//! HEC-RAS 7.0.1's numbering of faces, facepoints and fans (the "ledger").
//!
//! HEC-RAS keeps its mesh in index lists and numbers every element by the
//! position it was created at. The geometry built by [`super::hec`] does not
//! depend on those indices, but the HDF tables do. The ledger replays HEC's
//! list bookkeeping next to the geometric stages:
//!
//! - **Faces** are created while cells are initialized in HEC's TIN order
//!   ([`super::mesh_tin`]). Each cell lists its faces counter-clockwise from its
//!   face 0; a face not met before gets the next index, with the visiting cell
//!   as its first cell and the cell's counter-clockwise direction as `A -> B`.
//!   Perimeter faces are numbered at their place in that walk.
//! - **Facepoints** are created by visiting cells in index order and each cell's
//!   faces in list order; the start of face `t` becomes the next facepoint.
//! - **Facepoint face lists** start with the face that enters the facepoint in
//!   the creating cell's ring (interior facepoints) and run counter-clockwise;
//!   perimeter lists run counter-clockwise between their two perimeter faces.
//!   The list's first face is the first face of the HDF facepoint fan.
//! - **Perimeter splits** keep the split face's index for the first part,
//!   append the second part and the new facepoint, and insert the new face
//!   after the old one in the cell's list.
//! - **Collapses** keep the face's `A` facepoint index, splice `B`'s faces into
//!   `A`'s list in place of the collapsed face, drop the face from both cells'
//!   lists, and later compact faces and facepoints in order.
//!
//! These rules reproduce HEC-RAS 7.0.1's numbering. They are checked against HDF tables HEC-RAS 7.0.1 wrote (see
//! `docs/legacy-mesher.md`).

use super::construction::EdgeOwner;
use super::mesh_tin::TinOrder;
use crate::fxhash::FxHashMap as HashMap;
use std::sync::atomic::{AtomicU64, Ordering};

const NONE: u32 = u32::MAX;

#[derive(Debug, Clone, Copy)]
#[cfg_attr(test, derive(PartialEq, Eq))]
struct LFace {
    /// Facepoint slots.
    a: u32,
    b: u32,
    cell_a: u32,
    /// `NONE` for a perimeter face.
    cell_b: u32,
    alive: bool,
}

impl LFace {
    fn prev(&self, c: u32) -> u32 {
        if self.cell_a == c { self.a } else { self.b }
    }
    fn other(&self, c: u32) -> u32 {
        if self.cell_a == c {
            self.cell_b
        } else {
            self.cell_a
        }
    }
    fn perimeter(&self) -> bool {
        self.cell_b == NONE
    }
}

/// HEC-RAS's numbering, replayed alongside [`super::construction::Stage`].
#[derive(Debug, Clone)]
#[cfg_attr(test, derive(PartialEq, Eq))]
pub(crate) struct Ledger {
    faces: Vec<LFace>,
    /// Facepoint slot -> stage node (`NONE` once collapsed away).
    fp_node: Vec<u32>,
    /// Stage node -> facepoint slot (`NONE` when absent or collapsed away).
    node_fp: Vec<u32>,
    fp_faces: Vec<Vec<u32>>,
    cell_faces: Vec<Vec<u32>>,
    /// Set when an operation could not be replayed; the numbering is then unused.
    pub broken: Option<String>,
}

/// The final numbering, in HEC's order.
#[derive(Debug, Clone)]
pub(crate) struct Numbering {
    /// Stage node of each facepoint, in HEC facepoint order.
    pub facepoint_nodes: Vec<u32>,
    /// `(a, b, cell0, cell1)` per face in HEC order; facepoints are final
    /// indexes, `cell1 = u32::MAX` for perimeter faces.
    pub faces: Vec<(u32, u32, u32, u32)>,
    /// Real cell rings (final facepoint indexes) starting at HEC's face 0.
    pub rings: Vec<Vec<u32>>,
    /// First face of each facepoint's fan (final face index).
    pub fan_start: Vec<u32>,
}

impl Ledger {
    /// Build the numbering HEC has after creating faces and facepoints, from
    /// rings that already start at HEC's face 0. `perimeter(c, a, b)` tells
    /// whether ring edge `a -> b` of cell `c` is a perimeter face.
    #[cfg(test)]
    pub(crate) fn new(
        rings: &[Vec<u32>],
        order: &TinOrder,
        perimeter: impl Fn(u32, u32, u32) -> bool,
    ) -> Self {
        let n_nodes = rings
            .iter()
            .flat_map(|r| r.iter().copied())
            .max()
            .map_or(0, |m| m as usize + 1);
        Self::new_sequential(rings, order, n_nodes, perimeter)
    }

    /// Exact sequential construction (also used as fallback whenever `new_with_owner`
    /// detects a non-manifold or single-cell interior edge, so `broken` messages
    /// and partial state match verbatim).
    fn new_sequential(
        rings: &[Vec<u32>],
        order: &TinOrder,
        n_nodes: usize,
        perimeter: impl Fn(u32, u32, u32) -> bool,
    ) -> Self {
        let n = rings.len();
        let mut lg = Ledger {
            faces: Vec::with_capacity(rings.iter().map(Vec::len).sum::<usize>() / 2 + 8),
            fp_node: Vec::new(),
            node_fp: vec![NONE; n_nodes],
            fp_faces: Vec::new(),
            cell_faces: vec![Vec::new(); n],
            broken: None,
        };
        // Facepoints: cells by index, ring vertices in order.
        for r in rings {
            for &v in r {
                let vi = v as usize;
                if vi >= lg.node_fp.len() {
                    lg.node_fp.resize(vi + 1, NONE);
                }
                if lg.node_fp[vi] == NONE {
                    lg.node_fp[vi] = lg.fp_node.len() as u32;
                    lg.fp_node.push(v);
                }
            }
        }
        lg.fp_faces = vec![Vec::new(); lg.fp_node.len()];
        // Faces: cells in initialization order, ring edges in order.
        let mut by_rank: Vec<u32> = (0..n as u32).collect();
        by_rank.sort_by_key(|&c| order.init_rank.get(c as usize).copied().unwrap_or(u32::MAX));
        let mut interior: HashMap<(u32, u32), u32> = HashMap::default();
        for &c in &by_rank {
            let r = &rings[c as usize];
            let k = r.len();
            let mut list = Vec::with_capacity(k);
            for t in 0..k {
                let (a, b) = (r[t], r[(t + 1) % k]);
                let (sa, sb) = (lg.node_fp[a as usize], lg.node_fp[b as usize]);
                if perimeter(c, a, b) {
                    list.push(lg.faces.len() as u32);
                    lg.faces.push(LFace {
                        a: sa,
                        b: sb,
                        cell_a: c,
                        cell_b: NONE,
                        alive: true,
                    });
                    continue;
                }
                match interior.get(&(a.min(b), a.max(b))) {
                    None => {
                        interior.insert((a.min(b), a.max(b)), lg.faces.len() as u32);
                        list.push(lg.faces.len() as u32);
                        lg.faces.push(LFace {
                            a: sa,
                            b: sb,
                            cell_a: c,
                            cell_b: NONE,
                            alive: true,
                        });
                    }
                    Some(&f) => {
                        let face = &mut lg.faces[f as usize];
                        if face.cell_b != NONE || face.a != sb || face.b != sa {
                            lg.broken.get_or_insert(format!("face {a}-{b} of cell {c}"));
                        }
                        face.cell_b = c;
                        list.push(f);
                    }
                }
            }
            lg.cell_faces[c as usize] = list;
        }
        // The lowest such face, so the message does not depend on the map's
        // iteration order (with `RandomState` it changed from run to run).
        if lg.broken.is_none()
            && let Some(f) = interior
                .values()
                .copied()
                .filter(|&f| lg.faces[f as usize].cell_b == NONE)
                .min()
        {
            lg.broken = Some(format!("interior face {f} has one cell"));
        }
        lg.build_fp_lists();
        lg
    }

    /// Parallel prefix-sum construction using a shared [`EdgeOwner`].
    ///
    /// Exactness:
    /// 1. Facepoint numbering assigns each node `v` the index of its earliest
    ///    `(cell, ring_pos)` encounter. Recording `min(((c as u64) << 32) | t)`
    ///    atomically and collecting winners per cell range in ascending `c`
    ///    order yields the identical `fp_node`, `node_fp`, and `(c, t)` creator
    ///    pair for every facepoint.
    /// 2. `by_rank` is sorted stably by `order.init_rank`; `rank_of[c]` is
    ///    bijective on `0..n`. For every non-perimeter edge `(c, a, b)`, if
    ///    `owner.unique_owner(a, b) == Some(c)` and
    ///    `owner.unique_owner(b, a) == Some(d)` with `d != c`, the undirected
    ///    edge appears exactly twice among non-perimeter edges and is created
    ///    by whichever of `c, d` has smaller `rank_of`. Counting created faces
    ///    per `by_rank` chunk and taking prefix sums gives every created face
    ///    its exact sequential index without a hash table. Any non-manifold or
    ///    unmatched interior edge falls back to [`Self::new_sequential`].
    /// 3. Twin `cell_faces` slots are resolved in parallel from the creating
    ///    cell's small face list, and facepoint fan walks run in parallel from
    ///    each slot's `(c, t)` creator, merging `broken` in ascending slot
    ///    (hence ascending `(c, t)`) order.
    pub(crate) fn new_with_owner(
        rings: &[Vec<u32>],
        order: &TinOrder,
        n_nodes: usize,
        owner: &EdgeOwner,
        perimeter: impl Fn(u32, u32, u32) -> bool + Sync,
    ) -> Self {
        let n = rings.len();
        if n == 0 {
            return Self::new_sequential(rings, order, n_nodes, perimeter);
        }

        // 1. Facepoints via atomic min `(cell, ring_pos)` + prefix sums.
        let first_seen: Vec<AtomicU64> = (0..n_nodes).map(|_| AtomicU64::new(u64::MAX)).collect();
        let bounds_ok = crate::par::map_ranges(n, 4096, |range| {
            for c in range {
                for (t, &v) in rings[c].iter().enumerate() {
                    if v as usize >= n_nodes {
                        return false;
                    }
                    let key = ((c as u64) << 32) | (t as u64);
                    first_seen[v as usize].fetch_min(key, Ordering::Relaxed);
                }
            }
            true
        })
        .into_iter()
        .all(|ok| ok);
        if !bounds_ok {
            return Self::new_sequential(rings, order, n_nodes, perimeter);
        }
        let fp_chunks: Vec<Vec<(u32, u32, u32)>> = crate::par::map_ranges(n, 4096, |range| {
            let mut out = Vec::new();
            for c in range {
                for (t, &v) in rings[c].iter().enumerate() {
                    let key = ((c as u64) << 32) | (t as u64);
                    if first_seen[v as usize].load(Ordering::Relaxed) == key {
                        out.push((v, c as u32, t as u32));
                    }
                }
            }
            out
        });
        drop(first_seen);
        let n_fps: usize = fp_chunks.iter().map(Vec::len).sum();
        let mut fp_node: Vec<u32> = Vec::with_capacity(n_fps);
        let mut fp_creator: Vec<(u32, u32)> = Vec::with_capacity(n_fps);
        let mut node_fp: Vec<u32> = vec![NONE; n_nodes];
        for ch in fp_chunks {
            for (v, c, t) in ch {
                let s = fp_node.len() as u32;
                fp_node.push(v);
                fp_creator.push((c, t));
                node_fp[v as usize] = s;
            }
        }

        // 2. Initialization rank order (`by_rank` & inverse `rank_of`).
        let mut by_rank: Vec<u32> = (0..n as u32).collect();
        by_rank.sort_by_key(|&c| order.init_rank.get(c as usize).copied().unwrap_or(u32::MAX));
        let mut rank_of = vec![0u32; n];
        for (rk, &c) in by_rank.iter().enumerate() {
            rank_of[c as usize] = rk as u32;
        }

        // Pass 2a: verify manifold pairing and count created faces per rank chunk.
        let chunk_counts: Vec<Option<(usize, std::ops::Range<usize>)>> =
            crate::par::map_ranges(n, 4096, |range| {
                let mut created = 0usize;
                for rk in range.clone() {
                    let c = by_rank[rk];
                    let r = &rings[c as usize];
                    let k = r.len();
                    for t in 0..k {
                        let (a, b) = (r[t], r[(t + 1) % k]);
                        if perimeter(c, a, b) {
                            created += 1;
                        } else {
                            if owner.unique_owner(a, b) != Some(c) {
                                return None;
                            }
                            let d = owner.unique_owner(b, a)?;
                            if d == c || perimeter(d, b, a) {
                                return None;
                            }
                            if rank_of[c as usize] < rank_of[d as usize] {
                                created += 1;
                            }
                        }
                    }
                }
                Some((created, range))
            });
        let mut chunk_bases: Vec<(usize, std::ops::Range<usize>)> =
            Vec::with_capacity(chunk_counts.len());
        let mut total_faces = 0usize;
        for cc in chunk_counts {
            let Some((cnt, range)) = cc else {
                return Self::new_sequential(rings, order, n_nodes, perimeter);
            };
            chunk_bases.push((total_faces, range));
            total_faces += cnt;
        }

        // Pass 2b: create `LFace`s and cell-local created face slots in parallel.
        let built_chunks = crate::par::map(chunk_bases.len(), 1, |ci| {
            let (base, ref range) = chunk_bases[ci];
            let mut next_f = base as u32;
            let mut cfaces: Vec<LFace> = Vec::new();
            let mut ccells: Vec<(u32, Vec<u32>)> = Vec::with_capacity(range.len());
            for rk in range.clone() {
                let c = by_rank[rk];
                let r = &rings[c as usize];
                let k = r.len();
                let mut list = Vec::with_capacity(k);
                for t in 0..k {
                    let (a, b) = (r[t], r[(t + 1) % k]);
                    let (sa, sb) = (node_fp[a as usize], node_fp[b as usize]);
                    if perimeter(c, a, b) {
                        list.push(next_f);
                        cfaces.push(LFace {
                            a: sa,
                            b: sb,
                            cell_a: c,
                            cell_b: NONE,
                            alive: true,
                        });
                        next_f += 1;
                    } else {
                        let d = owner.unique_owner(b, a).expect("verified manifold");
                        if rank_of[c as usize] < rank_of[d as usize] {
                            list.push(next_f);
                            cfaces.push(LFace {
                                a: sa,
                                b: sb,
                                cell_a: c,
                                cell_b: d,
                                alive: true,
                            });
                            next_f += 1;
                        } else {
                            list.push(NONE);
                        }
                    }
                }
                ccells.push((c, list));
            }
            (cfaces, ccells)
        });
        let mut faces: Vec<LFace> = Vec::with_capacity(total_faces);
        let mut cell_faces: Vec<Vec<u32>> = vec![Vec::new(); n];
        for (cfaces, ccells) in built_chunks {
            faces.extend(cfaces);
            for (c, list) in ccells {
                cell_faces[c as usize] = list;
            }
        }

        // Pass 2c: resolve twin `NONE` slots in `cell_faces` in parallel.
        let twin_patches: Vec<Vec<(u32, u32, u32)>> = crate::par::map_ranges(n, 4096, |range| {
            let mut patches = Vec::new();
            for c in range {
                let cf = &cell_faces[c];
                let r = &rings[c];
                let k = r.len();
                for (t, &slot) in cf.iter().enumerate() {
                    if slot == NONE {
                        let (a, b) = (r[t], r[(t + 1) % k]);
                        let (sa, sb) = (node_fp[a as usize], node_fp[b as usize]);
                        let d = owner.unique_owner(b, a).expect("verified manifold");
                        let fi = cell_faces[d as usize]
                            .iter()
                            .copied()
                            .find(|&fi| {
                                fi != NONE && {
                                    let f = &faces[fi as usize];
                                    f.cell_a == d && f.cell_b == c as u32 && f.a == sb && f.b == sa
                                }
                            })
                            .expect("twin face created by earlier rank");
                        patches.push((c as u32, t as u32, fi));
                    }
                }
            }
            patches
        });
        for ch in twin_patches {
            for (c, t, fi) in ch {
                cell_faces[c as usize][t as usize] = fi;
            }
        }

        let mut lg = Ledger {
            faces,
            fp_node,
            node_fp,
            fp_faces: Vec::new(),
            cell_faces,
            broken: None,
        };

        // 3. Facepoint face lists in parallel, merging `broken` in ascending
        //    slot order (which matches ascending `(c, t)` creator order).
        let walk_chunks = crate::par::map_ranges(n_fps, 4096, |range| {
            let mut lists = Vec::with_capacity(range.len());
            let mut first_err: Option<(u32, u32)> = None;
            for s in range {
                let (c, t) = fp_creator[s];
                match lg.walk(c, t as usize) {
                    Some(l) => lists.push(l),
                    None => {
                        if first_err.is_none() {
                            first_err = Some((c, t));
                        }
                        lists.push(Vec::new());
                    }
                }
            }
            (lists, first_err)
        });
        let mut fp_faces = Vec::with_capacity(n_fps);
        for (lists, err) in walk_chunks {
            fp_faces.extend(lists);
            if lg.broken.is_none()
                && let Some((c, t)) = err
            {
                lg.broken = Some(format!("facepoint walk at cell {c} face {t}"));
            }
        }
        lg.fp_faces = fp_faces;
        lg
    }

    /// HEC's facepoint face lists, from the walk that creates each facepoint.
    fn build_fp_lists(&mut self) {
        let mut made = vec![false; self.fp_node.len()];
        for c in 0..self.cell_faces.len() as u32 {
            let k = self.cell_faces[c as usize].len();
            for i in 0..k {
                let fi = self.cell_faces[c as usize][i];
                let s = self.faces[fi as usize].prev(c);
                if made[s as usize] {
                    continue;
                }
                made[s as usize] = true;
                let list = self.walk(c, i);
                match list {
                    Some(l) => self.fp_faces[s as usize] = l,
                    None => {
                        self.broken
                            .get_or_insert(format!("facepoint walk at cell {c} face {i}"));
                    }
                }
            }
        }
    }

    fn next_ccw(&self, c: u32, f: u32) -> Option<u32> {
        let l = &self.cell_faces[c as usize];
        let i = l.iter().position(|&x| x == f)?;
        Some(l[(i + 1) % l.len()])
    }

    fn next_cw(&self, c: u32, f: u32) -> Option<u32> {
        let l = &self.cell_faces[c as usize];
        let i = l.iter().position(|&x| x == f)?;
        Some(l[(i + l.len() - 1) % l.len()])
    }

    /// Face list of the facepoint that starts face `i` of cell `c`.
    fn walk(&self, c: u32, i: usize) -> Option<Vec<u32>> {
        let cf = &self.cell_faces[c as usize];
        let fi = cf[i];
        let mut front: Vec<u32> = Vec::new(); // added at the beginning, in visit order
        let limit = self.faces.len() + 1;
        // Walk 1: clockwise around the facepoint.
        let (mut cell, mut f) = (c, fi);
        let mut hit_perimeter = self.faces[f as usize].perimeter();
        while !hit_perimeter {
            cell = self.faces[f as usize].other(cell);
            f = self.next_ccw(cell, f)?;
            if f == fi {
                // Closed: interior facepoint.
                let mut out: Vec<u32> = front.into_iter().rev().collect();
                out.push(fi);
                return Some(out);
            }
            front.push(f);
            if front.len() > limit {
                return None;
            }
            hit_perimeter = self.faces[f as usize].perimeter();
        }
        let mut out: Vec<u32> = front.into_iter().rev().collect();
        out.push(fi);
        // Walk 2: counter-clockwise from the cell's previous face.
        let mut cell = c;
        let mut f = cf[(i + cf.len() - 1) % cf.len()];
        out.push(f);
        while !self.faces[f as usize].perimeter() {
            cell = self.faces[f as usize].other(cell);
            f = self.next_cw(cell, f)?;
            out.push(f);
            if out.len() > limit {
                return None;
            }
        }
        Some(out)
    }

    /// Live interior faces in HEC's face order, as `(A node, B node, cell A,
    /// cell B)`.
    pub(crate) fn interior_faces(&self) -> Vec<(u32, u32, u32, u32)> {
        self.faces
            .iter()
            .filter(|f| f.alive && !f.perimeter())
            .filter_map(|f| {
                let (a, b) = (self.fp_node[f.a as usize], self.fp_node[f.b as usize]);
                (a != NONE && b != NONE).then_some((a, b, f.cell_a, f.cell_b))
            })
            .collect()
    }

    /// The facepoint slot of stage node `node`.
    pub(crate) fn slot(&self, node: u32) -> Option<u32> {
        let s = self.node_fp.get(node as usize).copied().unwrap_or(NONE);
        (s != NONE).then_some(s)
    }

    fn set_node_fp(&mut self, node: u32, slot: u32) {
        let i = node as usize;
        if i >= self.node_fp.len() {
            self.node_fp.resize(i + 1, NONE);
        }
        self.node_fp[i] = slot;
    }

    /// Stage nodes joined to `node` by a face, in HEC's facepoint face-list order.
    pub(crate) fn neighbour_nodes(&self, node: u32) -> Option<Vec<u32>> {
        let s = self.slot(node)?;
        let mut out = Vec::with_capacity(self.fp_faces[s as usize].len());
        for &f in &self.fp_faces[s as usize] {
            let face = &self.faces[f as usize];
            let o = if face.a == s { face.b } else { face.a };
            let v = self.fp_node[o as usize];
            if v == NONE {
                return None;
            }
            out.push(v);
        }
        Some(out)
    }

    /// HEC's global index of the interior face between nodes `a` and `b`.
    pub(crate) fn face_slot(&self, a: u32, b: u32) -> Option<u32> {
        let (sa, sb) = (self.slot(a)?, self.slot(b)?);
        self.fp_faces[sa as usize].iter().copied().find(|&f| {
            let face = &self.faces[f as usize];
            (face.a == sa && face.b == sb) || (face.a == sb && face.b == sa)
        })
    }

    /// `InsertBoundaryFacepointMaintainIndexing`: perimeter edge `a -> b` of
    /// cell `c` is split at the new stage node `q`.
    pub(crate) fn split(&mut self, c: u32, a: u32, b: u32, q: u32) {
        if self.broken.is_some() {
            return;
        }
        let (Some(sa), Some(sb)) = (self.slot(a), self.slot(b)) else {
            self.broken = Some(format!("split of unknown edge {a}-{b}"));
            return;
        };
        let Some(pos) = self.cell_faces[c as usize].iter().position(|&f| {
            let face = &self.faces[f as usize];
            face.perimeter() && face.cell_a == c && face.a == sa && face.b == sb
        }) else {
            self.broken = Some(format!("split face {a}-{b} not in cell {c}"));
            return;
        };
        let f = self.cell_faces[c as usize][pos];
        let s = self.fp_node.len() as u32;
        let g = self.faces.len() as u32;
        self.fp_node.push(q);
        self.set_node_fp(q, s);
        self.faces.push(LFace {
            a: s,
            b: sb,
            cell_a: c,
            cell_b: NONE,
            alive: true,
        });
        if let Some(x) = self.fp_faces[sb as usize].iter_mut().find(|x| **x == f) {
            *x = g;
        }
        self.fp_faces.push(vec![g, f]);
        self.faces[f as usize].b = s;
        self.cell_faces[c as usize].insert(pos + 1, g);
    }

    /// `CollapseFace` of the face between stage nodes `keep` and `gone`; the
    /// stage keeps node `keep`.
    pub(crate) fn collapse(&mut self, keep: u32, gone: u32) {
        if self.broken.is_some() {
            return;
        }
        let Some(f) = self.face_slot(keep, gone) else {
            self.broken = Some(format!("collapse of unknown face {keep}-{gone}"));
            return;
        };
        let face = self.faces[f as usize];
        let (sa, sb) = (face.a, face.b);
        let is_per = |lg: &Ledger, s: u32| {
            lg.fp_faces[s as usize]
                .iter()
                .any(|&x| lg.faces[x as usize].perimeter())
        };
        let touches_perimeter = is_per(self, sa) || is_per(self, sb);
        for c in [face.cell_a, face.cell_b] {
            if c != NONE {
                self.cell_faces[c as usize].retain(|&x| x != f);
            }
        }
        let la = std::mem::take(&mut self.fp_faces[sa as usize]);
        let lb = std::mem::take(&mut self.fp_faces[sb as usize]);
        let mut list = Vec::with_capacity(la.len() + lb.len());
        for &g in &la {
            if g == f {
                let Some(mut j) = lb.iter().position(|&x| x == f) else {
                    self.broken = Some(format!("face {f} missing at its facepoint"));
                    return;
                };
                for _ in 0..lb.len().saturating_sub(1) {
                    j = (j + 1) % lb.len();
                    list.push(lb[j]);
                }
            } else {
                list.push(g);
            }
        }
        for &g in &list {
            let x = &mut self.faces[g as usize];
            if x.a == sb {
                x.a = sa;
            } else if x.b == sb {
                x.b = sa;
            }
        }
        if touches_perimeter && !list.is_empty() {
            let per = |g: u32| self.faces[g as usize].perimeter();
            let mut k = 0;
            while !(per(list[0]) && per(list[list.len() - 1])) && k != list.len() {
                list.rotate_left(1);
                k += 1;
            }
        }
        self.fp_faces[sa as usize] = list;
        self.faces[f as usize].alive = false;
        self.fp_node[sa as usize] = keep;
        self.fp_node[sb as usize] = NONE;
        self.set_node_fp(gone, NONE);
        self.set_node_fp(keep, sa);
    }

    /// Compact faces and facepoints in order (`SqueezeNullFFP`) and express the
    /// numbering in final indexes.
    pub(crate) fn finish(&self) -> Result<Numbering, String> {
        if let Some(b) = &self.broken {
            return Err(b.clone());
        }
        let mut fp_final = vec![NONE; self.fp_node.len()];
        let mut facepoint_nodes = Vec::with_capacity(self.fp_node.len());
        let mut live_slots = Vec::with_capacity(self.fp_node.len());
        for (s, &v) in self.fp_node.iter().enumerate() {
            if v != NONE {
                fp_final[s] = facepoint_nodes.len() as u32;
                facepoint_nodes.push(v);
                live_slots.push(s as u32);
            }
        }
        let mut face_final = vec![NONE; self.faces.len()];
        let mut faces = Vec::with_capacity(self.faces.len());
        for (i, f) in self.faces.iter().enumerate() {
            if f.alive {
                face_final[i] = faces.len() as u32;
                let (a, b) = (fp_final[f.a as usize], fp_final[f.b as usize]);
                if a == NONE || b == NONE {
                    return Err(format!("face {i} uses a removed facepoint"));
                }
                faces.push((a, b, f.cell_a, f.cell_b));
            }
        }
        let ring_chunks = crate::par::map_ranges(self.cell_faces.len(), 4096, |range| {
            range
                .map(|c| {
                    self.cell_faces[c]
                        .iter()
                        .map(|&f| fp_final[self.faces[f as usize].prev(c as u32) as usize])
                        .collect::<Vec<u32>>()
                })
                .collect::<Vec<_>>()
        });
        let mut rings = Vec::with_capacity(self.cell_faces.len());
        for ch in ring_chunks {
            rings.extend(ch);
        }
        let fan_start = crate::par::map(live_slots.len(), 8192, |idx| {
            let s = live_slots[idx] as usize;
            self.fp_faces[s]
                .first()
                .map_or(NONE, |&f| face_final[f as usize])
        });
        Ok(Numbering {
            facepoint_nodes,
            faces,
            rings,
            fan_start,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// 2x2 grid of unit cells on a 3x3 node lattice (node = 3 * row + col),
    /// cells 0..4 row-major from the bottom left, rings CCW from the bottom edge.
    fn grid() -> (Vec<Vec<u32>>, TinOrder) {
        let rings = vec![
            vec![0, 1, 4, 3],
            vec![1, 2, 5, 4],
            vec![3, 4, 7, 6],
            vec![4, 5, 8, 7],
        ];
        let order = TinOrder {
            init_rank: vec![0, 1, 2, 3],
            fans: crate::legacy::mesh_tin::Fans::from_vecs(&vec![vec![]; 4]),
            offset: [0.0, 0.0],
            tin: Default::default(),
        };
        (rings, order)
    }

    fn per(rings: &[Vec<u32>]) -> impl Fn(u32, u32, u32) -> bool + '_ {
        move |c, a, b| {
            !rings.iter().enumerate().any(|(d, r)| {
                d as u32 != c && (0..r.len()).any(|i| r[i] == b && r[(i + 1) % r.len()] == a)
            })
        }
    }

    #[test]
    fn a_broken_numbering_names_the_lowest_single_cell_face() {
        // No edge declared a perimeter face: every outer edge becomes an
        // interior face with one cell; the message names the lowest (face 0).
        let (rings, order) = grid();
        for _ in 0..3 {
            let lg = Ledger::new(&rings, &order, |_, _, _| false);
            assert_eq!(lg.broken.as_deref(), Some("interior face 0 has one cell"));
        }
    }

    #[test]
    fn grid_numbering() {
        let (rings, order) = grid();
        let lg = Ledger::new(&rings, &order, per(&rings));
        let n = lg.finish().unwrap();
        // Facepoints in first appearance over cells by index.
        assert_eq!(n.facepoint_nodes, vec![0, 1, 4, 3, 2, 5, 7, 6, 8]);
        assert_eq!(n.faces.len(), 12);
        // Face 0: cell 0's bottom edge, perimeter; face 1: 1 -> 4 between cells 0 and 1.
        assert_eq!(n.faces[0], (0, 1, 0, NONE));
        assert_eq!(n.faces[1], (1, 2, 0, 1));
        assert_eq!(n.rings[0], vec![0, 1, 2, 3]);
        // Centre facepoint (node 4, final 2) is created by cell 0 at its face 2;
        // its fan starts with cell 0's face entering it (1 -> 4 = face 1).
        assert_eq!(n.fan_start[2], 1);
    }

    #[test]
    fn collapse_keeps_a_slot_and_compacts() {
        let (rings, order) = grid();
        let mut lg = Ledger::new(&rings, &order, per(&rings));
        // Collapse face 1 -> 4 (A = node 1): the stage keeps node 4.
        lg.collapse(4, 1);
        let n = lg.finish().unwrap();
        assert_eq!(n.faces.len(), 11);
        // Node 4 takes node 1's slot (index 1); node 4's old slot is removed.
        assert_eq!(n.facepoint_nodes, vec![0, 4, 3, 2, 5, 7, 6, 8]);
        assert_eq!(n.rings[0], vec![0, 1, 2]);
    }

    #[test]
    fn split_appends_face_and_facepoint() {
        let (rings, order) = grid();
        let mut lg = Ledger::new(&rings, &order, per(&rings));
        lg.split(0, 0, 1, 9);
        let n = lg.finish().unwrap();
        assert_eq!(n.facepoint_nodes.len(), 10);
        assert_eq!(*n.facepoint_nodes.last().unwrap(), 9);
        assert_eq!(n.faces[0], (0, 9, 0, NONE));
        assert_eq!(*n.faces.last().unwrap(), (9, 1, 0, NONE));
        assert_eq!(n.rings[0], vec![0, 9, 1, 2, 3]);
    }

    #[test]
    fn parallel_new_with_owner_matches_sequential_and_fallback() {
        // 80x80 grid with scrambled init_rank so cells create faces in non-index order.
        let k = 80u32;
        let n_nodes = ((k + 1) * (k + 1)) as usize;
        let mut rings = Vec::with_capacity((k * k) as usize);
        let mut init_rank = Vec::with_capacity((k * k) as usize);
        for j in 0..k {
            for i in 0..k {
                let p = j * (k + 1) + i;
                rings.push(vec![p, p + 1, p + k + 2, p + k + 1]);
                let c = j * k + i;
                // Deterministic permutation of init ranks with occasional ties.
                init_rank.push(((c.wrapping_mul(2654435761)) >> 16) % ((k * k) / 2));
            }
        }
        let order = TinOrder {
            init_rank,
            fans: crate::legacy::mesh_tin::Fans::from_vecs(&vec![vec![]; rings.len()]),
            offset: [0.0, 0.0],
            tin: Default::default(),
        };
        let is_perim = |a: u32, b: u32| -> bool {
            let (ax, ay) = (a % (k + 1), a / (k + 1));
            let (bx, by) = (b % (k + 1), b / (k + 1));
            (ay == 0 && by == 0)
                || (ay == k && by == k)
                || (ax == 0 && bx == 0)
                || (ax == k && bx == k)
        };
        let owner = EdgeOwner::from_rings(&rings, n_nodes, |_, a, b| is_perim(a, b));
        let seq = Ledger::new(&rings, &order, |_, a, b| is_perim(a, b))
            .finish()
            .unwrap();
        let par1 = crate::par::with_threads(1, || {
            Ledger::new_with_owner(&rings, &order, n_nodes, &owner, |_, a, b| is_perim(a, b))
                .finish()
                .unwrap()
        });
        let par8 = crate::par::with_threads(8, || {
            Ledger::new_with_owner(&rings, &order, n_nodes, &owner, |_, a, b| is_perim(a, b))
                .finish()
                .unwrap()
        });
        assert_eq!(seq.facepoint_nodes, par1.facepoint_nodes);
        assert_eq!(seq.faces, par1.faces);
        assert_eq!(seq.rings, par1.rings);
        assert_eq!(seq.fan_start, par1.fan_start);
        assert_eq!(seq.facepoint_nodes, par8.facepoint_nodes);
        assert_eq!(seq.faces, par8.faces);
        assert_eq!(seq.rings, par8.rings);
        assert_eq!(seq.fan_start, par8.fan_start);

        // Broken fallback: no edge declared perimeter -> exact same error message.
        let owner_all = EdgeOwner::from_rings(&rings, n_nodes, |_, _, _| false);
        let broken_seq = Ledger::new(&rings, &order, |_, _, _| false);
        let broken_par = crate::par::with_threads(8, || {
            Ledger::new_with_owner(&rings, &order, n_nodes, &owner_all, |_, _, _| false)
        });
        assert_eq!(broken_seq.broken, broken_par.broken);
        assert!(broken_par.broken.is_some());
    }
}
