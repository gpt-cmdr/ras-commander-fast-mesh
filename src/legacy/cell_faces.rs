//! HEC-RAS 7.0.1's topological face construction and its perimeter checks.
//!
//! cell and face construction builds each cell's face list from its TIN fan:
//! it never clips a Voronoi region. facepoint construction then walks around every
//! facepoint and rejects the mesh (`FacePerimeterConnectionError`, "n face
//! errors detected on the perimeter of the mesh") when:
//!
//! - an interior facepoint's walk reaches a perimeter face;
//! - a facepoint's two faces in its creating cell lead to the same neighbour;
//! - a perimeter facepoint does not have exactly three faces;
//! - two perimeter faces of one cell share an intermediate perimeter vertex.
//!
//! The geometric pipeline in [`super`] reproduces the accepted meshes. This
//! module replays the construction on HEC's own TIN ([`super::mesh_tin`]) only to
//! decide whether HEC-RAS accepts the mesh, and which cells it reports.

use super::mesh_tin::{TinArithmetic, TinOrder, TinTris};
use super::tin_geometry;
use crate::fxhash::{FxHashMap as HashMap, FxHashSet as HashSet};
use crate::geom::Point;

const NONE: i32 = -1;
const INLINE_CELL: usize = 8;
const CELL_UNINIT: u8 = u8::MAX;
const CELL_OVERFLOW: u8 = (INLINE_CELL + 1) as u8;

#[derive(Clone, Copy)]
struct Face {
    cell_a: i32,
    cell_b: i32,
    /// Facepoint at the start and end of the face in `cell_a`'s list.
    fp_a: i32,
    fp_b: i32,
}

impl Face {
    fn other(&self, c: i32) -> i32 {
        if c == self.cell_a {
            self.cell_b
        } else {
            self.cell_a
        }
    }
    fn either(&self, c: i32) -> bool {
        self.cell_a == c || self.cell_b == c
    }
    fn prev(&self, c: i32) -> i32 {
        if c == self.cell_a {
            self.fp_a
        } else {
            self.fp_b
        }
    }
    fn next(&self, c: i32) -> i32 {
        if c == self.cell_a {
            self.fp_b
        } else {
            self.fp_a
        }
    }
    fn set_prev(&mut self, c: i32, v: i32) {
        if c == self.cell_a {
            self.fp_a = v
        } else {
            self.fp_b = v
        }
    }
    fn set_next(&mut self, c: i32, v: i32) {
        if c == self.cell_a {
            self.fp_b = v
        } else {
            self.fp_a = v
        }
    }
}

/// Inline per-cell face list (`<= 8` faces without heap allocation; larger
/// cells spill to `extra`). Eliminates millions of small per-cell heap
/// allocations while `replay` runs concurrently with the main meshing threads.
#[derive(Clone, Copy)]
struct CellFaces {
    len: u8,
    buf: [u32; INLINE_CELL],
}

impl CellFaces {
    const UNINIT: Self = Self {
        len: CELL_UNINIT,
        buf: [0; INLINE_CELL],
    };
}

#[inline]
fn cell_slice<'a>(
    cells: &'a [CellFaces],
    extra: &'a HashMap<usize, Vec<u32>>,
    c: usize,
) -> &'a [u32] {
    let cf = &cells[c];
    if cf.len <= INLINE_CELL as u8 {
        &cf.buf[..cf.len as usize]
    } else {
        extra[&c].as_slice()
    }
}

/// Inputs in absolute coordinates.
pub(crate) struct Inputs<'a> {
    pub order: &'a TinOrder,
    /// HEC's cell centres.
    pub centers: &'a [Point],
    /// The counter-clockwise perimeter and its extent diagonal.
    pub perimeter: &'a [Point],
    /// The vertex after each perimeter vertex in its part.
    pub perimeter_next: &'a [usize],
    pub perimeter_diag: f64,
    pub arith: TinArithmetic,
    /// `ActualMinFaceLengthRatio` (0 disables the short-face rule).
    pub ratio: f64,
    /// The TIN filter tolerance.
    pub filter_tol: f64,
}

/// Successor and part of each vertex of a perimeter stored as
/// parts one after another (`next[i]`: the vertex after `i` in its part).
pub(crate) struct PartRing<'a> {
    next: &'a [usize],
    part: Vec<usize>,
}

impl<'a> PartRing<'a> {
    pub(crate) fn new(next: &'a [usize]) -> Self {
        let n = next.len();
        let mut part = vec![0; n];
        let (mut pid, mut start) = (0, 0);
        for i in 0..n {
            part[i] = pid;
            if next[i] == start {
                pid += 1;
                start = i + 1;
            }
        }
        Self { next, part }
    }

    pub(crate) fn next(&self, i: usize) -> usize {
        self.next[i]
    }

    /// HEC's `Polygon.PointsBetweenExclusive`: the vertices counter-clockwise
    /// strictly after the point at `s` (segment, fraction), up to and including
    /// the start of `e`'s segment; once round the whole part when `e` does not
    /// lie ahead of `s` on its segment. Nothing when the two points lie on
    /// different parts.
    pub(crate) fn between(&self, s: (usize, f64), e: (usize, f64)) -> Vec<usize> {
        if self.part[s.0] != self.part[e.0] || (s.0 == e.0 && s.1 < e.1) {
            return Vec::new();
        }
        let mut out = Vec::new();
        let mut v = self.next[s.0];
        loop {
            out.push(v);
            if v == e.0 || out.len() > self.next.len() {
                break;
            }
            v = self.next[v];
        }
        out
    }
}

/// Outcome of the replay.
#[derive(Debug, Clone, PartialEq)]
pub enum Verdict {
    /// HEC-RAS builds the mesh.
    Accepted,
    /// `FacePerimeterConnectionError` with these cells (distinct, ascending).
    Rejected(Vec<u32>),
    /// A case the replay does not model (HEC would raise `FatalPerimeterError`
    /// or fall back to a nearest-point projection).
    Unsupported(String),
}

fn circumcentre(a: Point, b: Point, c: Point) -> Option<Point> {
    let (bx, by) = (b[0] - a[0], b[1] - a[1]);
    let (cx, cy) = (c[0] - a[0], c[1] - a[1]);
    let (b_sq, c_sq) = (bx * bx + by * by, cx * cx + cy * cy);
    let d = 2.0 * (bx * cy - by * cx);
    if d == 0.0 {
        return None;
    }
    Some([
        a[0] + (cy * b_sq - by * c_sq) / d,
        a[1] + (bx * c_sq - cx * b_sq) / d,
    ])
}

/// HEC's counter-clockwise betweenness test on `(segment, fraction)` positions:
/// whether `mid` lies counter-clockwise from `start` before `end`, walking
/// segment indices from `start`'s and wrapping at `n`.
fn point_between_ccw(n: usize, start: (usize, f64), mid: (usize, f64), end: (usize, f64)) -> bool {
    if start.0 == end.0 {
        if start.1 == end.1 {
            return mid == start;
        }
        if start.1 < end.1 {
            return mid.0 == start.0 && mid.1 > start.1 && mid.1 < end.1;
        }
        return !(mid.0 == start.0 && mid.1 > end.1 && mid.1 < start.1);
    }
    let mut k = start.0;
    for _ in 0..=n {
        if k == n {
            k = 0;
        }
        if k == mid.0 {
            if mid.0 == start.0 {
                return mid.1 > start.1;
            }
            if mid.0 == end.0 {
                return mid.1 < end.1;
            }
            return true;
        }
        if k == end.0 {
            break;
        }
        k += 1;
    }
    false
}

/// cell and face construction followed by the facepoint checks. `inside` is the
/// buffered-perimeter containment test and `crosses` whether a segment meets
/// the perimeter, both in absolute coordinates.
pub(crate) fn replay(
    inp: &Inputs,
    inside: impl Fn(Point) -> bool,
    inside_unbuffered: impl Fn(Point) -> bool,
    crosses: impl Fn(Point, Point) -> bool,
) -> Verdict {
    let tin: &TinTris = &inp.order.tin;
    let off = inp.order.offset;
    let abs = |p: Point| [p[0] - off[0], p[1] - off[1]];
    let n = inp.centers.len();
    let sup = TinTris::SUPER as i32;
    // Circumcentre of each TIN triangle, computed once on first use.
    let mut cc_state: Vec<u8> = vec![0; tin.tris.len()];
    let mut cc_val: Vec<Point> = vec![[0.0, 0.0]; tin.tris.len()];
    let mut ccof = |t: u32| -> Option<Point> {
        let idx = t as usize;
        match cc_state[idx] {
            1 => Some(cc_val[idx]),
            2 => None,
            _ => {
                let [a, b, c] = tin.tris[idx].0.map(|i| tin.pts[i as usize]);
                match circumcentre(a, b, c) {
                    Some(p) => {
                        cc_state[idx] = 1;
                        cc_val[idx] = p;
                        Some(p)
                    }
                    None => {
                        cc_state[idx] = 2;
                        None
                    }
                }
            }
        }
    };

    // cell and face construction.
    let mut outside: Vec<u8> = vec![0; tin.tris.len()];
    let mut faces: Vec<Face> = Vec::with_capacity(3 * n);
    let mut cells: Vec<CellFaces> = vec![CellFaces::UNINIT; n];
    let mut extra: HashMap<usize, Vec<u32>> = HashMap::default();
    let mut list: Vec<u32> = Vec::with_capacity(16);
    let new_face = |faces: &mut Vec<Face>, a: i32, b: i32| -> u32 {
        let id = faces.len() as u32;
        faces.push(Face {
            cell_a: a,
            cell_b: b,
            fp_a: NONE,
            fp_b: NONE,
        });
        id
    };
    for t in 0..tin.tris.len() {
        for v in tin.tris[t].0 {
            let c = v as i32 - sup;
            if c < 0 || cells[c as usize].len != CELL_UNINIT {
                continue;
            }
            list.clear();
            for (before, q, after) in tin.tri_edge_tri(v, t as u32) {
                let d = q as i32 - sup;
                if d < 0 {
                    continue;
                }
                if cells[d as usize].len != CELL_UNINIT {
                    let other = cell_slice(&cells, &extra, d as usize);
                    if let Some(pos) = other.iter().position(|&f| faces[f as usize].either(c)) {
                        list.push(other[pos]);
                        let cw = other[(pos + other.len() - 1) % other.len()];
                        if faces[cw as usize].other(d) == NONE {
                            list.push(new_face(&mut faces, c, NONE));
                        }
                    }
                    continue;
                }
                let (Some(p1), Some(p2)) = (ccof(before), ccof(after)) else {
                    return Verdict::Unsupported("degenerate TIN triangle".into());
                };
                let (a1, a2) = (abs(p1), abs(p2));
                // Each triangle's circumcentre is tested once (`inside` is a
                // pure function of the point; each triangle is met up to six times).
                let mut outside_of = |t: u32, a: Point| -> bool {
                    let s = &mut outside[t as usize];
                    if *s == 0 {
                        *s = if inside(a) { 1 } else { 2 };
                    }
                    *s == 2
                };
                let before_out = outside_of(before, a1);
                let after_out = outside_of(after, a2);
                let (sv, sq) = (tin.pts[v as usize], tin.pts[q as usize]);
                let len = (sv[0] - sq[0]).hypot(sv[1] - sq[1]);
                if (p1[0] - p2[0]).hypot(p1[1] - p2[1]) < len * inp.ratio
                    && !before_out
                    && !after_out
                {
                    continue;
                }
                if !before_out || !after_out || crosses(a1, a2) {
                    list.push(new_face(&mut faces, c, d));
                    if after_out {
                        list.push(new_face(&mut faces, c, NONE));
                    }
                }
            }
            if list.len() <= INLINE_CELL {
                let mut buf = [0u32; INLINE_CELL];
                buf[..list.len()].copy_from_slice(&list);
                cells[c as usize] = CellFaces {
                    len: list.len() as u8,
                    buf,
                };
            } else {
                cells[c as usize].len = CELL_OVERFLOW;
                extra.insert(c as usize, list.clone());
            }
        }
    }
    drop(cc_state);
    drop(cc_val);
    drop(outside);
    if cells.iter().any(|c| c.len == CELL_UNINIT) {
        return Verdict::Unsupported("a cell was never initialized".into());
    }

    // facepoint construction.
    let pos_in = |cells: &[CellFaces], extra: &HashMap<usize, Vec<u32>>, c: i32, f: u32| -> usize {
        cell_slice(cells, extra, c as usize)
            .iter()
            .position(|&x| x == f)
            .expect("face in cell")
    };
    let next_ccw = |cells: &[CellFaces], extra: &HashMap<usize, Vec<u32>>, c: i32, f: u32| -> u32 {
        let l = cell_slice(cells, extra, c as usize);
        l[(pos_in(cells, extra, c, f) + 1) % l.len()]
    };
    let next_cw = |cells: &[CellFaces], extra: &HashMap<usize, Vec<u32>>, c: i32, f: u32| -> u32 {
        let l = cell_slice(cells, extra, c as usize);
        l[(pos_in(cells, extra, c, f) + l.len() - 1) % l.len()]
    };
    type Pop = (usize, f64);
    let mut dict: HashMap<u32, Option<Pop>> = HashMap::default();
    let mut internal: HashMap<u32, Vec<Point>> = HashMap::default();
    let mut fp_pos: Vec<Point> = Vec::with_capacity(n);
    let per = inp.perimeter;
    let mut bad: Vec<i32> = Vec::new();
    // Single reusable buffer for each facepoint's incident faces: the only use
    // of a facepoint's face list is checking `len != 3 && any perimeter face`
    // against `faces[f].cell_b == NONE` (immutable in this loop), so checking
    // inline avoids allocating ~N heap vectors.
    let mut fan_faces: Vec<u32> = Vec::with_capacity(8);
    let np = inp.perimeter.len();
    let pr = PartRing::new(inp.perimeter_next);
    let between =
        |s: Pop, e: Pop| -> Vec<Point> { pr.between(s, e).into_iter().map(|i| per[i]).collect() };
    for c in 0..n as i32 {
        let cl = cell_slice(&cells, &extra, c as usize);
        let nf = cl.len();
        for i in 0..nf {
            let f = cl[i];
            if faces[f as usize].prev(c) != NONE {
                continue;
            }
            // previous-facepoint computation.
            let cw = cl[(i + nf - 1) % nf];
            let (next_cell, prev_cell) = (faces[f as usize].other(c), faces[cw as usize].other(c));
            let (is_pop, pop, pos): (bool, Option<Pop>, Point) = if next_cell == NONE
                || prev_cell == NONE
            {
                if next_cell == NONE && prev_cell == NONE {
                    return Verdict::Unsupported("two consecutive perimeter faces".into());
                }
                let (b, rhr) = if next_cell == NONE {
                    (prev_cell, true)
                } else {
                    (next_cell, false)
                };
                let pr = tin_geometry::project_on(
                    inp.arith,
                    inp.centers[c as usize],
                    inp.centers[b as usize],
                    rhr,
                    inp.perimeter,
                    Some(inp.perimeter_next),
                    inp.perimeter_diag,
                );
                match pr {
                    Some((seg, t, q)) => (true, Some((seg, t)), q),
                    None => return Verdict::Unsupported("projection missed the perimeter".into()),
                }
            } else if next_cell == prev_cell {
                bad.push(next_cell);
                continue;
            } else {
                let Some(q) = tin_geometry::compute_center(
                    inp.arith,
                    inp.centers[c as usize],
                    inp.centers[next_cell as usize],
                    inp.centers[prev_cell as usize],
                ) else {
                    return Verdict::Unsupported("collinear facepoint centres".into());
                };
                (false, None, q)
            };
            let fp = fp_pos.len() as i32;
            fp_pos.push(pos);
            fan_faces.clear();
            fan_faces.push(f);
            faces[f as usize].set_prev(c, fp);
            let (mut walk_cell, mut walk_face) = (c, f);
            let mut closed = false;
            while faces[walk_face as usize].other(walk_cell) != NONE {
                walk_cell = faces[walk_face as usize].other(walk_cell);
                walk_face = next_ccw(&cells, &extra, walk_cell, walk_face);
                let p = faces[walk_face as usize].prev(walk_cell);
                if p == fp {
                    closed = true;
                    break;
                }
                if p != NONE {
                    return Verdict::Unsupported("facepoint walk met another facepoint".into());
                }
                faces[walk_face as usize].set_prev(walk_cell, fp);
                fan_faces.push(walk_face);
            }
            if !closed {
                if !is_pop {
                    bad.push(c);
                }
                match dict.remove(&walk_face) {
                    Some(stored) => {
                        let (Some(s), Some(e)) = (pop, stored) else {
                            return Verdict::Unsupported(
                                "perimeter face end without a projection".into(),
                            );
                        };
                        internal.insert(walk_face, between(s, e));
                    }
                    None => {
                        dict.insert(walk_face, pop);
                    }
                }
                faces[walk_face as usize].set_prev(walk_cell, fp);
                if !fan_faces.contains(&walk_face) {
                    fan_faces.push(walk_face);
                }
                // Second walk, clockwise.
                let (mut walk_cell, mut walk_face) = (c, cw);
                faces[walk_face as usize].set_next(walk_cell, fp);
                fan_faces.push(walk_face);
                let mut closed = false;
                while faces[walk_face as usize].other(walk_cell) != NONE {
                    walk_cell = faces[walk_face as usize].other(walk_cell);
                    walk_face = next_cw(&cells, &extra, walk_cell, walk_face);
                    let p = faces[walk_face as usize].next(walk_cell);
                    if p == fp {
                        closed = true;
                        break;
                    }
                    if p != NONE {
                        return Verdict::Unsupported("facepoint walk met another facepoint".into());
                    }
                    faces[walk_face as usize].set_next(walk_cell, fp);
                    fan_faces.push(walk_face);
                }
                if !closed {
                    if !is_pop {
                        bad.push(c);
                    }
                    match dict.remove(&walk_face) {
                        Some(stored) => {
                            let (Some(e), Some(s)) = (pop, stored) else {
                                return Verdict::Unsupported(
                                    "perimeter face end without a projection".into(),
                                );
                            };
                            internal.insert(walk_face, between(s, e));
                        }
                        None => {
                            dict.insert(walk_face, pop);
                        }
                    }
                    faces[walk_face as usize].set_next(walk_cell, fp);
                    if !fan_faces.contains(&walk_face) {
                        fan_faces.push(walk_face);
                    }
                }
            }
            if fan_faces.len() != 3
                && fan_faces
                    .iter()
                    .any(|&fi| faces[fi as usize].cell_b == NONE)
            {
                for &fi in &fan_faces {
                    bad.push(faces[fi as usize].cell_a);
                    bad.push(faces[fi as usize].cell_b);
                }
            }
        }
    }
    // Interior faces that cross the perimeter get its vertices as
    // intermediate points (the outside part runs along the perimeter).
    let tol = inp.filter_tol;
    let seg_x = |s: (Point, Point), r: (Point, Point)| -> Option<(Point, f64)> {
        let (d1, d2) = (
            [s.1[0] - s.0[0], s.1[1] - s.0[1]],
            [r.1[0] - r.0[0], r.1[1] - r.0[1]],
        );
        let den = d2[1] * d1[0] - d2[0] * d1[1];
        if den == 0.0 {
            return None;
        }
        let (e1, e2) = (s.0[1] - r.0[1], s.0[0] - r.0[0]);
        let t1 = (d2[0] * e1 - d2[1] * e2) / den;
        let t2 = (d1[0] * e1 - d1[1] * e2) / den;
        ((0.0..=1.0).contains(&t1) && (0.0..=1.0).contains(&t2))
            .then(|| ([s.0[0] + t1 * d1[0], s.0[1] + t1 * d1[1]], t1))
    };
    let perim_len: Vec<f64> = (0..np)
        .map(|i| {
            let (a, b) = (per[i], per[pr.next(i)]);
            (b[0] - a[0]).hypot(b[1] - a[1])
        })
        .collect();
    // `Polygon.DistanceAlong` and `Length` run over the parts in storage
    // order, as HEC holds them.
    let mut from_start = vec![0.0; np];
    let mut total = 0.0;
    for i in 0..np {
        from_start[i] = total;
        total += perim_len[i];
    }
    let along = |seg: usize, t: f64| from_start[seg] + t * perim_len[seg];
    for (fi, f) in faces.iter().enumerate() {
        if f.cell_b == NONE || f.fp_a < 0 || f.fp_b < 0 {
            continue;
        }
        let (a, b) = (fp_pos[f.fp_a as usize], fp_pos[f.fp_b as usize]);
        let len = (b[0] - a[0]).hypot(b[1] - a[1]);
        if len == 0.0 {
            continue;
        }
        let (ta, tb) = (tol / len, (len - tol) / len);
        let sa = [a[0] + ta * (b[0] - a[0]), a[1] + ta * (b[1] - a[1])];
        let sb = [a[0] + tb * (b[0] - a[0]), a[1] + tb * (b[1] - a[1])];
        if !crosses(sa, sb) {
            continue;
        }
        let hits: Vec<(Point, usize, f64)> = (0..np)
            .filter_map(|i| seg_x((per[i], per[pr.next(i)]), (a, b)).map(|(q, t)| (q, i, t)))
            .collect();
        if hits.len() <= 1 {
            continue;
        }
        // the travel direction through the first three crossings, or
        // the shortest-arc travel direction for two.
        let forward = if hits.len() > 2 {
            point_between_ccw(
                np,
                (hits[0].1, hits[0].2),
                (hits[1].1, hits[1].2),
                (hits[2].1, hits[2].2),
            )
        } else {
            let d = (along(hits[1].1, hits[1].2) - along(hits[0].1, hits[0].2)).rem_euclid(total);
            d <= 0.5 * total
        };
        let mut acc: Vec<Point> = Vec::new();
        let mut out: Vec<Point> = Vec::new();
        for k in 0..hits.len() - 1 {
            let (p, q) = (hits[k], hits[k + 1]);
            let mid = [(p.0[0] + q.0[0]) * 0.5, (p.0[1] + q.0[1]) * 0.5];
            if inside_unbuffered(mid) {
                continue;
            }
            acc.push(p.0);
            // Segment ends from p's segment towards q's, by segment index
            // (HEC's loop never wraps round the perimeter): each segment's
            // end going forward, its start going back.
            if forward {
                for k in p.1..q.1 {
                    acc.push(per[pr.next(k)]);
                }
            } else {
                for k in (q.1 + 1..=p.1).rev() {
                    acc.push(per[k]);
                }
            }
            acc.push(q.0);
            out.extend_from_slice(&acc);
        }
        if !out.is_empty() {
            internal.entry(fi as u32).or_default().extend(out);
        }
    }
    if !internal.is_empty() {
        let mut has_internal = vec![false; faces.len()];
        for &fi in internal.keys() {
            has_internal[fi as usize] = true;
        }
        let mut seen: HashSet<(u64, u64)> = HashSet::default();
        for ci in 0..n {
            let cl = cell_slice(&cells, &extra, ci);
            if !cl.iter().any(|&f| has_internal[f as usize]) {
                continue;
            }
            seen.clear();
            let mut dup = false;
            for &f in cl {
                if has_internal[f as usize]
                    && let Some(v) = internal.get(&f)
                    && v.iter()
                        .any(|p| !seen.insert((p[0].to_bits(), p[1].to_bits())))
                {
                    dup = true;
                    break;
                }
            }
            if dup {
                bad.push(ci as i32);
            }
        }
    }
    let mut bad: Vec<u32> = bad
        .into_iter()
        .filter(|&c| c >= 0)
        .map(|c| c as u32)
        .collect();
    bad.sort_unstable();
    bad.dedup();
    if bad.is_empty() {
        Verdict::Accepted
    } else {
        Verdict::Rejected(bad)
    }
}
