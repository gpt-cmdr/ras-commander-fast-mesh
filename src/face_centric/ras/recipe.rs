//! RAS2025's default post-processing recipe for paved (triangular) regions
//! (v4): `SwapEdges`, `Smooth(10)`, `RemoveFaces(0)`, `Smooth(10)`,
//! `Split(0.9)`.
//!
//! Independent implementation of the behavior of RAS2025 0.1.0.5048 on a
//! small "sliding mesh" model built the way RAS2025 builds its region mesh
//! from the paver's TIN, so node, face and adjacency orders (which fix the
//! floating-point sums and the Gauss-Seidel update order) agree:
//! - nodes are TIN points (the 8 octagon points deleted); cells are the
//!   kept triangles in index order; faces are numbered by first use;
//! - arc facepoints are constrained: endpoints are fixed, interior ones are
//!   fixed on sized ("Constrained") arcs and slide along boundary or
//!   breakline arcs otherwise;
//! - face target lengths are the global size function at face midpoints,
//!   rounded to float32.

use super::sizefn::SizeFunction;
use super::tin::{Tin, circumcenter, cross, dist, in_circle};
use crate::geom::Point;

const FREE: isize = -1;
const FIXED: isize = -2;

/// .NET `Math.Max`.
fn nmax(a: f64, b: f64) -> f64 {
    if a != b {
        if a.is_nan() || b < a { a } else { b }
    } else if b.is_sign_negative() {
        a
    } else {
        b
    }
}

#[derive(Debug, Clone)]
pub struct Constraint {
    pub line: Vec<Point>,
    pub cum: Vec<f64>,
    /// Nodes on it may slide (else fixed).
    pub slide: bool,
}

impl Constraint {
    fn new(line: Vec<Point>, slide: bool) -> Self {
        let mut cum = Vec::with_capacity(line.len());
        let mut s = 0.0;
        for w in line.windows(2) {
            s += dist(w[0], w[1]);
            cum.push(s);
        }
        Constraint { line, cum, slide }
    }

    /// Nearest point `(point, segment, fraction)` (first strict minimum).
    fn nearest(&self, q: Point) -> (Point, usize, f64) {
        let mut best = f64::INFINITY;
        let mut seg = 0usize;
        for j in 0..self.line.len() - 1 {
            let (a, b) = (self.line[j], self.line[j + 1]);
            let dx = b[0] - a[0];
            let dy = b[1] - a[1];
            let l2 = dx * dx + dy * dy;
            let d2 = if l2 == 0.0 {
                (q[0] - a[0]).powi(2) + (q[1] - a[1]).powi(2)
            } else {
                let dot = dx * (q[0] - a[0]) + dy * (q[1] - a[1]);
                let u = dot / l2;
                if u <= 0.0 {
                    (q[0] - a[0]) * (q[0] - a[0]) + (q[1] - a[1]) * (q[1] - a[1])
                } else if u >= 1.0 {
                    (q[0] - b[0]) * (q[0] - b[0]) + (q[1] - b[1]) * (q[1] - b[1])
                } else {
                    let pa = (q[0] - a[0]) * (q[0] - a[0]) + (q[1] - a[1]) * (q[1] - a[1]);
                    (pa - u * dot).max(0.0)
                }
            };
            if d2 < best {
                best = d2;
                seg = j;
            }
        }
        let (a, b) = (self.line[seg], self.line[seg + 1]);
        let dx = b[0] - a[0];
        let dy = b[1] - a[1];
        let l2 = dx * dx + dy * dy;
        let t = if l2 == 0.0 {
            0.0
        } else {
            ((dx * (q[0] - a[0]) + dy * (q[1] - a[1])) / l2).clamp(0.0, 1.0)
        };
        let p = if t <= 0.0 {
            a
        } else if t >= 1.0 {
            b
        } else {
            [a[0] + t * dx, a[1] + t * dy]
        };
        (p, seg, t)
    }

    fn along(&self, seg: usize, frac: f64) -> f64 {
        let before = if seg > 0 { self.cum[seg - 1] } else { 0.0 };
        before + dist(self.line[seg], self.line[seg + 1]) * frac
    }

    fn length(&self) -> f64 {
        self.cum.last().copied().unwrap_or(0.0)
    }
}

/// The region mesh after paving.
#[derive(Debug, Clone)]
pub struct SlidingMesh {
    pub pts: Vec<Point>,
    pub node_deleted: Vec<bool>,
    pub node_state: Vec<isize>,
    node_on: Vec<(Point, usize, f64)>,
    node_faces: Vec<Vec<usize>>,
    pub face_nodes: Vec<[usize; 2]>,
    face_cells: Vec<[isize; 2]>,
    face_constraint: Vec<isize>,
    face_target: Vec<f32>,
    face_deleted: Vec<bool>,
    pub cell_faces: Vec<Vec<(usize, usize)>>,
    pub cell_deleted: Vec<bool>,
    constraints: Vec<Constraint>,
}

/// One arc's facepoints and its constraint polyline, in RAS2025's
/// constraint order (region ring arcs, islands, breaklines).
pub struct ArcConstraint {
    pub nodes: Vec<Point>,
    pub line: Vec<Point>,
    pub slide: bool,
}

impl SlidingMesh {
    /// Build from the paver TIN (RAS2025 "CopyToDynMesh", "ConstrainMesh",
    /// "AnnotateScale").
    pub fn from_tin(tin: &Tin, arcs: &[ArcConstraint], sf: &SizeFunction) -> Result<Self, String> {
        let n = tin.pts.len();
        let mut m = SlidingMesh {
            pts: tin.pts.clone(),
            node_deleted: (0..n).map(|i| i < super::tin::SUPER).collect(),
            node_state: vec![FREE; n],
            node_on: vec![([0.0, 0.0], 0, 0.0); n],
            node_faces: vec![Vec::new(); n],
            face_nodes: Vec::new(),
            face_cells: Vec::new(),
            face_constraint: Vec::new(),
            face_target: Vec::new(),
            face_deleted: Vec::new(),
            cell_faces: Vec::new(),
            cell_deleted: Vec::new(),
            constraints: Vec::new(),
        };
        let mut lookup: crate::fxhash::FxHashMap<(usize, usize), usize> =
            crate::fxhash::map_with_capacity(3 * tin.tris.len());
        for r in tin.tris.iter().filter(|r| !r.deleted) {
            let c = m.cell_faces.len();
            m.cell_faces.push(Vec::with_capacity(3));
            m.cell_deleted.push(false);
            for i in 0..3 {
                let (u, v) = (r.p[i], r.p[(i + 1) % 3]);
                let (f, o) = if let Some(&f) = lookup.get(&(u, v)) {
                    (f, 0)
                } else if let Some(&f) = lookup.get(&(v, u)) {
                    (f, 1)
                } else {
                    let f = m.face_nodes.len();
                    m.face_nodes.push([u, v]);
                    m.face_cells.push([-1, -1]);
                    m.face_constraint.push(FREE);
                    m.face_target.push(-1.0);
                    m.face_deleted.push(false);
                    lookup.insert((u, v), f);
                    (f, 0)
                };
                m.face_cells[f][o] = c as isize;
                m.cell_faces[c].push((f, o));
            }
        }
        for (f, fnodes) in m.face_nodes.iter().enumerate() {
            m.node_faces[fnodes[0]].push(f);
            m.node_faces[fnodes[1]].push(f);
        }
        for (i, d) in m.node_deleted.iter_mut().enumerate() {
            if m.node_faces[i].is_empty() {
                *d = true;
            }
        }
        // Constraints: locate each arc facepoint (nearby-corner test).
        let e = tin
            .pts
            .iter()
            .fold([f64::MAX, f64::MAX, -f64::MAX, -f64::MAX], |e, p| {
                [
                    e[0].min(p[0]),
                    e[1].min(p[1]),
                    e[2].max(p[0]),
                    e[3].max(p[1]),
                ]
            });
        let tol = 1e-15 * e[0].abs().max(e[2].abs()).max(e[1].abs().max(e[3].abs()));
        let mut t = tin.tris.iter().position(|r| !r.deleted).unwrap_or(0);
        for a in arcs {
            let cs = m.constraints.len() as isize;
            m.constraints.push(Constraint::new(a.line.clone(), a.slide));
            let mut prev: Option<usize> = None;
            for (i, &q) in a.nodes.iter().enumerate() {
                let (tt, p) = tin.locate_near(q, tol, t);
                if let Some(tt) = tt {
                    t = tt;
                }
                let p = p.ok_or("arc facepoint missing from the paved TIN")?;
                if i == 0 || i == a.nodes.len() - 1 {
                    m.node_state[p] = FIXED;
                } else {
                    m.node_state[p] = cs;
                    m.node_on[p] = m.constraints[cs as usize].nearest(m.pts[p]);
                }
                if let Some(pr) = prev
                    && let Some(f) = m.face_between(pr, p)
                {
                    m.face_constraint[f] = cs;
                }
                prev = Some(p);
            }
        }
        for f in 0..m.face_nodes.len() {
            let [a, b] = m.face_nodes[f];
            let mid = [
                (m.pts[a][0] + m.pts[b][0]) * 0.5,
                (m.pts[a][1] + m.pts[b][1]) * 0.5,
            ];
            m.face_target[f] = sf.query(mid) as f32;
        }
        Ok(m)
    }

    fn face_between(&self, a: usize, b: usize) -> Option<usize> {
        self.node_faces[a].iter().copied().find(|&f| {
            let n = self.face_nodes[f];
            (n[0] == a && n[1] == b) || (n[0] == b && n[1] == a)
        })
    }

    fn back(&self, he: (usize, usize)) -> usize {
        self.face_nodes[he.0][he.1]
    }

    fn fwd(&self, he: (usize, usize)) -> usize {
        self.face_nodes[he.0][1 - he.1]
    }

    fn next_by_cell(&self, he: (usize, usize)) -> Option<(usize, usize)> {
        let c = self.face_cells[he.0][he.1];
        if c < 0 {
            return None;
        }
        let n = self.fwd(he);
        self.cell_faces[c as usize]
            .iter()
            .copied()
            .find(|&h| self.back(h) == n)
    }

    /// Half-edges leaving `n`, in adjacency-list order (no allocation).
    fn half_edges(&self, n: usize) -> impl Iterator<Item = (usize, usize)> + '_ {
        self.node_faces[n].iter().flat_map(move |&f| {
            let fnodes = self.face_nodes[f];
            [
                (fnodes[0] == n).then_some((f, 0)),
                (fnodes[1] == n).then_some((f, 1)),
            ]
            .into_iter()
            .flatten()
        })
    }

    /// Shoelace area over the cell's ring, in ring order (no allocation; the
    /// same operations as collecting the ring first).
    fn cell_area(&self, c: usize) -> f64 {
        let hs = &self.cell_faces[c];
        let n = hs.len();
        let mut s = 0.0;
        for i in 0..n {
            let (p, q) = (
                self.pts[self.back(hs[i])],
                self.pts[self.back(hs[(i + 1) % n])],
            );
            s += (p[1] + q[1]) * (q[0] - p[0]);
        }
        -1.0 * s * 0.5
    }

    fn is_fixed(&self, n: usize) -> bool {
        let s = self.node_state[n];
        s == FIXED || (s >= 0 && !self.constraints[s as usize].slide)
    }

    fn movable(&self) -> Vec<usize> {
        (0..self.pts.len())
            .filter(|&n| !self.node_deleted[n] && !self.is_fixed(n))
            .collect()
    }

    fn internal(&self) -> Vec<usize> {
        (0..self.pts.len())
            .filter(|&n| {
                !self.node_deleted[n]
                    && self.node_faces[n]
                        .iter()
                        .all(|&f| self.face_cells[f][0] >= 0 && self.face_cells[f][1] >= 0)
            })
            .collect()
    }

    fn bearing(&self, he: (usize, usize)) -> f64 {
        let (a, b) = (self.pts[self.back(he)], self.pts[self.fwd(he)]);
        let r = (b[1] - a[1]).atan2(b[0] - a[0]);
        if r < 0.0 {
            r + 2.0 * std::f64::consts::PI
        } else {
            r
        }
    }

    fn valid_move(&self, n: usize, p: Point) -> bool {
        // Half-edges sorted by bearing with a stable sort on precomputed
        // keys: the same order as sorting the half-edges by their bearing.
        const STACK: usize = 32;
        let mut stack = [(0.0f64, (0usize, 0usize)); STACK];
        let mut heap: Vec<(f64, (usize, usize))> = Vec::new();
        let mut k = 0usize;
        for he in self.half_edges(n) {
            let e = (self.bearing(he), he);
            if k < STACK {
                stack[k] = e;
            } else {
                if k == STACK {
                    heap.extend_from_slice(&stack);
                }
                heap.push(e);
            }
            k += 1;
        }
        let keyed: &mut [(f64, (usize, usize))] = if k <= STACK {
            &mut stack[..k]
        } else {
            &mut heap[..]
        };
        keyed.sort_by(|a, b| a.0.total_cmp(&b.0));
        let s = |i: usize| keyed[i].1;
        for i in 0..k {
            let si = s(i);
            let c = self.face_cells[si.0][si.1];
            if c < 0 {
                continue;
            }
            let j = (i + 1) % k;
            let sj = s(j);
            let (a, b) = (self.fwd(si), self.fwd(sj));
            if !(cross(p, self.pts[a], self.pts[b]) > 0.0) {
                return false;
            }
            if self.cell_faces[c as usize].len() > 3 {
                let Some(nx) = self.next_by_cell(si) else {
                    return false;
                };
                let a3 = self.fwd(nx);
                if !(cross(p, self.pts[a], self.pts[a3]) > 0.0) {
                    return false;
                }
                // Node before b in cell c.
                let flip = (sj.0, 1 - sj.1);
                let c2 = self.face_cells[flip.0][flip.1];
                if c2 >= 0 {
                    let b4 = self.cell_faces[c2 as usize]
                        .iter()
                        .copied()
                        .find(|&h| self.fwd(h) == self.back(flip))
                        .map(|h| self.back(h));
                    if let Some(b4) = b4
                        && !(cross(p, self.pts[b4], self.pts[b]) > 0.0)
                    {
                        return false;
                    }
                }
            }
        }
        true
    }

    fn slide_bounds(&self, n: usize) -> Result<(f64, f64), String> {
        let s = self.node_state[n] as usize;
        let c = &self.constraints[s];
        let (_, seg, fr) = self.node_on[n];
        let t0 = c.along(seg, fr);
        let mut lo = -1.0;
        let mut hi = -1.0;
        for &f in &self.node_faces[n] {
            if self.face_constraint[f] != s as isize {
                continue;
            }
            let [a, b] = self.face_nodes[f];
            let m = if a == n { b } else { a };
            let pm = if self.node_state[m] == s as isize {
                self.node_on[m]
            } else {
                c.nearest(self.pts[m])
            };
            let tm = c.along(pm.1, pm.2);
            if tm < t0 {
                lo = tm;
            } else if tm > t0 {
                hi = tm;
            } else {
                return Err("points along an arc slid on top of each other".into());
            }
        }
        let has_lo = lo >= 0.0;
        if !has_lo {
            lo = 0.0;
        }
        let has_hi = hi >= 0.0;
        if !has_hi {
            hi = c.length();
        }
        if has_lo {
            lo = t0.min(nmax((1.0 - 0.1) * lo + 0.1 * hi.min(t0), lo + 0.0));
        }
        if has_hi {
            hi = nmax(t0, ((1.0 - 0.1) * hi + 0.1 * lo.max(t0)).min(hi - 0.0));
        }
        Ok((lo, hi))
    }

    fn move_or_slide(&mut self, n: usize, p: Point) -> Result<bool, String> {
        let s = self.node_state[n];
        if s >= 0 {
            if p == self.pts[n] {
                return Ok(false);
            }
            let c = &self.constraints[s as usize];
            let pop = c.nearest(p);
            if pop.0 == self.pts[n] {
                return Ok(false);
            }
            if !self.valid_move(n, pop.0) {
                return Ok(false);
            }
            let (lo, hi) = self.slide_bounds(n)?;
            if lo == hi {
                return Ok(false);
            }
            let t = c.along(pop.1, pop.2);
            if t < lo || t > hi {
                return Ok(false);
            }
            self.node_on[n] = pop;
            self.pts[n] = pop.0;
            Ok(true)
        } else if s == FREE {
            if !self.valid_move(n, p) {
                return Ok(false);
            }
            self.pts[n] = p;
            Ok(true)
        } else {
            Ok(false)
        }
    }

    /// RAS2025 scaled, area-weighted smoothing (Gauss-Seidel in node order).
    pub fn smooth(&mut self, iterations: usize, sliding: bool) -> Result<(), String> {
        let nodes = if sliding {
            self.movable()
        } else {
            self.internal()
        };
        for _ in 0..iterations {
            let mut moved = 0;
            for &n in &nodes {
                if let Some(p) = self.scaled_point(n)? {
                    if !p[0].is_finite() || !p[1].is_finite() {
                        return Err("smoothing produced a non-finite point".into());
                    }
                    if self.move_or_slide(n, p)? {
                        moved += 1;
                    }
                }
            }
            if moved == 0 {
                break;
            }
        }
        Ok(())
    }

    fn scaled_point(&self, n: usize) -> Result<Option<Point>, String> {
        let p = self.pts[n];
        let h = || self.half_edges(n);
        let mut tbar = 0f32;
        let mut k = 0u32;
        for (f, _) in h() {
            let t = self.face_target[f];
            if t > 0.0 {
                tbar += t;
                k += 1;
            }
        }
        if k == 0 {
            return Ok(None);
        }
        tbar /= k as f32;
        let (mut sx, mut sy, mut w_sum) = (0.0f64, 0.0f64, 0.0f64);
        for he in h() {
            let f = he.0;
            let q = self.pts[self.fwd(he)];
            let mut t = self.face_target[f];
            if t < 0.0 {
                t = tbar;
            }
            let [ca, cb] = self.face_cells[f];
            if ca < 0 && cb < 0 {
                continue;
            }
            let mut dx = q[0] - p[0];
            let mut dy = q[1] - p[1];
            let len = (dx * dx + dy * dy).sqrt();
            let fc = self.face_constraint[f];
            if fc >= 0 {
                let s = (0f32 - t) as f64 / (len * len);
                dx *= s;
                dy *= s;
            } else {
                dx /= t as f64;
                dy /= t as f64;
            }
            let g = if fc >= 0 {
                h().map(|x| x.0)
                    .find(|&g| self.face_constraint[g] == fc)
                    .unwrap_or(f)
            } else {
                f
            };
            let [a, b] = self.face_cells[g];
            let area = |c: isize| self.cell_area(c as usize);
            let mut w = 0.0;
            w = if a < 0 { w + area(b) } else { w + area(a) };
            w = if b < 0 { w + area(a) } else { w + area(b) };
            w /= len;
            w = nmax(w, 0.01 * t as f64);
            dx *= w;
            dy *= w;
            w_sum += w;
            sx += dx;
            sy += dy;
        }
        let x = p[0] + sx * 0.25 * tbar as f64 / w_sum;
        let y = p[1] + sy * 0.25 * tbar as f64 / w_sum;
        if dist(p, [x, y]) < 1e-4 * tbar as f64 {
            return Ok(None);
        }
        Ok(Some([x, y]))
    }

    fn set_face_node(&mut self, f: usize, k: usize, node: usize) {
        let old = self.face_nodes[f][k];
        if let Some(i) = self.node_faces[old].iter().position(|&x| x == f) {
            self.node_faces[old].remove(i);
        }
        self.face_nodes[f][k] = node;
        self.node_faces[node].push(f);
    }

    /// RAS2025 `SwapEdges()`: Delaunay flips, up to five passes.
    pub fn swap_edges(&mut self) -> Result<usize, String> {
        let mut total = 0;
        for _ in 0..5 {
            let mut flipped = 0;
            let mut f = 0;
            while f < self.face_nodes.len() {
                if !self.face_deleted[f] && self.should_flip(f)? && self.flip(f) {
                    flipped += 1;
                }
                f += 1;
            }
            total += flipped;
            if flipped == 0 {
                break;
            }
        }
        Ok(total)
    }

    fn tri_cells(&self, f: usize) -> Option<(usize, usize)> {
        let [a, b] = self.face_cells[f];
        if a < 0 || b < 0 {
            return None;
        }
        let (a, b) = (a as usize, b as usize);
        if self.cell_faces[a].len() != 3 || self.cell_faces[b].len() != 3 {
            return None;
        }
        Some((a, b))
    }

    fn should_flip(&self, f: usize) -> Result<bool, String> {
        if self.tri_cells(f).is_none() {
            return Ok(false);
        }
        let [a, b] = self.face_nodes[f];
        let (Some(h1), Some(h3)) = (self.next_by_cell((f, 0)), self.next_by_cell((f, 1))) else {
            return Ok(false);
        };
        let c = self.fwd(h1);
        let d = self.fwd(h3);
        Ok(in_circle(self.pts[c], self.pts[a], self.pts[b], self.pts[d])? > 0.0)
    }

    fn flip(&mut self, f: usize) -> bool {
        if self.face_constraint[f] >= 0 {
            return false;
        }
        let Some((ca, cb)) = self.tri_cells(f) else {
            return false;
        };
        let a = self.back((f, 0));
        let b = self.fwd((f, 0));
        let (Some(h1), Some(h3)) = (self.next_by_cell((f, 0)), self.next_by_cell((f, 1))) else {
            return false;
        };
        let c = self.fwd(h1);
        let d = self.fwd(h3);
        if cross(self.pts[a], self.pts[d], self.pts[c]) <= 0.0
            || cross(self.pts[c], self.pts[d], self.pts[b]) <= 0.0
        {
            return false;
        }
        let (Some(h2), Some(h4)) = (self.next_by_cell(h1), self.next_by_cell(h3)) else {
            return false;
        };
        self.set_face_node(f, 0, c);
        self.set_face_node(f, 1, d);
        self.face_cells[h2.0][h2.1] = cb as isize;
        self.face_cells[h4.0][h4.1] = ca as isize;
        // Both cells are triangles: rewrite their rings in place.
        let ra = &mut self.cell_faces[ca];
        ra.clear();
        ra.extend_from_slice(&[h4, h1, (f, 0)]);
        let rb = &mut self.cell_faces[cb];
        rb.clear();
        rb.extend_from_slice(&[h2, h3, (f, 1)]);
        true
    }

    /// RAS2025 `RemoveFaces(threshold)`: merge triangle pairs whose
    /// circumcenters are crossed by more than `threshold` (relative).
    pub fn merge_triangles(&mut self, threshold: f64) -> Result<usize, String> {
        let faces: Vec<usize> = (0..self.face_nodes.len())
            .filter(|&f| !self.face_deleted[f] && self.face_constraint[f] < 0)
            .collect();
        // Per-cell (area, circumcenter), computed on first use.
        let mut info: Vec<Option<(f64, Point)>> = vec![None; self.cell_faces.len()];
        let mut keyed: Vec<(f64, usize)> = Vec::with_capacity(faces.len());
        for &f in &faces {
            let key = match self.tri_cells(f) {
                None => f64::MAX,
                Some((a, b)) => {
                    let mut get = |c: usize| -> Result<(f64, Point), String> {
                        if let Some(v) = info[c] {
                            return Ok(v);
                        }
                        let h = &self.cell_faces[c];
                        let p = self.pts[self.back(h[0])];
                        let q = self.pts[self.fwd(h[0])];
                        let r = self.pts[self.fwd(h[1])];
                        let area = cross(p, q, r).abs() * 0.5;
                        let cc = circumcenter(p, q, r).ok_or("collinear cell")?;
                        info[c] = Some((area, cc));
                        Ok((area, cc))
                    };
                    let (aa, ca) = get(a)?;
                    let (ab, cb) = get(b)?;
                    let [na, nb] = self.face_nodes[f];
                    let (ux, uy) = unit(
                        self.pts[nb][0] - self.pts[na][0],
                        self.pts[nb][1] - self.pts[na][1],
                    );
                    let (px, py) = unit(uy, -ux);
                    ((cb[0] - ca[0]) * px + (cb[1] - ca[1]) * py) / (aa + ab).sqrt()
                }
            };
            keyed.push((key, f));
        }
        keyed.sort_by(|x, y| x.0.total_cmp(&y.0));
        let mut merged = 0;
        for (key, f) in keyed {
            if key >= threshold {
                break;
            }
            if self.tri_cells(f).is_none() {
                continue;
            }
            let (Some(h1), Some(h3)) = (self.next_by_cell((f, 0)), self.next_by_cell((f, 1)))
            else {
                continue;
            };
            let c = self.fwd(h1);
            let d = self.fwd(h3);
            let [a, b] = self.face_nodes[f];
            if sin_turn(self.pts[c], self.pts[a], self.pts[d]) <= 0.087
                || sin_turn(self.pts[d], self.pts[b], self.pts[c]) <= 0.087
            {
                continue;
            }
            self.merge_cells(f);
            merged += 1;
        }
        Ok(merged)
    }

    fn merge_cells(&mut self, f: usize) {
        let ca = self.face_cells[f][0] as usize;
        let cb = self.face_cells[f][1] as usize;
        let after = |cell: &Vec<(usize, usize)>, he: (usize, usize)| -> Vec<(usize, usize)> {
            let k = cell.iter().position(|&h| h == he).unwrap_or(0);
            (1..cell.len())
                .map(|i| cell[(k + i) % cell.len()])
                .collect()
        };
        let mut list = after(&self.cell_faces[ca], (f, 0));
        let lb = after(&self.cell_faces[cb], (f, 1));
        for &h in &lb {
            self.face_cells[h.0][h.1] = ca as isize;
        }
        list.extend(lb);
        self.cell_faces[ca] = list;
        self.cell_faces[cb].clear();
        self.cell_deleted[cb] = true;
        self.face_deleted[f] = true;
        for k in 0..2 {
            let n = self.face_nodes[f][k];
            if let Some(i) = self.node_faces[n].iter().position(|&x| x == f) {
                self.node_faces[n].remove(i);
            }
        }
    }

    /// RAS2025 `Split(threshold)`: split quads whose diagonal circumcenters
    /// are separated by more than `(1 - threshold) * sqrt(area)`.
    pub fn split_quads(&mut self, circumcenter_threshold: f64) -> Result<usize, String> {
        let mut count = 0;
        let mut c = 0;
        while c < self.cell_faces.len() {
            if !self.cell_deleted[c] && self.cell_faces[c].len() == 4 {
                let v: Vec<usize> = self.cell_faces[c].iter().map(|&h| self.back(h)).collect();
                let p: Vec<Point> = v.iter().map(|&i| self.pts[i]).collect();
                let mut cc = Vec::with_capacity(4);
                for k in 0..4 {
                    cc.push(
                        circumcenter(p[k], p[(k + 1) % 4], p[(k + 2) % 4])
                            .ok_or("collinear quad")?,
                    );
                }
                let (ux, uy) = unit(p[2][0] - p[0][0], p[2][1] - p[0][1]);
                let (nx, ny) = unit(-uy, ux);
                let s02 = (cc[2][0] - cc[0][0]) * nx + (cc[2][1] - cc[0][1]) * ny;
                let (ux, uy) = unit(p[3][0] - p[1][0], p[3][1] - p[1][1]);
                let (nx, ny) = unit(-uy, ux);
                let s13 = (cc[3][0] - cc[1][0]) * nx + (cc[3][1] - cc[1][1]) * ny;
                let s = self.cell_area(c).sqrt();
                let diag = if s02 > s13 {
                    (s02 > circumcenter_threshold * s).then_some((v[0], v[2]))
                } else {
                    (s13 > circumcenter_threshold * s).then_some((v[1], v[3]))
                };
                if let Some((na, nb)) = diag
                    && self.split_cell(c, na, nb)
                {
                    count += 1;
                }
            }
            c += 1;
        }
        Ok(count)
    }

    fn split_cell(&mut self, c: usize, na: usize, nb: usize) -> bool {
        if self.face_between(na, nb).is_some() {
            return false;
        }
        let faces = self.cell_faces[c].clone();
        let m = faces.len();
        for i in 0..m {
            let mm = self.fwd(faces[i]);
            let vec = if mm == na {
                (
                    self.pts[nb][0] - self.pts[na][0],
                    self.pts[nb][1] - self.pts[na][1],
                )
            } else if mm == nb {
                (
                    self.pts[na][0] - self.pts[nb][0],
                    self.pts[na][1] - self.pts[nb][1],
                )
            } else {
                continue;
            };
            let pin = self.pts[self.back(faces[i])];
            let pm = self.pts[mm];
            let vin = (pin[0] - pm[0], pin[1] - pm[1]);
            let po = self.pts[self.fwd(faces[(i + 1) % m])];
            let vout = (po[0] - pm[0], po[1] - pm[1]);
            let ang = |a: (f64, f64)| {
                let r = (vout.0 * a.1 - vout.1 * a.0).atan2(vout.0 * a.0 + vout.1 * a.1);
                if r < 0.0 {
                    r + 2.0 * std::f64::consts::PI
                } else {
                    r
                }
            };
            if ang(vin) <= ang(vec) {
                return false;
            }
        }
        let start = faces.iter().position(|&h| self.back(h) == na).unwrap_or(0);
        let mut second_faces = Vec::new();
        let mut first_faces = Vec::new();
        let mut in_second = false;
        for k in 0..m {
            let h = faces[(start + k) % m];
            if !in_second {
                second_faces.push(h);
                if self.fwd(h) == nb {
                    in_second = true;
                }
            } else {
                first_faces.push(h);
            }
        }
        let nf = self.face_nodes.len();
        self.face_nodes.push([na, nb]);
        self.face_cells.push([c as isize, -1]);
        self.face_constraint.push(FREE);
        self.face_target.push(-1.0);
        self.face_deleted.push(false);
        self.node_faces[na].push(nf);
        self.node_faces[nb].push(nf);
        let new_cell = self.cell_faces.len();
        self.face_cells[nf][1] = new_cell as isize;
        for &h in &second_faces {
            self.face_cells[h.0][h.1] = new_cell as isize;
        }
        first_faces.push((nf, 0));
        second_faces.push((nf, 1));
        self.cell_faces[c] = first_faces;
        self.cell_faces.push(second_faces);
        self.cell_deleted.push(false);
        true
    }

    /// RAS2025 `Default()` for a triangular (paver) region.
    pub fn default_recipe(&mut self) -> Result<(), String> {
        self.swap_edges()?;
        self.smooth(10, true)?;
        self.merge_triangles(0.0)?;
        self.smooth(10, true)?;
        self.split_quads(1.0 - 0.9)?;
        Ok(())
    }

    /// Live cells as node rings.
    pub fn cells(&self) -> Vec<Vec<usize>> {
        (0..self.cell_faces.len())
            .filter(|&c| !self.cell_deleted[c])
            .map(|c| self.cell_faces[c].iter().map(|&h| self.back(h)).collect())
            .collect()
    }
}

fn unit(dx: f64, dy: f64) -> (f64, f64) {
    let l = (dx * dx + dy * dy).sqrt();
    if l > 0.0 {
        (dx / l, dy / l)
    } else {
        (0.0, 0.0)
    }
}

fn sin_turn(p0: Point, p1: Point, p2: Point) -> f64 {
    let (ux, uy) = unit(p1[0] - p0[0], p1[1] - p0[1]);
    let (vx, vy) = unit(p2[0] - p0[0], p2[1] - p0[1]);
    ux * vy - uy * vx
}
