//! RAS Mapper 7.0.1's "clearing TIN" of a polygon, as its point generator
//! uses it to decide which existing points a line or region clears.
//!
//! The clearing TIN construction triangulates a (possibly
//! multi-part) polygon with Delaunay triangulation and marks the triangles outside
//! it deleted; a point is inside when the triangle containing it is not deleted.
//! The construction is checked against RAS Mapper 7.0.1's generated seeds.
//!
//! - **Frame and insertion** are those of [`super::mesh_tin`]: the polygon's
//!   extent, widened to 10 x the tolerance and an aspect ratio of at least 1/8,
//!   translated to its lower-left corner; eight super points; Bowyer-Watson
//!   insertion of every polygon point in stored order. The tolerance is
//!   `sqrt(|area|) / 1e6`. A point within the tolerance of a vertex of the
//!   triangle containing it is skipped (each ring repeats its first point).
//! - **Edge enforcement**, part by part, segment by segment. From the segment's
//!   start vertex the walk turns around the vertex to the triangle facing the
//!   segment's end. If that triangle holds the end, the edge is flagged.
//!   Otherwise the crossing with the opposite edge becomes a new point (or snaps
//!   to that edge's ends within the tolerance), the two triangles beside the
//!   crossed edge are refilled around it, and the walk continues from it. The
//!   edge's flag and the crossed edge's flag carry over to the pieces.
//! - **Failure.** RAS Mapper enforces all edges inside one exception handler.
//!   Any walk that steps off the triangulation (a missing neighbour) ends the
//!   enforcement there, and the remaining edges stay unflagged.
//! - **Labelling.** With one part, a flood from the super-point triangles
//!   deletes every triangle it reaches without crossing a flagged edge. With
//!   several parts the flood labels each triangle when it is first pushed:
//!   the parent's label, inverted across a flagged edge. A stack (last in,
//!   first out) drives both.
//! - **Query** (the clearing TIN point query): inside the frame, then the
//!   located triangle is not deleted. The walk starts where the previous query
//!   ended.

use super::mesh_tin::{MeshTinError, close_to, cross, in_circle_double, min3_index};
use super::netpow::{self, NetHost};
use crate::geom::Point;

#[derive(Clone, Copy, Debug)]
struct Tri {
    p: [u32; 3],
    at: [i32; 3],
    deleted: bool,
    /// Edge `i` (`p[i] -> p[i + 1]`) is a perimeter (polygon) edge.
    perim: [bool; 3],
}

/// Why edge enforcement stopped early (RAS Mapper swallows it).
#[derive(Debug, Clone, PartialEq)]
pub enum EnforceStop {
    /// The walk needed a neighbour that does not exist, at edge `edge`.
    OffTin { edge: usize },
}

/// A polygon's clearing TIN.
pub struct ClearingTin {
    pts: Vec<Point>,
    tris: Vec<Tri>,
    stack: Vec<i32>,
    walk: usize,
    tol: f64,
    offset: Point,
    /// Untranslated frame `[min x, min y, max x, max y]`.
    frame: [f64; 4],
    /// Points translated back to absolute coordinates (for queries).
    abs: Vec<Point>,
    query_walk: usize,
    /// Set when enforcement stopped early.
    pub stopped: Option<EnforceStop>,
}

fn distance(p: Point, q: Point) -> f64 {
    let h = NetHost::X64;
    netpow::root(
        h,
        netpow::square(h, p[0] - q[0]) + netpow::square(h, p[1] - q[1]),
    )
}

/// `Polygon.Area`: per part, the trapezoids of consecutive points above the
/// polygon's lowest y.
fn polygon_area(parts: &[Vec<Point>]) -> f64 {
    let min_y = parts
        .iter()
        .flatten()
        .fold(f64::INFINITY, |m, p| m.min(p[1]));
    let mut area = 0.0;
    for part in parts {
        let mut a = 0.0;
        for w in part.windows(2) {
            a += ((w[0][1] - min_y) + (w[1][1] - min_y)) * (w[1][0] - w[0][0]);
        }
        area += a * 0.5;
    }
    area
}

impl ClearingTin {
    /// Build the clearing TIN of a polygon given as its parts (each ring
    /// as stored, normally closed).
    pub fn new(parts: &[Vec<Point>]) -> Result<ClearingTin, MeshTinError> {
        let tol = polygon_area(parts).abs().sqrt() / 1_000_000.0;
        let all: Vec<Point> = parts.iter().flatten().copied().collect();
        let mut e = all.iter().fold(
            [f64::INFINITY, f64::INFINITY, -f64::INFINITY, -f64::INFINITY],
            |b, p| {
                [
                    b[0].min(p[0]),
                    b[1].min(p[1]),
                    b[2].max(p[0]),
                    b[3].max(p[1]),
                ]
            },
        );
        let min_dim = |e: &mut [f64; 4], w: f64, h: f64| {
            if w > 0.0 && e[2] - e[0] < w {
                let c = (e[2] + e[0]) * 0.5;
                e[2] = c + w / 2.0;
                e[0] = c - w / 2.0;
            }
            if h > 0.0 && e[3] - e[1] < h {
                let c = (e[3] + e[1]) * 0.5;
                e[3] = c + h / 2.0;
                e[1] = c - h / 2.0;
            }
        };
        min_dim(&mut e, tol * 10.0, tol * 10.0);
        let (dx, dy) = (e[2] - e[0], e[3] - e[1]);
        if dx > dy {
            if dy < dx * 0.125 {
                min_dim(&mut e, 0.0, dx * 0.125);
            }
        } else if dx < dy * 0.125 {
            min_dim(&mut e, dy * 0.125, 0.0);
        }
        let off = [-e[0], -e[1]];
        let t = [e[0] + off[0], e[1] + off[1], e[2] + off[0], e[3] + off[1]];
        let n = (t[2] - t[0]).max(t[3] - t[1]) * 0.05;
        let (mx, my) = ((t[0] + t[2]) * 0.5, (t[3] + t[1]) * 0.5);
        let mut tin = ClearingTin {
            pts: vec![
                [mx, t[3] + n * 2.0],
                [t[2] + n, t[3] + n],
                [t[2] + n * 2.0, my],
                [t[2] + n, t[1] - n],
                [mx, t[1] - n * 2.0],
                [t[0] - n, t[1] - n],
                [t[0] - n * 2.0, my],
                [t[0] - n, t[3] + n],
            ],
            tris: Vec::with_capacity(2 * all.len() + 16),
            stack: Vec::new(),
            walk: 0,
            tol,
            offset: off,
            frame: e,
            abs: Vec::new(),
            query_walk: 0,
            stopped: None,
        };
        let fan: [([u32; 3], [i32; 3]); 6] = if e[2] - e[0] > e[3] - e[1] {
            [
                ([0, 7, 6], [-1, -1, 4]),
                ([6, 5, 4], [-1, -1, 4]),
                ([4, 3, 2], [-1, -1, 5]),
                ([2, 1, 0], [-1, -1, 5]),
                ([0, 6, 4], [0, 1, 5]),
                ([0, 4, 2], [4, 2, 3]),
            ]
        } else {
            [
                ([0, 7, 6], [-1, -1, 4]),
                ([6, 5, 4], [-1, -1, 5]),
                ([4, 3, 2], [-1, -1, 5]),
                ([2, 1, 0], [-1, -1, 4]),
                ([0, 6, 2], [0, 5, 3]),
                ([6, 4, 2], [1, 2, 4]),
            ]
        };
        for (p, at) in fan {
            tin.add(p, at);
        }
        for p in &all {
            tin.insert([p[0] + off[0], p[1] + off[1]])?;
        }
        let mut k = 0usize;
        'enforce: for part in parts {
            for w in part.windows(2) {
                let a = [w[0][0] + off[0], w[0][1] + off[1]];
                let b = [w[1][0] + off[0], w[1][1] + off[1]];
                if let Err(s) = tin.enforce(a, b, k) {
                    tin.stopped = Some(s);
                    break 'enforce;
                }
                k += 1;
            }
        }
        tin.label(parts.len() > 1, all.len() > 3);
        tin.abs = tin
            .pts
            .iter()
            .map(|p| [p[0] + -off[0], p[1] + -off[1]])
            .collect();
        Ok(tin)
    }

    fn add(&mut self, p: [u32; 3], at: [i32; 3]) -> i32 {
        let t = Tri {
            p,
            at,
            deleted: false,
            perim: [false; 3],
        };
        if let Some(i) = self.stack.pop() {
            self.tris[i as usize] = t;
            i
        } else {
            self.tris.push(t);
            (self.tris.len() - 1) as i32
        }
    }

    fn locate(&mut self, q: Point) -> i32 {
        locate_in(&self.tris, &self.pts, &mut self.walk, q)
    }

    /// `DelaunayInsertPoint` (translated point): skipped within the tolerance
    /// of a vertex of its triangle.
    fn insert(&mut self, q: Point) -> Result<(), MeshTinError> {
        let t0 = self.locate(q);
        if t0 < 0 {
            return Err(MeshTinError::Locate {
                seed: self.pts.len(),
            });
        }
        let t = self.tris[t0 as usize];
        if t.p
            .iter()
            .any(|&i| close_to(NetHost::X64, q, self.pts[i as usize], self.tol))
        {
            return Ok(());
        }
        let p = self.pts.len() as u32;
        self.pts.push(q);
        let mut todo = vec![t0];
        while let Some(t) = todo.pop() {
            self.stack.push(t);
            self.tris[t as usize].deleted = true;
            for a in self.tris[t as usize].at {
                if self.in_hole(a, q)? {
                    todo.push(a);
                }
            }
        }
        self.fill(p);
        Ok(())
    }

    fn in_hole(&self, at: i32, q: Point) -> Result<bool, MeshTinError> {
        if at == -1 {
            return Ok(false);
        }
        let t = &self.tris[at as usize];
        if t.deleted {
            return Ok(false);
        }
        let [a, b, c] = t.p.map(|i| self.pts[i as usize]);
        in_circle_double(a, b, c, q)
    }

    /// `MakeInsertionHoleFromDeletedTrianglesAndFill`: refill the deleted
    /// triangles (stack order, newest first) around point `p`. Returns each
    /// boundary edge `(start, end, new triangle)`.
    fn fill(&mut self, p: u32) -> Vec<(u32, u32, i32)> {
        let mut edges: Vec<(u32, u32, i32)> = Vec::new();
        for &t in self.stack.iter().rev() {
            let tr = self.tris[t as usize];
            for k in 0..3 {
                let a = tr.at[k];
                if a == -1 || !self.tris[a as usize].deleted {
                    edges.push((tr.p[k], tr.p[(k + 1) % 3], a));
                }
            }
        }
        let mut right: Vec<(u32, i32)> = Vec::with_capacity(edges.len());
        let mut left: Vec<(u32, i32)> = Vec::with_capacity(edges.len());
        let set = |v: &mut Vec<(u32, i32)>, k: u32, t: i32| match v.iter_mut().find(|e| e.0 == k) {
            Some(e) => e.1 = t,
            None => v.push((k, t)),
        };
        let mut out = Vec::with_capacity(edges.len());
        for &(a, b, outside) in &edges {
            let n = self.add([a, b, p], [outside, -1, -1]);
            set(&mut right, a, n);
            set(&mut left, b, n);
            if outside >= 0 {
                let o = &mut self.tris[outside as usize];
                if let Some(k) = o.p.iter().position(|&v| v == b) {
                    o.at[k] = n;
                    if o.perim[k] {
                        self.tris[n as usize].perim[0] = true;
                    }
                }
            }
            out.push((a, b, n));
        }
        let get = |v: &[(u32, i32)], k: u32| v.iter().find(|e| e.0 == k).map_or(-1, |e| e.1);
        for &(a, b, n) in &out {
            let (r, l) = (get(&right, b), get(&left, a));
            let t = &mut self.tris[n as usize];
            t.at[1] = r;
            t.at[2] = l;
        }
        out
    }

    /// `SetEdgeType`: flag edge `a-b` of `t` and of its neighbour across it.
    fn set_edge(&mut self, t: i32, a: u32, b: u32) {
        if t < 0 {
            return;
        }
        let k = edge_of(&self.tris[t as usize], a, b);
        let Some(k) = k else {
            return;
        };
        self.tris[t as usize].perim[k] = true;
        let n = self.tris[t as usize].at[k];
        if n != -1
            && let Some(k2) = edge_of(&self.tris[n as usize], a, b)
        {
            self.tris[n as usize].perim[k2] = true;
        }
    }

    /// The triangle containing `q` and its closest vertex
    /// (triangle and nearest-point lookup).
    fn nearest(&mut self, q: Point, edge: usize) -> Result<(i32, u32), EnforceStop> {
        let t = self.locate(q);
        if t < 0 {
            return Err(EnforceStop::OffTin { edge });
        }
        let [p0, p1, p2] = self.tris[t as usize].p;
        let (d0, d1, d2) = (
            distance(q, self.pts[p0 as usize]),
            distance(q, self.pts[p1 as usize]),
            distance(q, self.pts[p2 as usize]),
        );
        let p = if d0 < d1 {
            if d0 < d2 { p0 } else { p2 }
        } else if d1 < d2 {
            p1
        } else {
            p2
        };
        Ok((t, p))
    }

    /// `EnforceEdgeSegment` for one polygon segment (translated coordinates).
    fn enforce(&mut self, a0: Point, b0: Point, edge: usize) -> Result<(), EnforceStop> {
        let off_tin = EnforceStop::OffTin { edge };
        let (_, pb) = self.nearest(b0, edge)?;
        let b = self.pts[pb as usize];
        let mut a = a0;
        // `Intersects` leaves its outputs unchanged when it finds nothing.
        let mut t_cross = 0.0f64;
        let mut guard = 0usize;
        loop {
            guard += 1;
            if guard > 4 * self.tris.len() + 64 {
                return Err(off_tin);
            }
            let (mut cur_tri, cur_pt) = self.nearest(a, edge)?;
            a = self.pts[cur_pt as usize];
            let mut turns = 0usize;
            let (slot, tri) = loop {
                turns += 1;
                if cur_tri < 0 || turns > self.tris.len() + 8 {
                    return Err(off_tin.clone());
                }
                let tri = self.tris[cur_tri as usize];
                let (slot, left_tri, right_tri) = if cur_pt == tri.p[0] {
                    (1, tri.at[0], tri.at[2])
                } else if cur_pt == tri.p[1] {
                    (2, tri.at[1], tri.at[0])
                } else {
                    (0, tri.at[2], tri.at[1])
                };
                let (sa, sb) = (
                    self.pts[tri.p[slot] as usize],
                    self.pts[tri.p[(slot + 1) % 3] as usize],
                );
                let pp = self.pts[cur_pt as usize];
                if cross(pp, sa, b) < 0.0 {
                    cur_tri = left_tri;
                    continue;
                }
                #[allow(clippy::neg_cmp_op_on_partial_ord)] // HEC's `!(x > 0)`, NaN included
                if !(cross(pp, sb, b) > 0.0) {
                    break (slot, tri);
                }
                cur_tri = right_tri;
            };
            if tri.p.contains(&pb) {
                self.set_edge(cur_tri, cur_pt, pb);
                return Ok(());
            }
            let (edge_a, edge_b) = (tri.p[slot], tri.p[(slot + 1) % 3]);
            let (sa, sb) = (self.pts[edge_a as usize], self.pts[edge_b as usize]);
            if let Some(t) = intersect_t1((a, b), (sa, sb)) {
                t_cross = t;
            }
            let pm = [
                a[0] + t_cross * (b[0] - a[0]),
                a[1] + t_cross * (b[1] - a[1]),
            ];
            if close_to(NetHost::X64, pm, sa, self.tol) {
                self.set_edge(cur_tri, cur_pt, edge_a);
                a = self.pts[edge_a as usize];
                continue;
            }
            if close_to(NetHost::X64, pm, sb, self.tol) {
                self.set_edge(cur_tri, cur_pt, edge_b);
                a = self.pts[edge_b as usize];
                continue;
            }
            let count = self.pts.len() as u32;
            self.pts.push(pm);
            let across = tri.at[slot];
            if across < 0 {
                // HEC marks the first triangle deleted before it fails on the
                // missing neighbour; the flag survives into the labelling.
                self.stack.push(cur_tri);
                self.tris[cur_tri as usize].deleted = true;
                return Err(off_tin);
            }
            let flagged = tri.perim[slot];
            self.stack.push(cur_tri);
            self.stack.push(across);
            self.tris[cur_tri as usize].deleted = true;
            self.tris[across as usize].deleted = true;
            let list = self.fill(count);
            if flagged {
                for &(_, _, inside) in &list {
                    self.set_edge(inside, count, edge_a);
                    self.set_edge(inside, count, edge_b);
                }
            }
            let last_tri = self.tris.len() as i32 - 1;
            self.set_edge(last_tri, cur_pt, count);
            a = pm;
        }
    }

    /// `MarkBadTrianglesAsDeleted`.
    fn label(&mut self, multipart: bool, enough: bool) {
        let is_super = |t: &Tri| t.p.iter().any(|&v| v < 8);
        let n = self.tris.len();
        let mut stack: Vec<usize> = Vec::new();
        if !multipart {
            for (i, t) in self.tris.iter_mut().enumerate().take(n) {
                if is_super(t) {
                    t.deleted = true;
                    stack.push(i);
                }
            }
            if !enough {
                return;
            }
            while let Some(i) = stack.pop() {
                self.tris[i].deleted = true;
                let t = self.tris[i];
                for k in 0..3 {
                    let a = t.at[k];
                    if a != -1 && !self.tris[a as usize].deleted && !t.perim[k] {
                        stack.push(a as usize);
                    }
                }
            }
            return;
        }
        let mut tested = vec![false; n];
        for (i, seen) in tested.iter_mut().enumerate() {
            if is_super(&self.tris[i]) {
                *seen = true;
                stack.push(i);
                self.tris[i].deleted = true;
            }
        }
        if !enough {
            return;
        }
        while let Some(i) = stack.pop() {
            let t = self.tris[i];
            for k in 0..3 {
                let a = t.at[k];
                if a == -1 || tested[a as usize] {
                    continue;
                }
                stack.push(a as usize);
                tested[a as usize] = true;
                if t.perim[k] {
                    if !self.tris[i].deleted {
                        self.tris[a as usize].deleted = true;
                    }
                } else if self.tris[i].deleted {
                    self.tris[a as usize].deleted = true;
                }
            }
        }
    }

    /// the clearing TIN point query (absolute coordinates).
    pub fn contains(&mut self, q: Point) -> bool {
        let f = self.frame;
        if q[0] < f[0] || q[0] > f[2] || q[1] < f[1] || q[1] > f[3] {
            return false;
        }
        let t = locate_in(&self.tris, &self.abs, &mut self.query_walk, q);
        t >= 0 && !self.tris[t as usize].deleted
    }

    /// Start the next query walk from triangle 0, as a newly built TIN does.
    pub fn reset_walk(&mut self) {
        self.query_walk = 0;
    }

    /// Number of triangles and points (diagnostics).
    pub fn size(&self) -> (usize, usize) {
        (self.tris.len(), self.pts.len())
    }

    /// The tolerance (diagnostics).
    pub fn tolerance(&self) -> f64 {
        self.tol
    }

    /// Translation applied to the points (diagnostics).
    pub fn offset(&self) -> Point {
        self.offset
    }
}

fn edge_of(t: &Tri, a: u32, b: u32) -> Option<usize> {
    (0..3).find(|&k| {
        let (x, y) = (t.p[k], t.p[(k + 1) % 3]);
        (x == a && y == b) || (x == b && y == a)
    })
}

/// The walk of `FindTriangleContainingPoint`, from `walk`.
fn locate_in(tris: &[Tri], pts: &[Point], walk: &mut usize, q: Point) -> i32 {
    if *walk > tris.len().saturating_sub(1) {
        *walk = 0;
    }
    let mut prev: i32 = -1;
    let mut count = 0usize;
    loop {
        let t = tris[*walk];
        let [a, b, c] = t.p.map(|i| pts[i as usize]);
        let cp = [cross(a, b, q), cross(b, c, q), cross(c, a, q)];
        let k = min3_index(cp[0], cp[1], cp[2]);
        if cp[k] >= 0.0 {
            return *walk as i32;
        }
        let next = t.at[k];
        if prev == next {
            return *walk as i32;
        }
        prev = *walk as i32;
        count += 1;
        if next == -1 || count == tris.len() {
            return -1;
        }
        *walk = next as usize;
    }
}

/// the segment intersection test with zero tolerance: the parameter `t1` along `s`,
/// written whenever the extents overlap and the lines are not parallel (HEC
/// computes it before the range test).
fn intersect_t1(s: (Point, Point), r: (Point, Point)) -> Option<f64> {
    let mbr = |p: (Point, Point)| {
        [
            p.0[0].min(p.1[0]),
            p.0[1].min(p.1[1]),
            p.0[0].max(p.1[0]),
            p.0[1].max(p.1[1]),
        ]
    };
    let (s_box, r_box) = (mbr(s), mbr(r));
    if s_box[2] < r_box[0] || s_box[0] > r_box[2] || s_box[1] > r_box[3] || s_box[3] < r_box[1] {
        return None;
    }
    let sdx = s.1[0] - s.0[0];
    let sdy = s.1[1] - s.0[1];
    let rdx = r.1[0] - r.0[0];
    let rdy = r.1[1] - r.0[1];
    let denom = rdy * sdx - rdx * sdy;
    if denom == 0.0 {
        return None;
    }
    let ody = s.0[1] - r.0[1];
    let odx = s.0[0] - r.0[0];
    Some((rdx * ody - rdy * odx) / denom)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn square(x0: f64, y0: f64, s: f64) -> Vec<Point> {
        vec![
            [x0, y0],
            [x0, y0 + s],
            [x0 + s, y0 + s],
            [x0 + s, y0],
            [x0, y0],
        ]
    }

    #[test]
    fn single_and_multi_part_containment() {
        let mut t = ClearingTin::new(&[square(0.0, 0.0, 10.0)]).unwrap();
        assert!(t.stopped.is_none());
        assert!(t.contains([5.0, 5.0]));
        assert!(!t.contains([15.0, 5.0]));
        // A square with a hole: parity labelling.
        let outer = square(0.0, 0.0, 30.0);
        let mut hole = square(10.0, 10.0, 10.0);
        hole.reverse();
        let mut t = ClearingTin::new(&[outer, hole]).unwrap();
        assert!(t.contains([5.0, 5.0]));
        assert!(!t.contains([15.0, 15.0]));
        assert!(!t.contains([35.0, 15.0]));
    }
}
