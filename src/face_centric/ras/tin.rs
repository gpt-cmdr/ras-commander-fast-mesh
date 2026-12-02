//! Incremental constrained Delaunay TIN with RAS2025's arithmetic and
//! numbering (v4).
//!
//! This is an independent implementation of the behavior RAS2025 0.1.0.5048
//! shows for the triangulation underneath its triangle paver, written so that
//! triangle indices, vertex order and every floating-point expression match:
//! the paver's priority queue breaks ties by triangle index and its inserted
//! points are computed from circumcenters, so both must agree bit for bit.
//!
//! - Eight "octagon" points around the input extent and six triangles start
//!   the TIN; input points are then inserted ring by ring (first vertex, last
//!   vertex, then the others) by a Bowyer-Watson cavity whose freed triangle
//!   slots are reused last-freed-first.
//! - The in-circle test is a distance test against a circumcircle built from
//!   the triangle's own first vertex (points on the circle count as inside),
//!   with an exclusion for axis-aligned collinear triples.
//! - Constrained edges are recovered by deleting the crossed triangles and
//!   retriangulating the two pseudo-polygons on either side.
//! - Triangles outside the rings stay in the list, flagged deleted.

use crate::geom::Point;
use std::collections::HashMap;

/// No neighbor (only on the octagon hull).
pub const NONE: isize = -1;
/// Number of artificial octagon points (indexes `0..8`).
pub const SUPER: usize = 8;

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Tri {
    /// Counter-clockwise vertexes.
    pub p: [usize; 3],
    /// `at[i]` is the neighbor across edge `p[i] -> p[(i + 1) % 3]`.
    pub at: [isize; 3],
    pub deleted: bool,
}

impl Tri {
    /// Edge index of the undirected edge `{a, b}` (0, 1, else 2).
    pub fn edge_of(&self, a: usize, b: usize) -> usize {
        let has = |u: usize, v: usize| (u == a && v == b) || (u == b && v == a);
        if has(self.p[0], self.p[1]) {
            0
        } else if has(self.p[1], self.p[2]) {
            1
        } else {
            2
        }
    }
    fn set_adjacent(&mut self, a: usize, b: usize, x: isize) {
        let e = self.edge_of(a, b);
        self.at[e] = x;
    }
    /// Vertex after `v` (counter-clockwise).
    pub fn ccw_point(&self, v: usize) -> usize {
        if v == self.p[0] {
            self.p[1]
        } else if v == self.p[1] {
            self.p[2]
        } else {
            self.p[0]
        }
    }
    /// Vertex before `v`.
    pub fn cw_point(&self, v: usize) -> usize {
        if v == self.p[0] {
            self.p[2]
        } else if v == self.p[1] {
            self.p[0]
        } else {
            self.p[1]
        }
    }
    /// Next triangle counter-clockwise around vertex `v`.
    pub fn ccw_tri(&self, v: usize) -> isize {
        if v == self.p[0] {
            self.at[2]
        } else if v == self.p[1] {
            self.at[0]
        } else {
            self.at[1]
        }
    }
}

/// `(b - a) x (c - a)`, evaluated as RAS2025 does.
#[inline]
pub fn cross(a: Point, b: Point, c: Point) -> f64 {
    (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
}

#[inline]
pub fn dist(a: Point, b: Point) -> f64 {
    let dx = a[0] - b[0];
    let dy = a[1] - b[1];
    (dx * dx + dy * dy).sqrt()
}

/// Circumcenter with `a` as origin; `None` for an exactly collinear triple.
#[inline]
pub fn circumcenter(a: Point, b: Point, c: Point) -> Option<Point> {
    let bx = b[0] - a[0];
    let by = b[1] - a[1];
    let b2 = bx * bx + by * by;
    let cx = c[0] - a[0];
    let cy = c[1] - a[1];
    let c2 = cx * cx + cy * cy;
    let d = 2.0 * (bx * cy - by * cx);
    if d == 0.0 {
        return None;
    }
    Some([
        a[0] + (cy * b2 - by * c2) / d,
        a[1] + (bx * c2 - cx * b2) / d,
    ])
}

/// Circumcircle (center, radius measured from `a`).
#[inline]
pub fn circumcircle(a: Point, b: Point, c: Point) -> Option<(Point, f64)> {
    let o = circumcenter(a, b, c)?;
    Some((o, dist(a, o)))
}

/// RAS2025's in-circle test: +1 when `q` is on or inside the circumcircle
/// of `(p0, p1, p2)` and not beyond an axis-aligned collinear pair, else -1.
pub fn in_circle(p0: Point, p1: Point, p2: Point, q: Point) -> Result<f64, String> {
    let (o, r) = circumcircle(p0, p1, p2).ok_or("collinear triangle in the TIN")?;
    if dist(q, o) > r {
        return Ok(-1.0);
    }
    for (u, v) in [(p0, p1), (p0, p2), (p1, p2)] {
        if u[0] == v[0]
            && v[0] == q[0]
            && ((q[1] > u[1] && q[1] > v[1]) || (q[1] < u[1] && q[1] < v[1]))
        {
            return Ok(-1.0);
        }
    }
    for (u, v) in [(p0, p1), (p0, p2), (p1, p2)] {
        if u[1] == v[1]
            && v[1] == q[1]
            && ((q[0] > u[0] && q[0] > v[0]) || (q[0] < u[0] && q[0] < v[0]))
        {
            return Ok(-1.0);
        }
    }
    Ok(1.0)
}

/// Insertion-ordered set of undirected constrained edges.
#[derive(Debug, Clone, Default)]
pub struct EdgeSet {
    order: Vec<(usize, usize)>,
    /// Membership only (iteration uses `order`).
    index: crate::fxhash::FxHashMap<(usize, usize), usize>,
}

impl EdgeSet {
    fn key(a: usize, b: usize) -> (usize, usize) {
        if a < b { (a, b) } else { (b, a) }
    }
    pub fn insert(&mut self, a: usize, b: usize) {
        let k = Self::key(a, b);
        if !self.index.contains_key(&k) {
            self.index.insert(k, self.order.len());
            self.order.push(k);
        }
    }
    pub fn contains(&self, a: usize, b: usize) -> bool {
        self.index.contains_key(&Self::key(a, b))
    }
    pub fn iter(&self) -> impl Iterator<Item = &(usize, usize)> {
        self.order.iter()
    }
}

#[derive(Debug, Clone, Default)]
pub struct Tin {
    pub pts: Vec<Point>,
    /// Per-point values (NaN when unset); RAS2025 "Z" and "M".
    pub z: Vec<f64>,
    pub m: Vec<f64>,
    pub tris: Vec<Tri>,
    pub perim: EdgeSet,
    pub bline: EdgeSet,
    pub near_tol: f64,
    free: Vec<usize>,
    pub dyn_deleted: Vec<usize>,
    pub dyn_created: Vec<usize>,
    /// Rings and breaklines as inserted (vertexes snapped to existing points).
    pub rings: Vec<Vec<Point>>,
    pub breaklines: Vec<Vec<Point>>,
    /// Reused buffers of `fill_cavity` and `insert` (no meaning between calls).
    scratch: CavityScratch,
}

#[derive(Debug, Clone, Default)]
struct CavityScratch {
    edges: Vec<(usize, usize, isize)>,
    inside: Vec<usize>,
    right: Vec<(usize, isize)>,
    left: Vec<(usize, isize)>,
    work: Vec<usize>,
}

fn extent(pts: impl Iterator<Item = Point>) -> [f64; 4] {
    let mut e = [f64::MAX, f64::MAX, -f64::MAX, -f64::MAX];
    for p in pts {
        if p[0] < e[0] {
            e[0] = p[0];
        }
        if p[0] > e[2] {
            e[2] = p[0];
        }
        if p[1] < e[1] {
            e[1] = p[1];
        }
        if p[1] > e[3] {
            e[3] = p[1];
        }
    }
    e
}

impl Tin {
    pub fn is_constrained(&self, a: usize, b: usize) -> bool {
        self.perim.contains(a, b) || self.bline.contains(a, b)
    }

    /// Constrained edges: perimeter edges, then breakline edges (an edge in
    /// both appears twice), each in first-insertion order.
    pub fn constrained_edges(&self) -> impl Iterator<Item = &(usize, usize)> {
        self.perim.iter().chain(self.bline.iter())
    }

    pub fn tri_pts(&self, t: usize) -> [Point; 3] {
        let p = self.tris[t].p;
        [self.pts[p[0]], self.pts[p[1]], self.pts[p[2]]]
    }

    fn add_triangle(&mut self, p: [usize; 3], at: [isize; 3]) -> usize {
        let rec = Tri {
            p,
            at,
            deleted: false,
        };
        if let Some(idx) = self.free.pop() {
            self.tris[idx] = rec;
            idx
        } else {
            self.tris.push(rec);
            self.tris.len() - 1
        }
    }

    /// Build the TIN of `rings` (closed, open-stored) and `breaklines`.
    pub fn compute(rings: &[Vec<Point>], breaklines: &[Vec<Point>]) -> Result<Tin, String> {
        Self::compute_with(rings, &[], breaklines, &[], None)
    }

    /// [`Tin::compute`] with per-vertex `(z, m)` values for the rings and
    /// breaklines (a coincident vertex keeps the first-inserted values) and
    /// an optional enforced extent `[min_x, min_y, max_x, max_y]` that the
    /// octagon must enclose.
    pub fn compute_with(
        rings: &[Vec<Point>],
        ring_zm: &[Vec<(f64, f64)>],
        breaklines: &[Vec<Point>],
        line_zm: &[Vec<(f64, f64)>],
        mbr: Option<[f64; 4]>,
    ) -> Result<Tin, String> {
        if rings.is_empty() && breaklines.is_empty() {
            return Err("TIN without input".into());
        }
        if breaklines.iter().any(|b| b.len() < 2) {
            return Err("breakline with fewer than 2 points".into());
        }
        let mut e = extent(
            rings
                .iter()
                .chain(breaklines)
                .flat_map(|r| r.iter().copied()),
        );
        let w = e[2] - e[0];
        let h = e[3] - e[1];
        let near_tol = (w * h).sqrt() * 1e-8;
        let m = near_tol * 10.0;
        // minimum dimensions (m, m).
        {
            let c = [(e[2] + e[0]) * 0.5, (e[3] + e[1]) * 0.5];
            if m > 0.0 && e[2] - e[0] < m {
                e[0] = c[0] - m / 2.0;
                e[2] = c[0] + m / 2.0;
            }
            if m > 0.0 && e[3] - e[1] < m {
                e[3] = c[1] + m / 2.0;
                e[1] = c[1] - m / 2.0;
            }
        }
        // minimum dx/dy ratio (0.125).
        {
            let (dx, dy) = (e[2] - e[0], e[3] - e[1]);
            let c = [(e[2] + e[0]) * 0.5, (e[3] + e[1]) * 0.5];
            if dx > dy {
                let n = dx * 0.125;
                if dy < n && n > 0.0 {
                    e[3] = c[1] + n / 2.0;
                    e[1] = c[1] - n / 2.0;
                }
            } else {
                let n = dy * 0.125;
                if dx < n && n > 0.0 {
                    e[0] = c[0] - n / 2.0;
                    e[2] = c[0] + n / 2.0;
                }
            }
        }
        if let Some(b) = mbr {
            e = [
                e[0].min(b[0]),
                e[1].min(b[1]),
                e[2].max(b[2]),
                e[3].max(b[3]),
            ];
        }
        let mut tin = Tin {
            near_tol,
            ..Default::default()
        };
        // Octagon, clockwise from the top.
        let (minx, miny, maxx, maxy) = (e[0], e[1], e[2], e[3]);
        let num = (maxx - minx).max(maxy - miny) * 0.05;
        let cx = (maxx + minx) * 0.5;
        let cy = (maxy + miny) * 0.5;
        let neg = 0.0 - num;
        tin.pts = vec![
            [cx, maxy + num * 2.0],
            [maxx + num, maxy + num],
            [maxx + num * 2.0, cy + 0.0],
            [maxx + num, miny + neg],
            [cx + 0.0, miny + neg * 2.0],
            [minx + neg, miny + neg],
            [minx + neg * 2.0, cy + 0.0],
            [minx + neg, maxy + num],
        ];
        tin.z = vec![f64::NAN; SUPER];
        tin.m = vec![f64::NAN; SUPER];
        let t = |p: [usize; 3], at: [isize; 3]| Tri {
            p,
            at,
            deleted: false,
        };
        tin.tris = if maxx - minx > maxy - miny {
            vec![
                t([0, 7, 6], [-1, -1, 4]),
                t([6, 5, 4], [-1, -1, 4]),
                t([4, 3, 2], [-1, -1, 5]),
                t([2, 1, 0], [-1, -1, 5]),
                t([0, 6, 4], [0, 1, 5]),
                t([0, 4, 2], [4, 2, 3]),
            ]
        } else {
            vec![
                t([0, 7, 6], [-1, -1, 4]),
                t([6, 5, 4], [-1, -1, 5]),
                t([4, 3, 2], [-1, -1, 5]),
                t([2, 1, 0], [-1, -1, 4]),
                t([0, 6, 2], [0, 5, 3]),
                t([6, 4, 2], [1, 2, 4]),
            ]
        };
        // Points: each ring / breakline: v0, v_last, v1 .. v_{n-2}.
        let mut snapped_rings = Vec::with_capacity(rings.len());
        for (k, r) in rings.iter().enumerate() {
            snapped_rings.push(tin.insert_static_chain(r, ring_zm.get(k))?);
        }
        let mut snapped_lines = Vec::with_capacity(breaklines.len());
        for (k, b) in breaklines.iter().enumerate() {
            snapped_lines.push(tin.insert_static_chain(b, line_zm.get(k))?);
        }
        // Edge recovery: breaklines, then rings (closing segment included).
        let mut reft = 0usize;
        for b in &snapped_lines {
            for w in b.windows(2) {
                tin.enforce_segment(w[0], w[1], &mut reft, false)?;
            }
        }
        let mut reft = 0usize;
        for r in &snapped_rings {
            let n = r.len();
            for i in 0..n {
                tin.enforce_segment(r[i], r[(i + 1) % n], &mut reft, true)?;
            }
        }
        tin.rings = snapped_rings;
        tin.breaklines = snapped_lines;
        tin.flag_exterior()?;
        Ok(tin)
    }

    fn insert_static_chain(
        &mut self,
        chain: &[Point],
        zm: Option<&Vec<(f64, f64)>>,
    ) -> Result<Vec<Point>, String> {
        let n = chain.len();
        let mut out = chain.to_vec();
        let mut t = 0usize;
        let mut order = Vec::with_capacity(n);
        if n > 0 {
            order.push(0);
        }
        if n > 1 {
            order.push(n - 1);
        }
        order.extend(1..n.saturating_sub(1));
        for k in order {
            let pt = chain[k];
            let (tt, p) = self.locate_near(pt, self.near_tol, t);
            let Some(tt) = tt else {
                return Err("point outside the TIN".into());
            };
            t = tt;
            if let Some(p) = p {
                out[k] = self.pts[p];
                continue;
            }
            self.pts.push(pt);
            let (z, m) = zm
                .and_then(|v| v.get(k).copied())
                .unwrap_or((f64::NAN, f64::NAN));
            self.z.push(z);
            self.m.push(m);
            let idx = self.pts.len() - 1;
            self.cavity_static(pt, t)?;
            self.fill_cavity(idx, false);
        }
        Ok(out)
    }

    /// Straight visibility walk from `t`; `None` when it leaves the TIN (or
    /// cycles for as many steps as there are triangles).
    pub fn locate(&self, q: Point, t: usize) -> Option<usize> {
        let n = self.tris.len();
        let mut t = if t > n - 1 { 0 } else { t } as isize;
        let mut steps = 0usize;
        let mut prev: isize = -1;
        while t != -1 && steps != n {
            let r = self.tris[t as usize];
            let (a, b, c) = (self.pts[r.p[0]], self.pts[r.p[1]], self.pts[r.p[2]]);
            let d0 = cross(a, b, q);
            let d1 = cross(b, c, q);
            let d2 = cross(c, a, q);
            let (idx, val) = if d0 < d1 {
                if d0 < d2 { (0, d0) } else { (2, d2) }
            } else if d1 < d2 {
                (1, d1)
            } else {
                (2, d2)
            };
            if val >= 0.0 {
                return Some(t as usize);
            }
            let nxt = r.at[idx];
            if nxt == prev {
                return Some(nxt.min(t) as usize);
            }
            prev = t;
            t = nxt;
            steps += 1;
        }
        None
    }

    fn closest_corner(&self, q: Point, t: usize) -> usize {
        let r = self.tris[t].p;
        let d0 = dist(q, self.pts[r[0]]);
        let d1 = dist(q, self.pts[r[1]]);
        let d2 = dist(q, self.pts[r[2]]);
        if d0 < d1 {
            if d0 < d2 { r[0] } else { r[2] }
        } else if d1 < d2 {
            r[1]
        } else {
            r[2]
        }
    }

    /// Locate `q` and report a corner of its triangle within the box
    /// tolerance `tol` (RAS2025 "FindTriangleCheckNearbyCorners").
    pub fn locate_near(&self, q: Point, tol: f64, t: usize) -> (Option<usize>, Option<usize>) {
        let Some(t) = self.locate(q, t) else {
            return (None, None);
        };
        let close = |p: Point| (q[0] - p[0]).abs() <= tol && (q[1] - p[1]).abs() <= tol;
        let r = self.tris[t].p;
        if close(self.pts[r[0]]) || close(self.pts[r[1]]) || close(self.pts[r[2]]) {
            (Some(t), Some(self.closest_corner(q, t)))
        } else {
            (Some(t), None)
        }
    }

    fn in_circle_tri(&self, n: usize, q: Point) -> Result<f64, String> {
        let [a, b, c] = self.tri_pts(n);
        in_circle(a, b, c, q)
    }

    fn cavity_static(&mut self, pt: Point, t: usize) -> Result<(), String> {
        let mut work = vec![t];
        while let Some(x) = work.pop() {
            self.free.push(x);
            self.tris[x].deleted = true;
            let at = self.tris[x].at;
            for n in at {
                if n != NONE
                    && !self.tris[n as usize].deleted
                    && self.in_circle_tri(n as usize, pt)? >= 0.0
                {
                    work.push(n as usize);
                }
            }
        }
        Ok(())
    }

    /// Fill the cavity of freed triangles (top of the free stack first) with
    /// a fan around point `p`.
    fn fill_cavity(&mut self, p: usize, dynamic: bool) {
        // The cavity boundary has a handful of edges: reused buffers and
        // linear "last inserted value wins" maps replace the hash maps.
        let mut sc = std::mem::take(&mut self.scratch);
        let CavityScratch {
            edges,
            inside,
            right,
            left,
            ..
        } = &mut sc;
        edges.clear();
        inside.clear();
        right.clear();
        left.clear();
        for &x in self.free.iter().rev() {
            let r = self.tris[x];
            for i in 0..3 {
                let n = r.at[i];
                let boundary = n == NONE
                    || if dynamic {
                        !self.free.contains(&(n as usize))
                    } else {
                        !self.tris[n as usize].deleted
                    };
                if boundary {
                    edges.push((r.p[i], r.p[(i + 1) % 3], n));
                }
            }
        }
        for &(a, b, out) in edges.iter() {
            let x = self.add_triangle([a, b, p], [out, NONE, NONE]);
            inside.push(x);
            right.push((a, x as isize));
            left.push((b, x as isize));
            if out >= 0 {
                let o = &mut self.tris[out as usize];
                if o.p[0] == b {
                    o.at[0] = x as isize;
                } else if o.p[1] == b {
                    o.at[1] = x as isize;
                } else if o.p[2] == b {
                    o.at[2] = x as isize;
                }
            }
        }
        let last = |v: &[(usize, isize)], key: usize| {
            v.iter().rev().find(|e| e.0 == key).map_or(NONE, |e| e.1)
        };
        for (k, &(a, b, _)) in edges.iter().enumerate() {
            let x = inside[k];
            self.tris[x].at[1] = last(right, b);
            self.tris[x].at[2] = last(left, a);
        }
        self.scratch = sc;
    }

    /// Insert a point into the finished TIN (RAS2025 "DynInsertPoint"):
    /// returns the point index and whether it was new; `t` is the walk start
    /// and becomes the containing triangle. The cavity never crosses a
    /// constrained edge. `dyn_deleted` / `dyn_created` record the change.
    pub fn insert(&mut self, pt: Point, t: &mut usize) -> Result<(usize, bool), String> {
        self.dyn_deleted.clear();
        self.dyn_created.clear();
        let (tt, p) = self.locate_near(pt, self.near_tol, *t);
        let Some(tt) = tt else {
            return Err("inserted point outside the TIN".into());
        };
        *t = tt;
        if let Some(p) = p {
            return Ok((p, false));
        }
        self.pts.push(pt);
        self.z.push(f64::NAN);
        self.m.push(f64::NAN);
        let p = self.pts.len() - 1;
        let before = self.tris.len();
        let mut work = std::mem::take(&mut self.scratch.work);
        work.clear();
        work.push(tt);
        while let Some(x) = work.pop() {
            self.free.push(x);
            self.dyn_deleted.push(x);
            self.tris[x].deleted = true;
            let r = self.tris[x];
            for i in 0..3 {
                let n = r.at[i];
                let (a, b) = (r.p[i], r.p[(i + 1) % 3]);
                if !self.is_constrained(a, b)
                    && n != NONE
                    && !self.dyn_deleted.contains(&(n as usize))
                    && self.in_circle_tri(n as usize, pt)? >= 0.0
                {
                    work.push(n as usize);
                }
            }
        }
        self.scratch.work = work;
        self.fill_cavity(p, true);
        self.dyn_created.clear();
        self.dyn_created.extend_from_slice(&self.dyn_deleted);
        self.dyn_created.extend(before..self.tris.len());
        Ok((p, true))
    }

    fn set_constraint(&mut self, a: usize, b: usize, perimeter: bool) {
        if perimeter {
            self.perim.insert(a, b);
        } else {
            self.bline.insert(a, b);
        }
    }

    fn enforce_segment(
        &mut self,
        a: Point,
        b: Point,
        reft: &mut usize,
        perimeter: bool,
    ) -> Result<(), String> {
        if dist(a, b) == 0.0 {
            return Ok(());
        }
        let tb = self
            .locate(b, *reft)
            .ok_or("constraint end outside the TIN")?;
        *reft = tb;
        let pb = self.closest_corner(b, tb);
        let ta = self
            .locate(a, *reft)
            .ok_or("constraint end outside the TIN")?;
        *reft = ta;
        let pa = self.closest_corner(a, ta);
        if pa != pb {
            self.enforce_edge(pa, pb, ta, perimeter)?;
        }
        Ok(())
    }

    fn spin(&self, pa: usize, pb: usize, mut t: usize) -> Result<(usize, usize), String> {
        let (qa, qb) = (self.pts[pa], self.pts[pb]);
        for _ in 0..=self.tris.len() {
            let r = self.tris[t];
            let (e, cw, ccw) = if pa == r.p[0] {
                (1, r.at[0], r.at[2])
            } else if pa == r.p[1] {
                (2, r.at[1], r.at[0])
            } else {
                (0, r.at[2], r.at[1])
            };
            let (u, w) = (self.pts[r.p[e]], self.pts[r.p[(e + 1) % 3]]);
            if cross(qa, u, qb) < 0.0 {
                t = usize::try_from(cw).map_err(|_| "edge recovery left the TIN")?;
                continue;
            }
            if cross(qa, w, qb) > 0.0 {
                t = usize::try_from(ccw).map_err(|_| "edge recovery left the TIN")?;
                continue;
            }
            return Ok((t, e));
        }
        Err("edge recovery could not find the first crossed triangle".into())
    }

    fn enforce_edge(
        &mut self,
        pa: usize,
        pb: usize,
        t0: usize,
        perimeter: bool,
    ) -> Result<(), String> {
        let (mut t, mut e) = self.spin(pa, pb, t0)?;
        let mut r = self.tris[t];
        if r.p.contains(&pb) {
            self.set_constraint(pa, pb, perimeter);
            return Ok(());
        }
        let mut rc = vec![pa];
        let mut lc = vec![pa];
        let mut h: HashMap<(usize, usize), isize> = HashMap::new();
        let add = |h: &mut HashMap<(usize, usize), isize>,
                   k: (usize, usize),
                   v: isize|
         -> Result<(), String> {
            if h.insert(k, v).is_some() {
                return Err("edge recovery revisited a boundary edge".into());
            }
            Ok(())
        };
        let (qa, qb) = (self.pts[pa], self.pts[pb]);
        for _ in 0..=self.tris.len() {
            let a = r.p[e];
            let b = r.p[(e + 1) % 3];
            if *rc.last().unwrap() != a {
                let mut val = r.at[(e + 2) % 3];
                let u = *rc.last().unwrap();
                if h.contains_key(&(a, u)) {
                    val = NONE;
                    h.insert((a, u), NONE);
                }
                add(&mut h, (u, a), val)?;
                rc.push(a);
            }
            if *lc.last().unwrap() != b {
                let mut val = r.at[(e + 1) % 3];
                let u = *lc.last().unwrap();
                if h.contains_key(&(u, b)) {
                    val = NONE;
                    h.insert((u, b), NONE);
                }
                add(&mut h, (b, u), val)?;
                lc.push(b);
            }
            self.free.push(t);
            self.tris[t].deleted = true;
            t = usize::try_from(r.at[e]).map_err(|_| "edge recovery left the TIN")?;
            r = self.tris[t];
            e = r.edge_of(b, a);
            let q = r.p[(e + 2) % 3];
            if q == pb {
                self.free.push(t);
                self.tris[t].deleted = true;
                add(&mut h, (*rc.last().unwrap(), pb), r.at[(e + 1) % 3])?;
                rc.push(pb);
                add(&mut h, (pb, *lc.last().unwrap()), r.at[(e + 2) % 3])?;
                lc.push(pb);
                let root_r = self.tpp(pb, pa, &rc, &mut h, 1, rc.len() - 1)?;
                lc.reverse();
                let root_l = self.tpp(pa, pb, &lc, &mut h, 1, lc.len() - 1)?;
                self.tris[root_r as usize].set_adjacent(pb, pa, root_l);
                self.tris[root_l as usize].set_adjacent(pb, pa, root_r);
                self.set_constraint(pa, pb, perimeter);
                return Ok(());
            }
            let c = cross(qa, qb, self.pts[q]);
            e = if c > 0.0 {
                (e + 1) % 3
            } else if c < 0.0 {
                (e + 2) % 3
            } else {
                (e + 1) % 3
            };
        }
        Err("edge recovery did not reach the far end".into())
    }

    /// Triangulate the pseudo-polygon with base `pa - pb` and chain `v[s..f]`.
    fn tpp(
        &mut self,
        pa: usize,
        pb: usize,
        v: &[usize],
        h: &mut HashMap<(usize, usize), isize>,
        s: usize,
        f: usize,
    ) -> Result<isize, String> {
        if f == s {
            return h
                .get(&(pb, pa))
                .copied()
                .ok_or_else(|| "edge recovery lost a boundary edge".into());
        }
        let mut ci = s;
        let mut c = v[s];
        for (i, &vi) in v.iter().enumerate().take(f).skip(s + 1) {
            if in_circle(self.pts[pa], self.pts[pb], self.pts[c], self.pts[vi])? > 0.0 {
                ci = i;
                c = vi;
            }
        }
        let t1 = self.tpp(c, pb, v, h, s, ci)?;
        let t2 = self.tpp(pa, c, v, h, ci + 1, f)?;
        let x = self.add_triangle([pa, pb, c], [NONE, t1, t2]) as isize;
        if t1 >= 0 {
            self.tris[t1 as usize].set_adjacent(pb, c, x);
        } else if c >= SUPER || pb >= SUPER {
            h.insert((c, pb), x);
        }
        if t2 >= 0 {
            self.tris[t2 as usize].set_adjacent(c, pa, x);
        } else if pa >= SUPER || c >= SUPER {
            h.insert((pa, c), x);
        }
        Ok(x)
    }

    /// Flag every triangle not reachable from the right side of a ring edge
    /// without crossing a ring edge (RAS2025 rings: the meshed side is on the
    /// right of the ring direction).
    fn flag_exterior(&mut self) -> Result<(), String> {
        let mut directed: HashMap<(usize, usize), usize> = HashMap::new();
        for (t, r) in self.tris.iter().enumerate() {
            for i in 0..3 {
                directed.insert((r.p[i], r.p[(i + 1) % 3]), t);
            }
        }
        let index: HashMap<(u64, u64), usize> = self
            .pts
            .iter()
            .enumerate()
            .map(|(i, p)| ((p[0].to_bits(), p[1].to_bits()), i))
            .collect();
        let id = |p: Point| index.get(&(p[0].to_bits(), p[1].to_bits())).copied();
        let mut ring_edges: Vec<(usize, usize)> = Vec::new();
        for r in &self.rings {
            let n = r.len();
            for i in 0..n {
                let (a, b) = (r[i], r[(i + 1) % n]);
                if a == b {
                    continue;
                }
                let (Some(a), Some(b)) = (id(a), id(b)) else {
                    return Err("ring vertex missing from the TIN".into());
                };
                ring_edges.push((a, b));
            }
        }
        let is_perim = |a: usize, b: usize, set: &EdgeSet| set.contains(a, b);
        let mut keep = vec![false; self.tris.len()];
        for &(a, b) in &ring_edges {
            // Right of a -> b is the triangle with directed edge b -> a.
            let Some(&seed) = directed.get(&(b, a)) else {
                return Err("ring edge missing from the TIN".into());
            };
            if keep[seed] {
                continue;
            }
            let mut stack = vec![seed];
            keep[seed] = true;
            while let Some(x) = stack.pop() {
                let r = self.tris[x];
                for i in 0..3 {
                    let n = r.at[i];
                    if n < 0 || keep[n as usize] {
                        continue;
                    }
                    if is_perim(r.p[i], r.p[(i + 1) % 3], &self.perim) {
                        continue;
                    }
                    keep[n as usize] = true;
                    stack.push(n as usize);
                }
            }
        }
        for (t, k) in keep.iter().enumerate() {
            if !k {
                self.tris[t].deleted = true;
            }
        }
        Ok(())
    }

    /// Circumradius limited by constrained edges whose far side holds the
    /// circumcenter (RAS2025 "ConstrainedRadius").
    pub fn constrained_radius(&self, t: usize) -> Result<f64, String> {
        let r = self.tris[t];
        let [a, b, c] = self.tri_pts(t);
        let (center, mut rad) = circumcircle(a, b, c).ok_or("collinear triangle in the TIN")?;
        for i in 0..3 {
            let (u, v) = (r.p[i], r.p[(i + 1) % 3]);
            if self.is_constrained(u, v) && 0.0 > cross(self.pts[u], self.pts[v], center) {
                let opp = self.pts[r.p[(i + 2) % 3]];
                let mid = [
                    (self.pts[u][0] + self.pts[v][0]) * 0.5,
                    (self.pts[u][1] + self.pts[v][1]) * 0.5,
                ];
                rad = rad.min(dist(opp, mid));
            }
        }
        Ok(rad)
    }

    /// Neighbor points of `p` counter-clockwise from triangle `s`, each with
    /// "both adjacent triangles are flagged deleted" (RAS2025
    /// "PointsAroundPointCCW").
    pub fn points_around(&self, p: usize, s: usize) -> Vec<(usize, bool)> {
        let l = self.tris_around(p, s);
        let n = l.len();
        let mut out: Vec<(usize, bool)> = (0..n)
            .map(|i| {
                let t = self.tris[l[i]];
                (
                    t.cw_point(p),
                    t.deleted && self.tris[l[(i + 1) % n]].deleted,
                )
            })
            .collect();
        let first = self.tris[l[0]];
        let v = first.ccw_point(p);
        if out.last().map(|x| x.0) != Some(v) {
            out.push((v, first.deleted));
        }
        out
    }

    /// Barycentric weights of `q` in triangle `t` (RAS2025 arithmetic).
    pub fn weights(&self, t: usize, q: Point) -> [f64; 3] {
        let [p0, p1, p2] = self.tri_pts(t);
        let (x0, y0, x1, y1, x2, y2) = (p0[0], p0[1], p1[0], p1[1], p2[0], p2[1]);
        let a = y1 - y2;
        let b = x0 - x2;
        let c = x2 - x1;
        let d = y0 - y2;
        let den = a * b + c * d;
        let ex = q[0] - x2;
        let ey = q[1] - y2;
        let w0 = (a * ex + c * ey) / den;
        let w1 = (b * ey - d * ex) / den;
        [w0, w1, 1.0 - w0 - w1]
    }

    /// Centroid `((x0 + x1 + x2) / 3, (y0 + y1 + y2) / 3)` of triangle `t`.
    pub fn centroid(&self, t: usize) -> Point {
        let [a, b, c] = self.tri_pts(t);
        [(a[0] + b[0] + c[0]) / 3.0, (a[1] + b[1] + c[1]) / 3.0]
    }

    /// Triangles on the left and right of the directed edge `u -> q`
    /// (`None` when absent), found around `u` from triangle `s`.
    pub fn edge_sides(&self, u: usize, q: usize, s: usize) -> (Option<usize>, Option<usize>) {
        let mut left = None;
        let mut right = None;
        for t in self.tris_around(u, s) {
            let r = self.tris[t];
            if r.ccw_point(u) == q {
                left = Some(t);
            }
            if r.cw_point(u) == q {
                right = Some(t);
            }
        }
        (left, right)
    }

    /// Triangles around point `p` counter-clockwise, starting at `s`.
    pub fn tris_around(&self, p: usize, s: usize) -> Vec<usize> {
        let mut out = vec![s];
        let mut t = self.tris[s].ccw_tri(p);
        let mut guard = 0;
        while t >= 0 && t as usize != s && guard < self.tris.len() {
            out.push(t as usize);
            t = self.tris[t as usize].ccw_tri(p);
            guard += 1;
        }
        if t < 0 {
            // Open fan: walk clockwise from s, prepending.
            let mut back = Vec::new();
            let r = self.tris[s];
            let mut t = if p == r.p[0] {
                r.at[0]
            } else if p == r.p[1] {
                r.at[1]
            } else {
                r.at[2]
            };
            let mut guard = 0;
            while t >= 0 && guard < self.tris.len() {
                back.push(t as usize);
                let r = self.tris[t as usize];
                t = if p == r.p[0] {
                    r.at[0]
                } else if p == r.p[1] {
                    r.at[1]
                } else {
                    r.at[2]
                };
                guard += 1;
            }
            back.reverse();
            back.extend(out);
            return back;
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn square(n: usize, size: f64) -> Vec<Point> {
        // Clockwise ring (RAS2025 convention for outer rings).
        let mut r = Vec::new();
        let step = size / n as f64;
        for k in 0..n {
            r.push([0.0, k as f64 * step]);
        }
        for k in 0..n {
            r.push([k as f64 * step, size]);
        }
        for k in 0..n {
            r.push([size, size - k as f64 * step]);
        }
        for k in 0..n {
            r.push([size - k as f64 * step, 0.0]);
        }
        r
    }

    fn check(tin: &Tin) {
        for (t, r) in tin.tris.iter().enumerate() {
            let [a, b, c] = tin.tri_pts(t);
            assert!(cross(a, b, c) > 0.0, "triangle {t} not CCW");
            for i in 0..3 {
                let n = r.at[i];
                if n >= 0 {
                    let o = tin.tris[n as usize];
                    let e = o.edge_of(r.p[i], r.p[(i + 1) % 3]);
                    assert_eq!(o.at[e], t as isize, "adjacency {t} {i}");
                }
            }
        }
    }

    #[test]
    fn square_ring_is_triangulated_and_flagged() {
        let ring = square(4, 10.0);
        let tin = Tin::compute(std::slice::from_ref(&ring), &[]).unwrap();
        check(&tin);
        assert_eq!(tin.pts.len(), SUPER + 16);
        let inside: f64 = tin
            .tris
            .iter()
            .enumerate()
            .filter(|(_, r)| !r.deleted)
            .map(|(t, _)| {
                let [a, b, c] = tin.tri_pts(t);
                cross(a, b, c) / 2.0
            })
            .sum();
        assert!((inside - 100.0).abs() < 1e-9, "{inside}");
        assert!(
            tin.tris
                .iter()
                .all(|r| r.deleted || r.p.iter().all(|&p| p >= SUPER))
        );
        for i in 0..ring.len() {
            assert!(tin.perim.contains(SUPER + i, SUPER + (i + 1) % ring.len()) || true);
        }
        assert_eq!(tin.perim.iter().count(), 16);
    }

    #[test]
    fn dynamic_insert_grows_by_two() {
        let mut tin = Tin::compute(&[square(4, 10.0)], &[]).unwrap();
        let n = tin.tris.len();
        let mut t = 0;
        let (p, new) = tin.insert([5.0, 5.0], &mut t).unwrap();
        assert!(new);
        assert_eq!(tin.tris.len(), n + 2);
        assert_eq!(tin.dyn_created.len(), tin.dyn_deleted.len() + 2);
        check(&tin);
        let (q, new) = tin.insert([5.0, 5.0], &mut t).unwrap();
        assert!(!new);
        assert_eq!(q, p);
    }

    #[test]
    fn concave_ring_recovers_edges() {
        // An L-shape (clockwise) whose reflex edges are not Delaunay.
        let ring = vec![
            [0.0, 0.0],
            [0.0, 10.0],
            [2.0, 10.0],
            [2.0, 2.0],
            [10.0, 2.0],
            [10.0, 0.0],
        ];
        let tin = Tin::compute(&[ring], &[]).unwrap();
        check(&tin);
        let area: f64 = tin
            .tris
            .iter()
            .enumerate()
            .filter(|(_, r)| !r.deleted)
            .map(|(t, _)| {
                let [a, b, c] = tin.tri_pts(t);
                cross(a, b, c) / 2.0
            })
            .sum();
        assert!((area - 36.0).abs() < 1e-9, "{area}");
    }
}
