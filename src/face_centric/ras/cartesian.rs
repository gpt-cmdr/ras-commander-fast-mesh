//! RAS2025's Cartesian regions (v5): an oversized rotated grid, boundary
//! arcs re-placed at grid-line crossings, grid cells cut by the region
//! boundary removed, the boundary band paved and merged into cut cells.
//!
//! Independent implementation of the behavior of RAS2025 0.1.0.5048 (read
//! from its observed behaviour and verified on
//! RAS2025 output from our inputs; see `docs/face-centric.md`, "Cartesian
//! regions"). Steps, in RAS2025's order:
//!
//! 1. the grid: the region's raw-arc ring is rotated by `-rotation` about its
//!    area centroid; `3 + round_half_up(extent / size)` nodes per direction
//!    span the rotated bounding box enlarged about its center to
//!    `f32((n - 1) * size)`; nodes are `ll (1 - t) + ur t`, rotated back;
//! 2. arcs that are not fixed (unset arcs) and border only this region or
//!    the exterior get the arc's crossings with the grid wherever the global
//!    size function is within 5% of `sqrt(f32(U V))`, else their own nodes;
//! 3. every grid face touched by a raw or discretized boundary ring is
//!    deleted with its cells, and grid components outside the region go;
//! 4. boundary grid faces are deleted, cascading, while their clearance to
//!    the boundary TIN is under 0.2 face lengths or (with a stretch rate)
//!    their length is outside the size function's tolerance;
//! 5. arc node strings are added (exterior arcs slide, others fixed), the
//!    gaps between grid and arcs are paved and merged;
//! 6. the perimeter cleanup (`cleanup`) merges and collapses short band
//!    faces and optimizes node skewness.

use super::sizefn::SizeFunction;
use super::tin::{SUPER, Tin, cross};
use crate::geom::Point;
use std::collections::{HashMap, HashSet};

pub const FREE: isize = -1;
pub const FIXED: isize = -2;
pub const MISSING: isize = -99;

/// One arc as the Cartesian region sees it (input coordinates).
#[derive(Debug, Clone)]
pub struct CartArc {
    /// Raw polyline (start node, vertices, end node).
    pub raw: Vec<Point>,
    /// Facepoints (node string), start to end.
    pub nodes: Vec<Point>,
    /// The arc's other side is the domain exterior.
    pub exterior: bool,
    /// Discretized before the region (a sized arc): never re-placed.
    pub fixed: bool,
    /// Target face length (the arc's own size), if it has one.
    pub size: Option<f32>,
}

/// A half-edge of a region ring: arc index and whether it is traversed
/// against the arc direction. The region is on the left.
pub type RingHe = (usize, bool);

#[derive(Debug, Clone)]
pub struct CartInput {
    pub arcs: Vec<CartArc>,
    /// Outer ring half-edges, counter-clockwise, in RAS2025's cell order.
    pub outer: Vec<RingHe>,
    /// Island rings as the region's half-edges (the region on the left, so
    /// clockwise around each island), largest island first.
    pub islands: Vec<Vec<RingHe>>,
    /// Arcs with the region on both sides.
    pub breaklines: Vec<usize>,
    pub u: f32,
    pub v: f32,
    pub rotation_deg: f64,
    pub stretch: f32,
}

/// Cartesian region result: points, counter-clockwise cells and the face
/// polylines that follow curved arcs.
#[derive(Debug, Clone)]
pub struct CartMesh {
    pub pts: Vec<Point>,
    pub cells: Vec<Vec<usize>>,
    /// Cells that are untouched grid quads (four grid nodes).
    pub grid_cells: Vec<bool>,
    /// Arc node strings after re-placement (index = arc).
    pub node_strings: Vec<Vec<Point>>,
    /// Final facepoints of the region's arcs (arc direction).
    pub arc_chains: Vec<Option<Vec<Point>>>,
    pub stats: CartStats,
}

#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct CartStats {
    pub grid_nodes: usize,
    pub grid_cells_kept: usize,
    pub replaced_arcs: usize,
    pub gap_cells: usize,
    pub steiner_points: usize,
    pub collapsed_faces: usize,
    pub merged_faces: usize,
}

// ------------------------------------------------------------------------
// Geometry primitives (plain f64, RAS2025 order of operations).

fn ccw(a: Point, b: Point, c: Point) -> f64 {
    (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
}

pub(crate) fn dist(a: Point, b: Point) -> f64 {
    let dx = a[0] - b[0];
    let dy = a[1] - b[1];
    (dx * dx + dy * dy).sqrt()
}

fn dist2(a: Point, b: Point) -> f64 {
    let dx = a[0] - b[0];
    let dy = a[1] - b[1];
    dx * dx + dy * dy
}

/// Squared distance from `p` to segment `a b` (RAS2025 order).
fn seg_dist2(a: Point, b: Point, p: Point) -> f64 {
    let dx = b[0] - a[0];
    let dy = b[1] - a[1];
    let l2 = dx * dx + dy * dy;
    if l2 == 0.0 {
        return dist2(p, a);
    }
    let ux = p[0] - a[0];
    let uy = p[1] - a[1];
    let d = dx * ux + dy * uy;
    let u = d / l2;
    if u <= 0.0 {
        return ux * ux + uy * uy;
    }
    if u >= 1.0 {
        return dist2(p, b);
    }
    (ux * ux + uy * uy - u * d).max(0.0)
}

/// Closed segment intersection (touching counts).
pub(crate) fn segs_meet(a: Point, b: Point, c: Point, d: Point) -> bool {
    let d1 = ccw(a, b, c);
    let d2 = ccw(a, b, d);
    let d3 = ccw(c, d, a);
    let d4 = ccw(c, d, b);
    if ((d1 > 0.0 && d2 < 0.0) || (d1 < 0.0 && d2 > 0.0))
        && ((d3 > 0.0 && d4 < 0.0) || (d3 < 0.0 && d4 > 0.0))
    {
        return true;
    }
    let on = |p: Point, q: Point, r: Point| {
        r[0] >= p[0].min(q[0])
            && r[0] <= p[0].max(q[0])
            && r[1] >= p[1].min(q[1])
            && r[1] <= p[1].max(q[1])
    };
    (d1 == 0.0 && on(a, b, c))
        || (d2 == 0.0 && on(a, b, d))
        || (d3 == 0.0 && on(c, d, a))
        || (d4 == 0.0 && on(c, d, b))
}

/// RAS2025 "Polygon.Area": positive for clockwise rings.
pub(crate) fn ring_area(r: &[Point]) -> f64 {
    let n = r.len();
    let mut s = 0.0;
    for i in 0..n {
        let (p, q) = (r[i], r[(i + 1) % n]);
        s += (p[1] + q[1]) * (q[0] - p[0]);
    }
    0.5 * s
}

/// RAS2025 "Polygon.Contains" (extent check, then even-odd crossings).
fn ring_contains(r: &[Point], q: Point) -> bool {
    let mut e = [f64::MAX, f64::MAX, -f64::MAX, -f64::MAX];
    for p in r {
        e[0] = e[0].min(p[0]);
        e[1] = e[1].min(p[1]);
        e[2] = e[2].max(p[0]);
        e[3] = e[3].max(p[1]);
    }
    if q[0] < e[0] || q[0] > e[2] || q[1] < e[1] || q[1] > e[3] {
        return false;
    }
    let n = r.len();
    let mut inside = false;
    for i in 0..n {
        let (a, b) = (r[i], r[(i + 1) % n]);
        if (a[0] <= q[0] && q[0] < b[0]) || (b[0] <= q[0] && q[0] < a[0]) {
            let dx = b[0] - a[0];
            let u = (b[0] - q[0]) / dx;
            let y = a[1] * u + b[1] * (1.0 - u);
            if q[1] > y {
                inside = !inside;
            }
        }
    }
    inside
}

/// Fan centroid of an open ring from its first point (RAS2025 order).
fn fan_centroid(p: &[Point]) -> Point {
    let (mut a, mut sx, mut sy) = (0.0, 0.0, 0.0);
    let p0 = p[0];
    for i in 0..p.len() - 1 {
        let (p1, p2) = (p[i], p[i + 1]);
        let tx = p0[0] + p1[0] + p2[0];
        let ty = p0[1] + p1[1] + p2[1];
        let c = (p1[0] - p0[0]) * (p2[1] - p0[1]) - (p2[0] - p0[0]) * (p1[1] - p0[1]);
        sx += c * tx;
        sy += c * ty;
        a += c;
    }
    [sx / (3.0 * a), sy / (3.0 * a)]
}

fn rotate(p: Point, o: Point, s: f64, c: f64) -> Point {
    let dx = p[0] - o[0];
    let dy = p[1] - o[1];
    let x = dx * c - dy * s;
    let y = dx * s + dy * c;
    [x + o[0], y + o[1]]
}

// ------------------------------------------------------------------------
// The region mesh (the subset of RAS2025's editable region mesh used here).

#[derive(Debug, Clone)]
pub struct Constraint {
    /// Raw arc polyline in walk direction.
    pub line: Vec<Point>,
    pub cum: Vec<f64>,
    pub slide: bool,
    /// Arc index and whether the walk runs against the arc.
    pub arc: usize,
    pub reversed: bool,
    /// First node of the walk.
    pub start: usize,
}

impl Constraint {
    pub fn new(line: Vec<Point>, slide: bool, arc: usize, reversed: bool, start: usize) -> Self {
        let mut cum = Vec::with_capacity(line.len());
        let mut acc = 0.0;
        for w in line.windows(2) {
            acc += dist(w[0], w[1]);
            cum.push(acc);
        }
        Constraint {
            line,
            cum,
            slide,
            arc,
            reversed,
            start,
        }
    }

    /// Arc length at `(segment, fraction)`.
    pub fn along(&self, seg: usize, frac: f64) -> f64 {
        let before = if seg > 0 { self.cum[seg - 1] } else { 0.0 };
        before + dist(self.line[seg], self.line[seg + 1]) * frac
    }

    pub fn length(&self) -> f64 {
        self.cum.last().copied().unwrap_or(0.0)
    }

    /// RAS2025 "PointAtDistanceFast".
    pub fn at(&self, s: f64) -> (Point, usize, f64) {
        let nseg = self.cum.len();
        if s == 0.0 || s.is_nan() || s < 0.0 {
            return (self.line[0], 0, 0.0);
        }
        match self.cum.binary_search_by(|c| c.total_cmp(&s)) {
            Ok(k) => {
                if k + 1 < nseg {
                    (self.line[k + 1], k + 1, 0.0)
                } else {
                    (self.line[nseg], nseg - 1, 1.0)
                }
            }
            Err(k) => {
                if k >= nseg {
                    return (self.line[nseg], nseg - 1, 1.0);
                }
                let before = if k > 0 { self.cum[k - 1] } else { 0.0 };
                let f = (s - before) / (self.cum[k] - before);
                let (a, b) = (self.line[k], self.line[k + 1]);
                ([a[0] + f * (b[0] - a[0]), a[1] + f * (b[1] - a[1])], k, f)
            }
        }
    }

    /// Nearest point `(point, segment, fraction)`.
    pub fn nearest(&self, q: Point) -> (Point, usize, f64) {
        nearest_on(&self.line, q, 0, self.line.len() - 2)
    }
}

#[derive(Debug, Clone, Default)]
pub struct DMesh {
    pub pts: Vec<Point>,
    pub node_del: Vec<bool>,
    pub node_state: Vec<isize>,
    pub node_edges: Vec<Vec<usize>>,
    pub fnodes: Vec<[usize; 2]>,
    pub fcells: Vec<[isize; 2]>,
    pub fdel: Vec<bool>,
    pub ftarget: Vec<f32>,
    pub fcons: Vec<isize>,
    /// Face polylines (`None` = straight).
    pub fsmooth: Vec<Option<Vec<Point>>>,
    pub node_on: Vec<(Point, usize, f64)>,
    pub cfaces: Vec<Vec<(usize, usize)>>,
    pub cdel: Vec<bool>,
    pub constraints: Vec<Constraint>,
    lookup: crate::fxhash::FxHashMap<(usize, usize), usize>,
}

fn ukey(a: usize, b: usize) -> (usize, usize) {
    if a < b { (a, b) } else { (b, a) }
}

impl DMesh {
    pub fn add_node(&mut self, p: Point) -> usize {
        self.pts.push(p);
        self.node_del.push(false);
        self.node_state.push(FREE);
        self.node_edges.push(Vec::new());
        self.node_on.push((p, 0, 0.0));
        self.pts.len() - 1
    }

    pub fn add_face(&mut self, a: usize, b: usize) -> usize {
        let f = self.fnodes.len();
        self.fnodes.push([a, b]);
        self.fcells.push([MISSING, MISSING]);
        self.fdel.push(false);
        self.ftarget.push(-1.0);
        self.fcons.push(FREE);
        self.fsmooth.push(None);
        self.node_edges[a].push(f);
        self.node_edges[b].push(f);
        self.lookup.insert(ukey(a, b), f);
        f
    }

    pub fn face_between(&self, a: usize, b: usize) -> Option<usize> {
        self.lookup
            .get(&ukey(a, b))
            .copied()
            .filter(|&f| !self.fdel[f])
    }

    pub fn add_cell(&mut self) -> usize {
        self.cfaces.push(Vec::new());
        self.cdel.push(false);
        self.cfaces.len() - 1
    }

    pub fn add_cell_face(&mut self, c: usize, f: usize, o: usize) {
        self.fcells[f][o] = c as isize;
        self.cfaces[c].push((f, o));
    }

    pub fn back(&self, h: (usize, usize)) -> usize {
        self.fnodes[h.0][h.1]
    }

    pub fn fwd(&self, h: (usize, usize)) -> usize {
        self.fnodes[h.0][1 - h.1]
    }

    pub fn delete_cell(&mut self, c: usize) {
        if self.cdel[c] {
            return;
        }
        self.cdel[c] = true;
        for &(f, o) in &self.cfaces[c] {
            if self.fcells[f][o] == c as isize {
                self.fcells[f][o] = MISSING;
            }
        }
    }

    pub fn delete_face(&mut self, f: usize) {
        if self.fdel[f] {
            return;
        }
        self.fdel[f] = true;
        for n in self.fnodes[f] {
            self.node_edges[n].retain(|&g| g != f);
        }
        self.lookup
            .remove(&ukey(self.fnodes[f][0], self.fnodes[f][1]));
    }

    /// Delete `f` and its cells; return every face of those cells.
    pub fn delete_face_and_dependents(&mut self, f: usize) -> Vec<usize> {
        let mut exposed = Vec::new();
        for side in 0..2 {
            let c = self.fcells[f][side];
            if c >= 0 {
                let c = c as usize;
                exposed.extend(self.cfaces[c].iter().map(|h| h.0));
                self.delete_cell(c);
            }
        }
        self.delete_face(f);
        exposed
    }

    pub fn delete_unused_nodes(&mut self) {
        for n in 0..self.pts.len() {
            if !self.node_del[n] && self.node_edges[n].is_empty() {
                self.node_del[n] = true;
            }
        }
    }

    pub fn ring(&self, c: usize) -> Vec<usize> {
        self.cfaces[c].iter().map(|&h| self.back(h)).collect()
    }

    pub fn live_cells(&self) -> impl Iterator<Item = usize> + '_ {
        (0..self.cfaces.len()).filter(|&c| !self.cdel[c])
    }

    pub fn is_fixed(&self, n: usize) -> bool {
        let s = self.node_state[n];
        s == FIXED || (s >= 0 && !self.constraints[s as usize].slide)
    }
}

// ------------------------------------------------------------------------
// 1. Grid.

/// Raw-arc outer ring, clockwise (RAS2025 "CellSmoothComplexPolygon").
fn raw_outer_cw(inp: &CartInput) -> Vec<Point> {
    let mut l: Vec<Point> = Vec::new();
    for &(a, rev) in &inp.outer {
        let mut pts = inp.arcs[a].raw.clone();
        if rev {
            pts.reverse();
        }
        if !l.is_empty() {
            l.pop();
        }
        l.extend(pts);
    }
    l.pop();
    l.reverse();
    l
}

/// Grid of `nx * ny` nodes (node `(i, j)` is `i * ny + j`); returns the
/// mesh and `(nx, ny)`.
pub fn oversized_grid(
    ring_cw: &[Point],
    u: f32,
    v: f32,
    rotation_deg: f64,
) -> (DMesh, usize, usize) {
    let origin = fan_centroid(ring_cw);
    let theta = (0.0 - rotation_deg) * (std::f64::consts::PI / 180.0);
    let (s, c) = (theta.sin(), theta.cos());
    let q: Vec<Point> = ring_cw.iter().map(|&p| rotate(p, origin, s, c)).collect();
    let mut e = [f64::MAX, -f64::MAX, f64::MAX, -f64::MAX];
    for p in &q {
        e[0] = e[0].min(p[0]);
        e[1] = e[1].max(p[0]);
        e[2] = e[2].min(p[1]);
        e[3] = e[3].max(p[1]);
    }
    let (w, h) = (e[1] - e[0], e[3] - e[2]);
    let nx = (3 + (0.5 + w / u as f64) as i64).max(2) as usize;
    let ny = (3 + (0.5 + h / v as f64) as i64).max(2) as usize;
    let wu = ((nx - 1) as f32 * u) as f64;
    let hv = ((ny - 1) as f32 * v) as f64;
    let cx = (e[1] + e[0]) * 0.5;
    let cy = (e[3] + e[2]) * 0.5;
    if wu > 0.0 && w < wu {
        e[0] = cx - wu / 2.0;
        e[1] = cx + wu / 2.0;
    }
    if hv > 0.0 && h < hv {
        e[3] = cy + hv / 2.0;
        e[2] = cy - hv / 2.0;
    }
    let mut m = DMesh::default();
    let back = 0.0 - theta;
    let (s2, c2) = (back.sin(), back.cos());
    for i in 0..nx {
        let t = i as f64 / (nx - 1).max(1) as f64;
        let x = e[0] * (1.0 - t) + e[1] * t;
        for j in 0..ny {
            let tu = j as f64 / (ny - 1).max(1) as f64;
            let y = e[2] * (1.0 - tu) + e[3] * tu;
            m.add_node(rotate([x, y], origin, s2, c2));
        }
    }
    let node = |i: usize, j: usize| i * ny + j;
    // ids[k][l]: faces of the (2nx-1) x (2ny-1) layout.
    let mut ids = vec![vec![usize::MAX; 2 * ny - 1]; 2 * nx - 1];
    for k in 0..2 * nx - 1 {
        for l in 0..2 * ny - 1 {
            if k % 2 == 1 && l % 2 == 0 {
                let f = m.add_face(node(k / 2, l / 2), node(k / 2 + 1, l / 2));
                m.ftarget[f] = u;
                ids[k][l] = f;
            } else if k % 2 == 0 && l % 2 == 1 {
                let f = m.add_face(node(k / 2, l / 2), node(k / 2, l / 2 + 1));
                m.ftarget[f] = v;
                ids[k][l] = f;
            }
        }
    }
    for mm in (1..2 * nx - 1).step_by(2) {
        for n in (1..2 * ny - 1).step_by(2) {
            let c = m.add_cell();
            m.add_cell_face(c, ids[mm - 1][n], 1);
            m.add_cell_face(c, ids[mm][n - 1], 0);
            m.add_cell_face(c, ids[mm + 1][n], 0);
            m.add_cell_face(c, ids[mm][n + 1], 1);
        }
    }
    (m, nx, ny)
}

// ------------------------------------------------------------------------
// 2. Arc re-placement.

/// Crossings of `line` with the live grid faces, ordered along the line:
/// `(segment, t, point)`; the point is `A + t (B - A)`, or the grid node on
/// an exact endpoint hit.
fn crossings(m: &DMesh, line: &[Point], index: &FaceIndex) -> Vec<(usize, f64, Point)> {
    let mut out: Vec<(usize, f64, Point)> = Vec::new();
    for i in 0..line.len() - 1 {
        let (a, b) = (line[i], line[i + 1]);
        let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
        let mut hits: Vec<(f64, Point)> = Vec::new();
        for f in index.near_segment(a, b) {
            if m.fdel[f] {
                continue;
            }
            let (a2, b2) = (m.pts[m.fnodes[f][0]], m.pts[m.fnodes[f][1]]);
            let (dx2, dy2) = (b2[0] - a2[0], b2[1] - a2[1]);
            let den = dy2 * dx - dx2 * dy;
            if den == 0.0 {
                continue;
            }
            let (t1, t2, p) = if a == a2 {
                (0.0, 0.0, a)
            } else if a == b2 {
                (0.0, 1.0, a)
            } else if b == a2 {
                (1.0, 0.0, b)
            } else if b == b2 {
                (1.0, 1.0, b)
            } else {
                let ey = a[1] - a2[1];
                let ex = a[0] - a2[0];
                let mut t1 = (dx2 * ey - dy2 * ex) / den;
                let mut t2 = (dx * ey - dy * ex) / den;
                let x = a[0] + t1 * dx;
                let y = a[1] + t1 * dy;
                let eps = 1e-6;
                if t1 < 0.0 && (x - a[0]).abs() < eps && (y - a[1]).abs() < eps {
                    t1 = 0.0;
                } else if t1 > 1.0 && (x - b[0]).abs() < eps && (y - b[1]).abs() < eps {
                    t1 = 1.0;
                }
                if t2 < 0.0 && (x - a2[0]).abs() < eps && (y - a2[1]).abs() < eps {
                    t2 = 0.0;
                } else if t2 > 1.0 && (x - b2[0]).abs() < eps && (y - b2[1]).abs() < eps {
                    t2 = 1.0;
                }
                let p = if t2 == 0.0 {
                    a2
                } else if t2 == 1.0 {
                    b2
                } else {
                    [x, y]
                };
                (t1, t2, p)
            };
            if (0.0..=1.0).contains(&t1) && (0.0..=1.0).contains(&t2) {
                hits.push((t1, p));
            }
        }
        hits.sort_by(|x, y| x.0.total_cmp(&y.0));
        for (t, p) in hits {
            if out.last().is_some_and(|l| l.2 == p) {
                continue;
            }
            out.push((i, t, p));
        }
    }
    // The arc's last point is never a crossing.
    if let Some(l) = out.last()
        && l.2 == line[line.len() - 1]
    {
        out.pop();
    }
    out
}

/// Nearest point of `line` to `q`: `(point, segment, fraction)`.
pub(crate) fn nearest_on(line: &[Point], q: Point, lo: usize, hi: usize) -> (Point, usize, f64) {
    let mut best = f64::INFINITY;
    let mut res = (line[lo], lo, 0.0);
    for j in lo..=hi.min(line.len() - 2) {
        let (a, b) = (line[j], line[j + 1]);
        let d2 = seg_dist2(a, b, q);
        if d2 < best {
            best = d2;
            let dx = b[0] - a[0];
            let dy = b[1] - a[1];
            let l2 = dx * dx + dy * dy;
            let t = if l2 == 0.0 {
                0.0
            } else {
                (((q[0] - a[0]) * dx + (q[1] - a[1]) * dy) / l2).clamp(0.0, 1.0)
            };
            let p = if t == 0.0 {
                a
            } else if t == 1.0 {
                b
            } else {
                [a[0] + t * dx, a[1] + t * dy]
            };
            res = (p, j, t);
        }
    }
    res
}

fn pop_gt(a: (usize, f64), b: (usize, f64)) -> bool {
    a.0 > b.0 || (a.0 == b.0 && !(a.1 <= b.1))
}

/// Raw-polyline vertices strictly inside each face of `chain` (both on
/// `raw`, in the same direction): the faces follow their arc.
pub fn chain_interiors(raw: &[Point], chain: &[Point]) -> Vec<Vec<Point>> {
    let last = raw.len() - 2;
    let pos: Vec<(usize, f64)> = chain
        .iter()
        .map(|&q| {
            let p = nearest_on(raw, q, 0, last);
            (p.1, p.2)
        })
        .collect();
    pos.windows(2)
        .map(|w| {
            let (lo, hi) = (w[0], w[1]);
            let mut v: Vec<Point> = Vec::new();
            for k in lo.0 + 1..=hi.0 {
                // Vertex k starts segment k.
                if (k, 0.0) > lo && (k, 0.0) < hi {
                    v.push(raw[k]);
                }
            }
            v
        })
        .collect()
}

/// RAS2025 "CombineNodeStrings".
fn combine(
    nodes: &[Point],
    raw: &[Point],
    xs: &[(usize, f64, Point)],
    g: f64,
    sf: &SizeFunction,
) -> Vec<Point> {
    let n = nodes.len();
    let mut l: Vec<(Point, usize, f64)> = vec![([0.0, 0.0], 0, 0.0); n];
    let last_seg = raw.len() - 2;
    l[0] = if nodes[0] == raw[0] {
        (raw[0], 0, 0.0)
    } else {
        nearest_on(raw, nodes[0], 0, last_seg)
    };
    l[n - 1] = if nodes[n - 1] == raw[raw.len() - 1] {
        (raw[raw.len() - 1], last_seg, 1.0)
    } else {
        nearest_on(raw, nodes[n - 1], 0, last_seg)
    };
    let mut stack = if n > 2 {
        vec![(0usize, n - 1)]
    } else {
        Vec::new()
    };
    while let Some((lo, hi)) = stack.pop() {
        let mid = (lo + hi) / 2;
        l[mid] = nearest_on(raw, nodes[mid], l[lo].1, l[hi].1);
        if lo + 1 < mid {
            stack.push((lo, mid));
        }
        if mid + 1 < hi {
            stack.push((mid, hi));
        }
    }
    let mut out = vec![nodes[0]];
    let (mut i, mut j) = (1usize, 0usize);
    for _ in 0..=(n + xs.len()) {
        let s = sf.query_range(out[out.len() - 1], false);
        if j < xs.len() && g > 0.95 * s && g < 1.05 * s {
            let pop = (xs[j].0, xs[j].1);
            out.push(xs[j].2);
            j += 1;
            while i < n && !pop_gt((l[i].1, l[i].2), pop) {
                i += 1;
            }
        } else {
            if i >= n {
                break;
            }
            let q = (l[i].1, l[i].2);
            out.push(l[i].0);
            i += 1;
            while j < xs.len() && !pop_gt((xs[j].0, xs[j].1), q) {
                j += 1;
            }
        }
    }
    dedupe(&mut out, 0.001);
    out
}

/// RAS2025 "InplaceDepupe".
fn dedupe(p: &mut Vec<Point>, tol: f64) {
    let n = p.len();
    if n == 0 {
        return;
    }
    let tol2 = tol * tol;
    let mut k = 1;
    for i in 1..n {
        if p[i] == p[k - 1] {
            continue;
        }
        if tol2 != 0.0 && dist2(p[i], p[k - 1]) <= tol2 {
            if i == n - 1 {
                p[k - 1] = p[i];
            }
            continue;
        }
        p[k] = p[i];
        k += 1;
    }
    p.truncate(k);
}

// ------------------------------------------------------------------------
// Spatial bucket index over faces.

/// Faces bucketed by grid cell, with the same keys and, in each bucket, the
/// faces in face order as the earlier hash-map buckets. Queries sort and
/// deduplicate, so the storage is invisible to them.
///
/// The buckets are a dense array over the grid's extent (keys from -1 to the
/// largest key + 1, the range any face's keys fall in; keys outside it have
/// no faces, as a missing hash-map entry had none). When that array would be
/// far larger than the faces need (a long, narrow region rotated against
/// the axes spans a large axis-aligned box), a hash map holds the buckets.
struct FaceIndex {
    cell: f64,
    origin: Point,
    /// Key range: x in `-1..nx-1`, y in `-1..ny-1`.
    nx: i64,
    ny: i64,
    start: Vec<usize>,
    items: Vec<usize>,
    sparse: Option<crate::fxhash::FxHashMap<(i64, i64), Vec<usize>>>,
}

impl FaceIndex {
    fn new(m: &DMesh, cell: f64) -> Self {
        let live = (0..m.fnodes.len()).filter(|&f| !m.fdel[f]).count();
        Self::with_budget(m, cell, 8 * live + (1 << 20))
    }

    /// The index with at most `budget` dense buckets (else hash-map buckets).
    fn with_budget(m: &DMesh, cell: f64, budget: usize) -> Self {
        let mut origin = [f64::MAX, f64::MAX];
        let mut top = [f64::MIN, f64::MIN];
        for p in &m.pts {
            origin[0] = origin[0].min(p[0]);
            origin[1] = origin[1].min(p[1]);
            top[0] = top[0].max(p[0]);
            top[1] = top[1].max(p[1]);
        }
        let mut ix = FaceIndex {
            cell,
            origin,
            nx: 0,
            ny: 0,
            start: vec![0],
            items: Vec::new(),
            sparse: None,
        };
        if m.pts.is_empty() {
            return ix;
        }
        let live: Vec<usize> = (0..m.fnodes.len()).filter(|&f| !m.fdel[f]).collect();
        let ends = |f: usize| (m.pts[m.fnodes[f][0]], m.pts[m.fnodes[f][1]]);
        let nx = ix.k(top[0], origin[0]).checked_add(3);
        let ny = ix.k(top[1], origin[1]).checked_add(3);
        let cells = nx
            .zip(ny)
            .and_then(|(x, y)| x.checked_mul(y))
            .and_then(|c| usize::try_from(c).ok())
            .filter(|&c| c <= budget);
        let (Some(nx), Some(ny), Some(cells)) = (nx, ny, cells) else {
            // Sparse buckets: unbounded key range, filled in face order.
            ix.nx = i64::MAX;
            ix.ny = i64::MAX;
            let mut map: crate::fxhash::FxHashMap<(i64, i64), Vec<usize>> =
                crate::fxhash::FxHashMap::default();
            for &f in &live {
                let (a, b) = ends(f);
                ix.for_keys(a, b, |key| map.entry(key).or_default().push(f));
            }
            ix.sparse = Some(map);
            return ix;
        };
        ix.nx = nx;
        ix.ny = ny;
        let at = |(x, y): (i64, i64)| ((x + 1) * ny + (y + 1)) as usize;
        let mut count = vec![0usize; cells + 1];
        for &f in &live {
            let (a, b) = ends(f);
            ix.for_keys(a, b, |key| count[at(key) + 1] += 1);
        }
        for i in 0..cells {
            count[i + 1] += count[i];
        }
        let mut fill = count.clone();
        let mut items = vec![0; count[cells]];
        for &f in &live {
            let (a, b) = ends(f);
            ix.for_keys(a, b, |key| {
                let i = at(key);
                items[fill[i]] = f;
                fill[i] += 1;
            });
        }
        ix.start = count;
        ix.items = items;
        ix
    }

    fn k(&self, x: f64, o: f64) -> i64 {
        ((x - o) / self.cell).floor() as i64
    }

    /// Keys of segment `a b` in the key range, in the order the key list
    /// had (x outer, y inner).
    fn for_keys(&self, a: Point, b: Point, mut f: impl FnMut((i64, i64))) {
        let (x0, x1) = (
            self.k(a[0].min(b[0]), self.origin[0]).saturating_sub(1),
            self.k(a[0].max(b[0]), self.origin[0]).saturating_add(1),
        );
        let (y0, y1) = (
            self.k(a[1].min(b[1]), self.origin[1]).saturating_sub(1),
            self.k(a[1].max(b[1]), self.origin[1]).saturating_add(1),
        );
        let (xmax, ymax) = (self.nx.saturating_sub(2), self.ny.saturating_sub(2));
        for x in x0.max(-1)..=x1.min(xmax) {
            for y in y0.max(-1)..=y1.min(ymax) {
                f((x, y));
            }
        }
    }

    fn near_segment(&self, a: Point, b: Point) -> Vec<usize> {
        let mut set: Vec<usize> = Vec::new();
        match &self.sparse {
            Some(map) => self.for_keys(a, b, |key| {
                if let Some(v) = map.get(&key) {
                    set.extend_from_slice(v);
                }
            }),
            None => {
                let ny = self.ny;
                self.for_keys(a, b, |(x, y)| {
                    let i = ((x + 1) * ny + (y + 1)) as usize;
                    set.extend_from_slice(&self.items[self.start[i]..self.start[i + 1]]);
                })
            }
        }
        set.sort_unstable();
        set.dedup();
        set
    }
}

// ------------------------------------------------------------------------
// 3. Ragged clip.

fn clip_ragged(m: &mut DMesh, lines: &[(Vec<Point>, bool)], index: &FaceIndex) {
    let mut to_delete: Vec<usize> = Vec::new();
    let mut cells_to_delete: Vec<usize> = Vec::new();
    for (line, closed) in lines {
        let n = line.len();
        let segs = if *closed { n } else { n - 1 };
        let mut touched = false;
        for i in 0..segs {
            let (a, b) = (line[i], line[(i + 1) % n]);
            for f in index.near_segment(a, b) {
                let (p, q) = (m.pts[m.fnodes[f][0]], m.pts[m.fnodes[f][1]]);
                if segs_meet(a, b, p, q) {
                    to_delete.push(f);
                    touched = true;
                }
            }
        }
        if !touched
            && let Some(c) = m.live_cells().find(|&c| {
                let r: Vec<Point> = m.ring(c).iter().map(|&k| m.pts[k]).collect();
                ring_contains(&r, line[0])
            })
        {
            cells_to_delete.push(c);
        }
    }
    for f in to_delete {
        if !m.fdel[f] && m.fcons[f] < 0 {
            m.delete_face_and_dependents(f);
        }
    }
    let rings: Vec<&Vec<Point>> = lines.iter().filter(|l| l.1).map(|l| &l.0).collect();
    let areas: Vec<f64> = rings.iter().map(|r| ring_area(r)).collect();
    let mut kept: HashSet<usize> = HashSet::new();
    for j in 0..m.pts.len() {
        if m.node_del[j] || kept.contains(&j) {
            continue;
        }
        let mut w = 0i32;
        for (r, a) in rings.iter().zip(&areas) {
            if ring_contains(r, m.pts[j]) {
                w += if *a < 0.0 { -1 } else { 1 };
            }
        }
        let keep = w > 0;
        let mut stack = vec![j];
        let mut seen: HashSet<usize> = HashSet::new();
        while let Some(n) = stack.pop() {
            if !seen.insert(n) {
                continue;
            }
            if keep {
                kept.insert(n);
            }
            for &f in &m.node_edges[n] {
                let o = if m.fnodes[f][0] == n {
                    m.fnodes[f][1]
                } else {
                    m.fnodes[f][0]
                };
                if !seen.contains(&o) {
                    stack.push(o);
                }
            }
        }
        if !keep {
            let mut comp: Vec<usize> = seen.into_iter().collect();
            comp.sort_unstable();
            for n in comp {
                let faces = m.node_edges[n].clone();
                for f in faces {
                    m.delete_face_and_dependents(f);
                }
                m.node_del[n] = true;
            }
        }
    }
    for c in cells_to_delete {
        m.delete_cell(c);
    }
    for f in 0..m.fnodes.len() {
        if !m.fdel[f] && m.fcells[f][0] < 0 && m.fcells[f][1] < 0 && m.fcons[f] < 0 {
            m.delete_face(f);
        }
    }
    m.delete_unused_nodes();
}

// ------------------------------------------------------------------------
// 4. Clearance / scale clip.

/// Triangles of `tin` the closed segment `a b` meets (edge-connected walk
/// from the triangles containing its ends).
fn tris_on_segment(tin: &Tin, a: Point, b: Point, cursor: &mut usize) -> Vec<usize> {
    let Some(ta) = tin.locate(a, *cursor) else {
        return Vec::new();
    };
    *cursor = ta;
    let tb = tin.locate(b, ta);
    let mut seen: HashSet<usize> = HashSet::new();
    let mut queue = std::collections::VecDeque::new();
    let mut out = Vec::new();
    for t in std::iter::once(ta).chain(tb) {
        if seen.insert(t) {
            queue.push_back(t);
        }
    }
    let meets = |t: usize| {
        let p = tin.tri_pts(t);
        (0..3).any(|i| segs_meet(a, b, p[i], p[(i + 1) % 3]))
    };
    let mut budget = tin.tris.len();
    while let Some(t) = queue.pop_front() {
        out.push(t);
        if budget == 0 {
            break;
        }
        budget -= 1;
        for &n in &tin.tris[t].at {
            if n < 0 {
                continue;
            }
            let n = n as usize;
            if seen.insert(n) && meets(n) {
                queue.push_back(n);
            }
        }
    }
    out
}

fn clearance(tin: &Tin, a: Point, b: Point, cursor: &mut usize) -> f64 {
    let mut best = f64::MAX;
    for t in tris_on_segment(tin, a, b, cursor) {
        let r = tin.tris[t].p;
        for i in 0..3 {
            best = best.min(seg_dist2(a, b, tin.pts[r[i]]));
            let j = r[(i + 1) % 3];
            if tin.is_constrained(r[i], j) {
                let (p, q) = (tin.pts[r[i]], tin.pts[j]);
                best = best.min(seg_dist2(p, q, a));
                best = best.min(seg_dist2(p, q, b));
            }
        }
    }
    best.sqrt()
}

fn clip_clearance(
    m: &mut DMesh,
    tin: &Tin,
    factor: f64,
    scale: Option<(&SizeFunction, f64)>,
) -> Result<(), String> {
    let mut stack: Vec<usize> = (0..m.fnodes.len()).filter(|&f| !m.fdel[f]).collect();
    let mut budget = 3 * stack.len() as i64 + 3 * m.fnodes.len() as i64;
    let mut cursor = 0usize;
    while let Some(f) = stack.pop() {
        budget -= 1;
        if budget < 0 {
            return Err("Cartesian clearance cascade did not terminate".into());
        }
        if m.fdel[f] {
            continue;
        }
        let [c0, c1] = m.fcells[f];
        if c0 >= 0 && c1 >= 0 {
            continue;
        }
        if c0 < 0 && c1 < 0 {
            m.delete_face(f);
            continue;
        }
        let (a, b) = (m.pts[m.fnodes[f][0]], m.pts[m.fnodes[f][1]]);
        let len = dist(a, b);
        let mut bad = false;
        if let Some((sf, tol)) = scale {
            let mid = [a[0] + 0.5 * (b[0] - a[0]), a[1] + 0.5 * (b[1] - a[1])];
            let s = sf.query_range(mid, true);
            bad = len > s * (1.0 + tol) || len < s * (1.0 - tol);
        }
        if !bad {
            bad = clearance(tin, a, b, &mut cursor) < len * factor;
        }
        if bad {
            let exposed = m.delete_face_and_dependents(f);
            stack.extend(exposed);
        }
    }
    m.delete_unused_nodes();
    Ok(())
}

// ------------------------------------------------------------------------
// 5. Arc node strings, gaps, paving.

fn he_nodes(arcs: &[CartArc], ns: &[Vec<Point>], he: RingHe) -> Vec<Point> {
    let _ = arcs;
    let mut v = ns[he.0].clone();
    if he.1 {
        v.reverse();
    }
    v
}

/// Add the arcs' node strings; returns the faces of outer and island arcs
/// (the original perimeter, in walk direction).
fn add_arcs(
    m: &mut DMesh,
    inp: &CartInput,
    ns: &[Vec<Point>],
    sf: &SizeFunction,
) -> HashSet<usize> {
    let mut perim = HashSet::new();
    let mut corner: HashMap<(u64, u64), usize> = HashMap::new();
    let key = |p: Point| (p[0].to_bits(), p[1].to_bits());
    let mut walks: Vec<(RingHe, bool, bool)> = Vec::new(); // (he, slide, perimeter)
    for &(a, rev) in &inp.outer {
        walks.push(((a, !rev), inp.arcs[a].exterior, true));
    }
    // Islands are walked as the island cell's ring (counter-clockwise
    // around the island): the region's half-edges flipped, in reverse.
    for isl in &inp.islands {
        let mut v: Vec<RingHe> = isl.iter().map(|&(a, rev)| (a, !rev)).collect();
        v.reverse();
        v.rotate_right(1);
        for he in v {
            walks.push((he, false, true));
        }
    }
    for &a in &inp.breaklines {
        walks.push(((a, false), !inp.arcs[a].fixed, false));
    }
    for (he, slide, is_perim) in walks {
        let pts = he_nodes(&inp.arcs, ns, he);
        let cid = m.constraints.len() as isize;
        let mut line = inp.arcs[he.0].raw.clone();
        if he.1 {
            line.reverse();
        }
        let mut get_corner = |m: &mut DMesh, p: Point| -> usize {
            *corner.entry(key(p)).or_insert_with(|| {
                let n = m.add_node(p);
                m.node_state[n] = FIXED;
                n
            })
        };
        let first = get_corner(m, pts[0]);
        m.constraints
            .push(Constraint::new(line, slide, he.0, he.1, first));
        let mut seq = vec![first];
        for (i, &q) in pts.iter().enumerate().take(pts.len() - 1).skip(1) {
            let n = m.add_node(q);
            m.node_state[n] = cid;
            m.node_on[n] = m.constraints[cid as usize].nearest(q);
            seq.push(n);
            let g = m.add_face(seq[i - 1], n);
            m.fcons[g] = cid;
            if let Some(s) = inp.arcs[he.0].size {
                m.ftarget[g] = s;
            } else if !inp.arcs[he.0].fixed {
                // Unset arcs carry the global size function (RAS2025 v5).
                // RAS2025 projects onto the raw line in its own direction.
                let raw = &inp.arcs[he.0].raw;
                let on = nearest_on(raw, q, 0, raw.len() - 2).0;
                m.ftarget[g] = sf.query(on) as f32;
            }
            if is_perim {
                perim.insert(g);
            }
        }
        let last = get_corner(m, pts[pts.len() - 1]);
        let g = m.add_face(seq[seq.len() - 1], last);
        m.fcons[g] = cid;
        if is_perim {
            perim.insert(g);
        }
    }
    perim
}

/// Bearing in `[0, 2 pi)`.
fn bearing(a: Point, b: Point) -> f64 {
    let r = (b[1] - a[1]).atan2(b[0] - a[0]);
    if r < 0.0 {
        r + 2.0 * std::f64::consts::PI
    } else {
        r
    }
}

/// Empty-side cycles (each traces the empty face on its left), as half-edge
/// lists.
fn empty_cycles(m: &DMesh) -> Vec<Vec<(usize, usize)>> {
    let mut visited: HashSet<(usize, usize)> = HashSet::new();
    let mut cycles = Vec::new();
    let n_faces = m.fnodes.len();
    for f in 0..n_faces {
        if m.fdel[f] {
            continue;
        }
        for o in 0..2 {
            let h0 = (f, o);
            if visited.contains(&h0) {
                continue;
            }
            if m.fcells[f][o] >= 0 {
                visited.insert(h0);
                continue;
            }
            let mut h = h0;
            let mut path: Vec<(usize, usize)> = Vec::new();
            while path.len() < 2 * n_faces {
                if visited.contains(&h) {
                    path.clear();
                    break;
                }
                visited.insert(h);
                path.push(h);
                let v = m.fwd(h);
                if let Some(k) = path.iter().rposition(|&x| m.back(x) == v) {
                    cycles.push(path[k..].to_vec());
                    path.truncate(k);
                }
                // Tightest left turn at v.
                let r = bearing(m.pts[v], m.pts[m.back(h)]);
                let mut best: Option<((usize, usize), f64)> = None;
                for &g in &m.node_edges[v] {
                    let ho = if m.fnodes[g][0] == v { (g, 0) } else { (g, 1) };
                    if g == h.0 && m.node_edges[v].len() > 1 {
                        continue;
                    }
                    let mut d = r - bearing(m.pts[v], m.pts[m.fwd(ho)]);
                    while d < 0.0 {
                        d += 2.0 * std::f64::consts::PI;
                    }
                    while d >= 2.0 * std::f64::consts::PI {
                        d -= 2.0 * std::f64::consts::PI;
                    }
                    if d == 0.0 {
                        d = 2.0 * std::f64::consts::PI;
                    }
                    if best.is_none_or(|b| d < b.1) {
                        best = Some((ho, d));
                    }
                }
                let Some((nh, _)) = best else { break };
                h = nh;
                if h == h0 {
                    if !path.is_empty() {
                        cycles.push(std::mem::take(&mut path));
                    }
                    break;
                }
            }
        }
    }
    cycles
}

/// Gap regions: `(outer ring clockwise, holes counter-clockwise)` as node
/// indexes, paver orientation.
fn gaps(m: &DMesh, perim: &HashSet<usize>) -> Vec<Vec<Vec<usize>>> {
    let cycles = empty_cycles(m);
    struct Cy {
        nodes: Vec<usize>,
        poly: Vec<Point>,
        area: f64, // positive = clockwise
        island: bool,
    }
    let mut cys: Vec<Cy> = cycles
        .iter()
        .filter(|c| c.len() >= 3)
        .map(|c| {
            let nodes: Vec<usize> = c.iter().map(|&h| m.fwd(h)).collect();
            let poly: Vec<Point> = nodes.iter().map(|&n| m.pts[n]).collect();
            let area = ring_area(&poly);
            let island = c.iter().all(|&h| h.1 == 0 && perim.contains(&h.0));
            Cy {
                nodes,
                poly,
                area,
                island,
            }
        })
        .collect();
    cys.sort_by(|a, b| {
        b.area
            .abs()
            .total_cmp(&a.area.abs())
            .then((b.area > 0.0).cmp(&(a.area > 0.0)))
    });
    let n = cys.len();
    let mut parent: Vec<Option<usize>> = vec![None; n];
    let contains = |o: &Cy, c: &Cy| -> bool {
        let set: HashSet<usize> = o.nodes.iter().copied().collect();
        match c.nodes.iter().find(|x| !set.contains(x)) {
            Some(&x) => ring_contains(&o.poly, m.pts[x]),
            // Congruent: the clockwise member is the parent.
            None => o.area > 0.0 && c.area <= 0.0,
        }
    };
    for i in 0..n {
        // Deepest earlier cycle containing i.
        // The deepest container: smallest, and of a congruent pair the
        // counter-clockwise member (the clockwise one contains it).
        let mut cand: Option<usize> = None;
        for j in 0..n {
            if j == i || !contains(&cys[j], &cys[i]) {
                continue;
            }
            let deeper = cand.is_none_or(|k| {
                let (aj, ak) = (cys[j].area.abs(), cys[k].area.abs());
                let congruent = cys[j].nodes.len() == cys[k].nodes.len()
                    && (aj - ak).abs() <= 1e-9 * aj.max(ak);
                if congruent {
                    cys[j].area < 0.0
                } else {
                    aj < ak
                }
            });
            if deeper {
                cand = Some(j);
            }
        }
        parent[i] = cand;
    }
    let mut out = Vec::new();
    for i in 0..n {
        if cys[i].area >= 0.0 || cys[i].island {
            continue; // clockwise (hole/exterior) or an island interior
        }
        // Counter-clockwise gap boundary: paved, holes = clockwise children.
        let mut outer = cys[i].nodes.clone();
        outer.reverse();
        let mut rings = vec![outer];
        for j in 0..n {
            if parent[j] == Some(i) && cys[j].area > 0.0 {
                // RAS2025 rebuilds the hole as an island cell of the gap
                // mesh and walks it from the half-edge after its first
                // face: the reversed cycle, started one node later.
                let mut h = cys[j].nodes.clone();
                h.reverse();
                h.rotate_left(1);
                rings.push(h);
            }
        }
        out.push(rings);
    }
    out
}

/// `use_scale`: RAS2025 paves the gaps with their size function only when
/// the region has a stretch rate; otherwise (a constant size of 1e10 and a
/// negative acceptance margin) every triangle is accepted and a gap is the
/// plain constrained triangulation of its rings.
fn fill_gaps(
    m: &mut DMesh,
    perim: &HashSet<usize>,
    use_scale: bool,
    stats: &mut CartStats,
) -> Result<(), String> {
    let all_gaps = gaps(m, perim);
    for rings in all_gaps {
        let pr: Vec<Vec<Point>> = rings
            .iter()
            .map(|r| r.iter().map(|&n| m.pts[n]).collect())
            .collect();
        let rsf = SizeFunction::gap(&pr)?;
        let mut paver = super::paver::Paver::new(&pr, &[], 0.0, &rsf)?;
        if use_scale {
            paver.run()?;
        }
        let tin = &paver.tin;
        // Weld the paver's points.
        let by: HashMap<(u64, u64), usize> = rings
            .iter()
            .flatten()
            .map(|&n| ((m.pts[n][0].to_bits(), m.pts[n][1].to_bits()), n))
            .collect();
        let tris = paver.triangles();
        // Smooth Steiner points (unscaled Laplacian, Gauss-Seidel, 3 sweeps).
        let mut pts = tin.pts.clone();
        let first_new = paver.boundary_points;
        let mut nbr: Vec<Vec<usize>> = vec![Vec::new(); pts.len()];
        let mut star: Vec<Vec<usize>> = vec![Vec::new(); pts.len()];
        for (k, t) in tris.iter().enumerate() {
            for i in 0..3 {
                let (a, b) = (t[i], t[(i + 1) % 3]);
                if !nbr[a].contains(&b) {
                    nbr[a].push(b);
                }
                if !nbr[b].contains(&a) {
                    nbr[b].push(a);
                }
                star[a].push(k);
            }
        }
        for _ in 0..3 {
            let mut moved = 0;
            for p in first_new..pts.len() {
                if nbr[p].is_empty() {
                    continue;
                }
                let mut s = [0.0, 0.0];
                for &q in &nbr[p] {
                    s[0] += pts[q][0];
                    s[1] += pts[q][1];
                }
                let c = [s[0] / nbr[p].len() as f64, s[1] / nbr[p].len() as f64];
                let old = pts[p];
                pts[p] = c;
                let ok = star[p].iter().all(|&k| {
                    let t = tris[k];
                    cross(pts[t[0]], pts[t[1]], pts[t[2]]) > 0.0
                });
                if ok && c != old {
                    moved += 1;
                } else {
                    pts[p] = old;
                }
            }
            if moved == 0 {
                break;
            }
        }
        let mut map = vec![usize::MAX; pts.len()];
        for (i, &p) in tin.pts.iter().enumerate() {
            if i < SUPER {
                continue;
            }
            if let Some(&n) = by.get(&(p[0].to_bits(), p[1].to_bits())) {
                map[i] = n;
            }
        }
        // Paver face targets: the gap size function at the (unsmoothed)
        // face midpoints, float32 ("AnnotateScale").
        let mut annotated: HashSet<(usize, usize)> = HashSet::new();
        let mut ptarget: HashMap<(usize, usize), f32> = HashMap::new();
        for t in &tris {
            for i in 0..3 {
                let (a, b) = (t[i], t[(i + 1) % 3]);
                if !annotated.insert((a.min(b), a.max(b))) {
                    continue;
                }
                let (pa, pb) = (tin.pts[a], tin.pts[b]);
                let mid = [0.5 * (pa[0] + pb[0]), 0.5 * (pa[1] + pb[1])];
                ptarget.insert((a.min(b), a.max(b)), rsf.query(mid) as f32);
            }
        }
        // Steiner points are appended in TIN point order ("MergeMesh").
        let mut used_pt = vec![false; pts.len()];
        for t in &tris {
            for &v in t {
                used_pt[v] = true;
            }
        }
        for i in SUPER..pts.len() {
            if used_pt[i] && map[i] == usize::MAX {
                map[i] = m.add_node(pts[i]);
                stats.steiner_points += 1;
            }
        }
        for t in &tris {
            let mut ids = [0usize; 3];
            for i in 0..3 {
                if map[t[i]] == usize::MAX {
                    map[t[i]] = m.add_node(pts[t[i]]);
                    stats.steiner_points += 1;
                }
                ids[i] = map[t[i]];
            }
            // Paver triangles are counter-clockwise.
            let c = m.add_cell();
            for i in 0..3 {
                let (a, b) = (ids[i], ids[(i + 1) % 3]);
                let (ta, tb) = (t[i], t[(i + 1) % 3]);
                let pt = ptarget.remove(&(ta.min(tb), ta.max(tb)));
                let (f, o) = match m.face_between(a, b) {
                    Some(f) if m.fnodes[f][0] == a => (f, 0),
                    Some(f) => (f, 1),
                    None => {
                        let f = m.add_face(a, b);
                        m.ftarget[f] = -1.0;
                        (f, 0)
                    }
                };
                // RAS2025 "MergeMesh": an existing face averages in float32.
                if let Some(pt) = pt {
                    if m.ftarget[f] < 0.0 {
                        m.ftarget[f] = pt;
                    } else if pt >= 0.0 {
                        m.ftarget[f] = 0.5f32 * (m.ftarget[f] + pt);
                    }
                }
                m.add_cell_face(c, f, o);
            }
            stats.gap_cells += 1;
        }
    }
    Ok(())
}

// ------------------------------------------------------------------------
// Driver.

/// Mesh one Cartesian region. `sf` is the global size function.
pub fn generate(inp: &CartInput, sf: &SizeFunction) -> Result<CartMesh, String> {
    let mut stats = CartStats::default();
    let ring_cw = raw_outer_cw(inp);
    if ring_cw.len() < 3 {
        return Err("Cartesian region without a ring".into());
    }
    let (mut m, nx, ny) = oversized_grid(&ring_cw, inp.u, inp.v, inp.rotation_deg);
    stats.grid_nodes = nx * ny;
    let index = FaceIndex::new(&m, (inp.u.max(inp.v)) as f64);
    // 2. Re-place free arcs at grid crossings.
    let g = ((inp.u * inp.v) as f64).sqrt();
    let mut ns: Vec<Vec<Point>> = inp.arcs.iter().map(|a| a.nodes.clone()).collect();
    let mut region_arcs: Vec<usize> = inp.breaklines.clone();
    region_arcs.extend(inp.outer.iter().map(|h| h.0));
    region_arcs.extend(inp.islands.iter().flatten().map(|h| h.0));
    for &a in &region_arcs {
        let arc = &inp.arcs[a];
        if arc.fixed {
            continue;
        }
        let xs = crossings(&m, &arc.raw, &index);
        ns[a] = combine(&ns[a], &arc.raw, &xs, g, sf);
        stats.replaced_arcs += 1;
    }
    // Rings: raw and discretized.
    let ring_of = |hes: &[RingHe], use_nodes: bool| -> Vec<Point> {
        let mut l: Vec<Point> = Vec::new();
        for &(a, rev) in hes {
            let mut pts = if use_nodes {
                ns[a].clone()
            } else {
                inp.arcs[a].raw.clone()
            };
            if rev {
                pts.reverse();
            }
            if !l.is_empty() {
                l.pop();
            }
            l.extend(pts);
        }
        l.pop();
        l.reverse();
        l
    };
    let mut lines: Vec<(Vec<Point>, bool)> = Vec::new();
    lines.push((ring_of(&inp.outer, false), true));
    for isl in &inp.islands {
        lines.push((ring_of(isl, false), true));
    }
    lines.push((ring_of(&inp.outer, true), true));
    for isl in &inp.islands {
        lines.push((ring_of(isl, true), true));
    }
    for &a in &inp.breaklines {
        lines.push((inp.arcs[a].raw.clone(), false));
        lines.push((ns[a].clone(), false));
    }
    // 3. Ragged clip.
    clip_ragged(&mut m, &lines, &index);
    // 4. Clearance (and scale) clip on the TIN of the boundary rings.
    let use_nodes = inp.stretch != 0.0;
    let mut trings = vec![ring_of(&inp.outer, use_nodes)];
    for isl in &inp.islands {
        trings.push(ring_of(isl, use_nodes));
    }
    let tblines: Vec<Vec<Point>> = inp
        .breaklines
        .iter()
        .map(|&a| {
            if use_nodes {
                ns[a].clone()
            } else {
                inp.arcs[a].raw.clone()
            }
        })
        .collect();
    let tin = Tin::compute(&trings, &tblines)?;
    let scale = if use_nodes {
        let mx = inp.u.max(inp.v) as f64;
        Some((sf, 0.05 + (mx / ((inp.u * inp.v) as f64).sqrt() - 1.0)))
    } else {
        None
    };
    clip_clearance(&mut m, &tin, 0.2, scale)?;
    stats.grid_cells_kept = m.live_cells().count();
    let node_count = m.pts.len();
    // 5. Arc node strings and gaps.
    let perim = add_arcs(&mut m, inp, &ns, sf);
    fill_gaps(&mut m, &perim, use_nodes, &mut stats)?;
    // 6. Perimeter cleanup.
    super::cartesian_cleanup::clean_perimeter(&mut m, node_count, sf, &mut stats)?;
    super::cartesian_cleanup::clean_perimeter(&mut m, node_count, sf, &mut stats)?;
    // Output.
    let mut used = vec![usize::MAX; m.pts.len()];
    let mut pts = Vec::new();
    let mut cells = Vec::new();
    let mut grid_cells = Vec::new();
    for c in m.live_cells() {
        let ring = m.ring(c);
        grid_cells.push(ring.len() == 4 && ring.iter().all(|&n| n < node_count));
        let mut r = Vec::with_capacity(ring.len());
        for n in ring {
            if used[n] == usize::MAX {
                used[n] = pts.len();
                pts.push(m.pts[n]);
            }
            r.push(used[n]);
        }
        cells.push(r);
    }
    // Final arc node chains (arc direction), first walk of each arc.
    let mut arc_chains: Vec<Option<Vec<Point>>> = vec![None; inp.arcs.len()];
    for (cid, c) in m.constraints.iter().enumerate() {
        if arc_chains[c.arc].is_some() {
            continue;
        }
        let mut chain = vec![m.pts[c.start]];
        let (mut u, mut prev) = (c.start, usize::MAX);
        for _ in 0..m.fnodes.len() {
            let Some(&f) = m.node_edges[u]
                .iter()
                .find(|&&f| f != prev && m.fcons[f] == cid as isize)
            else {
                break;
            };
            let [a, b] = m.fnodes[f];
            u = if a == u { b } else { a };
            prev = f;
            chain.push(m.pts[u]);
        }
        if c.reversed {
            chain.reverse();
        }
        arc_chains[c.arc] = Some(chain);
    }
    Ok(CartMesh {
        pts,
        cells,
        grid_cells,
        node_strings: ns,
        arc_chains,
        stats,
    })
}

#[cfg(test)]
mod face_index_tests {
    use super::*;

    /// The hash-map buckets (used when the dense array would be too large)
    /// answer every query exactly as the dense buckets do.
    #[test]
    fn sparse_face_index_matches_dense() {
        // A long strip rotated 37 degrees, clockwise ring.
        let ring: Vec<Point> = vec![
            [0.0, 0.0],
            [-300.0, 400.0],
            [1300.0, 1600.0],
            [1600.0, 1200.0],
        ];
        let (m, _, _) = oversized_grid(&ring, 25.0, 15.0, 37.0);
        let cell = 25.0;
        let dense = FaceIndex::new(&m, cell);
        let sparse = FaceIndex::with_budget(&m, cell, 0);
        assert!(dense.sparse.is_none() && sparse.sparse.is_some());
        let mut s = 0x2545_F491_4F6C_DD1Du64;
        let mut r = || {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            (s >> 11) as f64 / (1u64 << 53) as f64
        };
        for _ in 0..500 {
            let a = [-500.0 + 2500.0 * r(), -300.0 + 2300.0 * r()];
            let b = [a[0] + 300.0 * (r() - 0.5), a[1] + 300.0 * (r() - 0.5)];
            assert_eq!(dense.near_segment(a, b), sparse.near_segment(a, b));
        }
    }
}
