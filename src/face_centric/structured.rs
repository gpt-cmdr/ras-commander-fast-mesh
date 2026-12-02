//! Structured region interiors: Cartesian grid blocks and quadrilateral
//! (channel) regions by transfinite interpolation.

use super::FcError;
use super::predicates::{
    RingIndex, SegRelation, orient, point_segment_distance, seg_relation, winding_inside,
};
use crate::geom::Point;
use std::collections::{BTreeSet, HashMap};

/// A structured block in local indexes: points, CCW quads, and all quad edges.
#[derive(Debug, Clone, Default)]
pub struct Block {
    pub points: Vec<Point>,
    pub quads: Vec<[usize; 4]>,
    pub edges: Vec<[usize; 2]>,
}

fn quad_edges(quads: &[[usize; 4]]) -> Vec<[usize; 2]> {
    let mut set = BTreeSet::new();
    for q in quads {
        for k in 0..4 {
            let (a, b) = (q[k], q[(k + 1) % 4]);
            set.insert(if a < b { [a, b] } else { [b, a] });
        }
    }
    set.into_iter().collect()
}

/// Uniform bucket grid over segments.
struct SegGrid {
    cell: f64,
    buckets: HashMap<(i64, i64), Vec<usize>>,
    segs: Vec<(Point, Point)>,
}

impl SegGrid {
    fn new(segs: &[(Point, Point)], cell: f64) -> Result<Self, FcError> {
        let mut buckets: HashMap<(i64, i64), Vec<usize>> = HashMap::new();
        for (i, &(a, b)) in segs.iter().enumerate() {
            let (i0, j0) = key(cell, [a[0].min(b[0]), a[1].min(b[1])]);
            let (i1, j1) = key(cell, [a[0].max(b[0]), a[1].max(b[1])]);
            if (i1 - i0 + 1).saturating_mul(j1 - j0 + 1) > 1_000_000 {
                return Err(FcError::Budget {
                    what: "segment buckets",
                    limit: 1_000_000,
                });
            }
            for x in i0..=i1 {
                for y in j0..=j1 {
                    buckets.entry((x, y)).or_default().push(i);
                }
            }
        }
        Ok(Self {
            cell,
            buckets,
            segs: segs.to_vec(),
        })
    }

    /// Segments whose buckets overlap the box [lo, hi], sorted and unique.
    fn query(&self, lo: Point, hi: Point) -> Vec<usize> {
        let (i0, j0) = key(self.cell, lo);
        let (i1, j1) = key(self.cell, hi);
        let mut out = Vec::new();
        for x in i0..=i1 {
            for y in j0..=j1 {
                if let Some(v) = self.buckets.get(&(x, y)) {
                    out.extend_from_slice(v);
                }
            }
        }
        out.sort_unstable();
        out.dedup();
        out
    }
}

fn key(cell: f64, p: Point) -> (i64, i64) {
    ((p[0] / cell).floor() as i64, (p[1] / cell).floor() as i64)
}

#[derive(Debug, Clone)]
pub struct CartesianParams {
    pub dx: f64,
    pub dy: f64,
    pub rotation_deg: f64,
    pub origin: Point,
    /// Minimum gap to the region boundary as a fraction of min(dx, dy).
    pub buffer: f64,
}

/// Default grid origin of a Cartesian region (observed RAS2025 0.1.0.5048
/// rule, exact on the four Cartesian references): in the rotated frame the
/// grid covers the bounding box of the region with `ceil(extent / d)` cells
/// per direction, centered on the bounding box.
pub fn cartesian_origin(outer: &[Point], dx: f64, dy: f64, rotation_deg: f64) -> Point {
    let (s, c) = rotation_deg.to_radians().sin_cos();
    let (mut umin, mut umax, mut vmin, mut vmax) = (f64::MAX, f64::MIN, f64::MAX, f64::MIN);
    for q in outer {
        let (u, v) = (q[0] * c + q[1] * s, -q[0] * s + q[1] * c);
        umin = umin.min(u);
        umax = umax.max(u);
        vmin = vmin.min(v);
        vmax = vmax.max(v);
    }
    if outer.is_empty() || !(dx > 0.0 && dy > 0.0) {
        return outer.first().copied().unwrap_or([0.0, 0.0]);
    }
    let start = |lo: f64, hi: f64, d: f64| {
        let n = ((hi - lo) / d).ceil().max(1.0);
        0.5 * (lo + hi) - 0.5 * n * d
    };
    let (u0, v0) = (start(umin, umax, dx), start(vmin, vmax, dy));
    [u0 * c - v0 * s, u0 * s + v0 * c]
}

/// Cartesian block: the rotated/stretched grid clipped to the region. Grid
/// vertices must lie inside the region at least `buffer * min(dx, dy)` from its
/// discretized boundary; a grid square is kept when its four corners are kept
/// and no boundary segment touches it. The gap between the block and the
/// region boundary is left for the triangulated transition band.
pub fn cartesian_block(
    outer: &[Point],
    holes: &[Vec<Point>],
    boundary: &[(Point, Point)],
    p: &CartesianParams,
    limit: usize,
) -> Result<Block, FcError> {
    let (s, c) = p.rotation_deg.to_radians().sin_cos();
    let ex = [c, s];
    let ey = [-s, c];
    let to_local = |q: Point| {
        let (x, y) = (q[0] - p.origin[0], q[1] - p.origin[1]);
        [x * ex[0] + y * ex[1], x * ey[0] + y * ey[1]]
    };
    let (mut umin, mut umax, mut vmin, mut vmax) = (f64::MAX, f64::MIN, f64::MAX, f64::MIN);
    for &q in outer {
        let l = to_local(q);
        umin = umin.min(l[0]);
        umax = umax.max(l[0]);
        vmin = vmin.min(l[1]);
        vmax = vmax.max(l[1]);
    }
    let (i0, i1) = ((umin / p.dx).floor(), (umax / p.dx).ceil());
    let (j0, j1) = ((vmin / p.dy).floor(), (vmax / p.dy).ceil());
    let n_nodes = (i1 - i0 + 1.0) * (j1 - j0 + 1.0);
    if !(n_nodes.is_finite() && n_nodes <= limit as f64) {
        return Err(FcError::Budget {
            what: "cartesian grid nodes",
            limit,
        });
    }
    let (i0, i1, j0, j1) = (i0 as i64, i1 as i64, j0 as i64, j1 as i64);
    let ni = (i1 - i0 + 1) as usize;
    let nj = (j1 - j0 + 1) as usize;
    let at = |i: usize, j: usize| {
        let (u, v) = ((i0 + i as i64) as f64 * p.dx, (j0 + j as i64) as f64 * p.dy);
        [
            p.origin[0] + u * ex[0] + v * ey[0],
            p.origin[1] + u * ex[1] + v * ey[1],
        ]
    };
    let gap = p.buffer * p.dx.min(p.dy);
    let grid = SegGrid::new(boundary, p.dx.max(p.dy))?;
    let mut keep = vec![false; ni * nj];
    for j in 0..nj {
        for i in 0..ni {
            let q = at(i, j);
            let inside = winding_inside(q, outer) == Some(true)
                && holes.iter().all(|h| winding_inside(q, h) == Some(false));
            if !inside {
                continue;
            }
            let near = grid
                .query([q[0] - gap, q[1] - gap], [q[0] + gap, q[1] + gap])
                .into_iter()
                .any(|si| {
                    let (a, b) = grid.segs[si];
                    point_segment_distance(q, a, b) < gap
                });
            keep[j * ni + i] = !near;
        }
    }
    let mut index: HashMap<usize, usize> = HashMap::new();
    let mut block = Block::default();
    for j in 0..nj.saturating_sub(1) {
        for i in 0..ni.saturating_sub(1) {
            let ids = [
                j * ni + i,
                j * ni + i + 1,
                (j + 1) * ni + i + 1,
                (j + 1) * ni + i,
            ];
            if !ids.iter().all(|&k| keep[k]) {
                continue;
            }
            let corners = [at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1)];
            if square_touches_boundary(&corners, &grid) {
                continue;
            }
            let mut q = [0usize; 4];
            for (slot, &k) in q.iter_mut().zip(&ids) {
                let next = block.points.len();
                *slot = *index.entry(k).or_insert(next);
                if *slot == next {
                    block.points.push(at(k % ni, k / ni));
                }
            }
            block.quads.push(q);
        }
    }
    block.edges = quad_edges(&block.quads);
    Ok(block)
}

fn square_touches_boundary(corners: &[Point; 4], grid: &SegGrid) -> bool {
    let lo = [
        corners.iter().map(|c| c[0]).fold(f64::MAX, f64::min),
        corners.iter().map(|c| c[1]).fold(f64::MAX, f64::min),
    ];
    let hi = [
        corners.iter().map(|c| c[0]).fold(f64::MIN, f64::max),
        corners.iter().map(|c| c[1]).fold(f64::MIN, f64::max),
    ];
    grid.query(lo, hi).into_iter().any(|si| {
        let (a, b) = grid.segs[si];
        (0..4)
            .any(|k| seg_relation(corners[k], corners[(k + 1) % 4], a, b) != SegRelation::Disjoint)
            || winding_inside(a, corners) != Some(false)
    })
}

/// Lattice spacing, anchor point, edge direction and minimum gap to the
/// region boundary.
#[derive(Debug, Clone, Copy)]
pub struct LatticeParams {
    pub h: f64,
    pub anchor: Point,
    /// Unit vector of one lattice edge direction.
    pub dir: Point,
    pub gap: f64,
}

/// Seed points of a triangular region: an equilateral lattice with spacing
/// `h` and one edge direction along `dir` (rows of points `h` apart along
/// `dir`, rows `h * sqrt(3) / 2` apart, odd rows shifted by `h / 2`),
/// anchored at `anchor`. A lattice point is kept when it lies inside the
/// region (outside its holes), at least `gap` from every boundary segment,
/// and `keep(point)` holds (the caller's size-function test). RAS2025 paves
/// uniform-size zones of triangular regions as such a lattice grown from one
/// arc (observed on build 0.1.0.5048; the choice of that arc is inferred).
pub fn lattice_points(
    outer: &[Point],
    holes: &[Vec<Point>],
    boundary: &[(Point, Point)],
    lp: &LatticeParams,
    keep: impl Fn(Point) -> bool,
    limit: usize,
) -> Result<Vec<Point>, FcError> {
    let (h, anchor, gap) = (lp.h, lp.anchor, lp.gap);
    let norm = lp.dir[0].hypot(lp.dir[1]);
    let e1 = if norm > 0.0 && norm.is_finite() {
        [lp.dir[0] / norm, lp.dir[1] / norm]
    } else {
        [0.0, 1.0]
    };
    // Rows are perpendicular to e1; e2 is the row-to-row direction.
    let e2 = [e1[1], -e1[0]];
    let dx = h * 3f64.sqrt() / 2.0;
    let (mut amin, mut amax, mut bmin, mut bmax) = (f64::MAX, f64::MIN, f64::MAX, f64::MIN);
    for q in outer {
        let (u, v) = (q[0] - anchor[0], q[1] - anchor[1]);
        let a = u * e2[0] + v * e2[1];
        let b = u * e1[0] + v * e1[1];
        amin = amin.min(a);
        amax = amax.max(a);
        bmin = bmin.min(b);
        bmax = bmax.max(b);
    }
    let (i0, i1) = ((amin / dx).floor(), (amax / dx).ceil());
    let (j0, j1) = ((bmin / h).floor() - 1.0, (bmax / h).ceil());
    let n_nodes = (i1 - i0 + 1.0) * (j1 - j0 + 1.0);
    if !(n_nodes.is_finite() && n_nodes <= limit as f64) {
        return Err(FcError::Budget {
            what: "lattice nodes",
            limit,
        });
    }
    let grid = SegGrid::new(boundary, h)?;
    let outer_ix = RingIndex::new(outer);
    let hole_ix: Vec<RingIndex> = holes.iter().map(|r| RingIndex::new(r)).collect();
    let mut out = Vec::new();
    for i in i0 as i64..=i1 as i64 {
        let shift = if i.rem_euclid(2) == 1 { 0.5 * h } else { 0.0 };
        for j in j0 as i64..=j1 as i64 {
            let (a, b) = (i as f64 * dx, j as f64 * h + shift);
            let q = [
                anchor[0] + a * e2[0] + b * e1[0],
                anchor[1] + a * e2[1] + b * e1[1],
            ];
            let inside = outer_ix.inside(q) == Some(true)
                && hole_ix.iter().all(|r| r.inside(q) == Some(false));
            if !inside || !keep(q) {
                continue;
            }
            if !near_boundary(&grid, q, gap) {
                out.push(q);
            }
        }
    }
    Ok(out)
}

fn near_boundary(grid: &SegGrid, q: Point, gap: f64) -> bool {
    grid.query([q[0] - gap, q[1] - gap], [q[0] + gap, q[1] + gap])
        .into_iter()
        .any(|si| {
            let (a, b) = grid.segs[si];
            point_segment_distance(q, a, b) < gap
        })
}

/// Front seeds of a triangular region: the apex of the equilateral triangle
/// standing on each boundary face, on the region side (RAS2025 paves one such
/// row along the arcs that do not carry the lattice; observed on build
/// 0.1.0.5048). `faces` are `(a, b)` with the region on the left of `a -> b`.
/// An apex is kept when it lies inside the region, at least `gap_rel` times
/// its face length from every boundary segment, and at least `sep_rel` times
/// its face length from apexes kept before it.
pub fn front_apexes(
    outer: &[Point],
    holes: &[Vec<Point>],
    boundary: &[(Point, Point)],
    faces: &[(Point, Point)],
    gap_rel: f64,
    sep_rel: f64,
) -> Result<Vec<Point>, FcError> {
    let hmax = faces
        .iter()
        .map(|&(a, b)| crate::geom::distance(a, b))
        .fold(0.0, f64::max);
    if faces.is_empty() || !(hmax > 0.0 && hmax.is_finite()) {
        return Ok(Vec::new());
    }
    let grid = SegGrid::new(boundary, hmax)?;
    let outer_ix = RingIndex::new(outer);
    let hole_ix: Vec<RingIndex> = holes.iter().map(|r| RingIndex::new(r)).collect();
    let mut kept: Vec<(Point, f64)> = Vec::new();
    let mut buckets: HashMap<(i64, i64), Vec<usize>> = HashMap::new();
    let key = |q: Point| ((q[0] / hmax).floor() as i64, (q[1] / hmax).floor() as i64);
    for &(a, b) in faces {
        let l = crate::geom::distance(a, b);
        if l.is_nan() || l <= 0.0 {
            continue;
        }
        let (tx, ty) = ((b[0] - a[0]) / l, (b[1] - a[1]) / l);
        let k = 3f64.sqrt() / 2.0 * l;
        let q = [0.5 * (a[0] + b[0]) - ty * k, 0.5 * (a[1] + b[1]) + tx * k];
        let inside =
            outer_ix.inside(q) == Some(true) && hole_ix.iter().all(|r| r.inside(q) == Some(false));
        if !inside || near_boundary(&grid, q, gap_rel * l) {
            continue;
        }
        let (ci, cj) = key(q);
        let close = (ci - 1..=ci + 1).any(|x| {
            (cj - 1..=cj + 1).any(|y| {
                buckets.get(&(x, y)).is_some_and(|v| {
                    v.iter()
                        .any(|&i| crate::geom::distance(kept[i].0, q) < sep_rel * l.max(kept[i].1))
                })
            })
        });
        if !close {
            buckets.entry((ci, cj)).or_default().push(kept.len());
            kept.push((q, l));
        }
    }
    Ok(kept.into_iter().map(|(q, _)| q).collect())
}

/// A node of an elliptic quad patch: a facepoint of one of the four sides
/// (index along that side as given) or a new interior point.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum QuadNode {
    Bottom(usize),
    Right(usize),
    Top(usize),
    Left(usize),
    New(usize),
}

/// Elliptic (Laplace/Winslow) quad patch with curvilinear faces.
#[derive(Debug, Clone, Default)]
pub struct QuadPatch {
    pub points: Vec<Point>,
    /// Counter-clockwise cells (quads and transition/split triangles).
    pub cells: Vec<Vec<QuadNode>>,
    /// Intermediate points of interior faces, in `a -> b` polyline order.
    pub face_points: Vec<((QuadNode, QuadNode), Vec<Point>)>,
    pub transition_triangles: usize,
    pub split_quads: usize,
    pub iterations: usize,
}

/// Parameters of [`elliptic_quad`].
#[derive(Debug, Clone, Copy)]
pub struct EllipticParams {
    /// Fine-grid subdivisions per cell (face intermediate points = refine - 1).
    pub refine: usize,
    /// 0 = straight interior faces, 1 = faces follow the elliptic solution.
    pub multipoint: f64,
    pub max_iterations: usize,
    /// Budget on fine-grid nodes.
    pub max_fine_nodes: usize,
}

/// Point at arc-length fraction `q / r` of a polyline.
fn sample_polyline(poly: &[Point], q: usize, r: usize) -> Point {
    if q == 0 {
        return poly[0];
    }
    if q >= r {
        return poly[poly.len() - 1];
    }
    let total: f64 = poly
        .windows(2)
        .map(|w| crate::geom::distance(w[0], w[1]))
        .sum();
    let target = total * q as f64 / r as f64;
    let mut walked = 0.0;
    for w in poly.windows(2) {
        let l = crate::geom::distance(w[0], w[1]);
        if l > 0.0 && walked + l >= target {
            let t = (target - walked) / l;
            return [
                w[0][0] + t * (w[1][0] - w[0][0]),
                w[0][1] + t * (w[1][1] - w[0][1]),
            ];
        }
        walked += l;
    }
    poly[poly.len() - 1]
}

/// Fine boundary samples: `r` subdivisions of every face polyline.
fn fine_aligned(faces: &[Vec<Point>], r: usize) -> Vec<Point> {
    let mut out = Vec::with_capacity(faces.len() * r + 1);
    for f in faces {
        for q in 0..r {
            out.push(sample_polyline(f, q, r));
        }
    }
    out.push(side_point(faces, faces.len()));
    out
}

/// Fine boundary samples uniform in arc length over the whole side.
fn fine_uniform(faces: &[Vec<Point>], segments: usize) -> Vec<Point> {
    let mut poly: Vec<Point> = Vec::new();
    for f in faces {
        let skip = usize::from(!poly.is_empty());
        poly.extend_from_slice(&f[skip..]);
    }
    (0..=segments)
        .map(|q| sample_polyline(&poly, q, segments))
        .collect()
}

/// Arc-length fractions of the facepoints of a side.
fn facepoint_params(faces: &[Vec<Point>]) -> Vec<f64> {
    let lens: Vec<f64> = faces
        .iter()
        .map(|f| {
            f.windows(2)
                .map(|w| crate::geom::distance(w[0], w[1]))
                .sum()
        })
        .collect();
    let total: f64 = lens.iter().sum();
    let mut out = vec![0.0];
    let mut acc = 0.0;
    for l in &lens {
        acc += l;
        out.push(acc / total);
    }
    out
}

/// Facepoint `k` of a side given as face polylines.
fn side_point(faces: &[Vec<Point>], k: usize) -> Point {
    if k < faces.len() {
        faces[k][0]
    } else {
        let f = &faces[faces.len() - 1];
        f[f.len() - 1]
    }
}

type ParamNode = (QuadNode, f64, f64);

/// Fine elliptic grid over a quad patch (row-major, `w = nf + 1` columns).
struct Fine {
    x: Vec<Point>,
    nf: usize,
    mf: usize,
    w: usize,
    r: usize,
    equal: bool,
    iterations: usize,
    /// Arc-length fractions of the bottom and top fine nodes (sliding banks).
    bottom_params: Vec<f64>,
    top_params: Vec<f64>,
}

/// Polyline with cumulative arc length.
struct Track {
    pts: Vec<Point>,
    cum: Vec<f64>,
}

impl Track {
    fn new(faces: &[Vec<Point>]) -> Self {
        let mut pts: Vec<Point> = Vec::new();
        for f in faces {
            let skip = usize::from(!pts.is_empty());
            pts.extend_from_slice(&f[skip..]);
        }
        let mut cum = vec![0.0];
        for wd in pts.windows(2) {
            let l = cum[cum.len() - 1] + crate::geom::distance(wd[0], wd[1]);
            cum.push(l);
        }
        Self { pts, cum }
    }

    fn total(&self) -> f64 {
        self.cum[self.cum.len() - 1]
    }

    fn at(&self, s: f64) -> Point {
        let k = self
            .cum
            .partition_point(|&c| c <= s)
            .clamp(1, self.pts.len() - 1);
        let (a, b) = (self.pts[k - 1], self.pts[k]);
        let l = self.cum[k] - self.cum[k - 1];
        let t = if l > 0.0 {
            ((s - self.cum[k - 1]) / l).clamp(0.0, 1.0)
        } else {
            0.0
        };
        [a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])]
    }

    /// Arc length of the point of the track nearest `p` within [lo, hi].
    fn project(&self, p: Point, lo: f64, hi: f64) -> f64 {
        let k0 = self
            .cum
            .partition_point(|&c| c <= lo)
            .clamp(1, self.pts.len() - 1);
        let mut best = (f64::INFINITY, lo);
        for k in k0..self.pts.len() {
            if self.cum[k - 1] > hi {
                break;
            }
            let (a, b) = (self.pts[k - 1], self.pts[k]);
            let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
            let l2 = dx * dx + dy * dy;
            let t = if l2 > 0.0 {
                (((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / l2).clamp(0.0, 1.0)
            } else {
                0.0
            };
            let s = (self.cum[k - 1] + t * (self.cum[k] - self.cum[k - 1])).clamp(lo, hi);
            let q = self.at(s);
            let d = (q[0] - p[0]).hypot(q[1] - p[1]);
            if d < best.0 {
                best = (d, s);
            }
        }
        best.1
    }
}

/// Fine grid with Winslow smoothing. With `slide`, bottom and top fine nodes
/// slide along their sides so that grid lines meet them orthogonally (the
/// zero-flux bank condition of the Laplace formulation); corners stay fixed.
fn fine_solve(
    bottom: &[Vec<Point>],
    right: &[Vec<Point>],
    top: &[Vec<Point>],
    left: &[Vec<Point>],
    ep: &EllipticParams,
    slide: bool,
) -> Result<Fine, String> {
    let n = bottom.len();
    let (ml, mr) = (left.len(), right.len());
    let r = ep.refine.max(1);
    let equal = ml == mr;
    let mf = ml.max(mr) * r;
    let nf = n * r;
    let n_nodes = (nf + 1).saturating_mul(mf + 1);
    if n_nodes > ep.max_fine_nodes {
        return Err(format!("fine grid of {n_nodes} nodes exceeds the budget"));
    }
    let fb = fine_aligned(bottom, r);
    let ft = fine_aligned(top, r);
    let (fl, fr) = if equal {
        (fine_aligned(left, r), fine_aligned(right, r))
    } else {
        (fine_uniform(left, mf), fine_uniform(right, mf))
    };
    if fb[0] != fl[0] || fb[nf] != fr[0] || ft[nf] != fr[mf] || ft[0] != fl[mf] {
        return Err("side endpoints do not meet at the corners".into());
    }
    let (sb, st) = (params(&fb), params(&ft));
    let (sl, sr) = (params(&fl), params(&fr));
    let w = nf + 1;
    let mut x = vec![[0.0; 2]; n_nodes];
    let (p00, p10, p11, p01) = (fb[0], fb[nf], ft[nf], ft[0]);
    for j in 0..=mf {
        for i in 0..=nf {
            x[j * w + i] = if j == 0 {
                fb[i]
            } else if j == mf {
                ft[i]
            } else if i == 0 {
                fl[j]
            } else if i == nf {
                fr[j]
            } else {
                let (du, dv) = (st[i] - sb[i], sr[j] - sl[j]);
                let den = 1.0 - du * dv;
                let xi = (sb[i] + sl[j] * du) / den;
                let eta = sl[j] + xi * dv;
                let mut q = [0.0; 2];
                for d in 0..2 {
                    q[d] = (1.0 - eta) * fb[i][d]
                        + eta * ft[i][d]
                        + (1.0 - xi) * fl[j][d]
                        + xi * fr[j][d]
                        - ((1.0 - xi) * (1.0 - eta) * p00[d]
                            + xi * (1.0 - eta) * p10[d]
                            + xi * eta * p11[d]
                            + (1.0 - xi) * eta * p01[d]);
                }
                q
            };
        }
    }
    let (tb, tt) = (Track::new(bottom), Track::new(top));
    let mut pb: Vec<f64> = sb.iter().map(|f| f * tb.total()).collect();
    let mut pt: Vec<f64> = st.iter().map(|f| f * tt.total()).collect();
    let scale = fb
        .iter()
        .chain(&ft)
        .map(|p| (p[0] - p00[0]).abs().max((p[1] - p00[1]).abs()))
        .fold(1e-300, f64::max);
    let mut iterations = 0;
    if nf >= 2 && mf >= 2 {
        let budget = ((5.0e7 / n_nodes as f64) as usize).max(1);
        for it in 0..ep.max_iterations.min(budget) {
            let mut moved: f64 = 0.0;
            for j in 1..mf {
                for i in 1..nf {
                    let k = j * w + i;
                    let (e, wv, nn, sv) = (x[k + 1], x[k - 1], x[k + w], x[k - w]);
                    let xxi = [(e[0] - wv[0]) * 0.5, (e[1] - wv[1]) * 0.5];
                    let xeta = [(nn[0] - sv[0]) * 0.5, (nn[1] - sv[1]) * 0.5];
                    let a = xeta[0] * xeta[0] + xeta[1] * xeta[1];
                    let b = xxi[0] * xeta[0] + xxi[1] * xeta[1];
                    let g = xxi[0] * xxi[0] + xxi[1] * xxi[1];
                    let den = 2.0 * (a + g);
                    if den <= 0.0 {
                        continue;
                    }
                    let (ne, nw) = (x[k + w + 1], x[k + w - 1]);
                    let (se, sw) = (x[k - w + 1], x[k - w - 1]);
                    let mut q = [0.0; 2];
                    for d in 0..2 {
                        let cross = ne[d] - se[d] - nw[d] + sw[d];
                        q[d] = (a * (e[d] + wv[d]) + g * (nn[d] + sv[d]) - 0.5 * b * cross) / den;
                    }
                    if !(q[0].is_finite() && q[1].is_finite()) {
                        return Err("non-finite elliptic grid point".into());
                    }
                    moved = moved.max((q[0] - x[k][0]).abs().max((q[1] - x[k][1]).abs()));
                    x[k] = q;
                }
            }
            if slide {
                for (row, inner, track, par) in
                    [(0usize, 1usize, &tb, &mut pb), (mf, mf - 1, &tt, &mut pt)]
                {
                    for i in 1..nf {
                        let (lo, hi) = (par[i - 1], par[i + 1]);
                        let gap = 1e-6 * (hi - lo);
                        let s_new = track.project(x[inner * w + i], lo + gap, hi - gap);
                        let s = par[i] + 0.5 * (s_new - par[i]);
                        let q = track.at(s);
                        let k = row * w + i;
                        moved = moved.max((q[0] - x[k][0]).abs().max((q[1] - x[k][1]).abs()));
                        par[i] = s;
                        x[k] = q;
                    }
                }
            }
            iterations = it + 1;
            if moved < 1e-9 * scale {
                break;
            }
        }
    }
    let (lb, lt) = (tb.total(), tt.total());
    Ok(Fine {
        x,
        nf,
        mf,
        w,
        r,
        equal,
        iterations,
        bottom_params: pb.iter().map(|s| s / lb).collect(),
        top_params: pt.iter().map(|s| s / lt).collect(),
    })
}

/// Bank facepoint positions of a quad patch whose bottom and top slide
/// (orthogonal grid lines at the banks): arc-length fractions of the cell
/// nodes along `bottom` (c0->c1) and `top` (c3->c2). Face counts are kept.
pub fn sliding_bank_fractions(
    bottom: &[Vec<Point>],
    right: &[Vec<Point>],
    top: &[Vec<Point>],
    left: &[Vec<Point>],
    ep: &EllipticParams,
) -> Result<(Vec<f64>, Vec<f64>), String> {
    let n = bottom.len();
    if n == 0 || left.is_empty() || right.is_empty() || top.len() != n {
        return Err("sliding banks need equal bottom/top counts".into());
    }
    let f = fine_solve(bottom, right, top, left, ep, true)?;
    let pick = |p: &[f64]| (0..=n).map(|k| p[k * f.r]).collect::<Vec<f64>>();
    Ok((pick(&f.bottom_params), pick(&f.top_params)))
}

/// Node budget of the harmonic (Laplace) solve of one quad region.
const LAPLACE_MAX_NODES: usize = 60_000;

/// Bank facepoint fractions of a quad region by RAS2025's bank march (v4,
/// build 0.1.0.5048): both banks advance together, one facepoint each per
/// step. At each step the remaining bank lengths `D_b`, `D_t` give
/// remaining face counts `r = D / spacing`, the step count is their harmonic
/// mean `N = round_half_even(2 / (1 / r_b + 1 / r_t))`, and each bank moves
/// by `D / N`; both new points are then moved to the mean of their harmonic
/// along-coordinates (the contour through both), unless that leaves less than
/// half a step to the end. The march ends when `N <= 1`. The harmonic
/// along-coordinate is a P1 finite-element Laplace solution
/// ([`super::laplace`]: 0 and 1 on the end sides, zero flux on the banks)
/// on elements a third of the smallest mean side face. Returns the fractions
/// of the bottom (c0 -> c1) and top (c3 -> c2) banks; both have the same
/// count.
#[allow(clippy::too_many_arguments)]
pub fn bank_march_fractions(
    bottom: &[Vec<Point>],
    right: &[Vec<Point>],
    top: &[Vec<Point>],
    left: &[Vec<Point>],
    ep: &EllipticParams,
    spacing_bottom: f64,
    spacing_top: f64,
    max_faces: usize,
) -> Result<(Vec<f64>, Vec<f64>), String> {
    if bottom.is_empty() || top.len() != bottom.len() {
        return Err("sliding banks need equal bottom/top counts".into());
    }
    if !(spacing_bottom > 0.0 && spacing_top > 0.0) {
        return Err("bank spacing must be positive".into());
    }
    let _ = ep;
    let tracks = [bottom, right, top, left].map(Track::new);
    let (lb, lt) = (tracks[0].total(), tracks[2].total());
    // RAS2025 solves on elements a third of the smallest mean side face.
    let h = [bottom, right, top, left]
        .iter()
        .zip(&tracks)
        .map(|(f, t)| t.total() / f.len() as f64)
        .fold(f64::INFINITY, f64::min)
        / 3.0;
    let (kb, kt) = super::laplace::harmonic_bank_coordinates(
        &tracks[0].pts,
        &tracks[1].pts,
        &tracks[2].pts,
        &tracks[3].pts,
        h,
        LAPLACE_MAX_NODES,
    )?;
    // X(s) of each bank is piecewise linear through the knots; make it
    // monotone so it can be inverted.
    let monotone = |mut v: Vec<(f64, f64)>| {
        for k in 1..v.len() {
            if v[k].1 < v[k - 1].1 {
                v[k].1 = v[k - 1].1;
            }
        }
        v
    };
    let (kb, kt) = (monotone(kb), monotone(kt));
    let x_of = |k: &[(f64, f64)], s: f64| -> f64 {
        let i = k.partition_point(|q| q.0 < s).clamp(1, k.len() - 1);
        let (a, b) = (k[i - 1], k[i]);
        if b.0 > a.0 {
            a.1 + (b.1 - a.1) * ((s - a.0) / (b.0 - a.0)).clamp(0.0, 1.0)
        } else {
            b.1
        }
    };
    let s_of = |k: &[(f64, f64)], x: f64| -> f64 {
        let i = k.partition_point(|q| q.1 < x).clamp(1, k.len() - 1);
        let (a, b) = (k[i - 1], k[i]);
        if b.1 > a.1 {
            a.0 + (b.0 - a.0) * ((x - a.1) / (b.1 - a.1)).clamp(0.0, 1.0)
        } else {
            b.0
        }
    };
    let (mut sb, mut st) = (0.0, 0.0);
    let (mut out_b, mut out_t) = (vec![0.0], vec![0.0]);
    loop {
        let (db, dt) = (lb - sb, lt - st);
        let (rb, rt) = (db / spacing_bottom, dt / spacing_top);
        let n = (2.0 / (1.0 / rb + 1.0 / rt)).round_ties_even();
        if n.is_nan() || n <= 1.0 {
            break;
        }
        let (step_b, step_t) = (db / n, dt / n);
        let (nb, nt) = (sb + step_b, st + step_t);
        let m = 0.5 * (x_of(&kb, nb).clamp(0.0, 1.0) + x_of(&kt, nt).clamp(0.0, 1.0));
        let (pb, pt) = (s_of(&kb, m), s_of(&kt, m));
        let mut next_b = nb;
        let mut next_t = nt;
        if (lb - pb) / step_b >= 0.5 {
            next_b = pb;
        }
        if (lt - pt) / step_t >= 0.5 {
            next_t = pt;
        }
        if next_b <= sb || next_t <= st || next_b >= lb || next_t >= lt {
            return Err("quad region may be too skewed for the bank march".into());
        }
        sb = next_b;
        st = next_t;
        out_b.push(sb / lb);
        out_t.push(st / lt);
        if out_b.len() > max_faces {
            return Err("bank march exceeded the face budget".into());
        }
    }
    out_b.push(1.0);
    out_t.push(1.0);
    Ok((out_b, out_t))
}

/// Along-channel face count of a quad patch whose banks slide, by RAS2025's
/// observed rule (build 0.1.0.5048, `b_*` bend references): with `phi` the
/// harmonic along-channel coordinate (0 and 1 on the end sides, zero flux on
/// the banks) and `l1`, `l2` the bank arc lengths per unit `phi`, the count is
/// `integral of 2 l1 l2 / (l1 + l2) dphi` divided by the bank spacing, the
/// local harmonic mean of the two banks' face counts. Exact on annulus sectors
/// (30 and 60 faces where the banks give 25 and 38, 50 and 75); on meanders it
/// is 0 to 1.4 faces below RAS2025 (81.2 for 82, 78.3 for 79), against 3 to 6
/// for the bank length. `spacing_bottom` and `spacing_top` normalize each
/// bank. The fine sliding grid supplies `phi` (Winslow grid lines are
/// harmonic; sliding makes them orthogonal to the banks).
pub fn harmonic_along_count(
    bottom: &[Vec<Point>],
    right: &[Vec<Point>],
    top: &[Vec<Point>],
    left: &[Vec<Point>],
    ep: &EllipticParams,
    spacing_bottom: f64,
    spacing_top: f64,
) -> Result<f64, String> {
    if bottom.is_empty() || top.len() != bottom.len() {
        return Err("sliding banks need equal bottom/top counts".into());
    }
    if !(spacing_bottom > 0.0 && spacing_top > 0.0) {
        return Err("bank spacing must be positive".into());
    }
    let f = fine_solve(bottom, right, top, left, ep, true)?;
    let (lb, lt) = (Track::new(bottom).total(), Track::new(top).total());
    let mut sum = 0.0;
    for k in 0..f.nf {
        let a = (f.bottom_params[k + 1] - f.bottom_params[k]) * lb / spacing_bottom;
        let b = (f.top_params[k + 1] - f.top_params[k]) * lt / spacing_top;
        if a > 0.0 && b > 0.0 {
            sum += 2.0 * a * b / (a + b);
        }
    }
    if sum.is_finite() && sum > 0.0 {
        Ok(sum)
    } else {
        Err("degenerate sliding grid".into())
    }
}

/// Elliptic quad patch over four sides given as face polylines. `bottom`
/// runs c0->c1, `right` c1->c2, `top` c3->c2 and `left` c0->c3. Bottom and
/// top must have the same face count `n`; left and right may differ, in which
/// case the number of cells across changes between columns and transition
/// triangles are inserted (RAS2025: "triangles will be inserted to step
/// up/down the number of quads across the channel").
///
/// Interior node positions come from a Winslow (inverse Laplace) grid
/// generated on a fine grid whose boundary samples the sides exactly, starting
/// from transfinite interpolation. Cell nodes on the sides are the given
/// facepoints. Interior faces follow the fine-grid solution as polylines.
pub fn elliptic_quad(
    bottom: &[Vec<Point>],
    right: &[Vec<Point>],
    top: &[Vec<Point>],
    left: &[Vec<Point>],
    ep: &EllipticParams,
) -> Result<QuadPatch, String> {
    let n = bottom.len();
    let (ml, mr) = (left.len(), right.len());
    if n == 0 || ml == 0 || mr == 0 || top.len() != n {
        return Err(format!(
            "elliptic patch needs equal bottom/top counts: bottom {n} top {} left {ml} right {mr}",
            top.len()
        ));
    }
    let Fine {
        x,
        nf,
        mf,
        w,
        r,
        equal,
        iterations,
        ..
    } = fine_solve(bottom, right, top, left, ep, false)?;
    // Bilinear evaluation of the map at (xi, eta) in [0, 1]^2.
    let eval = |xi: f64, eta: f64| -> Point {
        let u = xi.clamp(0.0, 1.0) * nf as f64;
        let v = eta.clamp(0.0, 1.0) * mf as f64;
        let i = (u.floor() as usize).min(nf - 1);
        let j = (v.floor() as usize).min(mf - 1);
        let (tu, tv) = (u - i as f64, v - j as f64);
        let (a, b) = (x[j * w + i], x[j * w + i + 1]);
        let (c, d) = (x[(j + 1) * w + i + 1], x[(j + 1) * w + i]);
        let wa = (1.0 - tu) * (1.0 - tv);
        let wb = tu * (1.0 - tv);
        let wc = tu * tv;
        let wd = (1.0 - tu) * tv;
        [
            wa * a[0] + wb * b[0] + wc * c[0] + wd * d[0],
            wa * a[1] + wb * b[1] + wc * c[1] + wd * d[1],
        ]
    };
    let (tl, tr) = (facepoint_params(left), facepoint_params(right));
    let count = |k: usize| -> usize {
        let v = ml as f64 + (mr as f64 - ml as f64) * k as f64 / n as f64;
        (v.round() as usize).clamp(ml.min(mr), ml.max(mr))
    };
    let mut patch = QuadPatch {
        iterations,
        ..Default::default()
    };
    // Nodes per column with their (xi, eta) parameters.
    let mut cols: Vec<Vec<ParamNode>> = Vec::with_capacity(n + 1);
    let mut lookup: HashMap<QuadNode, Point> = HashMap::new();
    for k in 0..=n {
        let mk = if k == 0 {
            ml
        } else if k == n {
            mr
        } else {
            count(k)
        };
        let xi = k as f64 / n as f64;
        let mut col = Vec::with_capacity(mk + 1);
        for j in 0..=mk {
            let eta = if equal {
                j as f64 / mk as f64
            } else if mk == ml {
                tl[j]
            } else if mk == mr {
                tr[j]
            } else {
                j as f64 / mk as f64
            };
            let (node, at) = if k == 0 {
                (QuadNode::Left(j), side_point(left, j))
            } else if k == n {
                (QuadNode::Right(j), side_point(right, j))
            } else if j == 0 {
                (QuadNode::Bottom(k), side_point(bottom, k))
            } else if j == mk {
                (QuadNode::Top(k), side_point(top, k))
            } else {
                let q = eval(xi, eta);
                patch.points.push(q);
                (QuadNode::New(patch.points.len() - 1), q)
            };
            lookup.insert(node, at);
            col.push((node, xi, eta));
        }
        cols.push(col);
    }
    let pos = |nd: QuadNode| lookup[&nd];
    // Cells column strip by column strip; a zipper inserts transition triangles.
    let mut cells: Vec<Vec<ParamNode>> = Vec::new();
    for k in 0..n {
        let (ca, cb) = (&cols[k], &cols[k + 1]);
        let (ma, mb) = (ca.len() - 1, cb.len() - 1);
        let (mut a, mut b) = (0usize, 0usize);
        while a < ma || b < mb {
            let (ra, rb) = (ma - a, mb - b);
            let quad = ra == rb
                || (ra > rb && rb > 0 && ca[a + 1].2 >= cb[b + 1].2)
                || (rb > ra && ra > 0 && cb[b + 1].2 >= ca[a + 1].2);
            if quad {
                cells.push(vec![ca[a], cb[b], cb[b + 1], ca[a + 1]]);
                a += 1;
                b += 1;
            } else if ra > rb {
                cells.push(vec![ca[a], cb[b], ca[a + 1]]);
                patch.transition_triangles += 1;
                a += 1;
            } else {
                cells.push(vec![ca[a], cb[b], cb[b + 1]]);
                patch.transition_triangles += 1;
                b += 1;
            }
        }
    }
    let mut out_cells: Vec<Vec<ParamNode>> = Vec::with_capacity(cells.len());
    for c in cells {
        let pts: Vec<Point> = c.iter().map(|v| pos(v.0)).collect();
        let m = c.len();
        let convex = (0..m).all(|t| orient(pts[t], pts[(t + 1) % m], pts[(t + 2) % m]) > 0.0);
        if convex {
            out_cells.push(c);
            continue;
        }
        if m == 3 {
            return Err("inverted transition triangle".into());
        }
        // Split a non-convex quad along the diagonal that gives two CCW triangles.
        let ok = |t: [usize; 3]| orient(pts[t[0]], pts[t[1]], pts[t[2]]) > 0.0;
        let split = if ok([0, 1, 2]) && ok([0, 2, 3]) {
            [[0, 1, 2], [0, 2, 3]]
        } else if ok([1, 2, 3]) && ok([1, 3, 0]) {
            [[1, 2, 3], [1, 3, 0]]
        } else {
            return Err("elliptic cell is folded".into());
        };
        for t in split {
            out_cells.push(t.iter().map(|&q| c[q]).collect());
        }
        patch.split_quads += 1;
    }
    // Interior face polylines; faces on the sides follow their arcs instead.
    let side_of = |u: QuadNode| -> [bool; 4] {
        // bottom, right, top, left membership (corners belong to two sides).
        match u {
            QuadNode::Bottom(_) => [true, false, false, false],
            QuadNode::Top(_) => [false, false, true, false],
            QuadNode::Left(j) => [j == 0, false, j == ml, true],
            QuadNode::Right(j) => [j == 0, true, j == mr, false],
            QuadNode::New(_) => [false; 4],
        }
    };
    let on_side = |u: QuadNode, v: QuadNode| {
        let (a, b) = (side_of(u), side_of(v));
        (0..4).any(|s| a[s] && b[s])
    };
    let mut seen: BTreeSet<(QuadNode, QuadNode)> = BTreeSet::new();
    let mp = ep.multipoint.clamp(0.0, 1.0);
    for c in &out_cells {
        for t in 0..c.len() {
            let (u, v) = (c[t], c[(t + 1) % c.len()]);
            let key = if u.0 < v.0 { (u.0, v.0) } else { (v.0, u.0) };
            if on_side(u.0, v.0) || !seen.insert(key) || mp == 0.0 || r < 2 {
                continue;
            }
            let (pu, pv) = (pos(u.0), pos(v.0));
            let pts: Vec<Point> = (1..r)
                .map(|q| {
                    let t = q as f64 / r as f64;
                    let f = eval(u.1 + t * (v.1 - u.1), u.2 + t * (v.2 - u.2));
                    let ch = [pu[0] + t * (pv[0] - pu[0]), pu[1] + t * (pv[1] - pu[1])];
                    [ch[0] + mp * (f[0] - ch[0]), ch[1] + mp * (f[1] - ch[1])]
                })
                .collect();
            patch.face_points.push(((u.0, v.0), pts));
        }
    }
    patch.cells = out_cells
        .into_iter()
        .map(|c| c.into_iter().map(|v| v.0).collect())
        .collect();
    Ok(patch)
}

/// Normalized cumulative arc length of a polyline (0..=1).
fn params(side: &[Point]) -> Vec<f64> {
    let mut s = vec![0.0];
    for w in side.windows(2) {
        let last = s[s.len() - 1];
        s.push(last + crate::geom::distance(w[0], w[1]));
    }
    let total = s[s.len() - 1];
    s.iter().map(|x| x / total).collect()
}

/// TFI result: grid points (row-major, bottom row first), CCW quads, columns, rows.
pub type TfiGrid = (Vec<Point>, Vec<[usize; 4]>, usize, usize);

/// Transfinite interpolation over four discretized sides of a quad region.
/// `bottom` runs c0->c1, `right` c1->c2, `top` c3->c2 and `left` c0->c3, so
/// bottom/top and left/right must have equal point counts. Returns grid points
/// (bottom row first; boundary points are the given ones, exactly) and CCW quads.
pub fn tfi(
    bottom: &[Point],
    right: &[Point],
    top: &[Point],
    left: &[Point],
) -> Result<TfiGrid, String> {
    let (n, m) = (bottom.len(), left.len());
    if n < 2 || m < 2 || top.len() != n || right.len() != m {
        return Err(format!(
            "opposite sides need equal face counts: bottom {} top {} left {} right {}",
            bottom.len().saturating_sub(1),
            top.len().saturating_sub(1),
            left.len().saturating_sub(1),
            right.len().saturating_sub(1)
        ));
    }
    if bottom[0] != left[0]
        || bottom[n - 1] != right[0]
        || top[n - 1] != right[m - 1]
        || top[0] != left[m - 1]
    {
        return Err("side endpoints do not meet at the corners".into());
    }
    let (sb, st, sl, sr) = (params(bottom), params(top), params(left), params(right));
    let (p00, p10, p11, p01) = (bottom[0], bottom[n - 1], top[n - 1], top[0]);
    let mut pts = Vec::with_capacity(n * m);
    for j in 0..m {
        for i in 0..n {
            let p = if j == 0 {
                bottom[i]
            } else if j == m - 1 {
                top[i]
            } else if i == 0 {
                left[j]
            } else if i == n - 1 {
                right[j]
            } else {
                // Intersect xi = sb + eta (st - sb) with eta = sl + xi (sr - sl).
                let (du, dv) = (st[i] - sb[i], sr[j] - sl[j]);
                let den = 1.0 - du * dv;
                let xi = (sb[i] + sl[j] * du) / den;
                let eta = sl[j] + xi * dv;
                let mut q = [0.0; 2];
                for d in 0..2 {
                    q[d] = (1.0 - eta) * bottom[i][d]
                        + eta * top[i][d]
                        + (1.0 - xi) * left[j][d]
                        + xi * right[j][d]
                        - ((1.0 - xi) * (1.0 - eta) * p00[d]
                            + xi * (1.0 - eta) * p10[d]
                            + xi * eta * p11[d]
                            + (1.0 - xi) * eta * p01[d]);
                }
                q
            };
            if !(p[0].is_finite() && p[1].is_finite()) {
                return Err("non-finite interpolated point".into());
            }
            pts.push(p);
        }
    }
    let mut quads = Vec::with_capacity((n - 1) * (m - 1));
    for j in 0..m - 1 {
        for i in 0..n - 1 {
            let q = [
                j * n + i,
                j * n + i + 1,
                (j + 1) * n + i + 1,
                (j + 1) * n + i,
            ];
            for k in 0..4 {
                let (a, b, c) = (pts[q[k]], pts[q[(k + 1) % 4]], pts[q[(k + 2) % 4]]);
                if orient(a, b, c) <= 0.0 {
                    return Err(format!(
                        "interpolated cell ({i}, {j}) is not strictly convex"
                    ));
                }
            }
            quads.push(q);
        }
    }
    Ok((pts, quads, n, m))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ring(pts: &[Point]) -> Vec<(Point, Point)> {
        (0..pts.len())
            .map(|i| (pts[i], pts[(i + 1) % pts.len()]))
            .collect()
    }

    #[test]
    fn axis_aligned_block_respects_buffer() {
        let outer = vec![[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]];
        let p = CartesianParams {
            dx: 1.0,
            dy: 1.0,
            rotation_deg: 0.0,
            origin: [0.0, 0.0],
            buffer: 0.5,
        };
        let b = cartesian_block(&outer, &[], &ring(&outer), &p, 10_000).unwrap();
        // Nodes at 1..=9 are kept: 8 x 8 squares.
        assert_eq!(b.quads.len(), 64);
        assert_eq!(b.points.len(), 81);
        assert_eq!(b.edges.len(), 2 * 8 * 9);
    }

    #[test]
    fn rotated_stretched_block_is_ccw() {
        let outer = vec![[0.0, 0.0], [20.0, 0.0], [20.0, 20.0], [0.0, 20.0]];
        let p = CartesianParams {
            dx: 1.0,
            dy: 2.0,
            rotation_deg: 30.0,
            origin: [10.0, 10.0],
            buffer: 0.5,
        };
        let b = cartesian_block(&outer, &[], &ring(&outer), &p, 100_000).unwrap();
        assert!(!b.quads.is_empty());
        for q in &b.quads {
            let r: Vec<Point> = q.iter().map(|&k| b.points[k]).collect();
            assert!((crate::geom::signed_area(&r) - 2.0).abs() < 1e-9);
        }
    }

    #[test]
    fn lattice_is_equilateral_and_clipped() {
        let outer = vec![[0.0, 0.0], [100.0, 0.0], [100.0, 100.0], [0.0, 100.0]];
        let lp = LatticeParams {
            dir: [0.0, 1.0],
            h: 10.0,
            anchor: [0.0, 0.0],
            gap: 6.0,
        };
        let pts = lattice_points(&outer, &[], &ring(&outer), &lp, |_| true, 100_000).unwrap();
        assert!(!pts.is_empty());
        for q in &pts {
            assert!(q[0] >= 6.0 && q[0] <= 94.0 && q[1] >= 6.0 && q[1] <= 94.0);
        }
        // Nearest-neighbour distance is the lattice spacing.
        let d = crate::geom::distance(pts[0], pts[1]);
        assert!((d - 10.0).abs() < 1e-9, "{d}");
        let none = lattice_points(&outer, &[], &ring(&outer), &lp, |_| false, 100_000).unwrap();
        assert!(none.is_empty());
    }

    #[test]
    fn cartesian_origin_centers_the_grid() {
        // RAS2025 reference cart_rotated: 1000 x 800, dx 40, dy 25, 30 degrees.
        let outer = [[0.0, 0.0], [1000.0, 0.0], [1000.0, 800.0], [0.0, 800.0]];
        let o = cartesian_origin(&outer, 40.0, 25.0, 30.0);
        let (s, c) = 30f64.to_radians().sin_cos();
        let (u, v) = (o[0] * c + o[1] * s, -o[0] * s + o[1] * c);
        assert!((u.rem_euclid(40.0) - 33.0127).abs() < 1e-3, "{u}");
        assert!((v.rem_euclid(25.0) - 21.4102).abs() < 1e-3, "{v}");
        // Unrotated, extents a multiple of the spacing: the grid starts at the corner.
        let o = cartesian_origin(&outer, 40.0, 25.0, 0.0);
        assert!(o[0].abs() < 1e-9 && o[1].abs() < 1e-9, "{o:?}");
    }

    #[test]
    fn tfi_unit_square() {
        let side = |a: Point, b: Point, n: usize| -> Vec<Point> {
            (0..=n)
                .map(|k| {
                    let t = k as f64 / n as f64;
                    [a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])]
                })
                .collect()
        };
        let (c0, c1, c2, c3) = ([0.0, 0.0], [4.0, 0.0], [4.0, 2.0], [0.0, 2.0]);
        let (pts, quads, n, m) = tfi(
            &side(c0, c1, 4),
            &side(c1, c2, 2),
            &side(c3, c2, 4),
            &side(c0, c3, 2),
        )
        .unwrap();
        assert_eq!((n, m), (5, 3));
        assert_eq!(quads.len(), 8);
        assert!((pts[n + 1][0] - 1.0).abs() < 1e-12 && (pts[n + 1][1] - 1.0).abs() < 1e-12);
        assert!(
            tfi(
                &side(c0, c1, 4),
                &side(c1, c2, 2),
                &side(c3, c2, 3),
                &side(c0, c3, 2)
            )
            .is_err()
        );
    }
}
