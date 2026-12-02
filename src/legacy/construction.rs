//! HEC-RAS 7.0.1 mesh-construction stages that follow the Voronoi build.
//!
//! These rules reproduce RAS Mapper 7.0.1's mesher and are qualified against
//! meshes HEC-RAS 7.0.1 wrote; see `docs/legacy-mesher.md` ("HEC-RAS 7.0.1
//! construction rules").
//!
//! 1. **Short faces are never built.** A Delaunay edge whose Voronoi edge is
//!    shorter than `Min Face Length Ratio` x the seed distance, with both
//!    circumcenters inside the perimeter, gets no face (done by the caller as a
//!    circumcenter merge).
//! 2. **Facepoint position** (`Stage::place_facepoints`). An interior
//!    facepoint is the circumcenter of the lowest-index cell around it and
//!    that cell's two neighbours at the facepoint. Facepoints are created in
//!    that order: cells by index, each cell's new facepoints in CCW ring order
//!    after the ones that already exist (`Stage::creation_order`).
//! 3. **Perimeter split** (`Stage::split_perimeter`). While a perimeter cell
//!    has fewer than 8 facepoints and its true area (with the perimeter's
//!    intermediate points) is at least 1.2 x its facepoint-polygon area, the
//!    perimeter intermediate point giving the largest polygon becomes a
//!    facepoint, if that polygon is at least 1.2 x the facepoint area.
//! 4. **Breakline magnetization** (`Stage::magnetize`). The enforced lines are
//!    every breakline and every structure centerline, as one multipart
//!    polyline (refinement-region boundaries only when RAS Mapper itself
//!    builds the mesh, see `compare::enforced_lines_with_regions`). Each interior facepoint, in
//!    creation order, moves to the nearest point of the nearest segment when
//!    that is closer than `r = min(shortest face, 0.5 x mean face)` (f32), or to
//!    a line crossing within `r` of that point. The move must leave every cell
//!    around it "convex enough" (every turn strictly left and every interior
//!    angle below 170 degrees). Otherwise the facepoint's shortest face is
//!    collapsed onto the line point when that keeps the cells convex enough
//!    and the face is shorter than 0.4 x its seed distance.
//! 5. **Intermediate points** (`Stage::enforce_internal_points`). A face
//!    whose two facepoints moved onto the same line part, at different
//!    segments, gets the line's vertices between them.
//! 6. **Collapse passes** (`Stage::collapse_passes`). Up to 8 passes; each
//!    collapses a non-conflicting set of interior faces shorter than the ratio
//!    x the seed distance (f32) whose cells both have more than 3 faces. The
//!    merged facepoint is the perimeter endpoint, if any, else the midpoint.
//!
//! Order: HEC orders faces by its own triangulation, emulated in
//! [`super::mesh_tin`]. Each ring starts at HEC's face 0 (`Stage::apply_order`),
//! facepoints are created and magnetized in that order, and step 6 selects
//! conflicting short faces in HEC's global face order. Without the emulation
//! (a seed HEC would reject as a near duplicate) rings keep their geometric
//! start and short faces are selected by lowest cell index.

use super::mesh_numbering::Ledger;
use super::mesh_tin::{TinArithmetic, TinOrder};
use super::tin_geometry;
use crate::fxhash::{FxHashMap as HashMap, FxHashSet as HashSet};
use crate::geom::{self, Point};

/// HEC's "convex enough" test on a CCW polygon (`ArePointsConvexEnough`).
pub(crate) fn convex_enough(pts: &[Point]) -> bool {
    let n = pts.len();
    if n <= 2 {
        return false;
    }
    let bad = |a: Point, b: Point, c: Point| -> bool {
        let cross = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
        if (cross as f32) <= 1e-8_f32 {
            return true;
        }
        // Angle at b between c and a.
        if (c[0] - b[0]).abs() < 1e-15 && (c[1] - b[1]).abs() < 1e-15 {
            return false;
        }
        let (ux, uy) = (c[0] - b[0], c[1] - b[1]);
        let (vx, vy) = (a[0] - b[0], a[1] - b[1]);
        let cos = (ux * vx + uy * vy) / ((ux * ux + uy * uy).sqrt() * (vx * vx + vy * vy).sqrt());
        (cos.clamp(-1.0, 1.0).acos() as f32) >= 2.967_059_6_f32
    };
    (0..n).all(|i| !bad(pts[i], pts[(i + 1) % n], pts[(i + 2) % n]))
}

/// f32 face length as HEC computes it for magnetization radii.
fn len_f32(a: Point, b: Point) -> f32 {
    let dx = (a[0] - b[0]) as f32;
    let dy = (a[1] - b[1]) as f32;
    ((dx * dx + dy * dy) as f64).sqrt() as f32
}

fn seg_nearest(a: Point, b: Point, p: Point) -> (f64, Point) {
    let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
    let len = (dx * dx + dy * dy).sqrt();
    if len == 0.0 {
        return (geom::distance(a, p), a);
    }
    let proj = (dx * (p[0] - a[0]) + dy * (p[1] - a[1])) / len;
    if proj < 0.0 {
        return (geom::distance(a, p), a);
    }
    if proj > len {
        return (geom::distance(b, p), b);
    }
    let da = geom::distance(a, p);
    let h = da * da - proj * proj;
    let d = if h > 0.0 { h.sqrt() } else { 0.0 };
    let t = proj / len;
    (d, [a[0] + t * dx, a[1] + t * dy])
}

/// HEC's segment intersection (the segment intersection test with its default
/// `Epsilon = 1e-6`). The bounding boxes must overlap within `eps`, and the
/// lines must not be parallel. A crossing counts when both fractions lie in
/// `[0, 1]`, or in `(-eps, 1 + eps)`: touching or nearly touching segments
/// cross. The point is always `a1 + t1 x (a2 - a1)` with the unclamped `t1`.
fn seg_intersection(p1: Point, p2: Point, p3: Point, p4: Point) -> Option<Point> {
    const EPS: f64 = 1e-6;
    let (min_x, max_x) = (p1[0].min(p2[0]), p1[0].max(p2[0]));
    let (min_y, max_y) = (p1[1].min(p2[1]), p1[1].max(p2[1]));
    if max_x + EPS < p3[0].min(p4[0])
        || min_x - EPS > p3[0].max(p4[0])
        || min_y - EPS > p3[1].max(p4[1])
        || max_y + EPS < p3[1].min(p4[1])
    {
        return None;
    }
    let (dx1, dy1) = (p2[0] - p1[0], p2[1] - p1[1]);
    let (dx2, dy2) = (p4[0] - p3[0], p4[1] - p3[1]);
    let den = dy2 * dx1 - dx2 * dy1;
    if den == 0.0 {
        return None;
    }
    let (ny, nx) = (p1[1] - p3[1], p1[0] - p3[0]);
    let t1 = (dx2 * ny - dy2 * nx) / den;
    let t2 = (dx1 * ny - dy1 * nx) / den;
    let inside = |t: f64| t > -EPS && t < 1.0 + EPS;
    (inside(t1) && inside(t2)).then(|| [p1[0] + t1 * dx1, p1[1] + t1 * dy1])
}

/// The bin raster of HEC's spatial index over the extent (the bin-raster sizing rule
/// with the default 4096 bins), as RAS Mapper lays it over the perimeter's
/// extent for breakline magnetization. Rows count down from the top.
#[derive(Debug, Clone, Copy)]
pub(crate) struct SpatialBins {
    rows: i64,
    cols: i64,
    max_x: f64,
    min_x: f64,
    max_y: f64,
    min_y: f64,
    cell: f64,
}

impl SpatialBins {
    /// `extent` = `[min x, min y, max x, max y]`.
    pub(crate) fn new(extent: [f64; 4], max_cells: i64) -> Self {
        let [mut min_x, mut min_y, mut max_x, mut max_y] = extent;
        let mut max_cells = max_cells;
        if max_x == min_x && max_y == min_y {
            max_cells = 1;
        }
        let widen = |hi: &mut f64, lo: &mut f64| {
            if *hi == *lo {
                if *hi == 0.0 {
                    *hi += 0.01;
                    *lo -= 0.01;
                } else if *hi > 0.0 {
                    *hi *= 1.01;
                    *lo *= 0.99;
                } else {
                    *hi *= 0.99;
                    *lo *= 1.01;
                }
            }
        };
        widen(&mut max_x, &mut min_x);
        widen(&mut max_y, &mut min_y);
        let w = max_x - min_x;
        let h = max_y - min_y;
        let ratio = w / h;
        let (rows, cols) = if max_cells <= 1 {
            (1, 1)
        } else if h == 0.0 {
            (1, max_cells)
        } else if w == 0.0 {
            (max_cells, 1)
        } else {
            let k = (max_cells as f64 / ratio).sqrt();
            let cols = (k * ratio).floor() as i64;
            let rows = k.floor() as i64;
            if rows == 0 {
                (1, max_cells)
            } else if cols == 0 {
                (max_cells, 1)
            } else {
                (rows, cols)
            }
        };
        let size = (h / rows as f64).max(w / cols as f64) * 1.01;
        let (cx, cy) = (min_x + 0.5 * w, min_y + 0.5 * h);
        let (hx, hy) = (0.5 * cols as f64 * size, 0.5 * rows as f64 * size);
        let (max_x, min_x, max_y, min_y) = (cx + hx, cx - hx, cy + hy, cy - hy);
        let cell = ((max_x - min_x) / cols as f64).max((max_y - min_y) / rows as f64);
        Self {
            rows,
            cols,
            max_x,
            min_x,
            max_y,
            min_y,
            cell,
        }
    }

    fn row(&self, y: f64) -> i64 {
        ((self.max_y - y) / self.cell).floor() as i64
    }

    fn col(&self, x: f64) -> i64 {
        ((x - self.min_x) / self.cell).floor() as i64
    }

    /// The bin of a point, when the raster contains it (`AddInBounds`).
    fn bin_of(&self, p: Point) -> Option<i64> {
        if p[0] < self.min_x || p[0] > self.max_x || p[1] < self.min_y || p[1] > self.max_y {
            return None;
        }
        Some(self.col(p[0]) + self.row(p[1]) * self.cols)
    }

    /// The bins the box query over the extent visits, in its order: rows from the
    /// top, then columns (`RowColRange(..., limitToRaster: true)`).
    fn bins_in(&self, b: [f64; 4]) -> Vec<i64> {
        let [x0, y0, x1, y1] = b;
        if self.max_x < x0 || self.min_x > x1 || self.min_y > y1 || self.max_y < y0 {
            return Vec::new();
        }
        let c0 = if x0 <= self.min_x { 0 } else { self.col(x0) };
        let c1 = if x1 >= self.max_x {
            self.cols - 1
        } else {
            self.col(x1)
        };
        let r1 = if y0 <= self.min_y {
            self.rows - 1
        } else {
            self.row(y0)
        };
        let r0 = if y1 >= self.max_y { 0 } else { self.row(y1) };
        let cols = self.cols;
        (r0..=r1)
            .flat_map(move |r| (c0..=c1).map(move |c| c + r * cols))
            .collect()
    }
}

/// HEC's `Polyline.GetPartialSegmentIndex`: the part of global segment `g`,
/// found by .NET's `Array.BinarySearch` over the parts' first segment indexes
/// (`part_first`, ascending with repeats).
fn hec_part_of(part_first: &[i64], g: i64) -> usize {
    if part_first.len() <= 1 {
        return 0;
    }
    let (mut lo, mut hi) = (0_i64, part_first.len() as i64 - 1);
    while lo <= hi {
        let mid = lo + ((hi - lo) >> 1);
        match part_first[mid as usize].cmp(&g) {
            std::cmp::Ordering::Equal => return mid as usize,
            std::cmp::Ordering::Less => lo = mid + 1,
            std::cmp::Ordering::Greater => hi = mid - 1,
        }
    }
    (lo - 1).max(0) as usize
}

/// A crossing of two enforced-line segments: point and both `(part, segment)`.
type Crossing = (Point, (usize, usize), (usize, usize));

/// The enforced polyline: parts, flattened segments and their crossings.
pub(crate) struct Lines {
    /// `(part, local segment, a, b)`.
    segs: Vec<(usize, usize, Point, Point)>,
    parts: Vec<Vec<Point>>,
    grid: HashMap<(i64, i64), Vec<usize>>,
    h: f64,
    /// Crossings: point and the two `(part, segment)` pairs.
    crossings: Vec<Crossing>,
    crossing_grid: HashMap<(i64, i64), Vec<usize>>,
    /// HEC's crossing index over the perimeter extent, when known: the
    /// crossings of each bin in insertion order.
    hec_bins: Option<(SpatialBins, HashMap<i64, Vec<usize>>)>,
    /// Crossings whose point differs between x87 extended and double
    /// arithmetic (see [`Lines::new`]).
    thread_dependent: usize,
}

impl Lines {
    /// The enforced lines and their crossings, found as HEC's
    /// The self-intersection search finds them:
    /// - every pair of segments in a common spatial bin, except neighbours
    ///   within one part, a pair whose first segment ends where the second
    ///   starts, and a back-and-forth spike;
    /// - the point by the segment intersection test (1e-6 parameter tolerance), once
    ///   per unordered pair.
    ///
    /// `perimeter_extent` = `[min x, min y, max x, max y]` of the perimeter, over
    /// which HEC bins the crossings (`None`: crossings within the query box).
    ///
    /// HEC evaluates the bins in a parallel loop. In 32-bit `Ras.exe` only the
    /// main thread runs x87 at 64-bit precision; thread-pool workers run at
    /// 53 bits, which equals double arithmetic. Which bins the main thread
    /// takes varies from run to run, and HEC concatenates the per-thread
    /// lists in thread order, so neither the point of a crossing nor the
    /// list order is determined. Here crossings are ordered by segment pair
    /// and computed in `arith`; with x87 arithmetic, crossings whose point
    /// would differ under double arithmetic are counted
    /// ([`Lines::thread_dependent`]).
    pub(crate) fn new(
        parts: &[Vec<Point>],
        h: f64,
        perimeter_extent: Option<[f64; 4]>,
        arith: TinArithmetic,
    ) -> Self {
        let h = if h.is_finite() && h > 0.0 { h } else { 1.0 };
        let mut segs = Vec::new();
        // One-point parts have no segment but keep their part index, as in
        // HEC's polyline.
        let parts: Vec<Vec<Point>> = parts.to_vec();
        let mut part_first: Vec<i64> = Vec::with_capacity(parts.len());
        let mut first = 0_i64;
        for (pi, p) in parts.iter().enumerate() {
            part_first.push(first);
            first += p.len() as i64 - 1;
            for (k, w) in p.windows(2).enumerate() {
                segs.push((pi, k, w[0], w[1]));
            }
        }
        // HEC labels a crossing's segments with `GetPartialSegmentIndex`, a
        // binary search of the parts' first segment indexes. After a one-point
        // part two parts share a first index, and the search can return the
        // empty part.
        let label = |g: usize| -> (usize, usize) {
            let p = hec_part_of(&part_first, g as i64);
            (p, (g as i64 - part_first[p]).max(0) as usize)
        };
        let key = |v: f64| (v / h).floor() as i64;
        let mut grid: HashMap<(i64, i64), Vec<usize>> = HashMap::default();
        for (i, &(_, _, a, b)) in segs.iter().enumerate() {
            for gx in key(a[0].min(b[0]))..=key(a[0].max(b[0])) {
                for gy in key(a[1].min(b[1]))..=key(a[1].max(b[1])) {
                    grid.entry((gx, gy)).or_default().push(i);
                }
            }
        }
        let mut seen: HashSet<(usize, usize)> = HashSet::default();
        let mut crossings = Vec::new();
        let mut thread_dependent = 0;
        for bin in grid.values() {
            for (x, &i) in bin.iter().enumerate() {
                for &j in &bin[x + 1..] {
                    let (i, j) = (i.min(j), i.max(j));
                    let (si, sj) = (segs[i], segs[j]);
                    let (li, lj) = (label(i), label(j));
                    if li.0 == lj.0 && li.1.abs_diff(lj.1) <= 1 {
                        continue;
                    }
                    if !seen.insert((i, j)) {
                        continue;
                    }
                    if si.3 == sj.2 {
                        continue;
                    }
                    // A line that doubles back on itself over one segment
                    // (`a, b, a` or `b, a, b`) does not cross itself there.
                    if j - i == 2 && (si.2 == sj.2 || si.3 == sj.3) {
                        let m = segs[i + 1];
                        if (si.2 == sj.2 && si.2 == m.3 && si.3 == m.2 && sj.2 == m.3)
                            || (si.3 == sj.3 && si.3 == m.2 && sj.3 == m.2 && sj.2 == m.3)
                        {
                            continue;
                        }
                    }
                    let (s, r) = ((si.2, si.3), (sj.2, sj.3));
                    let p = tin_geometry::crossing(arith, s, r);
                    if arith == TinArithmetic::X87Extended
                        && tin_geometry::crossing(TinArithmetic::Double, s, r) != p
                    {
                        thread_dependent += 1;
                    }
                    if let Some(p) = p {
                        crossings.push((p, li, lj));
                    }
                }
            }
        }
        crossings.sort_by_key(|c| (c.1, c.2));
        let mut crossing_grid: HashMap<(i64, i64), Vec<usize>> = HashMap::default();
        for (i, c) in crossings.iter().enumerate() {
            crossing_grid
                .entry((key(c.0[0]), key(c.0[1])))
                .or_default()
                .push(i);
        }
        let hec_bins = perimeter_extent.map(|e| {
            let bins = SpatialBins::new(e, 4096);
            let mut m: HashMap<i64, Vec<usize>> = HashMap::default();
            for (i, c) in crossings.iter().enumerate() {
                if let Some(b) = bins.bin_of(c.0) {
                    m.entry(b).or_default().push(i);
                }
            }
            (bins, m)
        });
        Self {
            segs,
            parts,
            grid,
            h,
            crossings,
            crossing_grid,
            hec_bins,
            thread_dependent,
        }
    }

    /// With x87 arithmetic: crossings whose point (or existence) differs
    /// under double arithmetic, so that HEC-RAS's result depends on which
    /// thread evaluated them.
    pub(crate) fn thread_dependent(&self) -> usize {
        self.thread_dependent
    }

    pub(crate) fn is_empty(&self) -> bool {
        self.segs.is_empty()
    }

    pub(crate) fn crossing_count(&self) -> usize {
        self.crossings.len()
    }

    fn keys(&self, b: [f64; 4]) -> impl Iterator<Item = (i64, i64)> + use<> {
        let key = |v: f64, h: f64| (v / h).floor() as i64;
        let h = self.h;
        let (x0, x1, y0, y1) = (key(b[0], h), key(b[2], h), key(b[1], h), key(b[3], h));
        (x0..=x1).flat_map(move |x| (y0..=y1).map(move |y| (x, y)))
    }

    /// Whether [`Self::segments_in`] would return any segment for `b`.
    fn any_segment_in(&self, b: [f64; 4]) -> bool {
        self.keys(b)
            .filter_map(|k| self.grid.get(&k))
            .flatten()
            .any(|&i| {
                let (_, _, p, q) = self.segs[i];
                p[0].min(q[0]) <= b[2]
                    && p[0].max(q[0]) >= b[0]
                    && p[1].min(q[1]) <= b[3]
                    && p[1].max(q[1]) >= b[1]
            })
    }

    /// Segments whose bounding box meets `b` = [x0, y0, x1, y1], ascending.
    fn segments_in(&self, b: [f64; 4]) -> Vec<usize> {
        let mut out: Vec<usize> = self
            .keys(b)
            .filter_map(|k| self.grid.get(&k))
            .flatten()
            .copied()
            .filter(|&i| {
                let (_, _, p, q) = self.segs[i];
                p[0].min(q[0]) <= b[2]
                    && p[0].max(q[0]) >= b[0]
                    && p[1].min(q[1]) <= b[3]
                    && p[1].max(q[1]) >= b[1]
            })
            .collect();
        out.sort_unstable();
        out.dedup();
        out
    }

    /// Crossings HEC considers for a query box `b`: with HEC's bins, every
    /// crossing in a bin the box overlaps, in bin order (the caller tests the
    /// distance); otherwise the crossings inside the box.
    fn crossings_in(&self, b: [f64; 4]) -> Vec<usize> {
        if let Some((bins, m)) = &self.hec_bins {
            return bins
                .bins_in(b)
                .into_iter()
                .filter_map(|k| m.get(&k))
                .flatten()
                .copied()
                .collect();
        }
        let mut out: Vec<usize> = self
            .keys(b)
            .filter_map(|k| self.crossing_grid.get(&k))
            .flatten()
            .copied()
            .filter(|&i| {
                let p = self.crossings[i].0;
                p[0] >= b[0] && p[0] <= b[2] && p[1] >= b[1] && p[1] <= b[3]
            })
            .collect();
        out.sort_unstable();
        out
    }
}

/// Counters for the HEC stages.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct ConstructionStats {
    /// Crossings between enforced-line segments (magnetization targets).
    pub line_crossings: usize,
    /// With x87 arithmetic: crossings whose point differs under double
    /// arithmetic. HEC-RAS computes crossings in a parallel loop where only
    /// the main thread uses x87 extended precision, so for these the mesh
    /// `Ras.exe` builds can differ from run to run.
    pub line_crossings_thread_dependent: usize,
    pub facepoints_placed: usize,
    /// Facepoints whose HEC formula position was not used (see
    /// `Stage::place_facepoints`).
    pub facepoints_not_placed: usize,
    /// Perimeter facepoints moved along the perimeter to HEC's position
    /// (included in `facepoints_placed`).
    pub perimeter_facepoints_slid: usize,
    pub perimeter_splits: usize,
    pub magnetized: usize,
    pub magnetized_to_crossing: usize,
    pub magnetized_with_collapse: usize,
    pub magnetize_refused: usize,
    pub internal_point_faces: usize,
    /// Faces whose line points were dropped because a cell became invalid.
    pub internal_points_dropped: usize,
    pub collapse_passes: usize,
    pub collapsed_faces: usize,
    /// HEC's TIN order could not be emulated (geometric ring starts used).
    pub tin_order_unavailable: bool,
    /// Cells with no face to any neighbour of their TIN fan.
    pub tin_order_unmatched: usize,
    /// Faces, facepoints and fans are numbered as HEC-RAS numbers them
    /// ([`super::mesh_numbering`]).
    pub hec_numbering: bool,
    /// Why HEC's numbering could not be replayed, when it could not.
    pub numbering_error: Option<String>,
}

/// The owner cell of each directed interior ring edge, as a map `(a, b) ->
/// cell` filled cell by cell in ring order would hold it: when two cells list
/// the same directed edge, the later one wins. Edges are stored per start node
/// in insertion order, so a lookup takes the last match.
pub(crate) struct EdgeOwner {
    start: Vec<usize>,
    to: Vec<(u32, u32)>,
}

impl EdgeOwner {
    /// Build from cell rings, skipping edges for which `is_perim(c, a, b)` holds.
    /// Edges within each start-node bucket stay in exact `(cell, ring_pos)` order.
    pub(crate) fn from_rings(
        rings: &[Vec<u32>],
        n_nodes: usize,
        is_perim: impl Fn(u32, u32, u32) -> bool + Sync,
    ) -> Self {
        let edge_chunks: Vec<Vec<(u32, u32, u32)>> =
            crate::par::map_ranges(rings.len(), 4096, |range| {
                let cap: usize = range.clone().map(|c| rings[c].len()).sum();
                let mut out = Vec::with_capacity(cap);
                for c in range {
                    let r = &rings[c];
                    let k = r.len();
                    let cu = c as u32;
                    for i in 0..k {
                        let (a, b) = (r[i], r[(i + 1) % k]);
                        if !is_perim(cu, a, b) {
                            out.push((a, b, cu));
                        }
                    }
                }
                out
            });
        let mut start = vec![0usize; n_nodes + 1];
        let mut total = 0usize;
        for ch in &edge_chunks {
            total += ch.len();
            for &(a, _, _) in ch {
                start[a as usize + 1] += 1;
            }
        }
        for i in 0..n_nodes {
            start[i + 1] += start[i];
        }
        let mut fill = start.clone();
        let mut to = vec![(0u32, 0u32); total];
        for ch in edge_chunks {
            for (a, b, c) in ch {
                let k = &mut fill[a as usize];
                to[*k] = (b, c);
                *k += 1;
            }
        }
        EdgeOwner { start, to }
    }

    pub(crate) fn get(&self, &(a, b): &(u32, u32)) -> Option<&u32> {
        let a = a as usize;
        if a >= self.start.len().saturating_sub(1) {
            return None;
        }
        self.to[self.start[a]..self.start[a + 1]]
            .iter()
            .rev()
            .find(|e| e.0 == b)
            .map(|e| &e.1)
    }

    /// Return `Some(c)` iff directed edge `(a, b)` appears **exactly once**
    /// across all interior ring edges (used by parallel `Ledger::new_with_owner`
    /// to certify manifold pairing without a hash map).
    pub(crate) fn unique_owner(&self, a: u32, b: u32) -> Option<u32> {
        let ai = a as usize;
        if ai >= self.start.len().saturating_sub(1) {
            return None;
        }
        let mut found: Option<u32> = None;
        for &(to, c) in &self.to[self.start[ai]..self.start[ai + 1]] {
            if to == b {
                if found.is_some() {
                    return None;
                }
                found = Some(c);
            }
        }
        found
    }
}

/// Flat CSR node -> cells adjacency with sparse copy-on-write overrides for
/// the small fraction of nodes mutated by `collapse`.
struct NodeCells {
    start: Vec<usize>,
    flat: Vec<u32>,
    over: HashMap<u32, Vec<u32>>,
}

impl NodeCells {
    fn from_rings(rings: &[Vec<u32>], n_nodes: usize) -> Self {
        let mut start = vec![0usize; n_nodes + 1];
        for r in rings {
            for &v in r {
                start[v as usize + 1] += 1;
            }
        }
        for i in 0..n_nodes {
            start[i + 1] += start[i];
        }
        let mut fill = start.clone();
        let mut flat = vec![0u32; start[n_nodes]];
        for (c, r) in rings.iter().enumerate() {
            let cu = c as u32;
            for &v in r {
                let k = &mut fill[v as usize];
                flat[*k] = cu;
                *k += 1;
            }
        }
        Self {
            start,
            flat,
            over: HashMap::default(),
        }
    }

    #[inline]
    fn cells(&self, v: u32) -> &[u32] {
        if let Some(list) = self.over.get(&v) {
            return list.as_slice();
        }
        let vi = v as usize;
        if vi + 1 < self.start.len() {
            &self.flat[self.start[vi]..self.start[vi + 1]]
        } else {
            &[]
        }
    }

    fn take(&mut self, v: u32) -> Vec<u32> {
        if let Some(list) = self.over.insert(v, Vec::new()) {
            return list;
        }
        let vi = v as usize;
        if vi + 1 < self.start.len() {
            self.flat[self.start[vi]..self.start[vi + 1]].to_vec()
        } else {
            Vec::new()
        }
    }

    fn add_unique(&mut self, v: u32, c: u32) {
        let list = self.over.entry(v).or_insert_with(|| {
            let vi = v as usize;
            if vi + 1 < self.start.len() {
                self.flat[self.start[vi]..self.start[vi + 1]].to_vec()
            } else {
                Vec::new()
            }
        });
        if !list.contains(&c) {
            list.push(c);
        }
    }
}

/// Mutable mesh state between the Voronoi build and topology assembly.
pub(crate) struct Stage<'a> {
    pub seeds: &'a [Point],
    pub nodes: Vec<Point>,
    pub alive: Vec<bool>,
    pub perim: Vec<bool>,
    /// CCW facepoint rings of the real cells.
    pub rings: Vec<Vec<u32>>,
    /// Perimeter faces: `(cell, a, b)` ring edge -> intermediate points. The
    /// cell is part of the key: in a lens-shaped cell the same directed edge
    /// can also be a neighbour's interior face.
    pub perim_edges: HashMap<(u32, u32, u32), Vec<Point>>,
    /// Interior faces with intermediate points, keyed by a directed ring edge.
    pub face_interior: HashMap<(u32, u32), Vec<Point>>,
    /// HEC's cell and face order ([`super::mesh_tin`]); rings start at face 0.
    pub order: Option<std::sync::Arc<TinOrder>>,
    /// HEC's face and facepoint numbering, replayed with every change below.
    pub ledger: Option<Ledger>,
    /// The counter-clockwise perimeter (absolute coordinates, as HEC holds it)
    /// and its extent diagonal, for HEC's perimeter facepoint projection.
    pub perimeter: Vec<Point>,
    /// The vertex after each perimeter vertex in its part.
    pub perimeter_next: Vec<usize>,
    pub perimeter_diag: f64,
    /// Floating-point arithmetic of the HEC-RAS process being reproduced.
    pub arith: TinArithmetic,
}

impl<'a> Stage<'a> {
    /// Whether `(c, a, b)` is a perimeter face. Every key in `perim_edges`
    /// connects two perimeter nodes (`self.perim[a] && self.perim[b]`), so
    /// interior edges avoid hashing `perim_edges` altogether.
    #[inline]
    pub(crate) fn is_perim_edge(&self, c: u32, a: u32, b: u32) -> bool {
        self.perim[a as usize]
            && self.perim[b as usize]
            && self.perim_edges.contains_key(&(c, a, b))
    }

    /// Owner cell of each interior-face ring edge (perimeter faces excluded).
    pub(crate) fn edge_owner(&self) -> EdgeOwner {
        EdgeOwner::from_rings(&self.rings, self.nodes.len(), |c, a, b| {
            self.is_perim_edge(c, a, b)
        })
    }

    fn node_cells(&self) -> NodeCells {
        NodeCells::from_rings(&self.rings, self.nodes.len())
    }

    /// Facepoint positions by HEC's formulas ([`super::tin_geometry`]), from the
    /// cell that creates each facepoint: the lowest-index cell around it, at
    /// its ring position `i`. With `b` the cell across face `i` (leaving the
    /// facepoint) and `c` the cell across face `i - 1` (entering it), an
    /// interior facepoint is the circumcentre of `(a, b, c)`; a perimeter
    /// facepoint is projected from `a` and whichever of `b`, `c` is a real
    /// cell. Interior facepoints always take the circumcentre (this is what
    /// places facepoints of merged circumcentres). A perimeter facepoint is
    /// replaced only when it moves less than `1e-6 x seed distance`, so the
    /// clipped geometry never changes; anything larger is counted in
    /// `ConstructionStats::facepoints_not_placed`.
    ///
    /// Reuses a prebuilt [`EdgeOwner`].
    ///
    /// Exactness: for every node `v`, its target position (`compute_center` or
    /// `project_on`) and direct-placement predicate read only immutable state
    /// (`alive`, `perim`, `rings`, `perim_edges` keys, `owner`, `seeds`,
    /// `perimeter`, and `nodes[v]` itself). Those pure evaluations run in
    /// parallel across contiguous node ranges; mutations (`nodes[v]`,
    /// `attach_vertex_facepoint`, `slide_perimeter_facepoint`, and `stats`)
    /// apply sequentially in ascending `v = 0..n` order.
    pub(crate) fn place_facepoints_with_owner(
        &mut self,
        owner: &EdgeOwner,
        stats: &mut ConstructionStats,
    ) {
        let n = self.nodes.len();
        // Single pass over rings: since cells are visited in ascending order,
        // the first cell touching `v` is its minimum cell, and we only need the
        // count clamped to 3 (`empty` vs `< 3` vs `>= 3`).
        let mut min_cell = vec![u32::MAX; n];
        let mut cell_count = vec![0u8; n];
        for (c, r) in self.rings.iter().enumerate() {
            let cu = c as u32;
            for &v in r {
                let vi = v as usize;
                if min_cell[vi] == u32::MAX {
                    min_cell[vi] = cu;
                }
                cell_count[vi] = cell_count[vi].saturating_add(1);
            }
        }

        enum Placement {
            Skip,
            NotPlaced,
            Direct {
                pos: Point,
                on_seg: Option<(usize, f64)>,
            },
            TrySlide {
                pos: Point,
                seg: usize,
                t: f64,
            },
        }

        let chunks: Vec<Vec<Placement>> = crate::par::map_ranges(n, 4096, |range| {
            let mut out = Vec::with_capacity(range.len());
            for v in range {
                let cnt = cell_count[v];
                if !self.alive[v] || cnt == 0 || (!self.perim[v] && cnt < 3) {
                    out.push(Placement::Skip);
                    continue;
                }
                let a = min_cell[v];
                let r = &self.rings[a as usize];
                let rn = r.len();
                let Some(i) = r.iter().position(|&x| x as usize == v) else {
                    out.push(Placement::Skip);
                    continue;
                };
                let (prev, next) = (r[(i + rn - 1) % rn], r[(i + 1) % rn]);
                let v32 = v as u32;
                let leaving_perimeter = self.is_perim_edge(a, v32, next);
                let entering_perimeter = self.is_perim_edge(a, prev, v32);
                let b = owner.get(&(next, v32)).copied();
                let c = owner.get(&(v32, prev)).copied();
                let sa = self.seeds[a as usize];
                let interior = !leaving_perimeter && !entering_perimeter;
                let mut on_seg: Option<(usize, f64)> = None;
                let (p, scale) = match (leaving_perimeter, entering_perimeter, b, c) {
                    (false, false, Some(b), Some(c)) if b != c => (
                        tin_geometry::compute_center(
                            self.arith,
                            sa,
                            self.seeds[b as usize],
                            self.seeds[c as usize],
                        ),
                        geom::distance(sa, self.seeds[b as usize]),
                    ),
                    (true, false, _, Some(c)) => {
                        let pr = tin_geometry::project_on(
                            self.arith,
                            sa,
                            self.seeds[c as usize],
                            true,
                            &self.perimeter,
                            Some(&self.perimeter_next),
                            self.perimeter_diag,
                        );
                        on_seg = pr.map(|r| (r.0, r.1));
                        (pr.map(|r| r.2), geom::distance(sa, self.seeds[c as usize]))
                    }
                    (false, true, Some(b), _) => {
                        let pr = tin_geometry::project_on(
                            self.arith,
                            sa,
                            self.seeds[b as usize],
                            false,
                            &self.perimeter,
                            Some(&self.perimeter_next),
                            self.perimeter_diag,
                        );
                        on_seg = pr.map(|r| (r.0, r.1));
                        (pr.map(|r| r.2), geom::distance(sa, self.seeds[b as usize]))
                    }
                    _ => (None, 0.0),
                };
                let res = match p {
                    Some(pos)
                        if interior
                            || geom::distance(pos, self.nodes[v]) <= 1e-6 * scale.max(1.0) =>
                    {
                        Placement::Direct { pos, on_seg }
                    }
                    Some(pos) if !interior => match on_seg {
                        Some((seg, t)) => Placement::TrySlide { pos, seg, t },
                        None => Placement::NotPlaced,
                    },
                    _ => Placement::NotPlaced,
                };
                out.push(res);
            }
            out
        });

        let mut v = 0usize;
        for ch in chunks {
            for res in ch {
                match res {
                    Placement::Skip => {}
                    Placement::Direct { pos, on_seg } => {
                        self.nodes[v] = pos;
                        stats.facepoints_placed += 1;
                        if let Some((seg, t)) = on_seg {
                            self.attach_vertex_facepoint(v as u32, pos, seg, t);
                        }
                    }
                    Placement::TrySlide { pos, seg, t } => {
                        if self.slide_perimeter_facepoint(v as u32, seg, t) {
                            self.nodes[v] = pos;
                            stats.facepoints_placed += 1;
                            stats.perimeter_facepoints_slid += 1;
                        } else {
                            stats.facepoints_not_placed += 1;
                        }
                    }
                    Placement::NotPlaced => stats.facepoints_not_placed += 1,
                }
                v += 1;
            }
        }
    }

    /// Move perimeter facepoint `v` along the perimeter to a point inside
    /// perimeter segment `seg` (`0 < t < 1`), as HEC places it: the perimeter
    /// vertices of its two perimeter faces are re-split at the new position.
    /// HEC computes the position from the two cells' seeds; it can lie on
    /// another segment than where the clipped Voronoi edge met the perimeter.
    /// Returns false (nothing changed) when the two faces are not found or
    /// the new position is outside their vertex run.
    fn slide_perimeter_facepoint(&mut self, v: u32, seg: usize, t: f64) -> bool {
        if !(t > 0.0 && t < 1.0) {
            return false;
        }
        let ins: Vec<(u32, u32, u32)> = self
            .perim_edges
            .keys()
            .filter(|k| k.2 == v)
            .copied()
            .collect();
        let outs: Vec<(u32, u32, u32)> = self
            .perim_edges
            .keys()
            .filter(|k| k.1 == v)
            .copied()
            .collect();
        let ([k_in], [k_out]) = (ins.as_slice(), outs.as_slice()) else {
            return false;
        };
        let (start, end) = (
            self.perimeter[seg],
            self.perimeter[self.perimeter_next[seg]],
        );
        let run: Vec<Point> = self.perim_edges[k_in]
            .iter()
            .chain(&self.perim_edges[k_out])
            .copied()
            .collect();
        let split = match run.iter().position(|&q| q == start) {
            Some(i) if run.get(i + 1).is_none_or(|&q| q == end) => i + 1,
            Some(_) => return false,
            None if run.first() == Some(&end) => 0,
            None => return false,
        };
        self.perim_edges.insert(*k_in, run[..split].to_vec());
        self.perim_edges.insert(*k_out, run[split..].to_vec());
        true
    }

    /// A perimeter facepoint projected exactly onto perimeter vertex `p`
    /// (`PointOnPolyline` returned segment `seg` at fraction `t` of 0 or 1).
    /// `Polygon.PointsBetweenExclusive` lists the vertices after a face's start
    /// segment up to the start of its end segment, so the vertex is repeated
    /// as an intermediate point of the face ending here when it starts `seg`
    /// (`t = 0`), and of the face starting here when it ends `seg` (`t = 1`).
    fn attach_vertex_facepoint(&mut self, v: u32, p: Point, seg: usize, t: f64) {
        let at_start = if t == 0.0 && self.perimeter[seg] == p {
            true
        } else if t == 1.0 && self.perimeter[self.perimeter_next[seg]] == p {
            false
        } else {
            return;
        };
        for (&(_, a, b), int) in self.perim_edges.iter_mut() {
            if b == v {
                if int.last() == Some(&p) {
                    int.pop();
                }
                if at_start {
                    int.push(p);
                }
            } else if a == v {
                if int.first() == Some(&p) {
                    int.remove(0);
                }
                if !at_start {
                    int.insert(0, p);
                }
            }
        }
    }

    /// Rotate each ring so it starts at the facepoint that begins HEC's face 0:
    /// the face to the first neighbour in the cell's TIN fan that the cell
    /// actually shares a face with, reusing a prebuilt [`EdgeOwner`].
    ///
    /// Exactness: each cell's start index depends only on its own ring, its own
    /// TIN fan, and the immutable `owner` lookup; starts are computed in
    /// parallel and applied in ascending cell order.
    pub(crate) fn apply_order_with_owner(
        &mut self,
        order: &TinOrder,
        owner: &EdgeOwner,
        stats: &mut ConstructionStats,
    ) {
        let n_fans = order.fans.len();
        let starts: Vec<Option<usize>> = crate::par::map_ranges(n_fans, 4096, |range| {
            let mut nb: Vec<Option<u32>> = Vec::with_capacity(8);
            let mut out = Vec::with_capacity(range.len());
            for c in range {
                let fan = &order.fans[c];
                let r = &self.rings[c];
                let n = r.len();
                nb.clear();
                nb.extend((0..n).map(|i| owner.get(&(r[(i + 1) % n], r[i])).copied()));
                let start = fan
                    .iter()
                    .find_map(|&q| nb.iter().position(|&x| x == Some(q)));
                out.push(start);
            }
            out
        })
        .into_iter()
        .flatten()
        .collect();
        for (c, start) in starts.into_iter().enumerate() {
            match start {
                Some(s) => self.rings[c].rotate_left(s),
                None => stats.tin_order_unmatched += 1,
            }
        }
    }

    /// Facepoints in HEC-RAS creation order: cells by index; each cell's new
    /// facepoints in ring order. With HEC's order the ring starts at face 0;
    /// otherwise the start is after an existing facepoint.
    pub(crate) fn creation_order(&self) -> Vec<u32> {
        let mut made = vec![false; self.nodes.len()];
        let mut order = Vec::with_capacity(self.nodes.len());
        for r in &self.rings {
            let n = r.len();
            let start = if self.order.is_some() {
                0
            } else {
                (0..n)
                    .find(|&i| made[r[i] as usize] && !made[r[(i + 1) % n] as usize])
                    .map(|i| (i + 1) % n)
                    .unwrap_or(0)
            };
            for k in 0..n {
                let v = r[(start + k) % n];
                if !made[v as usize] {
                    made[v as usize] = true;
                    order.push(v);
                }
            }
        }
        order
    }

    /// The cell polygon with every face's intermediate points.
    fn polygon_with_interiors(&self, c: usize) -> Vec<Point> {
        let r = &self.rings[c];
        let mut pts = Vec::with_capacity(r.len() + 4);
        for i in 0..r.len() {
            let (a, b) = (r[i], r[(i + 1) % r.len()]);
            pts.push(self.nodes[a as usize]);
            if let Some(int) = self.perim_edges.get(&(c as u32, a, b)) {
                pts.extend_from_slice(int);
            } else if let Some(int) = self.face_interior.get(&(a, b)) {
                pts.extend_from_slice(int);
            } else if let Some(int) = self.face_interior.get(&(b, a)) {
                pts.extend(int.iter().rev());
            }
        }
        pts
    }

    /// HEC's `ValidateCell`: positive (CCW) area and no self-intersection.
    fn cell_valid(&self, c: usize) -> bool {
        let p = self.polygon_with_interiors(c);
        if geom::signed_area(&p) <= 0.0 {
            return false;
        }
        let n = p.len();
        for i in 0..n {
            for j in i + 2..n {
                if i == 0 && j == n - 1 {
                    continue;
                }
                // `Polyline.SelfIntersects` tests every ordered pair of
                // non-adjacent segments with the segment intersection test, whose
                // tolerance also rejects segments that nearly touch.
                let (a, b, c, d) = (p[i], p[(i + 1) % n], p[j], p[(j + 1) % n]);
                if seg_intersection(a, b, c, d).is_some() || seg_intersection(c, d, a, b).is_some()
                {
                    return false;
                }
            }
        }
        true
    }

    /// HEC's `SplitExternalCellMaintainIndexing`, repeated per cell.
    pub(crate) fn split_perimeter(&mut self, threshold: f64, stats: &mut ConstructionStats) {
        for c in 0..self.rings.len() {
            let r = &self.rings[c];
            let has = (0..r.len()).any(|i| {
                let (a, b) = (r[i], r[(i + 1) % r.len()]);
                self.perim[a as usize]
                    && self.perim[b as usize]
                    && self
                        .perim_edges
                        .get(&(c as u32, a, b))
                        .is_some_and(|v| !v.is_empty())
            });
            if !has {
                continue;
            }
            let true_area = geom::signed_area(&self.polygon_with_interiors(c)).abs();
            loop {
                let r = self.rings[c].clone();
                let n = r.len();
                if n >= 8 {
                    break;
                }
                let base: Vec<Point> = r.iter().map(|&v| self.nodes[v as usize]).collect();
                let mut a0 = geom::signed_area(&base).abs();
                if a0 == 0.0 {
                    a0 = 1e-15;
                }
                // A degenerate cell (fewer than three facepoints) is always split.
                let degenerate = n < 3 || a0 <= 1e-15;
                if !degenerate && true_area / a0 < threshold {
                    break;
                }
                // HEC builds one candidate list and keeps each face's last
                // trial point in it while it tries the next face.
                let mut pts = base.clone();
                pts.push(base[0]);
                let mut best: Option<(f64, usize, usize)> = None;
                for k in 0..n {
                    let (a, b) = (r[k], r[(k + 1) % n]);
                    let Some(int) = self.perim_edges.get(&(c as u32, a, b)) else {
                        continue;
                    };
                    if int.is_empty() {
                        continue;
                    }
                    let at = (k + 1) % n;
                    pts.insert(at, [0.0, 0.0]);
                    for (j, &q) in int.iter().enumerate() {
                        pts[at] = q;
                        if at == 0 {
                            let last = pts.len() - 1;
                            pts[last] = pts[0];
                        }
                        let area = geom::signed_area(&pts).abs();
                        if best.is_none_or(|b| area > b.0) {
                            best = Some((area, k, j));
                        }
                    }
                }
                let Some((area, k, j)) = best else {
                    break;
                };
                if !degenerate && area / a0 < threshold {
                    break;
                }
                let (a, b) = (r[k], r[(k + 1) % n]);
                let cu = c as u32;
                let int = self
                    .perim_edges
                    .remove(&(cu, a, b))
                    .expect("perimeter edge");
                let q = int[j];
                self.nodes.push(q);
                self.alive.push(true);
                self.perim.push(true);
                let qn = (self.nodes.len() - 1) as u32;
                self.rings[c].insert(k + 1, qn);
                if let Some(lg) = &mut self.ledger {
                    lg.split(cu, a, b, qn);
                }
                self.perim_edges.insert((cu, a, qn), int[..j].to_vec());
                self.perim_edges.insert((cu, qn, b), int[j + 1..].to_vec());
                stats.perimeter_splits += 1;
            }
        }
    }

    /// Rings of `cells` with `from` facepoints shown at `to`, consecutive
    /// duplicates (a collapsed face) removed.
    fn rings_convex(&self, cells: &[u32], from: &[u32], to: Point) -> bool {
        cells.iter().all(|&c| {
            let r = &self.rings[c as usize];
            let mut pts: Vec<Point> = Vec::with_capacity(r.len());
            let mut prev_moved = false;
            for &v in r {
                let moved = from.contains(&v);
                if moved && prev_moved {
                    continue;
                }
                pts.push(if moved { to } else { self.nodes[v as usize] });
                prev_moved = moved;
            }
            if pts.len() > 1 && from.contains(&r[0]) && from.contains(&r[r.len() - 1]) {
                pts.pop();
            }
            convex_enough(&pts)
        })
    }

    /// Merge facepoint `m` into `l` at `pos`.
    fn collapse(&mut self, l: u32, m: u32, pos: Point, nc: &mut NodeCells) {
        if let Some(lg) = &mut self.ledger {
            lg.collapse(l, m);
        }
        self.nodes[l as usize] = pos;
        self.alive[m as usize] = false;
        self.perim[l as usize] = self.perim[l as usize] || self.perim[m as usize];
        let cells = nc.take(m);
        for &c in &cells {
            let r = &mut self.rings[c as usize];
            for v in r.iter_mut() {
                if *v == m {
                    *v = l;
                }
            }
            let n = r.len();
            let mut keep: Vec<u32> = (0..n)
                .filter(|&i| r[i] != r[(i + 1) % n])
                .map(|i| r[i])
                .collect();
            if keep.is_empty() {
                keep.push(l);
            }
            *r = keep;
            nc.add_unique(l, c);
        }
        let rekey = |map: &mut HashMap<(u32, u32), Vec<Point>>| {
            let keys: Vec<(u32, u32)> = map
                .keys()
                .filter(|k| k.0 == m || k.1 == m)
                .copied()
                .collect();
            for k in keys {
                let v = map.remove(&k).expect("key");
                let nk = (
                    if k.0 == m { l } else { k.0 },
                    if k.1 == m { l } else { k.1 },
                );
                if nk.0 != nk.1 {
                    map.insert(nk, v);
                }
            }
        };
        let keys: Vec<(u32, u32, u32)> = self
            .perim_edges
            .keys()
            .filter(|k| k.1 == m || k.2 == m)
            .copied()
            .collect();
        for k in keys {
            let v = self.perim_edges.remove(&k).expect("key");
            let nk = (
                k.0,
                if k.1 == m { l } else { k.1 },
                if k.2 == m { l } else { k.2 },
            );
            if nk.1 != nk.2 {
                self.perim_edges.insert(nk, v);
            }
        }
        rekey(&mut self.face_interior);
    }

    /// Facepoints joined to `v` by a face, in ring order of `v`'s cells.
    fn neighbours(&self, v: u32, nc: &NodeCells) -> Vec<u32> {
        let mut out = Vec::new();
        for &c in nc.cells(v) {
            let r = &self.rings[c as usize];
            let n = r.len();
            if let Some(i) = r.iter().position(|&x| x == v) {
                for w in [r[(i + 1) % n], r[(i + n - 1) % n]] {
                    if w != v && !out.contains(&w) {
                        out.push(w);
                    }
                }
            }
        }
        out
    }

    /// Breakline magnetization; returns the moved facepoints' `(part, segment)`
    /// and the second line of crossings they were moved to.
    #[allow(clippy::type_complexity)]
    pub(crate) fn magnetize(
        &mut self,
        lines: &Lines,
        stats: &mut ConstructionStats,
    ) -> (HashMap<u32, (usize, usize)>, HashMap<u32, (usize, usize)>) {
        let mut moved: HashMap<u32, (usize, usize)> = HashMap::default();
        let mut second: HashMap<u32, (usize, usize)> = HashMap::default();
        let mut nc = self.node_cells();
        let order = self.creation_order();
        // Exact parallel pre-filter: mark every alive interior facepoint whose
        // initial shortest-face bounding box meets any enforced line segment.
        // Invariant: a vertex with `candidate[v] == false` can only become
        // eligible after an earlier move/collapse changes `nodes[v]`, its
        // neighbour set, or a neighbour's position. A simple move reactivates
        // the vertices of the moved node's incident rings, and a collapse
        // reactivates the surviving vertices of both endpoints' incident rings.
        let mut candidate: Vec<bool> = crate::par::map(self.nodes.len(), 4096, |vi| {
            if !self.alive[vi] || self.perim[vi] {
                return false;
            }
            let v = vi as u32;
            let p = self.nodes[vi];
            let mut shortest = f32::MAX;
            let mut has_nb = false;
            for &c in nc.cells(v) {
                let r = &self.rings[c as usize];
                let n = r.len();
                if let Some(i) = r.iter().position(|&x| x == v) {
                    for w in [r[(i + 1) % n], r[(i + n - 1) % n]] {
                        if w != v {
                            has_nb = true;
                            shortest = shortest.min(len_f32(p, self.nodes[w as usize]));
                        }
                    }
                }
            }
            if !has_nb {
                return false;
            }
            let s = shortest as f64;
            lines.any_segment_in([p[0] - s, p[1] - s, p[0] + s, p[1] + s])
        });
        for l in order {
            let li = l as usize;
            if !candidate[li] || !self.alive[li] || self.perim[li] || moved.contains_key(&l) {
                continue;
            }
            let mut nb = self.neighbours(l, &nc);
            // The search radius below is at most the shortest face (a minimum,
            // the same in any neighbour order), so with no line segment in
            // that wider box no segment can be found and nothing moves.
            if !nb.is_empty() {
                let p = self.nodes[li];
                let shortest = nb
                    .iter()
                    .map(|&w| len_f32(p, self.nodes[w as usize]))
                    .fold(f32::MAX, f32::min) as f64;
                let wide = [
                    p[0] - shortest,
                    p[1] - shortest,
                    p[0] + shortest,
                    p[1] + shortest,
                ];
                if !lines.any_segment_in(wide) {
                    continue;
                }
            }
            // HEC scans the facepoint's faces in its own list order, which
            // decides ties for the shortest face.
            if let Some(ord) = self.ledger.as_ref().and_then(|lg| lg.neighbour_nodes(l)) {
                let mut a = ord.clone();
                let mut b = nb.clone();
                a.sort_unstable();
                b.sort_unstable();
                if a == b {
                    nb = ord;
                }
            }
            if nb.is_empty() {
                continue;
            }
            let p = self.nodes[li];
            let lens: Vec<f32> = nb
                .iter()
                .map(|&w| len_f32(p, self.nodes[w as usize]))
                .collect();
            let (mut min_len, mut min_nb) = (f32::MAX, nb[0]);
            for (&w, &x) in nb.iter().zip(&lens) {
                if x < min_len {
                    min_len = x;
                    min_nb = w;
                }
            }
            let avg = lens.iter().sum::<f32>() / lens.len() as f32;
            let r = (min_len as f64).min(avg as f64 * 0.5) as f32;
            let half = (r * 2.0) as f64 * 0.5;
            let bx = [p[0] - half, p[1] - half, p[0] + half, p[1] + half];
            let mut best = f64::MAX;
            let mut hit: Option<((usize, usize), Point)> = None;
            for i in lines.segments_in(bx) {
                let (part, k, a, b) = lines.segs[i];
                let (d, _) = seg_nearest(a, b, p);
                let d = d as f32 as f64;
                if d < best {
                    best = d;
                    hit = Some(((part, k), tin_geometry::nearest_point(self.arith, a, b, p)));
                }
            }
            let Some((mut tuple, mut target)) = hit else {
                continue;
            };
            if best >= r as f64 {
                continue;
            }
            let mut tuple2 = None;
            let mut best_x = f64::MAX;
            let mut cross: Option<Crossing> = None;
            for i in lines.crossings_in(bx) {
                let (q, ta, tb) = lines.crossings[i];
                if ta.0 == tuple.0 || tb.0 == tuple.0 {
                    let d = geom::distance(q, target);
                    if d < best_x {
                        best_x = d;
                        cross = Some((q, ta, tb));
                    }
                }
            }
            if let Some((q, ta, tb)) = cross
                && best_x < r as f64
            {
                target = q;
                tuple = ta;
                tuple2 = Some(tb);
            }
            let cells = nc.cells(l).to_vec();
            if self.rings_convex(&cells, &[l], target) {
                self.nodes[li] = target;
                // A repeated vertex in a ring can make the first-occurrence
                // neighbour relation asymmetric after an earlier collapse.
                for &c in &cells {
                    for &w in &self.rings[c as usize] {
                        candidate[w as usize] = true;
                    }
                }
                moved.insert(l, tuple);
                if let Some(t2) = tuple2 {
                    second.insert(l, t2);
                    stats.magnetized_to_crossing += 1;
                }
                stats.magnetized += 1;
                continue;
            }
            // Move with a collapse of the shortest face.
            let m = min_nb;
            let mi = m as usize;
            if self.perim[mi] || !self.alive[mi] {
                stats.magnetize_refused += 1;
                continue;
            }
            let m_cells = nc.cells(m);
            let mut around = cells.clone();
            for &c in m_cells {
                if !around.contains(&c) {
                    around.push(c);
                }
            }
            if !self.rings_convex(&around, &[l, m], target) {
                stats.magnetize_refused += 1;
                continue;
            }
            // The two cells sharing the face l-m.
            let shared: Vec<u32> = cells
                .iter()
                .copied()
                .filter(|c| m_cells.contains(c))
                .collect();
            if shared.len() != 2 {
                stats.magnetize_refused += 1;
                continue;
            }
            let sd = geom::distance(
                self.seeds[shared[0] as usize],
                self.seeds[shared[1] as usize],
            );
            if geom::distance(self.nodes[li], self.nodes[mi]) >= sd * 0.4_f32 as f64 {
                stats.magnetize_refused += 1;
                continue;
            }
            let slot_m = self.ledger.as_ref().and_then(|lg| lg.slot(m));
            self.collapse(l, m, target, &mut nc);
            for &c in &around {
                for &w in &self.rings[c as usize] {
                    candidate[w as usize] = true;
                }
            }
            moved.insert(l, tuple);
            if let Some(t2) = tuple2 {
                second.insert(l, t2);
                stats.magnetized_to_crossing += 1;
            } else if slot_m.is_some()
                && self.ledger.as_ref().and_then(|lg| lg.slot(l)) == slot_m
                && let Some(&t2) = second.get(&m)
            {
                // HEC keys both maps by facepoint index and the merged
                // facepoint keeps the face's `A` index. When that is `m`'s,
                // `m`'s crossing label stays in place unless overwritten.
                second.insert(l, t2);
            }
            stats.magnetized += 1;
            stats.magnetized_with_collapse += 1;
        }
        (moved, second)
    }

    /// HEC's `EnforceInternalPoints`. HEC visits faces in its face order and
    /// reads each face from its `A` facepoint to its `B` facepoint; both
    /// decide which line's second label is tried and which cells are
    /// validated first. Without HEC's numbering, faces are visited by the
    /// lower cell's ring.
    pub(crate) fn enforce_internal_points(
        &mut self,
        lines: &Lines,
        moved: &HashMap<u32, (usize, usize)>,
        second: &HashMap<u32, (usize, usize)>,
        stats: &mut ConstructionStats,
    ) {
        let faces: Vec<(u32, u32, u32, u32)> =
            match self.ledger.as_ref().filter(|lg| lg.broken.is_none()) {
                Some(lg) => lg.interior_faces(),
                None => {
                    let owner = self.edge_owner();
                    let mut done: HashSet<(u32, u32)> = HashSet::default();
                    let mut out = Vec::new();
                    for (c, r) in self.rings.iter().enumerate() {
                        let n = r.len();
                        for i in 0..n {
                            let (a, b) = (r[i], r[(i + 1) % n]);
                            let Some(&d) = owner.get(&(b, a)) else {
                                continue;
                            };
                            if d == c as u32 || !done.insert((a.min(b), a.max(b))) {
                                continue;
                            }
                            out.push((a, b, c as u32, d));
                        }
                    }
                    out
                }
            };
        for (a, b, c, d) in faces {
            let (Some(&ta0), Some(&tb0)) = (moved.get(&a), moved.get(&b)) else {
                continue;
            };
            let (mut ta, mut tb) = (ta0, tb0);
            if ta.0 != tb.0 {
                if let Some(&t3) = second.get(&a) {
                    if t3.0 != tb.0 {
                        continue;
                    }
                    ta = t3;
                } else if let Some(&t4) = second.get(&b) {
                    if t4.0 != ta.0 {
                        continue;
                    }
                    tb = t4;
                } else {
                    continue;
                }
            }
            if ta.1 == tb.1 {
                continue;
            }
            let part = &lines.parts[ta.0];
            let (lo, hi) = (ta.1.min(tb.1), ta.1.max(tb.1));
            let mut pts: Vec<Point> = (lo..hi)
                .filter(|&j| j + 1 < part.len())
                .filter(|&j| geom::distance(part[j], part[j + 1]) >= 1e-6)
                .map(|j| part[j + 1])
                .collect();
            if ta.1 > tb.1 {
                pts.reverse();
            }
            if pts
                .first()
                .is_some_and(|q| geom::distance(*q, self.nodes[a as usize]) < 1e-6)
            {
                pts.remove(0);
            }
            if pts
                .last()
                .is_some_and(|q| geom::distance(*q, self.nodes[b as usize]) < 1e-6)
            {
                pts.pop();
            }
            if !pts.is_empty() {
                self.face_interior.remove(&(b, a));
                self.face_interior.insert((a, b), pts);
                // HEC drops the points when either cell would self-intersect
                // or lose positive area (`ValidateCell`).
                if self.cell_valid(c as usize) && self.cell_valid(d as usize) {
                    stats.internal_point_faces += 1;
                } else {
                    self.face_interior.remove(&(a, b));
                    stats.internal_points_dropped += 1;
                }
            }
        }
    }

    /// HEC's collapse passes (GetAllCollapsibleFaces + CollapseFaces).
    pub(crate) fn collapse_passes(&mut self, ratio: f64, stats: &mut ConstructionStats) {
        if ratio <= 0.0 {
            return;
        }
        let mut nc: Option<NodeCells> = None;
        for _ in 0..8 {
            // A contraction can give multiple ledger faces the same endpoints
            // without breaking the ledger. Rebuild from the current rings so
            // reverse-edge lookup sees the last non-perimeter owner, as in the
            // serial pass. The ledger still supplies the first matching slot
            // for a candidate's endpoints, which need not be its own slot.
            let owner = self.edge_owner();
            let mut faces: Vec<(u32, u32, u32, u32)> =
                crate::par::map_ranges(self.rings.len(), 4096, |range| {
                    let mut out = Vec::new();
                    for c in range {
                        let r = &self.rings[c];
                        if r.len() <= 3 {
                            continue;
                        }
                        let cu = c as u32;
                        for (i, &a) in r.iter().enumerate() {
                            let b = r[(i + 1) % r.len()];
                            if let Some(&d) = owner.get(&(b, a))
                                && cu < d
                                && self.rings[d as usize].len() > 3
                            {
                                // The serial collapse rounds the completed distances,
                                // unlike magnetize's single-precision component math.
                                let len =
                                    geom::distance(self.nodes[a as usize], self.nodes[b as usize])
                                        as f32;
                                let sd =
                                    geom::distance(self.seeds[c], self.seeds[d as usize]) as f32;
                                if (len as f64) < sd as f64 * ratio {
                                    out.push((a, b, cu, d));
                                }
                            }
                        }
                    }
                    out
                })
                .into_iter()
                .flatten()
                .collect();
            // No geometry changes during enumeration, filtering or picking.
            // Ordered chunks preserve (cell, ring position), and the stable
            // sort preserves that order for equal keys. Replay the same picks
            // serially before rebuilding ownership for the next pass.
            match (&self.ledger, &self.order) {
                (Some(lg), _) if lg.broken.is_none() => faces
                    .sort_by_cached_key(|f| (lg.face_slot(f.0, f.1).unwrap_or(u32::MAX), f.2, f.3)),
                (_, Some(o)) => faces.sort_by_cached_key(|f| (o.face_key(f.2, f.3), f.2, f.3)),
                _ => faces.sort_by_key(|f| (f.2, f.3)),
            }
            let mut cell_used: HashSet<u32> = HashSet::default();
            let mut node_used: HashSet<u32> = HashSet::default();
            let mut pick: Vec<(u32, u32)> = Vec::new();
            let mut again = false;
            for &(a, b, c, d) in &faces {
                if cell_used.contains(&c)
                    || cell_used.contains(&d)
                    || node_used.contains(&a)
                    || node_used.contains(&b)
                {
                    again = true;
                    continue;
                }
                cell_used.insert(c);
                cell_used.insert(d);
                node_used.insert(a);
                node_used.insert(b);
                pick.push((a, b));
            }
            if pick.is_empty() {
                break;
            }
            let nc_ref = nc.get_or_insert_with(|| self.node_cells());
            stats.collapse_passes += 1;
            for (a, b) in pick {
                let (pa, pb) = (self.nodes[a as usize], self.nodes[b as usize]);
                let pos = if self.perim[a as usize] {
                    pa
                } else if self.perim[b as usize] {
                    pb
                } else {
                    tin_geometry::midpoint(self.arith, pa, pb)
                };
                self.collapse(a, b, pos, nc_ref);
                stats.collapsed_faces += 1;
            }
            if !again {
                break;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn convexity_rule() {
        let sq = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
        assert!(convex_enough(&sq));
        let mut cw = sq;
        cw.reverse();
        assert!(!convex_enough(&cw));
        // A 175-degree vertex fails, 160 degrees passes.
        let flat = [
            [0.0, 0.0],
            [1.0, 0.0],
            [2.0, 0.0437],
            [2.0, 1.0],
            [0.0, 1.0],
        ];
        assert!(!convex_enough(&flat));
        let bent = [[0.0, 0.0], [1.0, -0.18], [2.0, 0.0], [2.0, 1.0], [0.0, 1.0]];
        assert!(convex_enough(&bent));
        assert!(!convex_enough(&sq[..2]));
    }

    #[test]
    fn crossings_skip_adjacent_segments() {
        let parts = vec![
            vec![[0.0, 0.0], [10.0, 0.0], [10.0, 10.0]],
            vec![[5.0, -5.0], [5.0, 5.0]],
        ];
        let l = Lines::new(&parts, 4.0, None, TinArithmetic::Double);
        assert_eq!(l.crossing_count(), 1);
        assert_eq!(l.crossings[0].0, [5.0, 0.0]);
        assert_eq!((l.crossings[0].1, l.crossings[0].2), ((0, 0), (1, 0)));
    }

    #[test]
    fn touching_and_nearly_touching_segments_cross() {
        // Both segments end at (10, 0): HEC counts it (t1 = t2 = 1).
        let parts = vec![
            vec![[0.0, 0.0], [10.0, 0.0]],
            vec![[10.0, 10.0], [10.0, 0.0]],
        ];
        let l = Lines::new(&parts, 4.0, None, TinArithmetic::Double);
        assert_eq!(l.crossing_count(), 1);
        assert_eq!(l.crossings[0].0, [10.0, 0.0]);
        // One segment's end is the other's start: not a crossing.
        let parts = vec![
            vec![[0.0, 0.0], [10.0, 0.0]],
            vec![[10.0, 0.0], [10.0, 10.0]],
        ];
        assert_eq!(
            Lines::new(&parts, 4.0, None, TinArithmetic::Double).crossing_count(),
            0
        );
        // A miss by 5e-8 of the segment length (and within 1e-6 of its box)
        // crosses, at the unclamped point.
        let parts = vec![
            vec![[0.0, 0.0], [10.0, 0.0]],
            vec![[10.0000005, -5.0], [10.0000005, 5.0]],
        ];
        let l = Lines::new(&parts, 4.0, None, TinArithmetic::Double);
        assert_eq!(l.crossing_count(), 1);
        assert!((l.crossings[0].0[0] - 10.0000005).abs() < 1e-12);
        // Beyond 1e-6 of the bounding box it does not.
        let parts = vec![
            vec![[0.0, 0.0], [10.0, 0.0]],
            vec![[10.000002, -5.0], [10.000002, 5.0]],
        ];
        assert_eq!(
            Lines::new(&parts, 4.0, None, TinArithmetic::Double).crossing_count(),
            0
        );
    }

    #[test]
    fn crossing_after_one_point_part_is_labelled_with_the_empty_part() {
        // Parts 1 and 2 both start at global segment 1; .NET's binary search
        // over [0, 1, 1] finds index 1, the one-point part.
        let parts = vec![
            vec![[0.0, 0.0], [10.0, 0.0]],
            vec![[50.0, 50.0]],
            vec![[5.0, -5.0], [5.0, 5.0]],
        ];
        let l = Lines::new(&parts, 4.0, None, TinArithmetic::Double);
        assert_eq!(l.crossing_count(), 1);
        assert_eq!((l.crossings[0].1, l.crossings[0].2), ((0, 0), (1, 0)));
        assert_eq!(hec_part_of(&[0, 1, 1], 1), 1);
        assert_eq!(hec_part_of(&[0, 1, 1], 2), 2);
        assert_eq!(hec_part_of(&[0, 3, 5], 4), 1);
    }

    #[test]
    fn empty_part_shifts_later_part_starts_back_one_segment() {
        // HEC-RAS 7.0.1 keeps a breakline with no vertices (`BreakLine
        // Polyline= 0`) as a part of `points - 1 = -1` segments (DMF4's Road
        // 162-164, 15 / 15 tables). Part starts are [0, 1, 0, 2] instead of
        // [0, 1, 1, 3]: the crossing of part 2's second segment (global 2)
        // with part 3 (global 3) is labelled (3, 0) / (3, 1), neighbours of
        // one part, so it is not a crossing.
        let parts = vec![
            vec![[100.0, 100.0], [110.0, 100.0]],
            vec![],
            vec![[0.0, 10.0], [10.0, 10.0], [10.0, 20.0]],
            vec![[5.0, 15.0], [15.0, 15.0]],
        ];
        let l = Lines::new(&parts, 4.0, None, TinArithmetic::Double);
        assert_eq!(l.crossing_count(), 0);
        assert_eq!(hec_part_of(&[0, 1, 0, 2], 2), 3);
        assert_eq!(hec_part_of(&[0, 1, 0, 2], 3), 3);
        // Without the empty part the same lines cross once.
        let parts = [parts[0].clone(), parts[2].clone(), parts[3].clone()];
        let l = Lines::new(&parts, 4.0, None, TinArithmetic::Double);
        assert_eq!(l.crossing_count(), 1);
        assert_eq!((l.crossings[0].1, l.crossings[0].2), ((1, 1), (2, 0)));
    }

    #[test]
    fn crossing_candidates_come_from_whole_bins() {
        // A 1000 x 1000 extent has 64 x 64 bins of 15.78 ft from x = -5: a
        // crossing 6 ft outside a 2 ft query box but in the same bin is a
        // candidate.
        let parts = vec![vec![[0.0, 0.0], [20.0, 0.0]], vec![[2.0, -5.0], [2.0, 5.0]]];
        let l = Lines::new(
            &parts,
            4.0,
            Some([0.0, -500.0, 1000.0, 500.0]),
            TinArithmetic::Double,
        );
        let b = [8.0, -1.0, 10.0, 1.0];
        assert_eq!(l.crossing_count(), 1);
        let bins = l.hec_bins.as_ref().unwrap().0;
        assert_eq!((bins.rows, bins.cols, bins.min_x), (64, 64, -5.0));
        assert_eq!(l.crossings_in(b), vec![0]);
        assert!(
            Lines::new(&parts, 4.0, None, TinArithmetic::Double)
                .crossings_in(b)
                .is_empty()
        );
    }

    #[test]
    fn crossings_skip_spikes_and_accept_hec_tolerance() {
        // P -> Q -> P -> R: the first and third segments share P with the
        // reversed middle segment between them; HEC does not count that.
        let (p, q, r) = ([0.0, 0.0], [10.0, 0.0], [0.0, 10.0]);
        let spike = Lines::new(&[vec![p, q, p, r]], 4.0, None, TinArithmetic::Double);
        assert_eq!(spike.crossing_count(), 0);
        // A T-junction that stops 1e-7 short of the other line (within HEC's
        // 1e-6 parameter tolerance) is a crossing, at the unclamped point.
        let parts = vec![
            vec![[0.0, 0.0], [10.0, 0.0]],
            vec![[5.0, 10.0], [5.0, 1e-6]],
        ];
        let l = Lines::new(&parts, 4.0, None, TinArithmetic::Double);
        assert_eq!(l.crossing_count(), 1);
        assert_eq!(l.crossings[0].0, [5.0, 0.0]);
        assert_eq!(l.thread_dependent(), 0);
    }

    #[test]
    fn nearest_point_on_segment() {
        let (d, q) = seg_nearest([0.0, 0.0], [10.0, 0.0], [3.0, 4.0]);
        assert_eq!((d, q), (4.0, [3.0, 0.0]));
        let (d, q) = seg_nearest([0.0, 0.0], [10.0, 0.0], [-3.0, 4.0]);
        assert_eq!((d, q), (5.0, [0.0, 0.0]));
    }

    #[test]
    fn rank2_hec_pipeline_matches_at_two_thread_budgets() {
        // Small end-to-end perturbed grid with diagonal breaklines.
        let mut seeds = Vec::new();
        for j in 0..8 {
            for i in 0..8 {
                let jx = if (i + j) % 3 == 0 { 0.35 } else { -0.2 };
                let jy = if (i * 2 + j) % 5 == 0 { 0.4 } else { -0.15 };
                seeds.push([10.0 * i as f64 + 5.0 + jx, 10.0 * j as f64 + 5.0 + jy]);
            }
        }
        let per = vec![[0.0, 0.0], [80.0, 0.0], [80.0, 80.0], [0.0, 80.0]];
        let lines = vec![
            vec![[10.0, 12.0], [70.0, 68.0]],
            vec![[12.0, 68.0], [68.0, 12.0]],
        ];
        let opts = super::super::LegacyOptions {
            short_face_rel: 0.15,
            hec_host: super::super::TargetHost::RasMapper,
            ..Default::default()
        };
        let m1 = crate::par::with_threads(1, || {
            super::super::generate_with_lines(&seeds, &per, &lines, &opts).unwrap()
        });
        let m8 = crate::par::with_threads(8, || {
            super::super::generate_with_lines(&seeds, &per, &lines, &opts).unwrap()
        });
        assert_eq!(m1.topology, m8.topology);
        assert_eq!(m1.layout, m8.layout);
        assert_eq!(m1.stats.hec, m8.stats.hec);
        assert!(m1.stats.hec.magnetized > 0);
        assert!(m1.stats.hec.hec_numbering);
    }

    const PROBE_NODES: [Point; 10] = [
        [0.0, 0.0],
        [0.02, 0.0],
        [0.0, 1.0],
        [0.013, 0.2],
        [0.006, 0.4],
        [0.003, 0.2],
        [0.003, 0.7],
        [-2.0, -1.0],
        [2.0, -1.0],
        [0.0, 3.0],
    ];
    const PROBE_SEEDS: [Point; 6] = [
        [0.0, 0.0],
        [1.0, 0.0],
        [20.0, 0.0],
        [10.0, 0.0],
        [1.1, 0.0],
        [20.1, 0.0],
    ];

    // Each group has the review topology: contracting 0-1 makes several
    // interior faces share endpoints. Groups have disjoint node and cell IDs.
    fn collapse_probe(seeds: &[Point], nodes: Vec<Point>) -> Stage<'_> {
        let mut rings = Vec::new();
        let mut perim_edges = HashMap::default();
        let mut perim = vec![false; nodes.len()];
        for group in 0..(nodes.len() / 10) as u32 {
            let node = group * 10;
            let cell = group * 6;
            rings.extend(
                [
                    &[0, 1, 3, 4, 5][..],
                    &[1, 2, 6, 4, 3],
                    &[2, 0, 5, 4, 6],
                    &[1, 0, 7, 8],
                    &[2, 1, 8, 9],
                    &[0, 2, 9, 7],
                ]
                .map(|ring| ring.iter().map(|v| node + v).collect::<Vec<_>>()),
            );
            for (c, a, b) in [(3, 7, 8), (4, 8, 9), (5, 9, 7)] {
                perim_edges.insert((cell + c, node + a, node + b), Vec::new());
                perim[(node + a) as usize] = true;
            }
        }
        let mut stage = Stage {
            seeds,
            alive: vec![true; nodes.len()],
            nodes,
            perim,
            rings,
            perim_edges,
            face_interior: HashMap::default(),
            order: None,
            ledger: None,
            perimeter: Vec::new(),
            perimeter_next: Vec::new(),
            perimeter_diag: 0.0,
            arith: TinArithmetic::Double,
        };
        let order = TinOrder {
            init_rank: (0..seeds.len() as u32).collect(),
            fans: Default::default(),
            offset: [0.0; 2],
            tin: Default::default(),
        };
        stage.ledger = Some(Ledger::new(&stage.rings, &order, |c, a, b| {
            stage.perim_edges.contains_key(&(c, a, b))
        }));
        let mut nc = stage.node_cells();
        for group in 0..(stage.nodes.len() / 10) as u32 {
            stage.collapse(group * 10, group * 10 + 1, [0.01, 0.0], &mut nc);
        }
        assert!(stage.ledger.as_ref().unwrap().broken.is_none());
        stage
    }

    // Selection and pass control from #106 (7cf340f). Share only the
    // contraction primitive so this catches changes in candidate enumeration,
    // ordering, and replay, even when the ledger says it is unbroken.
    fn parent_collapse_passes(stage: &mut Stage<'_>, ratio: f64, stats: &mut ConstructionStats) {
        if ratio <= 0.0 {
            return;
        }
        let mut nc = stage.node_cells();
        for _ in 0..8 {
            // Model the parent's CSR lookup independently: it returns the
            // last non-perimeter occurrence of each directed edge.
            let mut owner: HashMap<(u32, u32), u32> = HashMap::default();
            for (c, ring) in stage.rings.iter().enumerate() {
                for (i, &a) in ring.iter().enumerate() {
                    let b = ring[(i + 1) % ring.len()];
                    if !stage.perim_edges.contains_key(&(c as u32, a, b)) {
                        owner.insert((a, b), c as u32);
                    }
                }
            }
            // Only faces short enough to collapse can be picked: filtering
            // them before the (stable) sort keeps their relative order, and
            // the scan below reads nothing the filter would change.
            let short = |a: u32, b: u32, c: u32, d: u32| {
                let len = geom::distance(stage.nodes[a as usize], stage.nodes[b as usize]) as f32;
                let sd = geom::distance(stage.seeds[c as usize], stage.seeds[d as usize]) as f32;
                (len as f64) < sd as f64 * ratio
                    && stage.rings[c as usize].len() > 3
                    && stage.rings[d as usize].len() > 3
            };
            let mut faces: Vec<(u32, u32, u32, u32)> = Vec::new();
            for (c, r) in stage.rings.iter().enumerate() {
                let n = r.len();
                for i in 0..n {
                    let (a, b) = (r[i], r[(i + 1) % n]);
                    if let Some(&d) = owner.get(&(b, a))
                        && (c as u32) < d
                        && short(a, b, c as u32, d)
                    {
                        faces.push((a, b, c as u32, d));
                    }
                }
            }
            match (&stage.ledger, &stage.order) {
                // `sort_by_cached_key` is stable, like `sort_by_key`, and
                // computes each key once.
                (Some(lg), _) if lg.broken.is_none() => faces
                    .sort_by_cached_key(|f| (lg.face_slot(f.0, f.1).unwrap_or(u32::MAX), f.2, f.3)),
                (_, Some(o)) => faces.sort_by_cached_key(|f| (o.face_key(f.2, f.3), f.2, f.3)),
                _ => faces.sort_by_key(|f| (f.2, f.3)),
            }
            let mut cell_used: HashSet<u32> = HashSet::default();
            let mut node_used: HashSet<u32> = HashSet::default();
            let mut pick: Vec<(u32, u32)> = Vec::new();
            let mut again = false;
            for &(a, b, c, d) in &faces {
                let len = geom::distance(stage.nodes[a as usize], stage.nodes[b as usize]) as f32;
                let sd = geom::distance(stage.seeds[c as usize], stage.seeds[d as usize]) as f32;
                if !((len as f64) < sd as f64 * ratio
                    && stage.rings[c as usize].len() > 3
                    && stage.rings[d as usize].len() > 3)
                {
                    continue;
                }
                if cell_used.contains(&c)
                    || cell_used.contains(&d)
                    || node_used.contains(&a)
                    || node_used.contains(&b)
                {
                    again = true;
                    continue;
                }
                cell_used.insert(c);
                cell_used.insert(d);
                node_used.insert(a);
                node_used.insert(b);
                pick.push((a, b));
            }
            if pick.is_empty() {
                break;
            }
            stats.collapse_passes += 1;
            for (a, b) in pick {
                let (pa, pb) = (stage.nodes[a as usize], stage.nodes[b as usize]);
                let pos = if stage.perim[a as usize] {
                    pa
                } else if stage.perim[b as usize] {
                    pb
                } else {
                    tin_geometry::midpoint(stage.arith, pa, pb)
                };
                stage.collapse(a, b, pos, &mut nc);
                stats.collapsed_faces += 1;
            }
            if !again {
                break;
            }
        }
    }

    fn check_collapse_probe(
        seeds: &[Point],
        nodes: Vec<Point>,
        ratio: f64,
        threads: usize,
        context: impl std::fmt::Debug,
    ) -> (Stage<'_>, ConstructionStats) {
        let mut expected = collapse_probe(seeds, nodes.clone());
        let mut actual = collapse_probe(seeds, nodes);
        let mut serial_stats = ConstructionStats::default();
        let mut actual_stats = ConstructionStats::default();
        parent_collapse_passes(&mut expected, ratio, &mut serial_stats);
        crate::par::with_threads(threads, || actual.collapse_passes(ratio, &mut actual_stats));
        assert_eq!(actual_stats, serial_stats, "{context:?}");
        assert_eq!(actual.rings, expected.rings, "{context:?}");
        assert!(
            actual
                .nodes
                .iter()
                .zip(&expected.nodes)
                .all(|(a, b)| a.map(f64::to_bits) == b.map(f64::to_bits)),
            "node coordinates differ for {context:?}"
        );
        assert_eq!(actual.alive, expected.alive, "{context:?}");
        assert_eq!(actual.perim, expected.perim, "{context:?}");
        assert_eq!(actual.perim_edges, expected.perim_edges, "{context:?}");
        assert_eq!(actual.face_interior, expected.face_interior, "{context:?}");
        assert_eq!(actual.ledger, expected.ledger, "{context:?}");
        (actual, actual_stats)
    }

    #[test]
    fn collapse_matches_parent_after_endpoint_collision() {
        let (actual, stats) =
            check_collapse_probe(&PROBE_SEEDS, PROBE_NODES.to_vec(), 0.1, 1, "review probe");
        assert_eq!(stats.collapsed_faces, 2);
        assert_eq!(actual.nodes[2], [0.005, 0.5]);
        assert_eq!(
            actual.rings,
            [
                vec![2, 3, 4],
                vec![2, 6, 4, 3],
                vec![2, 4, 6],
                vec![2, 7, 8],
                vec![2, 8, 9],
                vec![2, 9, 7],
            ]
        );
    }

    #[test]
    fn collapse_matches_parent_across_seeds_and_chunks() {
        fn jitter(state: &mut u64) -> f64 {
            *state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            ((*state >> 32) as f64 / u32::MAX as f64 - 0.5) * 0.02
        }
        let mut chained = 0;
        for seed in 0..256 {
            let mut state = seed;
            let nodes = PROBE_NODES.map(|p| p.map(|x| x + jitter(&mut state)));
            let seeds = PROBE_SEEDS.map(|p| p.map(|x| x + jitter(&mut state)));
            // Tune the ratio around the rounded length of candidate (2,0,4,5)
            // after the setup contraction. Include equality and both sides of
            // the threshold, plus the review ratio to keep chained passes.
            let distance = geom::distance(seeds[4], seeds[5]) as f32 as f64;
            let length = geom::distance(nodes[2], [0.01, 0.0]) as f32 as f64;
            let threshold = length / distance;
            let ratio = match seed % 4 {
                0 => 0.1,
                1 => threshold * (1.0 - 1e-12),
                2 => threshold,
                _ => threshold * (1.0 + 1e-12),
            };
            let (_, stats) = check_collapse_probe(&seeds, nodes.to_vec(), ratio, 1, seed);
            chained += usize::from(stats.collapse_passes > 1);
        }
        assert!(chained > 0);

        // 9,006 rings exceed the 4,096-ring grain. At two threads the
        // split at ring 4,503 bisects a group of six.
        let seeds = PROBE_SEEDS.repeat(1501);
        let nodes = PROBE_NODES.repeat(1501);
        for threads in [2, 3, 8] {
            let (_, stats) = check_collapse_probe(&seeds, nodes.clone(), 0.1, threads, threads);
            assert_eq!(stats.collapsed_faces, 3002);
        }
    }
}
