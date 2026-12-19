//! RAS Mapper 7.0.1 computation-point generation, reproduced and qualified against `GeomMesh.generate` runs
//! (see `docs/legacy-mesher.md`, "Seed generation (RAS Mapper 7.0.1)").
//!
//! 1. **Perimeter lattice**: first point `(min x + dx/2, max y - dy/2)`, rows top
//!    to bottom, kept inside the perimeter and not within
//!    `0.25 max(dx, dy) - 0.0001` of it.
//! 2. **Refinement regions**, in order: points inside the region (and the
//!    perimeter) are deleted, then the region's own lattice is added. RAS
//!    Mapper tests a candidate against the perimeter only until the first
//!    candidate passes (its flag is never reset); that is reproduced.
//! 3. **Enforced lines**: breaklines, then SA/2D connection centerlines (added
//!    as temporary breaklines by `GeomMesh.generate`), then region boundaries.
//!    Each is discretized at its near spacing (`s = L / ceil(L / near)`).
//!    Rows of offsets per side: `near/2`, `near_repeats` more at `+near`, then
//!    rows whose spacing doubles while it stays at or below the far spacing,
//!    each `0.75 x` the new spacing further out. Existing points within
//!    `last offset + 0.75 far` of the line (and inside its removal buffer) are
//!    deleted. Rows are generated across all lines (row 0 of every line, then
//!    row 1, ...), left side then right side, one point per chord of
//!    `factor` discretization steps at its perpendicular offset; the first row
//!    also gets a point before the first and after the last chord unless
//!    another line passes within `2 near` of that end. A point inside the
//!    perimeter's `near/4` edge buffer, or closer than
//!    `max(own, other) blanking distance` (`0.4 x` the row gap) to an earlier
//!    line point, is dropped.
//!
//! The protection radius only shields points from *inactive* lines, so it has
//! no effect when every line is regenerated, which is what
//! `GeomMesh.generate` does.

use super::point_clearing::{line_removal, region_removal};
use super::predicates::inside;
use super::ringindex::RingIndex;
use super::seeds::{Clearing, SeedError, SeedOrigin, SeedSet};
use crate::fxhash::{FxHashMap as HashMap, FxHashSet as HashSet};
use crate::geom::{self, Point};
use crate::settings::{LegacyMeshSettings, Source, perimeter_buffer};

#[derive(Clone, Copy, PartialEq)]
enum RelPos {
    Before,
    Between,
    After,
}

fn seg_dist(a: Point, b: Point, p: Point) -> (f64, RelPos) {
    let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
    let len = (dx * dx + dy * dy).sqrt();
    if len == 0.0 {
        return (geom::distance(a, p), RelPos::Between);
    }
    let proj = (dx * (p[0] - a[0]) + dy * (p[1] - a[1])) / len;
    if proj < 0.0 {
        return (geom::distance(a, p), RelPos::Before);
    }
    if proj > len {
        return (geom::distance(b, p), RelPos::After);
    }
    let da = geom::distance(a, p);
    let h = da * da - proj * proj;
    (if h > 0.0 { h.sqrt() } else { 0.0 }, RelPos::Between)
}

/// Inside Clipper's open-path offset of `line` by `d` with square joins:
/// butt ends, or square caps (`square_cap`) that extend `d` past each end.
fn in_clipper_buffer(line: &[Point], d: f64, square_cap: bool, p: Point) -> bool {
    let n = line.len();
    for (k, w) in line.windows(2).enumerate() {
        let (a, b) = (w[0], w[1]);
        let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
        let len = (dx * dx + dy * dy).sqrt();
        if len == 0.0 {
            continue;
        }
        let (ux, uy) = (dx / len, dy / len);
        let along = (p[0] - a[0]) * ux + (p[1] - a[1]) * uy;
        let lat = (-(p[0] - a[0]) * uy + (p[1] - a[1]) * ux).abs();
        let lo = if square_cap && k == 0 { -d } else { 0.0 };
        let hi = if square_cap && k + 2 == n {
            len + d
        } else {
            len
        };
        if along >= lo && along <= hi && lat < d {
            return true;
        }
        // Square join at interior vertex `b`: the corner is cut at `d` along
        // the outward bisector.
        if k + 2 < n {
            let c = line[k + 2];
            let (ex, ey) = (c[0] - b[0], c[1] - b[1]);
            let le = (ex * ex + ey * ey).sqrt();
            if le == 0.0 {
                continue;
            }
            let (vx, vy) = (ex / le, ey / le);
            let turn = ux * vy - uy * vx;
            // Outward normals on the convex side.
            let sgn = if turn > 0.0 { 1.0 } else { -1.0 };
            let n1 = [sgn * uy, -sgn * ux];
            let n2 = [sgn * vy, -sgn * vx];
            let q = [p[0] - b[0], p[1] - b[1]];
            let c1 = n1[0] * q[1] - n1[1] * q[0];
            let c2 = q[0] * n2[1] - q[1] * n2[0];
            let within = if n1[0] * n2[1] - n1[1] * n2[0] >= 0.0 {
                c1 >= 0.0 && c2 >= 0.0
            } else {
                c1 <= 0.0 && c2 <= 0.0
            };
            let bis = [n1[0] + n2[0], n1[1] + n2[1]];
            let bl = (bis[0] * bis[0] + bis[1] * bis[1]).sqrt();
            if within && bl > 0.0 && (q[0] * bis[0] + q[1] * bis[1]) / bl < d {
                return true;
            }
        }
    }
    false
}
fn dist_ring(ring: &[Point], p: Point) -> f64 {
    let n = ring.len();
    (0..n)
        .map(|i| seg_dist(ring[i], ring[(i + 1) % n], p).0)
        .fold(f64::INFINITY, f64::min)
}

/// line discretization: steps of `L / ceil(L / step)` along the whole
/// point list, accumulating the arc position by repeated addition.
fn discretize(pts: &[Point], step: f64) -> Option<Vec<Point>> {
    if pts.len() < 2 {
        return None;
    }
    let total: f64 = pts.windows(2).map(|w| geom::distance(w[0], w[1])).sum();
    if total == 0.0 || step.partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater) {
        return None;
    }
    let n = (total / step).ceil();
    let s = total / n;
    let mut out = vec![pts[0]];
    let (mut walked, mut next) = (0.0, s);
    for w in pts.windows(2) {
        let len = geom::distance(w[0], w[1]);
        if len == 0.0 {
            continue;
        }
        while next <= walked + len {
            let t = (next - walked) / len;
            out.push([
                w[0][0] + t * (w[1][0] - w[0][0]),
                w[0][1] + t * (w[1][1] - w[0][1]),
            ]);
            next += s;
        }
        walked += len;
    }
    let last = pts[pts.len() - 1];
    if geom::distance(last, out[out.len() - 1]) > s * 0.01 {
        out.push(last);
    }
    Some(out)
}

struct Line {
    index: usize,
    is_region: bool,
    orig: Vec<Point>,
    disc: Vec<Point>,
    near: f32,
    far: [f32; 2],
    repeats: u32,
    add_before: bool,
    add_after: bool,
    offsets: [Vec<f32>; 2],
    factors: [Vec<i32>; 2],
}

/// RAS Mapper's segment spatial index (the segment spatial index)
/// over the discretized lines, as the end-point rule queries it.
///
/// - The grid spans the perimeter's extent with
///   `max(1, min(4096, round(segments / 32)))` bins. Its rows and columns follow
///   the extent's aspect ratio (the bin-raster sizing rule): `rows =
///   floor(sqrt(n / a))`, `cols = floor(sqrt(n / a) * a)` with `a = width /
///   height`, and the cell size `max(height / rows, width / cols) * 1.01`, the
///   grid centred on the extent.
/// - A segment is filed in every cell of its four-connected grid walk
///   (segment rasterization).
/// - A point query returns its own cell's list only, so a line that passes
///   within 2 near of an end but is filed only in neighbouring cells does not
///   suppress the end's extra point. Qualified on BLE Cummins2D 1 m, where it
///   adds the 14 end points RAS Mapper generated (see `docs/legacy-mesher.md`).
struct SegmentBins {
    min_x: f64,
    max_y: f64,
    max_x: f64,
    min_y: f64,
    cell: f64,
    rows: i64,
    cols: i64,
    bins: Vec<Vec<(usize, usize)>>,
}

impl SegmentBins {
    fn new<'a>(ring: &[Point], lines: impl Iterator<Item = &'a [Point]> + Clone) -> Self {
        let b = bbox(ring);
        let (mut min_x, mut min_y, mut max_x, mut max_y) = (b[0], b[1], b[2], b[3]);
        let segments: usize = lines.clone().map(|l| l.len().saturating_sub(1)).sum();
        let n = ((segments as f64 / 32.0).round() as i64).clamp(1, 4096);
        let (w, h) = (max_x - min_x, max_y - min_y);
        let (rows, cols) = if w > 0.0 && h > 0.0 && n > 1 {
            let a = w / h;
            let r = (n as f64 / a).sqrt();
            match (r.floor() as i64, (r * a).floor() as i64) {
                (0, _) => (1, n),
                (_, 0) => (n, 1),
                rc => rc,
            }
        } else {
            (1, 1)
        };
        let cell0 = (h / rows as f64).max(w / cols as f64) * 1.01;
        let (cx, cy) = (min_x + 0.5 * w, min_y + 0.5 * h);
        let (hx, hy) = (0.5 * cols as f64 * cell0, 0.5 * rows as f64 * cell0);
        (max_x, min_x, max_y, min_y) = (cx + hx, cx - hx, cy + hy, cy - hy);
        // raster assignment recomputes the cell size from the corners.
        let cell = ((max_x - min_x) / cols as f64).max((max_y - min_y) / rows as f64);
        let mut g = SegmentBins {
            min_x,
            max_y,
            max_x,
            min_y,
            cell,
            rows,
            cols,
            bins: vec![Vec::new(); (rows * cols) as usize],
        };
        for (li, l) in lines.enumerate() {
            for k in 0..l.len().saturating_sub(1) {
                g.add(l[k], l[k + 1], (li, k));
            }
        }
        g
    }

    fn row(&self, y: f64) -> i64 {
        ((self.max_y - y) / self.cell).floor() as i64
    }

    fn col(&self, x: f64) -> i64 {
        ((x - self.min_x) / self.cell).floor() as i64
    }

    fn contains(&self, p: Point) -> bool {
        p[0] >= self.min_x && p[0] <= self.max_x && p[1] >= self.min_y && p[1] <= self.max_y
    }

    /// The segment clipped to the grid (Liang-Barsky), when it leaves it.
    fn clip(&self, a: Point, b: Point) -> Option<(Point, Point)> {
        if self.contains(a) && self.contains(b) {
            return Some((a, b));
        }
        let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
        let (mut t0, mut t1) = (0.0f64, 1.0f64);
        for (p, q) in [
            (-dx, a[0] - self.min_x),
            (dx, self.max_x - a[0]),
            (-dy, a[1] - self.min_y),
            (dy, self.max_y - a[1]),
        ] {
            if p == 0.0 {
                if q < 0.0 {
                    return None;
                }
            } else {
                let t = q / p;
                if p < 0.0 {
                    t0 = t0.max(t);
                } else {
                    t1 = t1.min(t);
                }
            }
        }
        (t0 <= t1).then(|| {
            (
                [a[0] + t0 * dx, a[1] + t0 * dy],
                [a[0] + t1 * dx, a[1] + t1 * dy],
            )
        })
    }

    fn add(&mut self, a: Point, b: Point, key: (usize, usize)) {
        let Some((a, b)) = self.clip(a, b) else {
            return;
        };
        let clamp_r = |r: i64| {
            if r < 0 {
                0
            } else if r == self.rows {
                self.rows - 1
            } else {
                r
            }
        };
        let clamp_c = |c: i64| {
            if c < 0 {
                0
            } else if c == self.cols {
                self.cols - 1
            } else {
                c
            }
        };
        let (mut r, mut c) = (clamp_r(self.row(a[1])), clamp_c(self.col(a[0])));
        let (r1, c1) = (clamp_r(self.row(b[1])), clamp_c(self.col(b[0])));
        let (ddx, ddy) = (b[0] - a[0], b[1] - a[1]);
        let put = |r: i64, c: i64, bins: &mut Vec<Vec<(usize, usize)>>| {
            if (0..self.rows).contains(&r) && (0..self.cols).contains(&c) {
                bins[(c + r * self.cols) as usize].push(key);
            }
        };
        let mut bins = std::mem::take(&mut self.bins);
        if r == r1 || c == c1 {
            let (sr, sc) = ((r1 - r).signum(), (c1 - c).signum());
            loop {
                put(r, c, &mut bins);
                if r == r1 && c == c1 {
                    break;
                }
                r += sr;
                c += sc;
            }
            self.bins = bins;
            return;
        }
        // Rows grow downward (y decreases): the next row boundary is the
        // cell's bottom when going down and its top when going up.
        let (min_x, max_y, cell) = (self.min_x, self.max_y, self.cell);
        put(r, c, &mut bins);
        while !(r == r1 && c == c1) {
            let ty = if r1 > r {
                (max_y - cell * (r + 1) as f64 - a[1]) / ddy
            } else {
                (max_y - cell * r as f64 - a[1]) / ddy
            };
            let tx = if c1 > c {
                (min_x + cell * (c + 1) as f64 - a[0]) / ddx
            } else {
                (min_x + cell * c as f64 - a[0]) / ddx
            };
            let row_step = if r1 > r { r < r1 } else { r > r1 };
            if (ty < tx && row_step) || c == c1 {
                r += (r1 - r).signum();
            } else {
                c += (c1 - c).signum();
            }
            put(r, c, &mut bins);
        }
        self.bins = bins;
    }

    /// The keys filed in `p`'s cell (a point query on the spatial index).
    fn at(&self, p: Point) -> &[(usize, usize)] {
        if !self.contains(p) {
            return &[];
        }
        let (r, c) = (self.row(p[1]), self.col(p[0]));
        if !(0..self.rows).contains(&r) || !(0..self.cols).contains(&c) {
            return &[];
        }
        &self.bins[(c + r * self.cols) as usize]
    }
}

fn round_even(x: f64) -> f64 {
    let r = x.round();
    if (x - x.trunc()).abs() == 0.5 && r % 2.0 != 0.0 {
        r - x.signum()
    } else {
        r
    }
}

/// `ComputeOffsetSpacing`, in f32 as RAS Mapper computes it.
fn offsets(near: f32, far: f32, repeats: u32) -> (Vec<f32>, Vec<i32>) {
    let base = if near <= far {
        1
    } else {
        round_even((near / far) as f64) as i32
    };
    let mut off = vec![near * 0.5];
    let mut fac = vec![base];
    for _ in 0..repeats {
        off.push(off[off.len() - 1] + near);
        fac.push(base);
    }
    let (mut s, mut f) = (near, base);
    for _ in 0..9 {
        let m = if near <= far {
            s *= 2.0;
            f *= 2;
            if s > far {
                break;
            }
            0.75_f32
        } else {
            s /= 2.0;
            f = round_even(f as f64 / 2.0) as i32;
            if s < far {
                break;
            }
            1.0
        };
        off.push(off[off.len() - 1] + s * m);
        fac.push(f);
    }
    (off, fac)
}

/// Perpendicular segment of `2 offset` at the chord midpoint: (left, right).
fn perpendicular(a: Point, b: Point, offset: f64) -> (Point, Point) {
    let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
    let len = (dx * dx + dy * dy).sqrt();
    let r = (offset * 2.0) / len;
    let (hx, hy) = (dx * 0.5 * r, dy * 0.5 * r);
    let m = [a[0] + 0.5 * dx, a[1] + 0.5 * dy];
    ([m[0] - hy, m[1] + hx], [m[0] + hy, m[1] - hx])
}

fn bbox(p: &[Point]) -> [f64; 4] {
    p.iter().fold(
        [f64::INFINITY, f64::INFINITY, -f64::INFINITY, -f64::INFINITY],
        |b, q| {
            [
                b[0].min(q[0]),
                b[1].min(q[1]),
                b[2].max(q[0]),
                b[3].max(q[1]),
            ]
        },
    )
}

/// Lattice over the extent of `region`'s parts (rings); `outer` is the
/// perimeter constraint whose pass flag RAS Mapper never resets. A point is in
/// a multi-part region when an odd number of its rings contain it (disjoint
/// parts and holes), and its distance to the region is to the nearest ring.
/// A cell size as RAS Mapper's float32 feature attribute widens it (finite
/// sizes only; others are left for the caller's validation).
fn f32_size(v: f64) -> f64 {
    if v.is_finite() { v as f32 as f64 } else { v }
}

fn lattice(
    region: &[Vec<Point>],
    dx: f64,
    dy: f64,
    outer: Option<&[Point]>,
    hexagon: bool,
) -> Result<Vec<(Point, usize, usize)>, SeedError> {
    let all: Vec<Point> = region.iter().flatten().copied().collect();
    let b = bbox(&all);
    let (ax, ay) = (b[0] + 0.5 * dx, b[3] - 0.5 * dy);
    let cols = ((b[2] - b[0]) / dx).ceil();
    let rows = ((b[3] - b[1]) / dy).ceil();
    if !(cols * rows).is_finite() || cols * rows > 5.0e8 {
        return Err(SeedError::TooManyPoints { count: cols * rows });
    }
    let buf = perimeter_buffer(dx, dy);
    let rix: Vec<RingIndex> = region.iter().map(|r| RingIndex::new(r)).collect();
    let oix = outer.map(RingIndex::new);
    // `distance >= buf`, decided from the segments near the point
    // (`RingIndex::at_least`); the region's distance is the minimum over its
    // rings, so it is below `buf` exactly when some ring's is.
    let ring_at_least =
        |ix: &RingIndex, p: Point| ix.at_least(p, buf, |p, a, b| seg_dist(a, b, p).0);
    let in_region = |p: Point| rix.iter().filter(|ix| ix.inside(p)).count() % 2 == 1;
    let region_near = |p: Point| !rix.iter().all(|ix| ring_at_least(ix, p));
    let n_rows = rows as usize;
    let n_cols = cols as usize;
    // Candidate generation per row depends only on read-only indices (`rix`,
    // `dx`, `dy`, `hexagon`). Rows run in parallel and merge in ascending
    // `(row, col)` order. For `outer: Some(o)`, RAS Mapper's sticky pass reached
    // turns true at the earliest candidate passing `o.inside && ring_at_least`
    // and never resets; scanning the ordered chunks sequentially until that
    // first hit reproduces it identically.
    let chunks: Vec<Vec<(Point, usize, usize)>> = crate::par::map_ranges(n_rows, 16, |row_range| {
        let mut local = Vec::new();
        for i in row_range {
            // "Generate as Hexagon": odd rows shift by half a cell (same column count).
            let shift = if hexagon && i % 2 == 1 { 0.5 * dx } else { 0.0 };
            for j in 0..n_cols {
                let p = [ax + dx * j as f64 + shift, ay - dy * i as f64];
                if !in_region(p) || region_near(p) {
                    continue;
                }
                local.push((p, i, j));
            }
        }
        local
    });
    let mut out = Vec::with_capacity(chunks.iter().map(Vec::len).sum());
    match &oix {
        None => {
            for chunk in chunks {
                out.extend(chunk);
            }
        }
        Some(o) => {
            let mut reached = false;
            for chunk in chunks {
                if reached {
                    out.extend(chunk);
                    continue;
                }
                for (p, i, j) in chunk {
                    if !reached && o.inside(p) && ring_at_least(o, p) {
                        reached = true;
                    }
                    if reached {
                        out.push((p, i, j));
                    }
                }
            }
        }
    }
    Ok(out)
}

fn ring_of(perimeter: &[Point]) -> Vec<Point> {
    let mut ring: Vec<Point> = Vec::with_capacity(perimeter.len());
    for &p in perimeter {
        if ring.last() != Some(&p) {
            ring.push(p);
        }
    }
    while ring.len() > 1 && ring.first() == ring.last() {
        ring.pop();
    }
    ring
}

/// Polyline intersects or lies inside the ring.
fn touches(ring: &[Point], line: &[Point]) -> bool {
    line.iter().any(|&p| inside(p, ring))
        || line.windows(2).any(|w| {
            let n = ring.len();
            (0..n).any(|i| {
                super::predicates::segments_intersect(w[0], w[1], ring[i], ring[(i + 1) % n])
            })
        })
}

/// Generate seeds with RAS Mapper 7.0.1's rules. SA/2D connection
/// centerlines (`settings.connection_lines`) are generated as breaklines,
/// after the breaklines.
pub fn generate(perimeter: &[Point], settings: &LegacyMeshSettings) -> Result<SeedSet, SeedError> {
    generate_with(perimeter, settings, false, false, Clearing::default())
}

/// [`generate`] with RAS Mapper's "Generate as Hexagon" option for the
/// perimeter lattice and for refinement-region lattices.
pub fn generate_with(
    perimeter: &[Point],
    settings: &LegacyMeshSettings,
    hexagon: bool,
    hexagon_regions: bool,
    clearing: Clearing,
) -> Result<SeedSet, SeedError> {
    let ring = ring_of(perimeter);
    if let Some(index) = ring
        .iter()
        .position(|p| !p[0].is_finite() || !p[1].is_finite())
    {
        return Err(SeedError::NonFinite {
            what: "perimeter",
            index,
        });
    }
    if ring.len() < 3 || geom::signed_area(&ring) == 0.0 {
        return Err(SeedError::DegeneratePerimeter);
    }
    // RAS Mapper holds cell sizes as the feature table's float32 values, so a
    // size that float32 cannot represent (Weise_2D's 0.1 m) reaches the point
    // generator widened from float32: 0.1 -> 0.100000001490116, which places
    // the lattice at 0.05000000074506, 0.15000000223517, ...
    let (dx, dy) = (
        f32_size(settings.spacing_dx.value),
        f32_size(settings.spacing_dy.value),
    );
    for (what, v) in [("spacing_dx", dx), ("spacing_dy", dy)] {
        if !(v.is_finite() && v > 0.0) {
            return Err(SeedError::BadSpacing { what, value: v });
        }
    }
    let started = std::time::Instant::now();
    let pix = RingIndex::new(&ring);
    let mut set = SeedSet::default();
    let mut pts: Vec<Point> = Vec::new();
    let mut origin: Vec<SeedOrigin> = Vec::new();
    for (p, row, col) in lattice(std::slice::from_ref(&ring), dx, dy, None, hexagon)? {
        pts.push(p);
        origin.push(SeedOrigin::Lattice { row, col });
    }
    set.stats.lattice_points = pts.len();

    // Each region as its rings (parts); degenerate parts are dropped.
    let regions: Vec<Vec<Vec<Point>>> = settings
        .refinement_regions
        .iter()
        .map(|r| {
            r.rings()
                .into_iter()
                .filter(|q| geom::signed_area(q) != 0.0)
                .collect()
        })
        .collect();
    let in_region =
        |parts: &[Vec<Point>], p: Point| parts.iter().filter(|q| inside(p, q)).count() % 2 == 1;
    for (ri, r) in settings.refinement_regions.iter().enumerate() {
        let region = &regions[ri];
        if region.is_empty() {
            continue;
        }
        let keep: Vec<bool> = crate::par::map(pts.len(), 4096, |idx| {
            let p = pts[idx];
            !(in_region(region, p) && pix.inside(p))
        });
        let mut k = 0;
        pts.retain(|_| {
            k += 1;
            keep[k - 1]
        });
        let mut k = 0;
        origin.retain(|_| {
            k += 1;
            keep[k - 1]
        });
        let rdx = if r.spacing_dx > 0.0 {
            f32_size(r.spacing_dx)
        } else {
            dx
        };
        let rdy = if r.spacing_dy > 0.0 {
            f32_size(r.spacing_dy)
        } else {
            rdx
        };
        for (p, _, _) in lattice(region, rdx, rdy, Some(&ring), hexagon_regions)? {
            pts.push(p);
            origin.push(SeedOrigin::Region { region: ri });
            set.stats.region_points += 1;
        }
    }

    // Step 1: line parameters. Breaklines, then SA/2D connection centerlines
    // (RAS Mapper's temporary breaklines), then region boundaries. Each line's
    // `touches` check and discretization are independent and merged in exact
    // input order.
    let mesh = dx as f32;
    let polylines: Vec<&crate::settings::BreaklineSettings> = settings
        .breaklines
        .iter()
        .chain(&settings.connection_lines)
        .collect();
    let mut lines: Vec<Line> = crate::par::map(polylines.len(), 4, |li| {
        let b = polylines[li];
        let orig = b.points.clone();
        if orig.len() < 2 || !touches(&ring, &orig) {
            return None;
        }
        let raw_near =
            (b.near_spacing.source != Source::Default).then_some(b.near_spacing.value as f32);
        let raw_far =
            (b.far_spacing.source != Source::Default).then_some(b.far_spacing.value as f32);
        let mut fallback = mesh;
        if raw_near.is_none() || raw_far.is_none() {
            for (ri, r) in settings.refinement_regions.iter().enumerate() {
                if !regions[ri].is_empty() && orig.iter().all(|&p| in_region(&regions[ri], p)) {
                    fallback = if r.spacing_dx > 0.0 {
                        r.spacing_dx as f32
                    } else {
                        mesh
                    };
                    break;
                }
            }
        }
        let near = raw_near.filter(|v| *v > 0.0).unwrap_or(fallback);
        let far = raw_far.filter(|v| *v > 0.0).unwrap_or(fallback);
        let disc = discretize(&orig, near as f64)?;
        let len: f64 = disc.windows(2).map(|w| geom::distance(w[0], w[1])).sum();
        Some(Line {
            index: li,
            is_region: false,
            orig,
            disc,
            near: (near as f64).min(len) as f32,
            far: [far, far],
            repeats: b.near_repeats.value,
            add_before: true,
            add_after: true,
            offsets: [Vec::new(), Vec::new()],
            factors: [Vec::new(), Vec::new()],
        })
    })
    .into_iter()
    .flatten()
    .collect();
    let n_bl = polylines.len();
    // Every part of a region is its own closed line.
    let reg_parts: Vec<(usize, &crate::settings::RefinementRegion, &Vec<Point>)> = settings
        .refinement_regions
        .iter()
        .enumerate()
        .flat_map(|(ri, r)| regions[ri].iter().map(move |part| (ri, r, part)))
        .collect();
    lines.extend(
        crate::par::map(reg_parts.len(), 4, |idx| {
            let (ri, r, part) = reg_parts[idx];
            let mut orig = part.clone();
            if orig.len() < 3 || !touches(&ring, &orig) {
                return None;
            }
            orig.push(orig[0]);
            let rdx = if r.spacing_dx > 0.0 {
                r.spacing_dx as f32
            } else {
                mesh
            };
            let near = if r.perimeter_spacing > 0.0 {
                r.perimeter_spacing as f32
            } else {
                rdx
            };
            let far_out = if r.far_spacing > 0.0 {
                r.far_spacing as f32
            } else {
                mesh
            };
            let disc = discretize(&orig, near as f64)?;
            let len: f64 = disc.windows(2).map(|w| geom::distance(w[0], w[1])).sum();
            Some(Line {
                index: n_bl + ri,
                is_region: true,
                orig,
                disc,
                near: (near as f64).min(len) as f32,
                far: [(far_out as f64).min(len) as f32, rdx],
                repeats: r.near_repeats,
                // End points are added for polylines only.
                add_before: false,
                add_after: false,
                offsets: [Vec::new(), Vec::new()],
                factors: [Vec::new(), Vec::new()],
            })
        })
        .into_iter()
        .flatten(),
    );
    // Step 2: no end point where a segment of another line within 2 near
    // shares the end's spatial-index bin.
    let bins = SegmentBins::new(&ring, lines.iter().map(|l| l.disc.as_slice()));
    let end_flags: Vec<(bool, bool)> = crate::par::map(lines.len(), 16, |i| {
        if lines[i].is_region {
            return (lines[i].add_before, lines[i].add_after);
        }
        let r2 = (lines[i].near * 2.0) as f64;
        let (first, last) = (lines[i].disc[0], lines[i].disc[lines[i].disc.len() - 1]);
        let blocked = |end: Point| {
            bins.at(end).iter().any(|&(j, k)| {
                j != i && seg_dist(lines[j].disc[k], lines[j].disc[k + 1], end).0 < r2
            })
        };
        (!blocked(first), !blocked(last))
    });
    for (l, (before, after)) in lines.iter_mut().zip(end_flags) {
        l.add_before = before;
        l.add_after = after;
    }
    // Step 3: offsets.
    for l in &mut lines {
        for side in 0..2 {
            let (o, f) = offsets(l.near, l.far[side], l.repeats);
            l.offsets[side] = o;
            l.factors[side] = f;
        }
    }
    // Step 4: delete existing points near the lines. Points are bucketed on
    // a grid so each line only visits the points near its bounding box.
    //
    // Parallelism and exactness:
    // - Per line, building the removal TIN(s) (with side-1 sharing side-0's
    //   TIN when `reach` and `cap` agree on a polyline), gathering `near` in
    //   exact bucket-scan order (deduplicated with a per-line `HashSet`), and
    //   evaluating the pure predicates (`bbox`, `seg_dist` hit, `pix.inside`,
    //   and analytic `in_clipper_buffer` when `Clearing::Analytic`) depend
    //   only on read-only inputs and run in parallel across lines (in memory-
    //   bounded batches).
    // - Applying `ClearingTin::contains` stays strictly sequential in exact
    //   `(line, side, near)` order while skipping already-removed `pi`,
    //   because `ClearingTin::contains` mutates its internal `walk` hint.
    let mut remove = vec![false; pts.len()];
    let cell = dx.max(dy);
    let bucket = |v: f64| (v / cell).floor() as i64;
    let mut buckets: HashMap<(i64, i64), Vec<usize>> = HashMap::default();
    for (pi, p) in pts.iter().enumerate() {
        buckets
            .entry((bucket(p[0]), bucket(p[1])))
            .or_default()
            .push(pi);
    }
    enum LineRemoval {
        Analytic,
        RasMapper {
            side0: Option<Box<super::clearing_tin::ClearingTin>>,
            /// `None` means reuse `side0` after `reset_walk()`.
            side1: Option<Option<Box<super::clearing_tin::ClearingTin>>>,
        },
    }
    struct PreparedLine {
        cands: [Vec<usize>; 2],
        removal: LineRemoval,
    }
    let batch_size = (64 * crate::par::threads()).max(64);
    for batch in lines.chunks(batch_size) {
        let prepared: Vec<PreparedLine> = crate::par::map(batch.len(), 1, |bi| {
            let l = &batch[bi];
            let bb = bbox(&l.disc);
            let mut cands: [Vec<usize>; 2] = [Vec::new(), Vec::new()];
            let mut side_params = [(0.0f64, 0.0f64); 2];
            for side in 0..2 {
                let offs = &l.offsets[side];
                let facs = &l.factors[side];
                let far = l.far[side];
                let n = l.disc.len();
                let maxf = (*facs.iter().max().expect("one row") - 1).max(0) as usize;
                let (near_index, far_index) = if l.near <= far {
                    (
                        maxf.min(n - 1),
                        (n as i64 - 1 - maxf as i64).max(0) as usize,
                    )
                } else {
                    (1.min(n - 1), n.saturating_sub(2))
                };
                let seg_a = (l.disc[0], l.disc[near_index]);
                let seg_b = (l.disc[far_index], l.disc[n - 1]);
                let reach = offs[offs.len() - 1] as f64 + far as f64 * 0.75;
                let near_off = offs[0] as f64;
                let cap = near_off * 1.1;
                side_params[side] = (reach, cap);

                // Every point the hit test below can accept lies within `reach`
                // of a discretized segment or of one of the two end chords.
                let mut seen: HashSet<usize> = HashSet::default();
                let mut segs: Vec<(Point, Point)> =
                    l.disc.windows(2).map(|w| (w[0], w[1])).collect();
                segs.push(seg_a);
                segs.push(seg_b);
                let out_cands = &mut cands[side];
                for (a, b) in segs {
                    for gx in bucket(a[0].min(b[0]) - reach)..=bucket(a[0].max(b[0]) + reach) {
                        for gy in bucket(a[1].min(b[1]) - reach)..=bucket(a[1].max(b[1]) + reach) {
                            if let Some(v) = buckets.get(&(gx, gy)) {
                                for &pi in v {
                                    if !seen.insert(pi) {
                                        continue;
                                    }
                                    let p = pts[pi];
                                    if p[0] < bb[0] - reach
                                        || p[0] > bb[2] + reach
                                        || p[1] < bb[1] - reach
                                        || p[1] > bb[3] + reach
                                    {
                                        continue;
                                    }
                                    let mut hit = false;
                                    for (seg, want, add) in [
                                        (seg_a, RelPos::Before, l.add_before),
                                        (seg_b, RelPos::After, l.add_after),
                                    ] {
                                        let (d, rel) = seg_dist(seg.0, seg.1, p);
                                        let lim = if rel == want && !add {
                                            near_off * 0.25
                                        } else {
                                            reach
                                        };
                                        if d < lim {
                                            hit = true;
                                        }
                                    }
                                    if !hit && far_index > near_index {
                                        hit = l.disc[near_index..=far_index]
                                            .windows(2)
                                            .any(|w| seg_dist(w[0], w[1], p).0 < reach);
                                    }
                                    if !hit || !pix.inside(p) {
                                        continue;
                                    }
                                    if matches!(clearing, Clearing::Analytic) {
                                        let in_rem = if l.is_region {
                                            let reg = &l.orig[..l.orig.len() - 1];
                                            let ins = inside(p, reg);
                                            (if side == 0 { !ins } else { ins })
                                                && dist_ring(reg, p) < reach
                                        } else {
                                            in_clipper_buffer(&l.orig, reach, false, p)
                                                || in_clipper_buffer(&l.orig, cap, true, p)
                                        };
                                        if !in_rem {
                                            continue;
                                        }
                                    }
                                    out_cands.push(pi);
                                }
                            }
                        }
                    }
                }
            }
            let removal = match clearing {
                Clearing::Analytic => LineRemoval::Analytic,
                Clearing::RasMapper(sort) => {
                    let (reach0, cap0) = side_params[0];
                    let (reach1, cap1) = side_params[1];
                    if l.is_region {
                        LineRemoval::RasMapper {
                            side0: region_removal(&l.orig, reach0, sort).map(Box::new),
                            side1: Some(region_removal(&l.orig, -reach1, sort).map(Box::new)),
                        }
                    } else {
                        let side0 = line_removal(&l.orig, reach0, cap0, sort).map(Box::new);
                        let side1 = if reach1 == reach0 && cap1 == cap0 {
                            None
                        } else {
                            Some(line_removal(&l.orig, reach1, cap1, sort).map(Box::new))
                        };
                        LineRemoval::RasMapper { side0, side1 }
                    }
                }
            };
            PreparedLine { cands, removal }
        });
        for mut prep in prepared {
            match &mut prep.removal {
                LineRemoval::Analytic => {
                    for cands in &prep.cands {
                        for &pi in cands {
                            remove[pi] = true;
                        }
                    }
                }
                LineRemoval::RasMapper { side0, side1 } => {
                    if let Some(tin) = side0.as_mut() {
                        for &pi in &prep.cands[0] {
                            if !remove[pi] && tin.contains(pts[pi]) {
                                remove[pi] = true;
                            }
                        }
                    }
                    let tin1 = match side1 {
                        Some(t) => t.as_mut(),
                        None => {
                            if let Some(t) = side0.as_mut() {
                                t.reset_walk();
                            }
                            side0.as_mut()
                        }
                    };
                    if let Some(tin) = tin1 {
                        for &pi in &prep.cands[1] {
                            if !remove[pi] && tin.contains(pts[pi]) {
                                remove[pi] = true;
                            }
                        }
                    }
                }
            }
        }
    }
    set.stats.cleared_by_breaklines = remove.iter().filter(|r| **r).count();
    // Step 5: generate rows across all lines.
    //
    // Parallelism and exactness: chords, perpendicular offsets, `pix.inside`
    // and `pix.at_least` are independent across `(row, line, side)` and run in
    // parallel. The blanking grid deduplication and `max_blank` updates then
    // run sequentially in exact `(row, line, side, chord)` order.
    let rows = lines
        .iter()
        .map(|l| l.offsets[0].len().max(l.offsets[1].len()))
        .max()
        .unwrap_or(0);
    let mut bl_pts: Vec<Point> = Vec::new();
    let mut bl_blank: Vec<f64> = Vec::new();
    let mut bl_origin: Vec<SeedOrigin> = Vec::new();
    let mut max_blank = 0.0_f64;
    // Grid for the blanking test, sized by the largest blanking distance of
    // any row (computed as in the loop below).
    let mut grid_h = 0.0_f64;
    let mut row_tasks: Vec<(usize, usize, usize)> = Vec::new();
    for row in 0..rows {
        for (li, l) in lines.iter().enumerate() {
            for side in 0..2 {
                let offs = &l.offsets[side];
                if row >= offs.len() {
                    continue;
                }
                row_tasks.push((row, li, side));
                let off = offs[row] as f64;
                let along = (l.near.min(l.far[side]) * l.factors[side][row] as f32) as f64;
                let prev = if row > 0 { offs[row - 1] as f64 } else { -off };
                let mut blank = (off - prev).min(along);
                if row + 1 < offs.len() {
                    blank = blank.min(offs[row + 1] as f64 - off);
                }
                grid_h = grid_h.max(blank * 0.4_f32 as f64);
            }
        }
    }
    let grid_h = if grid_h > 0.0 && grid_h.is_finite() {
        grid_h
    } else {
        1.0
    };
    let key = |q: Point| {
        (
            (q[0] / grid_h).floor() as i64,
            (q[1] / grid_h).floor() as i64,
        )
    };
    struct RowBatch {
        line_index: usize,
        row: u32,
        far: bool,
        plus: bool,
        blank: f64,
        candidates: usize,
        outside: usize,
        passed: Vec<(Point, usize)>,
    }
    let prepared_rows: Vec<RowBatch> = crate::par::map(row_tasks.len(), 1, |ti| {
        let (row, li, side) = row_tasks[ti];
        let l = &lines[li];
        let offs = &l.offsets[side];
        let facs = &l.factors[side];
        let far = l.far[side];
        let edge = (l.near * 0.25) as f64;
        let step_len = l.near.min(far);
        let off = offs[row] as f64;
        let fac = facs[row];
        let along = (step_len * fac as f32) as f64;
        let prev = if row > 0 { offs[row - 1] as f64 } else { -off };
        let mut blank = (off - prev).min(along);
        if row + 1 < offs.len() {
            blank = blank.min(offs[row + 1] as f64 - off);
        }
        blank *= 0.4_f32 as f64;
        let mut chords: Vec<(Point, Point, bool, bool)> = Vec::new();
        let n = l.disc.len();
        if l.near <= far {
            let f = fac.max(1) as usize;
            let mut i = 0;
            while i + f < n {
                chords.push((l.disc[i], l.disc[i + f], i == 0, i == n - 2));
                i += f;
            }
        } else {
            let k = round_even(l.near as f64 / along).max(1.0) as usize;
            for j in 0..n - 1 {
                let (a, b) = (l.disc[j], l.disc[j + 1]);
                for q in 0..k {
                    let t0 = q as f64 / k as f64;
                    let t1 = (q + 1) as f64 / k as f64;
                    let pa = [a[0] + t0 * (b[0] - a[0]), a[1] + t0 * (b[1] - a[1])];
                    let pb = [a[0] + t1 * (b[0] - a[0]), a[1] + t1 * (b[1] - a[1])];
                    chords.push((pa, pb, j == 0, j == n - 2));
                }
            }
        }
        let mut candidates = 0usize;
        let mut outside = 0usize;
        let mut passed = Vec::with_capacity(chords.len());
        let mut eval = |a: Point, b: Point, chord: usize| {
            let (left, right) = perpendicular(a, b, off);
            let q = if side == 0 { left } else { right };
            candidates += 1;
            if !pix.inside(q) || !pix.at_least(q, edge, |p, a, b| seg_dist(a, b, p).0) {
                outside += 1;
                return;
            }
            passed.push((q, chord));
        };
        for (ci, &(a, b, first, last)) in chords.iter().enumerate() {
            eval(a, b, ci);
            if row == 0 {
                let (dx_, dy_) = (b[0] - a[0], b[1] - a[1]);
                if first && l.add_before {
                    eval([a[0] - dx_, a[1] - dy_], a, ci);
                } else if last && l.add_after {
                    eval(b, [b[0] + dx_, b[1] + dy_], ci);
                }
            }
        }
        RowBatch {
            line_index: l.index,
            row: row as u32,
            far: row as u32 > l.repeats,
            plus: side == 0,
            blank,
            candidates,
            outside,
            passed,
        }
    });
    let mut grid: HashMap<(i64, i64), Vec<usize>> = HashMap::default();
    for batch in prepared_rows {
        let blank = batch.blank;
        max_blank = max_blank.max(blank);
        set.stats.breakline_candidates += batch.candidates;
        set.stats.breakline_outside += batch.outside;
        'cand: for (q, chord) in batch.passed {
            // Any earlier point within max(own, other) blanking
            // distance; both are at most `grid_h`, so the 3 x 3
            // neighbourhood of grid cells holds every candidate.
            let (gx, gy) = key(q);
            for cx in gx - 1..=gx + 1 {
                for cy in gy - 1..=gy + 1 {
                    let Some(bin) = grid.get(&(cx, cy)) else {
                        continue;
                    };
                    for &k in bin {
                        let (o, ob) = (bl_pts[k], bl_blank[k]);
                        if (o[0] - q[0]).abs() <= max_blank
                            && (o[1] - q[1]).abs() <= max_blank
                            && geom::distance(o, q) < blank.max(ob)
                        {
                            set.stats.breakline_deduped += 1;
                            continue 'cand;
                        }
                    }
                }
            }
            grid.entry((gx, gy)).or_default().push(bl_pts.len());
            bl_pts.push(q);
            bl_blank.push(blank);
            bl_origin.push(SeedOrigin::Breakline {
                line: batch.line_index,
                part: 0,
                row: batch.row,
                far: batch.far,
                chord,
                plus: batch.plus,
            });
        }
    }
    set.stats.breakline_seeds = bl_pts.len();
    let mut k = 0;
    pts.retain(|_| {
        k += 1;
        !remove[k - 1]
    });
    let mut k = 0;
    origin.retain(|_| {
        k += 1;
        !remove[k - 1]
    });
    pts.extend(bl_pts);
    origin.extend(bl_origin);
    set.points = pts;
    set.origin = origin;
    set.stats.generation_ms = started.elapsed().as_secs_f64() * 1e3;
    Ok(set)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::legacy::ringindex::AT_LEAST_REL;

    /// The pre-`at_least` decision: `RingIndex::distance` with HEC's
    /// Pythagorean `seg_dist`, compared with the threshold.
    fn baseline_at_least(ix: &RingIndex, p: Point, r: f64) -> bool {
        ix.distance(p, |p, a, b| seg_dist(a, b, p).0) >= r
    }

    fn fast_at_least(ix: &RingIndex, p: Point, r: f64) -> bool {
        ix.at_least(p, r, |p, a, b| seg_dist(a, b, p).0)
    }

    /// A U-shaped perimeter whose long, nearly horizontal bottom edge lies just
    /// below a `RingIndex` grid row (review of PR #96, F1): `seg_dist`'s
    /// `da * da - proj * proj` loses about sqrt(eps) * L to cancellation, so a
    /// point a little more than `r` above the grid line is within `r` by
    /// `seg_dist` although the segment is outside the box `p ± r`.
    fn long_edge_ring(span: f64, n: usize, ya: f64, yb: f64, top: f64) -> Vec<Point> {
        let mut ring = vec![
            [0.0, 0.0],
            [1000.0, 0.0],
            [1000.0, ya],
            [span - 1000.0, yb],
            [span - 1000.0, 0.0],
            [span, 0.0],
            [span, top],
        ];
        // Pad the top edge with collinear vertices to `n` vertices (this sets
        // the index's grid size).
        let k = n - ring.len() - 1;
        for i in 1..=k {
            ring.push([span - span * i as f64 / (k + 1) as f64, top]);
        }
        ring.push([0.0, top]);
        ring
    }

    #[test]
    fn at_least_agrees_with_the_distance_on_the_review_counterexamples() {
        // span 500,000, 400 vertices: grid cell 12,500; dx = dy = 0.1, buf 0.0249.
        let ring = long_edge_ring(
            500_000.0,
            400,
            12_499.999_9,
            12_499.999_8,
            100_000.075_400_1,
        );
        let ix = RingIndex::new(&ring);
        let p = [386_300.05, 12_500.025_400_1];
        assert!(ix.inside(p));
        // `seg_dist` cancels on this edge, so its value depends on how the
        // platform's `hypot` rounds `da`: 0.0259 with the Windows C runtime,
        // under 0.0249 with glibc, and different again in the review's Python.
        // The property under test holds whichever way it rounds: the baseline
        // follows the nearest edge's distance, and `at_least` agrees with it.
        let d = seg_dist(ring[2], ring[3], p).0;
        assert_eq!(baseline_at_least(&ix, p, 0.0249), d >= 0.0249, "{d}");
        assert_eq!(
            fast_at_least(&ix, p, 0.0249),
            baseline_at_least(&ix, p, 0.0249)
        );
        // A long edge just below a grid row where `seg_dist` cancels to 0 (found by
        // search; the previous box margin skipped the edge and kept the point).
        let ring = long_edge_ring(2.0e6, 400, 50_000.0 - 1e-4, 50_000.0 - 2e-4, 400_000.0);
        let ix = RingIndex::new(&ring);
        let p = [1_998_800.0, 50_000.002_500_001_494];
        assert_eq!(seg_dist(ring[2], ring[3], p).0, 0.0);
        assert!(!baseline_at_least(&ix, p, 0.0005));
        assert!(!fast_at_least(&ix, p, 0.0005));
        // span 100,000, 100 vertices: grid cell 5,000.
        let ring = long_edge_ring(100_000.0, 100, 4_999.999_9, 4_999.999_8, 20_000.0);
        let ix = RingIndex::new(&ring);
        for (p, r) in [
            ([70_000.0, 5_000.000_601_000_5], 0.0005),
            ([70_000.0, 5_000.002_101_002], 0.002),
        ] {
            assert_eq!(
                fast_at_least(&ix, p, r),
                baseline_at_least(&ix, p, r),
                "{p:?} {r}"
            );
        }
    }

    #[test]
    fn at_least_matches_the_distance_on_random_long_near_axis_edges() {
        let mut s: u64 = 0x5851_f42d_4c95_7f2d;
        let mut next = || {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            (s >> 11) as f64 / (1u64 << 53) as f64
        };
        let mut checked = 0usize;
        let mut worst = 0.0f64;
        for case in 0..60 {
            let span = [1.0e3, 1.0e4, 1.0e5, 5.0e5, 2.0e6][case % 5];
            let n = [8, 40, 100, 400, 2000][(case / 5) % 5];
            // An edge placed just below a grid row of the index.
            let top = span * (0.2 + 0.6 * next());
            let cell = {
                // The grid cell size as `RingIndex` computes it.
                let side = ((n as f64).sqrt() * 2.0).clamp(1.0, 2048.0);
                span.max(top) / side
            };
            let row = (1.0 + (next() * 3.0).floor()) * cell;
            let tilt = 1e-4 * (next() - 0.5);
            let ya = row - 1e-4 - 1e-4 * next();
            let ring = long_edge_ring(span, n, ya, ya + tilt, top.max(row + 2.0 * cell));
            let ix = RingIndex::new(&ring);
            for _ in 0..400 {
                let r = [1e-6, 1e-4, 5e-4, 2e-3, 0.0249, 0.25, 3.0][(next() * 7.0) as usize % 7];
                // Anywhere along the edge, or near its far end, where the
                // Pythagorean form cancels most.
                let x = if next() < 0.5 {
                    1000.0 + (span - 2000.0) * next()
                } else {
                    span - 1000.0 - 300.0 * next()
                };
                // Just above the grid line, within a few r (and a few
                // sqrt(eps) * L) of the edge.
                let y = row + r * 3.0 * next() + 2e-7 * span * next();
                let p = [x, y];
                assert_eq!(
                    fast_at_least(&ix, p, r),
                    baseline_at_least(&ix, p, r),
                    "{span} {n} {p:?} {r}"
                );
                // t_least's accuracy contract for seg_dist on this edge.
                let (a, b) = (ring[2], ring[3]);
                let l = geom::distance(a, b);
                let t = (((p[0] - a[0]) * (b[0] - a[0]) + (p[1] - a[1]) * (b[1] - a[1])) / (l * l))
                    .clamp(0.0, 1.0);
                let d = geom::distance(p, [a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])]);
                let err = (seg_dist(a, b, p).0 - d).abs();
                assert!(err <= AT_LEAST_REL * (d + l) / 4.0, "{err:e} {d:e} {l}");
                worst = worst.max(err / (d + l));
                // And anywhere inside or around the area.
                let q = [span * next(), (top + 10.0) * next()];
                assert_eq!(
                    fast_at_least(&ix, q, r),
                    baseline_at_least(&ix, q, r),
                    "{span} {n} {q:?} {r}"
                );
                checked += 2;
            }
        }
        assert_eq!(checked, 48_000);
        // Cancellation reaches about sqrt(eps) / 2 relative to d + L here.
        assert!(worst > 1e-9, "{worst:e}");
    }

    #[test]
    fn segment_bins_answer_only_the_point_s_own_cell() {
        // 3200 segments: round(3200 / 32) = 100 bins, a 10 x 10 grid of
        // 1.01 * 100 over the 1000 x 1000 extent, centred (origin at -5).
        let ring = vec![[0.0, 0.0], [1000.0, 0.0], [1000.0, 1000.0], [0.0, 1000.0]];
        let line: Vec<Point> = (0..=3200)
            .map(|i| [i as f64 * 1000.0 / 3200.0, 10.0])
            .collect();
        let bins = SegmentBins::new(&ring, std::iter::once(line.as_slice()));
        assert_eq!((bins.rows, bins.cols), (10, 10));
        assert!((bins.cell - 101.0).abs() < 1e-9 && (bins.min_x + 5.0).abs() < 1e-9);
        let here = bins.at([50.0, 10.0]);
        assert!(here.contains(&(0, 0)) && !here.contains(&(0, 1600)));
        // A diagonal segment is filed along its four-connected walk.
        let diag = vec![[1.0, 1.0], [999.0, 999.0]];
        let bins = SegmentBins::new(&ring, std::iter::once(diag.as_slice()));
        assert_eq!(bins.bins.iter().filter(|b| !b.is_empty()).count(), 1);
        assert!(bins.at([900.0, 100.0]).contains(&(0, 0)));
    }

    #[test]
    fn offset_rows_follow_doubling() {
        // near 25, far 100: 12.5, then spacing 50 (+37.5) and 100 (+75).
        let (o, f) = offsets(25.0, 100.0, 0);
        assert_eq!(o, vec![12.5, 50.0, 125.0]);
        assert_eq!(f, vec![1, 2, 4]);
        // near = far: one row; repeats add rows at +near.
        let (o, f) = offsets(50.0, 50.0, 2);
        assert_eq!(o, vec![25.0, 75.0, 125.0]);
        assert_eq!(f, vec![1, 1, 1]);
        // near > far halves the spacing (factor rounds to even).
        let (o, f) = offsets(100.0, 25.0, 0);
        assert_eq!(o, vec![50.0, 100.0, 125.0]);
        assert_eq!(f, vec![4, 2, 1]);
    }

    #[test]
    fn straight_breakline_rows_ends_and_clearing() {
        use crate::settings::{BreaklineSettings, Setting};
        let per = vec![[0.0, 0.0], [200.0, 0.0], [200.0, 100.0], [0.0, 100.0]];
        let def = |v: f64| Setting {
            value: v,
            source: Source::Default,
        };
        let st = LegacyMeshSettings {
            area: "a".into(),
            spacing_dx: Setting {
                value: 20.0,
                source: Source::Text,
            },
            spacing_dy: def(20.0),
            shift_dx: None,
            shift_dy: None,
            min_face_length_ratio: def(0.05),
            breaklines: vec![BreaklineSettings {
                name: "b".into(),
                points: vec![[30.0, 50.0], [170.0, 50.0]],
                parts: vec![(0, 2)],
                near_spacing: def(20.0),
                far_spacing: def(20.0),
                near_repeats: Setting {
                    value: 0,
                    source: Source::Default,
                },
                protection_radius: Setting {
                    value: false,
                    source: Source::Default,
                },
            }],
            connection_lines: vec![],
            refinement_regions: vec![],
            program_version: None,
        };
        let s = generate(&per, &st).unwrap();
        // 7 chords x 2 sides, plus one point pair before and after the line.
        assert_eq!(s.stats.breakline_seeds, 18);
        for q in [
            [20.0, 60.0],
            [20.0, 40.0],
            [180.0, 60.0],
            [180.0, 40.0],
            [40.0, 60.0],
        ] {
            assert!(s.points.contains(&q), "{q:?}");
        }
        // Lattice rows within 10 + 0.75 x 20 = 25 of the line are cleared
        // between its ends; the columns beyond the ends stay.
        assert!(!s.points.contains(&[30.0, 70.0]));
        assert!(!s.points.contains(&[170.0, 30.0]));
        assert!(s.points.contains(&[10.0, 50.0]));
        assert!(s.points.contains(&[190.0, 70.0]));
        assert!(s.points.contains(&[30.0, 90.0]));
        assert_eq!(s.points.len(), 50 - 24 + 18);
    }

    #[test]
    fn hexagon_option_shifts_odd_rows() {
        let per = vec![[0.0, 0.0], [100.0, 0.0], [100.0, 40.0], [0.0, 40.0]];
        use crate::settings::Setting;
        let def = |v: f64| Setting {
            value: v,
            source: Source::Default,
        };
        let st = LegacyMeshSettings {
            area: "a".into(),
            spacing_dx: def(10.0),
            spacing_dy: def(10.0),
            shift_dx: None,
            shift_dy: None,
            min_face_length_ratio: def(0.05),
            breaklines: vec![],
            connection_lines: vec![],
            refinement_regions: vec![],
            program_version: None,
        };
        let sq = generate(&per, &st).unwrap();
        let hx = generate_with(&per, &st, true, false, Clearing::Analytic).unwrap();
        // Row 0 (y = 35) is unchanged; row 1 (y = 25) moves by +5 and loses
        // its last point to the perimeter buffer.
        let row = |s: &SeedSet, y: f64| -> Vec<f64> {
            s.points
                .iter()
                .filter(|p| p[1] == y)
                .map(|p| p[0])
                .collect()
        };
        assert_eq!(row(&sq, 35.0), row(&hx, 35.0));
        assert_eq!(
            row(&hx, 25.0),
            (0..9).map(|j| 10.0 + 10.0 * j as f64).collect::<Vec<_>>()
        );
        assert_eq!(row(&sq, 25.0).len(), 10);
    }

    #[test]
    fn multi_part_region_refines_each_part_only() {
        use crate::settings::{RefinementRegion, Setting};
        let def = |v: f64| Setting {
            value: v,
            source: Source::Default,
        };
        let sq = |x0: f64| {
            vec![
                [x0, 20.0],
                [x0 + 40.0, 20.0],
                [x0 + 40.0, 60.0],
                [x0, 60.0],
                [x0, 20.0],
            ]
        };
        let mut polygon = sq(20.0);
        polygon.extend(sq(140.0));
        let region = RefinementRegion {
            name: "two".into(),
            polygon,
            parts: vec![(0, 5), (5, 5)],
            spacing_dx: 5.0,
            spacing_dy: 5.0,
            perimeter_spacing: 5.0,
            near_repeats: 0,
            far_spacing: 20.0,
            protection_radius: false,
        };
        assert_eq!(region.rings().len(), 2);
        let st = LegacyMeshSettings {
            area: "a".into(),
            spacing_dx: def(20.0),
            spacing_dy: def(20.0),
            shift_dx: None,
            shift_dy: None,
            min_face_length_ratio: def(0.05),
            breaklines: vec![],
            connection_lines: vec![],
            refinement_regions: vec![region],
            program_version: None,
        };
        let per = vec![[0.0, 0.0], [200.0, 0.0], [200.0, 80.0], [0.0, 80.0]];
        let s = generate(&per, &st).unwrap();
        let fine = |x0: f64, x1: f64| {
            s.origin
                .iter()
                .zip(&s.points)
                .filter(|(o, p)| matches!(o, SeedOrigin::Region { .. }) && p[0] > x0 && p[0] < x1)
                .count()
        };
        // Both parts receive a 5 ft lattice; the gap between them none.
        assert!(fine(20.0, 60.0) > 30, "{}", fine(20.0, 60.0));
        assert_eq!(fine(20.0, 60.0), fine(140.0, 180.0));
        assert_eq!(fine(60.0, 140.0), 0);
        // Between the parts: the rings' outside rows only; the base lattice
        // there lies within each ring's clearing reach.
        let gap: Vec<_> = s
            .points
            .iter()
            .zip(&s.origin)
            .filter(|(p, _)| p[0] > 60.0 && p[0] < 140.0)
            .collect();
        assert!(!gap.is_empty());
        assert!(
            gap.iter()
                .all(|(_, o)| matches!(o, SeedOrigin::Breakline { .. }))
        );
    }

    #[test]
    fn discretize_matches_equal_steps() {
        let d = discretize(&[[0.0, 0.0], [10.0, 0.0], [10.0, 5.0]], 4.0).unwrap();
        // L = 15, n = 4, s = 3.75.
        assert_eq!(d.len(), 5);
        assert_eq!(d[1], [3.75, 0.0]);
        assert_eq!(d[3], [10.0, 1.25]);
        assert_eq!(d[4], [10.0, 5.0]);
    }

    #[test]
    fn generate_threaded_matches_single_threaded() {
        use crate::settings::{BreaklineSettings, RefinementRegion, Setting};
        let def = |v: f64| Setting {
            value: v,
            source: Source::Default,
        };
        let per = vec![[0.0, 0.0], [400.0, 0.0], [400.0, 300.0], [0.0, 300.0]];
        // Region extending slightly outside the perimeter on the top edge so
        // `lattice` exercises RAS Mapper's sticky `outer` pass flag across row chunks.
        let region = RefinementRegion {
            name: "r1".into(),
            polygon: vec![
                [40.0, 120.0],
                [180.0, 120.0],
                [180.0, 320.0],
                [40.0, 320.0],
                [40.0, 120.0],
            ],
            parts: vec![(0, 5)],
            spacing_dx: 4.0,
            spacing_dy: 4.0,
            perimeter_spacing: 4.0,
            near_repeats: 1,
            far_spacing: 12.0,
            protection_radius: false,
        };
        let bl = |name: &str, pts: Vec<Point>, near: f64, far: f64| BreaklineSettings {
            name: name.into(),
            parts: vec![(0, pts.len())],
            points: pts,
            near_spacing: Setting {
                value: near,
                source: Source::Text,
            },
            far_spacing: Setting {
                value: far,
                source: Source::Text,
            },
            near_repeats: Setting {
                value: 1,
                source: Source::Text,
            },
            protection_radius: Setting {
                value: false,
                source: Source::Default,
            },
        };
        let st = LegacyMeshSettings {
            area: "a".into(),
            spacing_dx: def(6.0),
            spacing_dy: def(6.0),
            shift_dx: None,
            shift_dy: None,
            min_face_length_ratio: def(0.05),
            breaklines: vec![
                bl("b1", vec![[20.0, 60.0], [380.0, 80.0]], 3.0, 12.0),
                bl("b2", vec![[220.0, 20.0], [260.0, 280.0]], 4.0, 8.0),
                bl("b3", vec![[100.0, 200.0], [350.0, 220.0]], 8.0, 4.0),
            ],
            connection_lines: vec![],
            refinement_regions: vec![region],
            program_version: None,
        };
        for (hex, clearing) in [(false, Clearing::default()), (true, Clearing::Analytic)] {
            let s1 = crate::par::with_threads(1, || generate_with(&per, &st, hex, hex, clearing))
                .unwrap();
            let s8 = crate::par::with_threads(8, || generate_with(&per, &st, hex, hex, clearing))
                .unwrap();
            assert_eq!(s1.points.len(), s8.points.len());
            for (p, q) in s1.points.iter().zip(&s8.points) {
                assert_eq!(p[0].to_bits(), q[0].to_bits());
                assert_eq!(p[1].to_bits(), q[1].to_bits());
            }
            assert_eq!(s1.origin, s8.origin);
            assert_eq!(s1.stats.lattice_points, s8.stats.lattice_points);
            assert_eq!(s1.stats.region_points, s8.stats.region_points);
            assert_eq!(
                s1.stats.cleared_by_breaklines,
                s8.stats.cleared_by_breaklines
            );
            assert_eq!(s1.stats.breakline_candidates, s8.stats.breakline_candidates);
            assert_eq!(s1.stats.breakline_outside, s8.stats.breakline_outside);
            assert_eq!(s1.stats.breakline_deduped, s8.stats.breakline_deduped);
            assert_eq!(s1.stats.breakline_seeds, s8.stats.breakline_seeds);
        }
    }
}
