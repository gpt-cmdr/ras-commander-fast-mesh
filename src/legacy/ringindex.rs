//! Uniform-grid index over the segments of a closed ring (a perimeter).
//!
//! Point-in-polygon, distance-to-ring and segment-overlap queries against a
//! long perimeter were O(perimeter vertices) per query, which made mesh
//! construction O(cells x perimeter vertices). The index answers the same
//! queries from the grid cells a query can touch. Results are identical to the
//! brute-force versions: the same predicates and formulas run on a subset of
//! segments that provably contains every segment that can affect the result,
//! and candidate lists are returned in ascending segment order.

use super::predicates::orient;
use crate::geom::Point;

/// Relative accuracy [`RingIndex::at_least`] requires of its distance function
/// (about 8 times what HEC's Pythagorean segment distance needs).
pub const AT_LEAST_REL: f64 = 1e-6;

pub struct RingIndex<'a> {
    ring: &'a [Point],
    /// The vertex after each vertex in its part.
    next: Vec<u32>,
    x0: f64,
    y0: f64,
    x1: f64,
    y1: f64,
    h: f64,
    nx: usize,
    ny: usize,
    /// Flat CSR over the `nx * ny` grid cells: cell `c` owns
    /// `cell_segs[cell_start[c]..cell_start[c + 1]]`, stored in strictly
    /// ascending segment order.
    cell_start: Vec<u32>,
    cell_segs: Vec<u32>,
    /// The first grid column of each segment's bounding box.
    seg_cx0: Vec<u32>,
    /// The longest segment (Euclidean length), for [`Self::at_least`]'s bound.
    max_seg_len: f64,
}

impl<'a> RingIndex<'a> {
    pub fn new(ring: &'a [Point]) -> Self {
        let n = ring.len();
        Self::with_next(ring, (0..n).map(|i| ((i + 1) % n) as u32).collect())
    }

    /// An index over several closed parts stored one after another: `next[i]`
    /// is the vertex after `i` in its part. Holes run clockwise, so the
    /// winding number is zero inside them.
    pub fn with_next(ring: &'a [Point], next: Vec<u32>) -> Self {
        let n = ring.len();
        let (mut x0, mut y0, mut x1, mut y1) =
            (f64::INFINITY, f64::INFINITY, -f64::INFINITY, -f64::INFINITY);
        for p in ring {
            x0 = x0.min(p[0]);
            y0 = y0.min(p[1]);
            x1 = x1.max(p[0]);
            y1 = y1.max(p[1]);
        }
        let side = ((n as f64).sqrt() * 2.0).clamp(1.0, 2048.0);
        let h = ((x1 - x0).max(y1 - y0) / side).max(f64::MIN_POSITIVE);
        let nx = (((x1 - x0) / h).floor() as usize + 1).max(1);
        let ny = (((y1 - y0) / h).floor() as usize + 1).max(1);
        let n_cells = nx * ny;
        let cell_of = |x: f64, y: f64| -> (usize, usize) {
            let cx = ((x - x0) / h).floor().clamp(0.0, (nx - 1) as f64) as usize;
            let cy = ((y - y0) / h).floor().clamp(0.0, (ny - 1) as f64) as usize;
            (cx, cy)
        };
        let mut cell_start = vec![0u32; n_cells + 1];
        let mut seg_cx0 = vec![0u32; n];
        let mut bounds: Vec<(u32, u32, u32, u32)> = Vec::with_capacity(n);
        let mut max_seg_len = 0.0f64;
        for i in 0..n {
            let (a, b) = (ring[i], ring[next[i] as usize]);
            max_seg_len = max_seg_len.max((b[0] - a[0]).hypot(b[1] - a[1]));
            let (cx0, cy0) = cell_of(a[0].min(b[0]), a[1].min(b[1]));
            let (cx1, cy1) = cell_of(a[0].max(b[0]), a[1].max(b[1]));
            seg_cx0[i] = cx0 as u32;
            bounds.push((cx0 as u32, cy0 as u32, cx1 as u32, cy1 as u32));
            for cy in cy0..=cy1 {
                let row = cy * nx;
                for cx in cx0..=cx1 {
                    cell_start[row + cx + 1] += 1;
                }
            }
        }
        for c in 0..n_cells {
            cell_start[c + 1] += cell_start[c];
        }
        let mut fill = cell_start.clone();
        let mut cell_segs = vec![0u32; cell_start[n_cells] as usize];
        for (i, &(cx0, cy0, cx1, cy1)) in bounds.iter().enumerate() {
            for cy in cy0 as usize..=cy1 as usize {
                let row = cy * nx;
                for cx in cx0 as usize..=cx1 as usize {
                    let slot = &mut fill[row + cx];
                    cell_segs[*slot as usize] = i as u32;
                    *slot += 1;
                }
            }
        }
        Self {
            ring,
            next,
            x0,
            y0,
            x1,
            y1,
            h,
            nx,
            ny,
            cell_start,
            cell_segs,
            seg_cx0,
            max_seg_len,
        }
    }

    #[inline]
    fn cell_slice(&self, idx: usize) -> &[u32] {
        let s = self.cell_start[idx] as usize;
        let e = self.cell_start[idx + 1] as usize;
        &self.cell_segs[s..e]
    }

    fn cell(&self, x: f64, y: f64) -> (usize, usize) {
        let cx = ((x - self.x0) / self.h)
            .floor()
            .clamp(0.0, (self.nx - 1) as f64) as usize;
        let cy = ((y - self.y0) / self.h)
            .floor()
            .clamp(0.0, (self.ny - 1) as f64) as usize;
        (cx, cy)
    }

    /// Segments whose cells overlap the box, ascending and unique, written into
    /// a caller-owned buffer so hot loops avoid repeated heap allocations.
    pub fn segments_in_into(&self, b: [f64; 4], out: &mut Vec<usize>) {
        out.clear();
        if b[0] > self.x1 || b[2] < self.x0 || b[1] > self.y1 || b[3] < self.y0 {
            return;
        }
        let (cx0, cy0) = self.cell(b[0], b[1]);
        let (cx1, cy1) = self.cell(b[2], b[3]);
        if cx0 == cx1 && cy0 == cy1 {
            // Every cell's CSR slice is already strictly ascending and unique.
            out.extend(
                self.cell_slice(cy0 * self.nx + cx0)
                    .iter()
                    .map(|&i| i as usize),
            );
            return;
        }
        for cy in cy0..=cy1 {
            let row = cy * self.nx;
            for cx in cx0..=cx1 {
                out.extend(self.cell_slice(row + cx).iter().map(|&i| i as usize));
            }
        }
        out.sort_unstable();
        out.dedup();
    }

    /// Segments whose cells overlap the box, ascending and unique.
    pub fn segments_in(&self, b: [f64; 4]) -> Vec<usize> {
        let mut out = Vec::new();
        self.segments_in_into(b, &mut out);
        out
    }

    /// Whether any segment registered in a cell overlapping `b` satisfies
    /// `pred` (zero allocation, short-circuits on the first hit).
    pub fn any_segment_in(&self, b: [f64; 4], mut pred: impl FnMut(usize) -> bool) -> bool {
        if b[0] > self.x1 || b[2] < self.x0 || b[1] > self.y1 || b[3] < self.y0 {
            return false;
        }
        let (cx0, cy0) = self.cell(b[0], b[1]);
        let (cx1, cy1) = self.cell(b[2], b[3]);
        for cy in cy0..=cy1 {
            let row = cy * self.nx;
            for cx in cx0..=cx1 {
                for &i in self.cell_slice(row + cx) {
                    if pred(i as usize) {
                        return true;
                    }
                }
            }
        }
        false
    }

    /// Same result as [`super::predicates::inside`] (winding number, robust
    /// orientation), from the segments that can cross the ray `p -> +x`.
    pub fn inside(&self, p: Point) -> bool {
        if !(p[1] >= self.y0 && p[1] <= self.y1 && p[0] <= self.x1) {
            return false;
        }
        // The segments `segments_in([p.x, p.y, x1, p.y])` returns, each once:
        // a segment is counted in the first of its columns on this row the
        // ray reaches. The winding number is an integer sum, so the visiting
        // order does not matter.
        let (cxp, cy) = self.cell(p[0], p[1]);
        let (cxe, _) = self.cell(self.x1, p[1]);
        let row = cy * self.nx;
        let mut wn = 0i64;
        for cx in cxp..=cxe {
            for &i in self.cell_slice(row + cx) {
                let i = i as usize;
                if self.seg_cx0[i].max(cxp as u32) != cx as u32 {
                    continue;
                }
                let (a, b) = (self.ring[i], self.ring[self.next[i] as usize]);
                if a[1] <= p[1] {
                    if b[1] > p[1] && orient(a, b, p) > 0.0 {
                        wn += 1;
                    }
                } else if b[1] <= p[1] && orient(a, b, p) < 0.0 {
                    wn -= 1;
                }
            }
        }
        wn != 0
    }

    /// `self.distance(p, seg_dist) > r`, from the segments near `p` only: a
    /// segment within `r` of `p` has a point in the box `p ± r` and so is
    /// registered in a cell the box overlaps. The box is widened slightly so
    /// that rounding in `seg_dist` cannot hide a segment at distance `r`.
    pub fn farther_than(
        &self,
        p: Point,
        r: f64,
        seg_dist: impl Fn(Point, Point, Point) -> f64,
    ) -> bool {
        if self.ring.is_empty() {
            return f64::INFINITY > r;
        }
        let m = r.abs() * (1.0 + 1e-6)
            + 1e-9
                * (self.x1 - self.x0)
                    .max(self.y1 - self.y0)
                    .max(p[0].abs())
                    .max(p[1].abs());
        let b = [p[0] - m, p[1] - m, p[0] + m, p[1] + m];
        if b[0] > self.x1 || b[2] < self.x0 || b[1] > self.y1 || b[3] < self.y0 {
            return self.distance(p, seg_dist) > r;
        }
        let (cx0, cy0) = self.cell(b[0], b[1]);
        let (cx1, cy1) = self.cell(b[2], b[3]);
        for cy in cy0..=cy1 {
            let row = cy * self.nx;
            for cx in cx0..=cx1 {
                for &i in self.cell_slice(row + cx) {
                    let i = i as usize;
                    // `<=`: a NaN distance is skipped, as `f64::min` skips it.
                    if seg_dist(p, self.ring[i], self.ring[self.next[i] as usize]) <= r {
                        return false;
                    }
                }
            }
        }
        true
    }

    /// `self.distance(p, seg_dist) >= r`, decided from the segments near `p`
    /// when that is provably the same answer, and otherwise by `distance`.
    ///
    /// `seg_dist` must be within `AT_LEAST_REL * (d + L) + eps * |coordinates|`
    /// of the true distance `d` from `p` to each segment of length `L`. Both
    /// callers' functions are: the clamped projection is accurate to a few
    /// ulps, and HEC's Pythagorean form (`seeds701::seg_dist`,
    /// `sqrt(da * da - proj * proj)`) loses at most about
    /// `sqrt(64 eps) * |p - a| <= 1.2e-7 * (d + L)` to cancellation.
    ///
    /// The search box `p ± m` uses `m = (|r| + AT_LEAST_REL * L_max) /
    /// (1 - 2 AT_LEAST_REL)` plus a rounding margin. Then:
    /// - a segment outside the box has `d > m`, so its `seg_dist` is above
    ///   `r`: if every segment in the box is at least `r`, so is `distance`'s
    ///   minimum, whichever segments its search visits;
    /// - with `m <= h` the box lies inside `distance`'s first search box
    ///   (`p ± h`), so a segment in the box nearer than `r` is also in every
    ///   set `distance` minimizes over, and `distance` is below `r` too.
    ///
    /// When `m > h`, `r` is not finite or `p` is not, `distance` decides.
    pub fn at_least(
        &self,
        p: Point,
        r: f64,
        seg_dist: impl Fn(Point, Point, Point) -> f64,
    ) -> bool {
        if self.ring.is_empty() {
            return f64::INFINITY >= r;
        }
        if !r.is_finite() || !p[0].is_finite() || !p[1].is_finite() {
            return self.distance(p, seg_dist) >= r;
        }
        let m = (r.abs() + AT_LEAST_REL * self.max_seg_len) / (1.0 - 2.0 * AT_LEAST_REL)
            + 1e-9
                * (self.x1 - self.x0)
                    .max(self.y1 - self.y0)
                    .max(p[0].abs())
                    .max(p[1].abs());
        let b = [p[0] - m, p[1] - m, p[0] + m, p[1] + m];
        if m > self.h
            || m.is_nan()
            || b[0] > self.x1
            || b[2] < self.x0
            || b[1] > self.y1
            || b[3] < self.y0
        {
            return self.distance(p, seg_dist) >= r;
        }
        let (cx0, cy0) = self.cell(b[0], b[1]);
        let (cx1, cy1) = self.cell(b[2], b[3]);
        for cy in cy0..=cy1 {
            let row = cy * self.nx;
            for cx in cx0..=cx1 {
                for &i in self.cell_slice(row + cx) {
                    let i = i as usize;
                    // `<`: a NaN distance is skipped, as `f64::min` skips it.
                    if seg_dist(p, self.ring[i], self.ring[self.next[i] as usize]) < r {
                        return false;
                    }
                }
            }
        }
        true
    }
    /// Distance from `p` to the ring, computed per segment by `seg_dist`; the
    /// minimum over the segments within the smallest sufficient search box.
    pub fn distance(&self, p: Point, seg_dist: impl Fn(Point, Point, Point) -> f64) -> f64 {
        let n = self.ring.len();
        let mut r = self.h;
        let span = (self.x1 - self.x0).max(self.y1 - self.y0);
        let far = (p[0] - self.x0)
            .abs()
            .max((p[0] - self.x1).abs())
            .max((p[1] - self.y0).abs())
            .max((p[1] - self.y1).abs())
            + span;
        let mut segs: Vec<usize> = Vec::new();
        loop {
            let all = r >= far;
            let d = if all {
                (0..n)
                    .map(|i| seg_dist(p, self.ring[i], self.ring[self.next[i] as usize]))
                    .fold(f64::INFINITY, f64::min)
            } else {
                self.segments_in_into([p[0] - r, p[1] - r, p[0] + r, p[1] + r], &mut segs);
                segs.iter()
                    .map(|&i| seg_dist(p, self.ring[i], self.ring[self.next[i] as usize]))
                    .fold(f64::INFINITY, f64::min)
            };
            if all || d <= r {
                return d;
            }
            r *= 2.0;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::legacy::predicates::inside;

    #[test]
    fn matches_brute_force() {
        // A star-shaped 40-gon with collinear and axis-aligned pieces.
        let mut ring = Vec::new();
        for k in 0..40 {
            let a = k as f64 * std::f64::consts::TAU / 40.0;
            let r = if k % 2 == 0 { 100.0 } else { 37.5 };
            ring.push([(r * a.cos()).round(), (r * a.sin()).round()]);
        }
        let idx = RingIndex::new(&ring);
        let d = |p: Point, a: Point, b: Point| {
            let (abx, aby) = (b[0] - a[0], b[1] - a[1]);
            let l2 = abx * abx + aby * aby;
            let t = if l2 > 0.0 {
                (((p[0] - a[0]) * abx + (p[1] - a[1]) * aby) / l2).clamp(0.0, 1.0)
            } else {
                0.0
            };
            crate::geom::distance(p, [a[0] + t * abx, a[1] + t * aby])
        };
        let n = ring.len();
        let mut scratch = Vec::new();
        for i in -120..=120 {
            for j in -120..=120 {
                let p = [i as f64 * 1.01 + 0.5, j as f64 * 0.99];
                assert_eq!(idx.inside(p), inside(p, &ring), "{p:?}");
                let brute = (0..n)
                    .map(|k| d(p, ring[k], ring[(k + 1) % n]))
                    .fold(f64::INFINITY, f64::min);
                assert_eq!(idx.distance(p, d), brute, "{p:?}");
                for r in [0.0, 0.01, 0.5, 3.0, 40.0, brute] {
                    assert_eq!(idx.farther_than(p, r, d), brute > r, "{p:?} {r}");
                    assert_eq!(idx.at_least(p, r, d), brute >= r, "{p:?} {r}");
                }
            }
        }
        // On a vertex row and column.
        for &p in &ring {
            assert_eq!(idx.inside(p), inside(p, &ring));
            let b = [p[0] - 1.0, p[1] - 1.0, p[0] + 1.0, p[1] + 1.0];
            idx.segments_in_into(b, &mut scratch);
            assert_eq!(scratch, idx.segments_in(b));
            assert!(idx.any_segment_in(b, |k| scratch.contains(&k)));
            assert!(!idx.any_segment_in(b, |_| false));
        }
        // Threaded `inside` matches single-threaded bit-for-bit.
        let pts: Vec<Point> = (-60..=60)
            .flat_map(|i| (-60..=60).map(move |j| [i as f64 * 1.7 + 0.25, j as f64 * 1.7 - 0.1]))
            .collect();
        let one =
            crate::par::with_threads(1, || crate::par::map(pts.len(), 64, |i| idx.inside(pts[i])));
        let many =
            crate::par::with_threads(8, || crate::par::map(pts.len(), 64, |i| idx.inside(pts[i])));
        assert_eq!(one, many);
    }
}
