//! Robust planar predicates for the face-centric mesher.
//!
//! Orientation signs are exact for the given `f64` inputs (Shewchuk adaptive
//! predicates via the `robust` crate). Constructed points are ordinary `f64`
//! arithmetic.

use crate::geom::Point;

#[inline]
fn c(p: Point) -> robust::Coord<f64> {
    robust::Coord { x: p[0], y: p[1] }
}

/// Twice the signed area of (a, b, p), exact in sign.
#[inline]
pub fn orient(a: Point, b: Point, p: Point) -> f64 {
    robust::orient2d(c(a), c(b), c(p))
}

#[inline]
fn sign(x: f64) -> i8 {
    if x > 0.0 {
        1
    } else if x < 0.0 {
        -1
    } else {
        0
    }
}

/// `p` lies within the axis-aligned bounding box of segment ab (closed).
#[inline]
fn in_box(a: Point, b: Point, p: Point) -> bool {
    p[0] >= a[0].min(b[0])
        && p[0] <= a[0].max(b[0])
        && p[1] >= a[1].min(b[1])
        && p[1] <= a[1].max(b[1])
}

/// `p` lies on the closed segment ab (exact).
pub fn on_segment(a: Point, b: Point, p: Point) -> bool {
    orient(a, b, p) == 0.0 && in_box(a, b, p)
}

/// Relation between two closed segments.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SegRelation {
    Disjoint,
    /// Interiors cross at a single point.
    Cross,
    /// The segments meet at exactly one point that is an endpoint of at least one of them.
    Touch,
    /// Collinear with a shared stretch of positive length.
    Overlap,
}

/// Exact classification of closed segments ab and cd.
pub fn seg_relation(a: Point, b: Point, p: Point, q: Point) -> SegRelation {
    let o1 = sign(orient(a, b, p));
    let o2 = sign(orient(a, b, q));
    let o3 = sign(orient(p, q, a));
    let o4 = sign(orient(p, q, b));
    if o1 == 0 && o2 == 0 {
        // Collinear: project on the dominant axis.
        let ax = if (b[0] - a[0]).abs() >= (b[1] - a[1]).abs() {
            0
        } else {
            1
        };
        let (s0, s1) = (a[ax].min(b[ax]), a[ax].max(b[ax]));
        let (t0, t1) = (p[ax].min(q[ax]), p[ax].max(q[ax]));
        let lo = s0.max(t0);
        let hi = s1.min(t1);
        return if lo < hi {
            SegRelation::Overlap
        } else if lo == hi {
            SegRelation::Touch
        } else {
            SegRelation::Disjoint
        };
    }
    if o1 * o2 < 0 && o3 * o4 < 0 {
        return SegRelation::Cross;
    }
    if (o1 == 0 && in_box(a, b, p))
        || (o2 == 0 && in_box(a, b, q))
        || (o3 == 0 && in_box(p, q, a))
        || (o4 == 0 && in_box(p, q, b))
    {
        return SegRelation::Touch;
    }
    SegRelation::Disjoint
}

/// Winding-number containment. `None` when `p` lies exactly on the ring.
pub fn winding_inside(p: Point, ring: &[Point]) -> Option<bool> {
    let n = ring.len();
    let mut wn = 0i64;
    for i in 0..n {
        let (a, b) = (ring[i], ring[(i + 1) % n]);
        if on_segment(a, b, p) {
            return None;
        }
        if a[1] <= p[1] {
            if b[1] > p[1] && orient(a, b, p) > 0.0 {
                wn += 1;
            }
        } else if b[1] <= p[1] && orient(a, b, p) < 0.0 {
            wn -= 1;
        }
    }
    Some(wn != 0)
}

/// [`winding_inside`] for many points against one ring: the ring's edges
/// bucketed by horizontal band.
///
/// An edge can change the winding number or contain `p` only when its closed
/// y-range holds `p[1]` (`on_segment` includes the box test), and every such
/// edge is registered in the band of `p[1]`. [`RingIndex::inside`] runs the same
/// exact tests on that band's edges, so it returns `winding_inside`'s value.
#[derive(Debug, Clone)]
pub struct RingIndex<'a> {
    ring: &'a [Point],
    y0: f64,
    cell: f64,
    /// Edge indexes per band, `starts[k]..starts[k + 1]` into `edges`.
    starts: Vec<u32>,
    edges: Vec<u32>,
}

impl<'a> RingIndex<'a> {
    pub fn new(ring: &'a [Point]) -> Self {
        let n = ring.len();
        let (mut y0, mut y1, mut dy) = (f64::INFINITY, f64::NEG_INFINITY, 0.0);
        for i in 0..n {
            let (a, b) = (ring[i], ring[(i + 1) % n]);
            y0 = y0.min(a[1]);
            y1 = y1.max(a[1]);
            dy += (b[1] - a[1]).abs();
        }
        let bands = if n == 0 || !(y1 > y0 && y0.is_finite() && y1.is_finite()) {
            1
        } else {
            // About one edge-height per band, at most n bands.
            let mean = dy / n as f64;
            (((y1 - y0) / mean.max((y1 - y0) / n as f64)).ceil() as usize).clamp(1, n.max(1))
        };
        let cell = if bands > 1 {
            (y1 - y0) / bands as f64
        } else {
            f64::INFINITY
        };
        let band = |y: f64| -> usize {
            if !(cell.is_finite()) {
                return 0;
            }
            (((y - y0) / cell).floor().max(0.0) as usize).min(bands - 1)
        };
        let mut count = vec![0u32; bands + 1];
        let span = |i: usize| {
            let (a, b) = (ring[i], ring[(i + 1) % n]);
            (band(a[1].min(b[1])), band(a[1].max(b[1])))
        };
        for i in 0..n {
            let (k0, k1) = span(i);
            for k in k0..=k1 {
                count[k + 1] += 1;
            }
        }
        for k in 0..bands {
            count[k + 1] += count[k];
        }
        let mut fill = count.clone();
        let mut edges = vec![0u32; count[bands] as usize];
        for i in 0..n {
            let (k0, k1) = span(i);
            for k in k0..=k1 {
                edges[fill[k] as usize] = i as u32;
                fill[k] += 1;
            }
        }
        RingIndex {
            ring,
            y0,
            cell,
            starts: count,
            edges,
        }
    }

    /// Same result as `winding_inside(p, ring)`.
    pub fn inside(&self, p: Point) -> Option<bool> {
        let n = self.ring.len();
        let bands = self.starts.len() - 1;
        if !p[1].is_finite() {
            return winding_inside(p, self.ring);
        }
        let k = if self.cell.is_finite() {
            (((p[1] - self.y0) / self.cell).floor().max(0.0) as usize).min(bands - 1)
        } else {
            0
        };
        let mut wn = 0i64;
        let mut on = false;
        for &i in &self.edges[self.starts[k] as usize..self.starts[k + 1] as usize] {
            let i = i as usize;
            let (a, b) = (self.ring[i], self.ring[(i + 1) % n]);
            if on_segment(a, b, p) {
                on = true;
                break;
            }
            if a[1] <= p[1] {
                if b[1] > p[1] && orient(a, b, p) > 0.0 {
                    wn += 1;
                }
            } else if b[1] <= p[1] && orient(a, b, p) < 0.0 {
                wn -= 1;
            }
        }
        if on { None } else { Some(wn != 0) }
    }
}

/// Distance from `p` to segment ab.
pub fn point_segment_distance(p: Point, a: Point, b: Point) -> f64 {
    let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
    let l2 = dx * dx + dy * dy;
    let t = if l2 > 0.0 {
        (((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / l2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let (x, y) = (a[0] + t * dx, a[1] + t * dy);
    (p[0] - x).hypot(p[1] - y)
}

/// Circumcenter of triangle (a, b, p), or `None` when degenerate.
pub fn circumcenter(a: Point, b: Point, p: Point) -> Option<Point> {
    let (bx, by) = (b[0] - a[0], b[1] - a[1]);
    let (cx, cy) = (p[0] - a[0], p[1] - a[1]);
    let d = 2.0 * (bx * cy - by * cx);
    if d == 0.0 || !d.is_finite() {
        return None;
    }
    let b2 = bx * bx + by * by;
    let c2 = cx * cx + cy * cy;
    let out = [
        a[0] + (cy * b2 - by * c2) / d,
        a[1] + (bx * c2 - cx * b2) / d,
    ];
    (out[0].is_finite() && out[1].is_finite()).then_some(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn relations() {
        use SegRelation::*;
        let o = [0.0, 0.0];
        assert_eq!(seg_relation(o, [2.0, 2.0], [0.0, 2.0], [2.0, 0.0]), Cross);
        assert_eq!(seg_relation(o, [1.0, 0.0], [1.0, 0.0], [1.0, 1.0]), Touch);
        assert_eq!(seg_relation(o, [1.0, 0.0], [0.5, 0.0], [0.5, 1.0]), Touch);
        assert_eq!(seg_relation(o, [2.0, 0.0], [1.0, 0.0], [3.0, 0.0]), Overlap);
        assert_eq!(seg_relation(o, [1.0, 0.0], [1.0, 0.0], [3.0, 0.0]), Touch);
        assert_eq!(
            seg_relation(o, [1.0, 0.0], [2.0, 0.0], [3.0, 0.0]),
            Disjoint
        );
        assert_eq!(
            seg_relation(o, [1.0, 0.0], [0.0, 1.0], [1.0, 1.0]),
            Disjoint
        );
    }

    #[test]
    fn winding() {
        let sq = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
        assert_eq!(winding_inside([0.5, 0.5], &sq), Some(true));
        assert_eq!(winding_inside([1.5, 0.5], &sq), Some(false));
        assert_eq!(winding_inside([1.0, 0.5], &sq), None);
        let mut cw = sq;
        cw.reverse();
        assert_eq!(winding_inside([0.5, 0.5], &cw), Some(true));
    }

    #[test]
    fn circumcenter_right_triangle() {
        let cc = circumcenter([0.0, 0.0], [2.0, 0.0], [0.0, 2.0]).unwrap();
        assert!((cc[0] - 1.0).abs() < 1e-15 && (cc[1] - 1.0).abs() < 1e-15);
        assert!(circumcenter([0.0, 0.0], [1.0, 1.0], [2.0, 2.0]).is_none());
    }

    /// `RingIndex::inside` equals `winding_inside` for points inside, outside,
    /// on vertices, on edges, on vertex rows and above or below the ring.
    #[test]
    fn ring_index_matches_winding_inside() {
        let mut seed = 0x2545_F491_4F6C_DD1Du64;
        let mut rnd = move || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            (seed >> 11) as f64 / (1u64 << 53) as f64
        };
        // A wavy ring with horizontal and vertical runs and repeated y values.
        let mut ring: Vec<Point> = Vec::new();
        for i in 0..400 {
            ring.push([i as f64 * 5.0, (i as f64 * 0.21).sin() * 40.0]);
        }
        for i in 0..50 {
            ring.push([2000.0, i as f64 * 20.0]);
        }
        for i in 0..400 {
            ring.push([2000.0 - i as f64 * 5.0, 1000.0 + ((i % 7) as f64) * 10.0]);
        }
        ring.push([0.0, 600.0]);
        ring.push([0.0, 600.0 - 1e-9]);
        for ring in [
            ring.clone(),
            ring.iter().rev().copied().collect::<Vec<_>>(),
            vec![[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]],
        ] {
            let ix = RingIndex::new(&ring);
            let mut pts: Vec<Point> = (0..20000)
                .map(|_| [rnd() * 2200.0 - 100.0, rnd() * 1300.0 - 150.0])
                .collect();
            pts.extend(ring.iter().copied());
            for w in ring.windows(2) {
                pts.push([0.5 * (w[0][0] + w[1][0]), 0.5 * (w[0][1] + w[1][1])]);
                pts.push([rnd() * 2000.0, w[0][1]]);
            }
            for p in pts {
                assert_eq!(ix.inside(p), winding_inside(p, &ring), "{p:?}");
            }
        }
    }
}
