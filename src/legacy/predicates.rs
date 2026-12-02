//! Robust orientation wrappers (Shewchuk adaptive predicates via the `robust`
//! crate) and the small constructions the legacy mesher needs.
//!
//! Predicates are exact in sign for the given `f64` inputs, provided no
//! intermediate product underflows: the `robust` crate does not guarantee the
//! sign when it does (for example `orient((0,0),(0,1e-200),(1e-200,0))` returns
//! 0 instead of a negative value). Inputs are translated near the origin, and
//! coordinates in projected feet or metres stay far from that range. Constructed points
//! (circumcenters, intersections) are ordinary `f64` arithmetic in coordinates
//! translated near the origin.

use crate::geom::Point;

#[inline]
fn c(p: Point) -> robust::Coord<f64> {
    robust::Coord { x: p[0], y: p[1] }
}

/// Twice the signed area of (a, b, c), exact in sign unless an intermediate
/// product underflows (subnormal-scale coordinate differences), where the
/// `robust` crate gives no guarantee.
#[inline]
pub fn orient(a: Point, b: Point, p: Point) -> f64 {
    robust::orient2d(c(a), c(b), c(p))
}

/// Side of `p` relative to directed line a->b as +1 (left) or -1 (right).
///
/// Exact collinearity is resolved as left. Every consumer uses this one rule, so
/// degenerate configurations (a perimeter vertex exactly on a Voronoi edge, or a
/// Voronoi vertex exactly on the perimeter) are classified consistently.
#[inline]
pub fn side(a: Point, b: Point, p: Point) -> i8 {
    if orient(a, b, p) >= 0.0 { 1 } else { -1 }
}

/// Winding-number point-in-polygon with robust orientation. Points exactly on the
/// boundary have an unspecified result.
pub fn inside(p: Point, ring: &[Point]) -> bool {
    let n = ring.len();
    let mut wn = 0i64;
    for i in 0..n {
        let (a, b) = (ring[i], ring[(i + 1) % n]);
        if a[1] <= p[1] {
            if b[1] > p[1] && orient(a, b, p) > 0.0 {
                wn += 1;
            }
        } else if b[1] <= p[1] && orient(a, b, p) < 0.0 {
            wn -= 1;
        }
    }
    wn != 0
}

/// Circumcenter of a counter-clockwise triangle, or `None` if the construction
/// is numerically degenerate.
pub fn circumcenter(a: Point, b: Point, p: Point) -> Option<Point> {
    let (bx, by) = (b[0] - a[0], b[1] - a[1]);
    let (cx, cy) = (p[0] - a[0], p[1] - a[1]);
    let d = 2.0 * (bx * cy - by * cx);
    if d == 0.0 || !d.is_finite() {
        return None;
    }
    let b2 = bx * bx + by * by;
    let c2 = cx * cx + cy * cy;
    let ux = (cy * b2 - by * c2) / d;
    let uy = (bx * c2 - cx * b2) / d;
    let out = [a[0] + ux, a[1] + uy];
    (out[0].is_finite() && out[1].is_finite()).then_some(out)
}

/// Proper or endpoint-touching segments (a, b) and (p, q) intersect, using the
/// strict sign convention of [`side`] on both segments. This is the directed
/// rule used for clipping ownership; it misses some touching contacts (a zero
/// orientation counts as "left"). Use [`segments_intersect`] for validation.
pub fn segments_cross(a: Point, b: Point, p: Point, q: Point) -> bool {
    side(a, b, p) != side(a, b, q) && side(p, q, a) != side(p, q, b)
}

fn on_segment(a: Point, b: Point, p: Point) -> bool {
    p[0] >= a[0].min(b[0])
        && p[0] <= a[0].max(b[0])
        && p[1] >= a[1].min(b[1])
        && p[1] <= a[1].max(b[1])
}

/// Closed segments (a, b) and (p, q) share at least one point: a proper
/// crossing, an endpoint touching the other segment, or a collinear overlap.
/// Exact in sign (see the module note on underflow).
pub fn segments_intersect(a: Point, b: Point, p: Point, q: Point) -> bool {
    let (o1, o2) = (orient(a, b, p), orient(a, b, q));
    let (o3, o4) = (orient(p, q, a), orient(p, q, b));
    if ((o1 > 0.0 && o2 < 0.0) || (o1 < 0.0 && o2 > 0.0))
        && ((o3 > 0.0 && o4 < 0.0) || (o3 < 0.0 && o4 > 0.0))
    {
        return true;
    }
    (o1 == 0.0 && on_segment(a, b, p))
        || (o2 == 0.0 && on_segment(a, b, q))
        || (o3 == 0.0 && on_segment(p, q, a))
        || (o4 == 0.0 && on_segment(p, q, b))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn circumcenter_of_right_triangle_is_hypotenuse_midpoint() {
        let cc = circumcenter([0.0, 0.0], [2.0, 0.0], [0.0, 2.0]).unwrap();
        assert!((cc[0] - 1.0).abs() < 1e-15 && (cc[1] - 1.0).abs() < 1e-15);
        assert!(circumcenter([0.0, 0.0], [1.0, 1.0], [2.0, 2.0]).is_none());
    }

    #[test]
    fn side_and_inside() {
        let sq = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
        assert!(inside([0.5, 0.5], &sq));
        assert!(!inside([1.5, 0.5], &sq));
        assert_eq!(side([0.0, 0.0], [1.0, 0.0], [0.5, 0.0]), 1);
        assert_eq!(side([0.0, 0.0], [1.0, 0.0], [0.5, -1e-300]), -1);
        assert!(segments_cross(
            [0.0, 0.0],
            [2.0, 2.0],
            [0.0, 2.0],
            [2.0, 0.0]
        ));
        assert!(!segments_cross(
            [0.0, 0.0],
            [1.0, 0.0],
            [0.0, 1.0],
            [1.0, 1.0]
        ));
    }

    #[test]
    fn inclusive_intersection_detects_touching() {
        // T-contact: an endpoint on the other segment's interior.
        assert!(segments_intersect(
            [0.0, 0.0],
            [6.0, 0.0],
            [3.0, 0.0],
            [4.0, 6.0]
        ));
        assert!(segments_intersect(
            [0.0, 0.0],
            [6.0, 0.0],
            [2.0, 6.0],
            [3.0, 0.0]
        ));
        // The directed rule misses the second contact (zero counts as left).
        assert!(!segments_cross(
            [0.0, 0.0],
            [6.0, 0.0],
            [2.0, 6.0],
            [3.0, 0.0]
        ));
        // Collinear overlap and collinear disjoint.
        assert!(segments_intersect(
            [0.0, 0.0],
            [2.0, 0.0],
            [1.0, 0.0],
            [3.0, 0.0]
        ));
        assert!(!segments_intersect(
            [0.0, 0.0],
            [1.0, 0.0],
            [2.0, 0.0],
            [3.0, 0.0]
        ));
        assert!(!segments_intersect(
            [0.0, 0.0],
            [1.0, 1.0],
            [0.0, 2.0],
            [1.0, 3.0]
        ));
    }
}
