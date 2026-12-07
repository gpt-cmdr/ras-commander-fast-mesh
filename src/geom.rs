//! Planar geometry primitives.
//!
//! Predicates use plain `f64` arithmetic. They are adequate for validating
//! existing meshes; production meshing must replace them with robust
//! (adaptive-precision) predicates before relying on them for construction.

/// Planar coordinate in the mesh's projected CRS units.
pub type Point = [f64; 2];

/// Twice the signed area of triangle (a, b, c); positive when counter-clockwise.
pub fn orient2d(a: Point, b: Point, c: Point) -> f64 {
    (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
}

/// Signed polygon area (shoelace); positive for counter-clockwise rings.
pub fn signed_area(ring: &[Point]) -> f64 {
    let n = ring.len();
    if n < 3 {
        return 0.0;
    }
    // Translate to the first vertex to limit cancellation at state-plane magnitudes.
    let o = ring[0];
    let mut twice = 0.0;
    for i in 0..n {
        let p = ring[i];
        let q = ring[(i + 1) % n];
        twice += (p[0] - o[0]) * (q[1] - o[1]) - (q[0] - o[0]) * (p[1] - o[1]);
    }
    0.5 * twice
}

pub fn distance(a: Point, b: Point) -> f64 {
    (b[0] - a[0]).hypot(b[1] - a[1])
}

pub fn midpoint(a: Point, b: Point) -> Point {
    [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])]
}

/// True when every turn of a counter-clockwise ring is a left turn (or collinear
/// within `tol`, expressed as twice-area per squared edge-length scale).
pub fn is_convex_ccw(ring: &[Point], tol: f64) -> bool {
    let n = ring.len();
    (0..n).all(|i| {
        let a = ring[i];
        let b = ring[(i + 1) % n];
        let c = ring[(i + 2) % n];
        // The hypot product (not `sqrt(ab2 * bc2)`): the squared product
        // overflows to infinity for edges above ~1e77 and underflows to
        // zero for edges below ~1e-81, either of which silently corrupts
        // the tolerance test. `hypot` scales internally across the range.

        let scale = distance(a, b) * distance(b, c);
        orient2d(a, b, c) >= -tol * scale.max(f64::MIN_POSITIVE)
    })
}

/// Point-in-polygon test (even-odd rule); boundary points are not guaranteed either way.
pub fn point_in_polygon(p: Point, ring: &[Point]) -> bool {
    let mut inside = false;
    let n = ring.len();
    let mut j = n.wrapping_sub(1);
    for i in 0..n {
        let (a, b) = (ring[i], ring[j]);
        if (a[1] > p[1]) != (b[1] > p[1]) {
            let x = a[0] + (p[1] - a[1]) * (b[0] - a[0]) / (b[1] - a[1]);
            if p[0] < x {
                inside = !inside;
            }
        }
        j = i;
    }
    inside
}

/// Proper or touching intersection between closed segments ab and cd.
pub fn segments_intersect(a: Point, b: Point, c: Point, d: Point) -> bool {
    let d1 = orient2d(c, d, a);
    let d2 = orient2d(c, d, b);
    let d3 = orient2d(a, b, c);
    let d4 = orient2d(a, b, d);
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
    (d1 == 0.0 && on(c, d, a))
        || (d2 == 0.0 && on(c, d, b))
        || (d3 == 0.0 && on(a, b, c))
        || (d4 == 0.0 && on(a, b, d))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn area_and_orientation() {
        let sq = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
        assert_eq!(signed_area(&sq), 1.0);
        let mut cw = sq;
        cw.reverse();
        assert_eq!(signed_area(&cw), -1.0);
        assert!(is_convex_ccw(&sq, 1e-12));
        assert!(point_in_polygon([0.5, 0.5], &sq));
        assert!(!point_in_polygon([1.5, 0.5], &sq));
    }

    #[test]
    fn convexity_holds_at_extreme_scales() {
        // Regression: a `sqrt(ab2 * bc2)` tolerance scale overflows to
        // infinity above ~1e77 (accepting every turn) and underflows to
        // zero below ~1e-81. The hypot product must keep both verdicts.
        let concave = [[0.0, 0.0], [2.0, 0.0], [1.0, 0.5], [2.0, 2.0], [0.0, 2.0]];
        let square = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
        for s in [1e80, 1e-90] {
            let scaled = |ring: &[[f64; 2]]| -> Vec<Point> {
                ring.iter().map(|p| [p[0] * s, p[1] * s]).collect()
            };
            assert!(!is_convex_ccw(&scaled(&concave), 1e-9), "scale {s}");
            assert!(is_convex_ccw(&scaled(&square), 1e-9), "scale {s}");
        }
        // Distinguishes the formulas at the underflow end: the squared
        // product scales to zero here, so this within-tolerance turn is
        // only accepted with the hypot product.
        let near_collinear = [
            [0.0, 0.0],
            [1.0, 0.0],
            [2.0, -1e-10],
            [2.0, 1.0],
            [0.0, 1.0],
        ];
        let tiny: Vec<Point> = near_collinear
            .iter()
            .map(|p| [p[0] * 1e-90, p[1] * 1e-90])
            .collect();
        assert!(is_convex_ccw(&tiny, 1e-9));
    }

    #[test]
    fn area_is_translation_tolerant() {
        let o = [2_000_000.123, 300_000.456];
        let sq: Vec<Point> = [[0.0, 0.0], [50.0, 0.0], [50.0, 50.0], [0.0, 50.0]]
            .iter()
            .map(|p| [p[0] + o[0], p[1] + o[1]])
            .collect();
        assert!((signed_area(&sq) - 2500.0).abs() < 1e-6);
    }

    #[test]
    fn segment_intersection() {
        assert!(segments_intersect(
            [0.0, 0.0],
            [2.0, 2.0],
            [0.0, 2.0],
            [2.0, 0.0]
        ));
        assert!(!segments_intersect(
            [0.0, 0.0],
            [1.0, 0.0],
            [0.0, 1.0],
            [1.0, 1.0]
        ));
        assert!(segments_intersect(
            [0.0, 0.0],
            [1.0, 0.0],
            [1.0, 0.0],
            [1.0, 1.0]
        ));
    }
}
