//! HEC-RAS 7.0.1's coordinate formulas for facepoints, so that the written
//! coordinates are bit-identical, not only within tolerance.
//!
//! HEC-RAS computes every facepoint in absolute coordinates:
//! - an interior facepoint is the circumcentre of the creating cell's centre
//!   `a` and the centres `b` and `c` of the cells across the creating cell's
//!   face that leaves the facepoint and the face that enters it, by the
//!   centre formula below, in that argument order;
//! - a perimeter facepoint is where the ray from the midpoint of two cell
//!   centres, perpendicular to them, first meets the perimeter;
//! - a collapse puts the merged facepoint at `(a + b) * 0.5`, and a breakline
//!   move uses the nearest point `a + t (b - a)` of a line segment.
//!
//! The formulas reproduce RAS Mapper 7.0.1's results. Each comes in
//! the two arithmetics HEC-RAS runs it with ([`TinArithmetic`]). HEC-RAS takes
//! lengths with `Math.Pow(x, 2)` and `Math.Pow(s, 0.5)`; [`super::netpow`]
//! returns what .NET Framework returns for them on the matching host (x64 for
//! double arithmetic, x86 for x87).

use super::mesh_tin::TinArithmetic;
use super::netpow::{self, NetHost};
use super::x87::Ext;
use crate::geom::Point;

/// The floating-point unit HEC-RAS computes with: IEEE double operations, or
/// x87 extended precision where a value is rounded to double only when it is
/// stored (a field, an argument or a by-reference result) and keeps 64
/// significand bits in between ([`super::x87`]).
pub(crate) trait Arith: Copy {
    /// The .NET host whose `Math.Pow` goes with this arithmetic.
    const HOST: NetHost;
    fn v(x: f64) -> Self;
    fn add(self, o: Self) -> Self;
    fn sub(self, o: Self) -> Self;
    fn mul(self, o: Self) -> Self;
    fn div(self, o: Self) -> Self;
    /// Store to a double.
    fn st(self) -> f64;
}

impl Arith for f64 {
    const HOST: NetHost = NetHost::X64;
    fn v(x: f64) -> Self {
        x
    }
    fn add(self, o: Self) -> Self {
        self + o
    }
    fn sub(self, o: Self) -> Self {
        self - o
    }
    fn mul(self, o: Self) -> Self {
        self * o
    }
    fn div(self, o: Self) -> Self {
        self / o
    }
    fn st(self) -> f64 {
        self
    }
}

impl Arith for Ext {
    const HOST: NetHost = NetHost::X86;
    fn v(x: f64) -> Self {
        Ext::from_f64(x)
    }
    fn add(self, o: Self) -> Self {
        self.plus(o)
    }
    fn sub(self, o: Self) -> Self {
        self.minus(o)
    }
    fn mul(self, o: Self) -> Self {
        self.times(o)
    }
    fn div(self, o: Self) -> Self {
        self.over(o)
    }
    fn st(self) -> f64 {
        self.to_f64()
    }
}

/// `Math.Pow(Math.Pow(x, 2) + Math.Pow(y, 2), 0.5)`: the powers return
/// doubles and the sum is passed (rounded) to the root.
fn pow_len<A: Arith>(x: f64, y: f64) -> f64 {
    let s = A::v(netpow::square(A::HOST, x))
        .add(A::v(netpow::square(A::HOST, y)))
        .st();
    netpow::root(A::HOST, s)
}

fn compute_center_in<A: Arith>(a: Point, b: Point, c: Point) -> Option<Point> {
    let (ax, ay) = (A::v(a[0]), A::v(a[1]));
    let abx = A::v(b[0]).sub(ax);
    let aby = A::v(b[1]).sub(ay);
    // Under x87 the first squared length is spilled to its stack slot (see
    // `mesh_tin::in_circle_x87`).
    let ab_sq = A::v(abx.mul(abx).add(aby.mul(aby)).st());
    let acx = A::v(c[0]).sub(ax);
    let acy = A::v(c[1]).sub(ay);
    let ac_sq = acx.mul(acx).add(acy.mul(acy));
    let det2 = A::v(2.0).mul(abx.mul(acy).sub(aby.mul(acx)));
    if det2.st() == 0.0 {
        return None;
    }
    Some([
        ax.add(acy.mul(ab_sq).sub(aby.mul(ac_sq)).div(det2)).st(),
        ay.add(abx.mul(ac_sq).sub(acx.mul(ab_sq)).div(det2)).st(),
    ])
}

/// Circumcentre of `a`, `b`, `c` by HEC's centre formula (relative to `a`).
pub(crate) fn compute_center(arith: TinArithmetic, a: Point, b: Point, c: Point) -> Option<Point> {
    match arith {
        TinArithmetic::Double => compute_center_in::<f64>(a, b, c),
        TinArithmetic::X87Extended => compute_center_in::<Ext>(a, b, c),
    }
}

/// .NET `Math.Sign` as a double.
fn sign(v: f64) -> f64 {
    if v > 0.0 {
        1.0
    } else if v < 0.0 {
        -1.0
    } else {
        0.0
    }
}

fn unit<A: Arith>(v: Point) -> Point {
    let l = pow_len::<A>(v[0], v[1]);
    if l > 0.0 {
        [A::v(v[0]).div(A::v(l)).st(), A::v(v[1]).div(A::v(l)).st()]
    } else {
        [0.0, 0.0]
    }
}

/// Left-hand unit normal of the segment `a -> b`.
fn perpendicular_unit<A: Arith>(a: Point, b: Point) -> Point {
    let dx = A::v(b[0]).sub(A::v(a[0])).st();
    let dy = A::v(b[1]).sub(A::v(a[1])).st();
    if dx == 0.0 {
        return [sign(-dy), 0.0];
    }
    if dy == 0.0 {
        return [0.0, sign(dx)];
    }
    unit::<A>([-dy, dx])
}

/// Intersection of segments `s` and `r`, HEC's way (the segment intersection test):
/// the parameters `t1` along `s` and `t2` along `r`, accepted within the
/// `eps` parameter tolerance and then clamped to [0, 1], and the point
/// `s.0 + t1 (s.1 - s.0)`. The point uses `t1` before clamping: HEC computes
/// it before the range test.
fn intersects<A: Arith>(
    s: (Point, Point),
    r: (Point, Point),
    eps: f64,
) -> Option<(f64, f64, Point)> {
    let mbr = |p: (Point, Point)| {
        [
            p.0[0].min(p.1[0]),
            p.0[1].min(p.1[1]),
            p.0[0].max(p.1[0]),
            p.0[1].max(p.1[1]),
        ]
    };
    let (s_box, r_box) = (mbr(s), mbr(r));
    if s_box[2] + eps < r_box[0]
        || s_box[0] - eps > r_box[2]
        || s_box[1] - eps > r_box[3]
        || s_box[3] + eps < r_box[1]
    {
        return None;
    }
    let sdx = A::v(s.1[0]).sub(A::v(s.0[0]));
    let sdy = A::v(s.1[1]).sub(A::v(s.0[1]));
    let rdx = A::v(r.1[0]).sub(A::v(r.0[0]));
    let rdy = A::v(r.1[1]).sub(A::v(r.0[1]));
    let denom = rdy.mul(sdx).sub(rdx.mul(sdy));
    if denom.st() == 0.0 {
        return None;
    }
    let ody = A::v(s.0[1]).sub(A::v(r.0[1]));
    let odx = A::v(s.0[0]).sub(A::v(r.0[0]));
    // `t1`, `t2`, `x` and `y` are by-reference results, so each is stored.
    let mut t1 = rdx.mul(ody).sub(rdy.mul(odx)).div(denom).st();
    let mut t2 = sdx.mul(ody).sub(sdy.mul(odx)).div(denom).st();
    let point = [
        A::v(s.0[0]).add(A::v(t1).mul(sdx)).st(),
        A::v(s.0[1]).add(A::v(t1).mul(sdy)).st(),
    ];
    if (0.0..=1.0).contains(&t1) && (0.0..=1.0).contains(&t2) {
        return Some((t1, t2, point));
    }
    if t1 > -eps && t1 < 1.0 + eps && t2 > -eps && t2 < 1.0 + eps {
        t1 = t1.clamp(0.0, 1.0);
        t2 = t2.clamp(0.0, 1.0);
        return Some((t1, t2, point));
    }
    None
}

/// The crossing point of two enforced-line segments as HEC's
/// self-intersection search computes it (the segment intersection test with its
/// default 1e-6 tolerance), or `None`.
pub(crate) fn crossing(
    arith: TinArithmetic,
    s: (Point, Point),
    r: (Point, Point),
) -> Option<Point> {
    match arith {
        TinArithmetic::Double => intersects::<f64>(s, r, 1e-6).map(|i| i.2),
        TinArithmetic::X87Extended => intersects::<Ext>(s, r, 1e-6).map(|i| i.2),
    }
}

/// `a + t (b - a)`.
fn at_fraction<A: Arith>(a: Point, b: Point, t: f64) -> Point {
    let f = |i: usize| A::v(a[i]).add(A::v(t).mul(A::v(b[i]).sub(A::v(a[i])))).st();
    [f(0), f(1)]
}

/// HEC's perimeter extent diagonal (`Extent.DeltaXY`, the `Math.Pow` form).
pub(crate) fn extent_diagonal(arith: TinArithmetic, ring: &[Point]) -> f64 {
    let (mut x0, mut y0, mut x1, mut y1) = (f64::MAX, f64::MAX, f64::MIN, f64::MIN);
    for p in ring {
        x0 = x0.min(p[0]);
        y0 = y0.min(p[1]);
        x1 = x1.max(p[0]);
        y1 = y1.max(p[1]);
    }
    // The extent's widths are properties, so they reach `Math.Pow` as doubles.
    match arith {
        TinArithmetic::Double => pow_len::<f64>(x1 - x0, y1 - y0),
        TinArithmetic::X87Extended => pow_len::<Ext>(x1 - x0, y1 - y0),
    }
}

/// point distance: `Math.Pow`/`Math.Sqrt` of the stored differences.
fn distance_to<A: Arith>(a: Point, p: Point) -> f64 {
    pow_len::<A>(
        A::v(a[0]).sub(A::v(p[0])).st(),
        A::v(a[1]).sub(A::v(p[1])).st(),
    )
}

/// the segment primitive's projection length of `p` onto `a -> b` and the segment's
/// length (`(dx (px - ax) + dy (py - ay)) / Length`).
fn projection_on<A: Arith>(a: Point, b: Point, p: Point) -> (f64, f64) {
    let len = distance_to::<A>(a, b);
    if len == 0.0 {
        return (0.0, 0.0);
    }
    let (px, py) = (A::v(p[0]).sub(A::v(a[0])), A::v(p[1]).sub(A::v(a[1])));
    let (dx, dy) = (
        A::v(b[0]).sub(A::v(a[0])).st(),
        A::v(b[1]).sub(A::v(a[1])).st(),
    );
    let along = A::v(dx).mul(px).add(A::v(dy).mul(py)).div(A::v(len)).st();
    (along, len)
}

/// the point-to-segment distance: the end point's distance outside the segment,
/// otherwise `sqrt(|pa|^2 - along^2)` (0 when that is not positive).
fn segment_distance<A: Arith>(a: Point, b: Point, p: Point) -> f64 {
    let (along, len) = projection_on::<A>(a, b, p);
    if len == 0.0 || along < 0.0 {
        return distance_to::<A>(a, p);
    }
    if along > len {
        return distance_to::<A>(b, p);
    }
    let pa = A::v(distance_to::<A>(a, p));
    let r = pa.mul(pa).sub(A::v(along).mul(A::v(along))).st();
    if r > 0.0 { r.sqrt() } else { 0.0 }
}

/// the nearest point on a segment: the fraction and the point.
fn nearest_on_segment<A: Arith>(a: Point, b: Point, p: Point) -> (f64, Point) {
    let (along, len) = projection_on::<A>(a, b, p);
    if len == 0.0 || along < 0.0 {
        return (0.0, a);
    }
    if along > len {
        return (1.0, b);
    }
    let t = A::v(along).div(A::v(distance_to::<A>(a, b))).st();
    (t, at_fraction::<A>(a, b, t))
}

fn project_in<A: Arith>(
    a: Point,
    b: Point,
    left: bool,
    ring: &[Point],
    next: Option<&[usize]>,
    diag: f64,
) -> Option<(usize, f64, Point)> {
    let mut v = perpendicular_unit::<A>(a, b);
    if !left {
        v = [-v[0], -v[1]];
    }
    let half = A::v(0.5);
    let mid = [
        A::v(a[0]).add(half.mul(A::v(b[0]).sub(A::v(a[0])))).st(),
        A::v(a[1]).add(half.mul(A::v(b[1]).sub(A::v(a[1])))).st(),
    ];
    let u = unit::<A>(v);
    let delta = [
        A::v(u[0]).mul(A::v(diag)).st(),
        A::v(u[1]).mul(A::v(diag)).st(),
    ];
    let pb = [
        A::v(mid[0]).add(A::v(delta[0])).st(),
        A::v(mid[1]).add(A::v(delta[1])).st(),
    ];
    let n = ring.len();
    let mut best = f64::MAX;
    let mut out = None;
    for i in 0..n {
        let j = next.map_or((i + 1) % n, |nx| nx[i]);
        let s = (ring[i], ring[j]);
        if let Some((t1, t2, _)) = intersects::<A>(s, (mid, pb), 1e-6)
            && t2 < best
        {
            best = t2;
            out = Some((i, t1, at_fraction::<A>(s.0, s.1, t1)));
        }
    }
    if out.is_none() {
        // HEC falls back to the perimeter point nearest the midpoint
        // (nearest point on the polyline): the first segment with the smallest
        // the point-to-segment distance, at its nearest point.
        let mut best: Option<(f64, usize)> = None;
        for i in 0..n {
            let j = next.map_or((i + 1) % n, |nx| nx[i]);
            let d = segment_distance::<A>(ring[i], ring[j], mid);
            if best.is_none_or(|b| d < b.0) {
                best = Some((d, i));
            }
        }
        if let Some((_, i)) = best {
            let j = next.map_or((i + 1) % n, |nx| nx[i]);
            let (t, q) = nearest_on_segment::<A>(ring[i], ring[j], mid);
            out = Some((i, t, q));
        }
    }
    out
}

/// Perimeter facepoint between cell centres `a` (the creating cell) and `b`,
/// as HEC's `PointOnPolyline`: the first perimeter crossing of the ray from
/// their midpoint along the left-hand normal (`left`) or the right-hand
/// normal, with its segment index and fraction along it. `ring` is the
/// counter-clockwise perimeter; with several parts, `next[i]` is the vertex
/// after `i` in its part (`None`: one closed ring). `diag` is its
/// [`extent_diagonal`]. When the ray meets no segment, the perimeter point
/// nearest the midpoint, as HEC falls back to (the nearest point on a segment on
/// the first nearest segment).
pub(crate) fn project_on(
    arith: TinArithmetic,
    a: Point,
    b: Point,
    left: bool,
    ring: &[Point],
    next: Option<&[usize]>,
    diag: f64,
) -> Option<(usize, f64, Point)> {
    match arith {
        TinArithmetic::Double => project_in::<f64>(a, b, left, ring, next, diag),
        TinArithmetic::X87Extended => project_in::<Ext>(a, b, left, ring, next, diag),
    }
}

fn midpoint_in<A: Arith>(a: Point, b: Point) -> Point {
    let h = A::v(0.5);
    [
        A::v(a[0]).add(A::v(b[0])).mul(h).st(),
        A::v(a[1]).add(A::v(b[1])).mul(h).st(),
    ]
}

/// `Point2Double.MidPoint`: `(a + b) * 0.5` per coordinate.
pub(crate) fn midpoint(arith: TinArithmetic, a: Point, b: Point) -> Point {
    match arith {
        TinArithmetic::Double => midpoint_in::<f64>(a, b),
        TinArithmetic::X87Extended => midpoint_in::<Ext>(a, b),
    }
}

fn nearest_point_in<A: Arith>(a: Point, b: Point, p: Point) -> Point {
    // `A.distance(B)`: the differences are `Math.Pow` arguments.
    let length = pow_len::<A>(
        A::v(a[0]).sub(A::v(b[0])).st(),
        A::v(a[1]).sub(A::v(b[1])).st(),
    );
    if length == 0.0 {
        return a;
    }
    let dx = A::v(b[0]).sub(A::v(a[0]));
    let dy = A::v(b[1]).sub(A::v(a[1]));
    let px = A::v(p[0]).sub(A::v(a[0]));
    let py = A::v(p[1]).sub(A::v(a[1]));
    let along = dx.mul(px).add(dy.mul(py)).div(A::v(length));
    let n3d = along.st();
    if n3d < 0.0 {
        return a;
    }
    if n3d > length {
        return b;
    }
    let t = along.div(A::v(length)).st();
    at_fraction::<A>(a, b, t)
}

/// the nearest point on a segment: the point of segment `a -> b` nearest `p`.
pub(crate) fn nearest_point(arith: TinArithmetic, a: Point, b: Point, p: Point) -> Point {
    match arith {
        TinArithmetic::Double => nearest_point_in::<f64>(a, b, p),
        TinArithmetic::X87Extended => nearest_point_in::<Ext>(a, b, p),
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn segment_m_nearest_point_and_distance() {
        let (a, b) = ([0.0, 0.0], [4.0, 0.0]);
        for ar in [TinArithmetic::Double, TinArithmetic::X87Extended] {
            let f = |p: Point| match ar {
                TinArithmetic::Double => (
                    segment_distance::<f64>(a, b, p),
                    nearest_on_segment::<f64>(a, b, p),
                ),
                TinArithmetic::X87Extended => (
                    segment_distance::<Ext>(a, b, p),
                    nearest_on_segment::<Ext>(a, b, p),
                ),
            };
            // Inside the segment HEC squares the rooted |pa| again, so the
            // distance carries that rounding (sqrt(10)^2 - 1 is not exactly 9).
            let (d, near) = f([1.0, 3.0]);
            assert!((d - 3.0).abs() < 1e-12, "{d}");
            assert_eq!(near, (0.25, [1.0, 0.0]));
            assert_eq!(f([-3.0, 4.0]), (5.0, (0.0, a)));
            assert_eq!(f([7.0, 4.0]), (5.0, (1.0, b)));
        }
    }

    use super::*;

    #[test]
    fn center_projection_midpoint_nearest() {
        for ar in [TinArithmetic::Double, TinArithmetic::X87Extended] {
            let c = compute_center(ar, [0.0, 0.0], [2.0, 0.0], [0.0, 2.0]).unwrap();
            assert_eq!(c, [1.0, 1.0]);
            let ring = [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]];
            let d = extent_diagonal(ar, &ring);
            // Cells at (5, 2) and (7, 2): the left normal of a -> b points +y.
            assert_eq!(
                project_on(ar, [5.0, 2.0], [7.0, 2.0], true, &ring, None, d).map(|r| r.2),
                Some([6.0, 10.0])
            );
            assert_eq!(
                project_on(ar, [5.0, 2.0], [7.0, 2.0], false, &ring, None, d).map(|r| r.2),
                Some([6.0, 0.0])
            );
            assert_eq!(midpoint(ar, [1.0, 3.0], [2.0, 4.0]), [1.5, 3.5]);
            assert_eq!(
                nearest_point(ar, [0.0, 0.0], [4.0, 0.0], [1.0, 3.0]),
                [1.0, 0.0]
            );
        }
    }
}
