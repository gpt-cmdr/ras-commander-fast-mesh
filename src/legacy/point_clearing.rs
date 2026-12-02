//! The area in which RAS Mapper 7.0.1 clears existing points around a line,
//! built and tested as its one-sided point clearing does, checked against
//! RAS Mapper 7.0.1's generated seeds.
//!
//! - **Polyline:** the union (Clipper, NonZero) of a square-capped buffer at
//!   `1.1 x` the first row offset and a butt-ended buffer at the reach
//!   (the union of the two line buffers).
//! - **Region:** the region buffered outward (outside side) or inward (inside
//!   side) by the reach (`BufferPolygon`), kept together with the region ring
//!   as parts of one polygon (`MergeToMultipartPolygon`, no union).
//! - Every Clipper call scales by 1000 and truncates
//!   (`new IntPoint(x * 1000, y * 1000)`), passes the points in reverse order,
//!   and converts back by `x * 0.001`. Each part of a result is closed and
//!   reversed; a negative part is kept only when `|area / length| > 0.001`.
//!   Each input polygon goes to Clipper as one path of all its points, parts
//!   included.
//! - The polygon is triangulated as a clearing TIN ([`super::clearing_tin`]);
//!   a point is cleared when that TIN contains it. RAS Mapper's own labelling
//!   of that TIN decides, including where it departs from the polygon (regions
//!   whose parts are joined by a slit, and buffers with holes).

use super::clearing_tin::ClearingTin;
use super::clipper::{
    ClipType, Clipper, ClipperOffset, EndType, IntPoint, JoinType, NetSort, Path, PolyFillType,
    PolyType,
};
use super::netpow::{self, NetHost};
use crate::geom::Point;

const SHIFT: f64 = 1000.0;
const UNSHIFT: f64 = 1.0 / 1000.0;

/// `ConvertSimpleFeatureToClipperPoints` (offset 0): every point, reversed.
fn to_clipper(points: &[Point]) -> Path {
    points
        .iter()
        .rev()
        .map(|p| IntPoint::from_f64((p[0] - 0.0) * SHIFT, (p[1] - 0.0) * SHIFT))
        .collect()
}

fn distance(p: Point, q: Point) -> f64 {
    let h = NetHost::X64;
    netpow::root(
        h,
        netpow::square(h, p[0] - q[0]) + netpow::square(h, p[1] - q[1]),
    )
}

/// the polygon area of a closed list.
fn compute_area(p: &[Point]) -> f64 {
    let n = p.len();
    let mut a = 0.0;
    for i in 0..n {
        let (sa, sb) = if i == 0 {
            (p[0], p[n - 1])
        } else {
            (p[i], p[i - 1])
        };
        a += 0.5 * (sa[1] + sb[1]) * (sb[0] - sa[0]);
    }
    a
}

/// `ConvertClipperPointsToPolygon`: the parts of a Clipper solution.
fn to_parts(solution: &[Path]) -> Vec<Vec<Point>> {
    let mut parts = Vec::new();
    for path in solution {
        if path.is_empty() {
            continue;
        }
        let mut ring: Vec<Point> = path
            .iter()
            .map(|q| [q.x as f64 * UNSHIFT, q.y as f64 * UNSHIFT])
            .collect();
        ring.push(ring[0]);
        let area = compute_area(&ring);
        let keep = if area < 0.0 {
            let length: f64 = ring.windows(2).map(|w| distance(w[1], w[0])).sum();
            (area / length).abs() > UNSHIFT
        } else {
            true
        };
        if keep {
            ring.reverse();
            parts.push(ring);
        }
    }
    parts
}

fn offset(points: &[Point], d: f64, end: EndType, sort: NetSort) -> Option<Vec<Vec<Point>>> {
    let mut co = ClipperOffset::new();
    co.sort = sort;
    co.add_path(&to_clipper(points), JoinType::Square, end);
    let sol = co.execute(d * SHIFT).ok()?;
    Some(to_parts(&sol))
}

/// The removal TIN of a polyline: `reach` is the last row offset plus 0.75
/// far, `cap` is 1.1 x the first row offset.
pub(crate) fn line_removal(
    line: &[Point],
    reach: f64,
    cap: f64,
    sort: NetSort,
) -> Option<ClearingTin> {
    let capped = offset(line, cap, EndType::OpenSquare, sort)?;
    let butt = offset(line, reach, EndType::OpenButt, sort)?;
    if capped.is_empty() && butt.is_empty() {
        return None;
    }
    let mut c = Clipper::new();
    c.sort = sort;
    for (i, poly) in [capped, butt].iter().enumerate() {
        let all: Vec<Point> = poly.iter().flatten().copied().collect();
        let typ = if i == 0 {
            PolyType::Subject
        } else {
            PolyType::Clip
        };
        c.add_path(&to_clipper(&all), typ).ok()?;
    }
    let sol = c
        .execute(
            ClipType::Union,
            PolyFillType::NonZero,
            PolyFillType::NonZero,
        )
        .ok()?;
    let parts = to_parts(&sol);
    if parts.is_empty() {
        return None;
    }
    ClearingTin::new(&parts).ok()
}

/// The removal TIN of a region ring (closed, as RAS Mapper holds it) for one
/// side: `reach` positive outside, negative inside.
pub(crate) fn region_removal(ring: &[Point], reach: f64, sort: NetSort) -> Option<ClearingTin> {
    let mut co = ClipperOffset::new();
    co.sort = sort;
    co.add_path(&to_clipper(ring), JoinType::Square, EndType::ClosedPolygon);
    let sol = co.execute(reach * SHIFT).ok()?;
    let mut parts = to_parts(&sol);
    parts.push(ring.to_vec());
    ClearingTin::new(&parts).ok()
}
