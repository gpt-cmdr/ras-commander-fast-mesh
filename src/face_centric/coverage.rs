//! How far a supplied line is from the arcs that stand for it.
//!
//! The mapping merges lines, and the fix snaps, folds, splits and drops them.
//! [`Check`] compares each supplied line with the arcs that the result of those
//! steps attributes to it, so that a line that is lost or moved is reported even
//! where another line runs beside it.

use super::fix::{LeftOut, rounded};
use super::predicates::point_segment_distance;
use super::tagmap::polyline_length;
use crate::geom::{Point, distance};
use crate::legacy::ringindex::RingIndex;
use serde_json::{Value, json};
use std::collections::{BTreeMap, HashMap, HashSet};

/// `lost_lines` code: a supplied line, or part of it, is missing from the mesh.
pub(crate) const LINE_LOST: &str = "line_lost";
/// `lost_lines` code: a documented rule left the line, or part of it, out.
pub(crate) const LINE_DROPPED: &str = "line_dropped";
/// `moved_lines` code: the arcs that stand for the line are away from it.
pub(crate) const LINE_MOVED: &str = "line_moved";
/// `straightened_lines` code: a face is away from the line, which bends there.
pub(crate) const LINE_STRAIGHTENED: &str = "line_straightened";
/// `tiny_faces` code: lines are so close that faces or cells there are tiny.
pub(crate) const TINY_FACES: &str = "tiny_faces";

/// A line farther than this fraction of its face length from its arcs is lost,
/// or than this many fix tolerances, which can be a large part of a short face.
/// The larger limit applies.
const LOST_FRACTION: f64 = 0.1;
const LOST_TOLERANCES: f64 = 5.0;
/// From this part of that limit on, the line is reported as moved.
pub(super) const MOVED: f64 = 0.3;
/// The same as a fraction of the face length.
pub(crate) const MOVED_FRACTION: f64 = MOVED * LOST_FRACTION;

/// How far a line with faces `face_length` long can be from its arcs before
/// part of it is lost, after a fix with this tolerance.
pub(super) fn lost_beyond(face_length: f64, tolerance: f64) -> f64 {
    (LOST_FRACTION * face_length).max(LOST_TOLERANCES * tolerance)
}

/// Edges of several lines or rings, one line after another.
pub(super) struct Edges {
    points: Vec<Point>,
    /// The vertex after each vertex; the last vertex of an open line has itself.
    next: Vec<u32>,
    line: Vec<u32>,
    lo: Point,
    hi: Point,
}

impl Edges {
    pub fn new<'p>(lines: impl IntoIterator<Item = &'p [Point]>, closed: bool) -> Self {
        let mut e = Self {
            points: Vec::new(),
            next: Vec::new(),
            line: Vec::new(),
            lo: [f64::INFINITY; 2],
            hi: [f64::NEG_INFINITY; 2],
        };
        for (k, l) in lines.into_iter().enumerate().filter(|(_, l)| !l.is_empty()) {
            let first = e.points.len() as u32;
            e.points.extend_from_slice(l);
            let last = e.points.len() as u32 - 1;
            e.next.extend(first + 1..=last);
            e.next.push(if closed { first } else { last });
            e.line.resize(e.points.len(), k as u32);
        }
        for p in &e.points {
            e.lo = [e.lo[0].min(p[0]), e.lo[1].min(p[1])];
            e.hi = [e.hi[0].max(p[0]), e.hi[1].max(p[1])];
        }
        e
    }

    pub fn index(&self) -> EdgeIndex<'_> {
        EdgeIndex {
            edges: self,
            index: RingIndex::with_next(&self.points, self.next.clone()),
            area: Vec::new(),
        }
    }

    /// The edges of a perimeter, round the inside of any of its `rings`, as the
    /// mapping reads it (a ring inside another one is meshed too).
    pub fn round<'a>(&'a self, rings: &'a [Vec<Point>]) -> EdgeIndex<'a> {
        EdgeIndex {
            area: rings.iter().map(|r| RingIndex::new(r)).collect(),
            ..self.index()
        }
    }

    /// Edges that together go round an area, all in one direction, holes in the
    /// other one.
    pub fn outline(&self) -> EdgeIndex<'_> {
        EdgeIndex {
            area: vec![RingIndex::with_next(&self.points, self.next.clone())],
            ..self.index()
        }
    }
}

pub(super) struct EdgeIndex<'a> {
    edges: &'a Edges,
    index: RingIndex<'a>,
    /// Rings round the area that the edges enclose, if they do. A stretch of a
    /// line outside it does not count as away from them.
    area: Vec<RingIndex<'a>>,
}

impl EdgeIndex<'_> {
    /// The edges, of the lines that satisfy `of`, that can be within `reach` of
    /// segment `s`.
    fn near(&self, s: [Point; 2], reach: f64, of: impl Fn(usize) -> bool) -> Vec<[Point; 2]> {
        let lo = [0, 1].map(|i| s[0][i].min(s[1][i]) - reach);
        let hi = [0, 1].map(|i| s[0][i].max(s[1][i]) + reach);
        let e = self.edges;
        (self.index.segments_in([lo[0], lo[1], hi[0], hi[1]]))
            .into_iter()
            .filter(|&i| of(e.line[i] as usize))
            .map(|i| [e.points[i], e.points[e.next[i] as usize]])
            .collect()
    }

    /// The largest distance from `line` to the edges, when it is at most `snap`
    /// at the vertices and segment midpoints of `line` and at most `limit` in
    /// between; `None` otherwise.
    pub fn offset(&self, line: &[Point], snap: f64, limit: f64) -> Option<f64> {
        let mut worst = 0.0f64;
        let middles = line.windows(2).map(|w| middle(w[0], w[1]));
        let (lo, hi) = (self.edges.lo, self.edges.hi);
        let outside = |p: Point| (0..2).any(|k| p[k] < lo[k] - snap || p[k] > hi[k] + snap);
        for p in line.iter().copied().chain(middles) {
            if outside(p) || self.index.farther_than(p, snap, point_segment_distance) {
                return None;
            }
            worst = worst.max(self.index.distance(p, point_segment_distance));
        }
        let covered = |r: f64| self.gaps(line, r).is_empty();
        if covered(worst + 1e-6 * limit) {
            return Some(worst);
        }
        covered(limit).then(|| smallest(worst, limit, covered))
    }

    /// The stretches of `line` farther than `reach` from every edge.
    fn gaps(&self, line: &[Point], reach: f64) -> Vec<[Point; 2]> {
        let gaps = uncovered(line, |s| self.near(s, reach, |_| true), reach);
        gaps.into_iter().flat_map(|gap| self.clip(gap)).collect()
    }

    /// The parts of a segment that are inside the area, if there is one.
    pub fn clip(&self, [a, b]: [Point; 2]) -> Vec<[Point; 2]> {
        if self.area.is_empty() {
            return vec![[a, b]];
        }
        let at = |t: f64| [0, 1].map(|k| a[k] + t * (b[k] - a[k]));
        let side = |p: Point, q: Point, r: Point| {
            (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])
        };
        let mut cuts = vec![0.0, 1.0];
        for [c, d] in self.near([a, b], 0.0, |_| true) {
            let (from, to) = (side(c, d, a), side(c, d, b));
            if from != to && side(a, b, c) * side(a, b, d) <= 0.0 {
                cuts.push((from / (from - to)).clamp(0.0, 1.0));
            }
        }
        cuts.sort_unstable_by(f64::total_cmp);
        cuts.windows(2)
            .filter(|t| t[1] > t[0])
            .filter(|t| {
                let p = at(0.5 * (t[0] + t[1]));
                self.area.iter().any(|r| r.inside(p))
            })
            .map(|t| [at(t[0]), at(t[1])])
            .collect()
    }
}

fn middle(a: Point, b: Point) -> Point {
    [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])]
}

/// The smallest distance between `low` and `high` for which `holds`; it holds
/// for `high` and everything above the result.
fn smallest(mut low: f64, mut high: f64, holds: impl Fn(f64) -> bool) -> f64 {
    for _ in 0..30 {
        let r = 0.5 * (low + high);
        if holds(r) {
            high = r;
        } else {
            low = r;
        }
    }
    high
}

/// The stretches of `line` farther than `reach` from every edge. `edges` gives
/// the edges that can reach a segment of `line`. Each segment is covered with
/// the union of their capsules: a rectangle along an edge and a disk at each
/// end.
fn uncovered(
    line: &[Point],
    edges: impl Fn([Point; 2]) -> Vec<[Point; 2]>,
    reach: f64,
) -> Vec<[Point; 2]> {
    let sub = |a: Point, b: Point| [a[0] - b[0], a[1] - b[1]];
    let dot = |a: Point, b: Point| a[0] * b[0] + a[1] * b[1];
    let mut gaps = Vec::new();
    for w in line.windows(2) {
        let start = w[0];
        let length = distance(start, w[1]);
        if length == 0.0 {
            continue; // both neighbours cover this point
        }
        let axis = sub(w[1], start).map(|d| d / length);
        let mut intervals = Vec::new();
        let edges = edges([start, w[1]]);
        for [a, b] in &edges {
            let len = distance(*a, *b);
            if len > 0.0 {
                let unit = sub(*b, *a).map(|d| d / len);
                let normal = [-unit[1], unit[0]];
                let rel = sub(start, *a);
                let mut span = (0.0f64, length);
                for (dir, lo, hi) in [(unit, 0.0, len), (normal, -reach, reach)] {
                    let offset = dot(rel, dir);
                    let speed = dot(axis, dir);
                    if speed == 0.0 {
                        if offset < lo || offset > hi {
                            span.1 = f64::NEG_INFINITY;
                        }
                    } else {
                        let (x, y) = ((lo - offset) / speed, (hi - offset) / speed);
                        span = (span.0.max(x.min(y)), span.1.min(x.max(y)));
                    }
                }
                if span.0 <= span.1 {
                    intervals.push(span);
                }
            }
        }
        for &point in edges.iter().flatten() {
            let rel = sub(point, start);
            let perpendicular = dot(rel, [-axis[1], axis[0]]).abs();
            if perpendicular <= reach {
                let center = dot(rel, axis);
                let radius = ((reach - perpendicular) * (reach + perpendicular)).sqrt();
                intervals.push((center - radius, center + radius));
            }
        }
        intervals.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
        let at = |t: f64| [start[0] + t * axis[0], start[1] + t * axis[1]];
        let mut covered = 0.0f64;
        for (from, to) in intervals.into_iter().chain([(length, length)]) {
            let from = from.min(length);
            if from > covered {
                gaps.push([at(covered), at(from)]);
            }
            covered = covered.max(to);
        }
    }
    gaps
}

/// A supplied line and what stands for it.
pub(super) struct Supplied<'a> {
    pub feature: &'a str,
    pub name: &'a str,
    pub line: Vec<Point>,
    /// The arcs, as given to the fix. The perimeter stands for every line.
    pub arcs: Vec<u32>,
    /// The line that the mapping merged this one into, and how far that is.
    pub merged: Option<(String, f64)>,
    pub face_length: f64,
}

/// The conceptual mesh that supplied lines are compared with.
pub(super) struct Check<'a> {
    /// The perimeter of the 2D area.
    pub area: EdgeIndex<'a>,
    /// The arcs of the conceptual mesh.
    pub arcs: EdgeIndex<'a>,
    /// The arcs that each arc given to the fix became.
    pub became: HashMap<u32, Vec<usize>>,
    /// Arcs that are part of the perimeter.
    pub perimeter: Vec<bool>,
    pub left_out: Vec<LeftOut>,
    pub cell_size: f64,
    pub tolerance: f64,
}

/// Records for `lost_lines` and `moved_lines`.
#[derive(Default)]
pub(super) struct Findings {
    pub lost: Vec<Value>,
    pub moved: Vec<Value>,
}

impl Check<'_> {
    pub fn line(&self, s: &Supplied, out: &mut Findings) {
        let size = s.face_length.min(self.cell_size);
        let merged_by = s.merged.as_ref().map_or(0.0, |m| m.1);
        let lost = lost_beyond(size, self.tolerance);
        let (near, far) = (MOVED * lost, merged_by + lost);
        let mine: HashSet<usize> = (s.arcs.iter())
            .flat_map(|a| self.became.get(a).into_iter().flatten().copied())
            .collect();
        let of = |arc: usize| self.perimeter[arc] || mine.contains(&arc);
        // Stretches of `line` that no arc of this line, nor any of `also`, is near.
        let gaps = |line: &[Point], also: &[[Point; 2]], reach: f64| -> Vec<[Point; 2]> {
            let edges = |e: [Point; 2]| {
                let mut edges = self.arcs.near(e, reach, of);
                edges.extend(also);
                edges
            };
            (uncovered(line, edges, reach).into_iter())
                .flat_map(|gap| self.area.clip(gap))
                .collect()
        };
        // The parts of the line that no record accounts for yet.
        let mut missing = gaps(&s.line, &[], near);
        if missing.is_empty() {
            return;
        }
        let length = |g: &[Point; 2]| distance(g[0], g[1]);
        let real = |g: &[Point; 2]| length(g) > 1e-6 * near; // not only rounding
        // `gaps` with their total length and the middle of the longest one.
        let record = |code: &str, gaps: &[[Point; 2]], reason: &str| {
            let at = gaps.iter().max_by(|a, b| length(a).total_cmp(&length(b)));
            json!({
                "code": code, "feature": s.feature, "name": s.name,
                "length": polyline_length(&s.line), "near": at.map(|g| middle(g[0], g[1])),
                "lost_length": gaps.iter().map(length).sum::<f64>(), "reason": reason,
            })
        };
        // What the rules left out, one record per rule.
        let mut rules: BTreeMap<&str, Vec<[Point; 2]>> = BTreeMap::new();
        for l in &self.left_out {
            if s.arcs.contains(&l.arc) && !l.reason.is_empty() {
                let edges = l.line.windows(2).map(|w| [w[0], w[1]]);
                rules.entry(&l.reason).or_default().extend(edges);
            }
        }
        for (reason, edges) in &rules {
            let (mut by_rule, mut left) = (Vec::new(), Vec::new());
            for &[from, to] in &missing {
                let mut at = from;
                for gap in gaps(&[from, to], edges, near) {
                    by_rule.push([at, gap[0]]);
                    left.push(gap);
                    at = gap[1];
                }
                by_rule.push([at, to]);
            }
            by_rule.retain(real);
            if !by_rule.is_empty() {
                out.lost.push(record(LINE_DROPPED, &by_rule, reason));
                missing = left;
            }
        }
        missing.retain(real);
        let left_out: Vec<[Point; 2]> = rules.into_values().flatten().collect();
        let into = s.merged.as_ref().map(|m| format!("merged into {}", m.0));
        if !gaps(&s.line, &left_out, far).is_empty() {
            let into = into.map_or(String::new(), |m| m + "; ");
            let reason = format!("{into}no arc that stands for it within {}", rounded(far));
            out.lost.push(record(LINE_LOST, &missing, &reason));
        } else if !missing.is_empty() {
            let by = smallest(near, far, |r| gaps(&s.line, &left_out, r).is_empty());
            let away = format!("up to {} away", rounded(by));
            let reason = into.map_or(format!("its arcs are {away}"), |m| format!("{m}, {away}"));
            let mut r = record(LINE_MOVED, &missing, &reason);
            if let Some(r) = r.as_object_mut() {
                r.remove("lost_length");
                r.insert("moved_by".into(), json!(by));
                r.insert("face_length".into(), json!(size));
                if let Some((into, _)) = &s.merged {
                    r.insert("merged_into".into(), json!(into));
                }
            }
            out.moved.push(r);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Points that repeat (a segment without length) neither hide a gap nor
    /// make one.
    #[test]
    fn gaps_are_what_no_edge_is_near() {
        let line = [[0.0, 0.0], [0.0, 0.0], [10.0, 0.0], [10.0, 0.0]];
        let gaps = |edges: &[[Point; 2]], reach| uncovered(&line, |_| edges.to_vec(), reach);
        let whole = [[0.0, 0.0], [10.0, 0.0]];
        assert_eq!(gaps(&[], 1.0), [whole]);
        assert_eq!(gaps(&[[[0.0, 5.0], [10.0, 5.0]]], 1.0), [whole]);
        assert_eq!(gaps(&[[[0.0, 1.0], [10.0, 1.0]]], 1.0), [[[0.0; 2]; 2]; 0]);
        // An end reaches as far as its edge does, not farther.
        let ends = [[[-5.0, 0.0], [2.0, 0.0]], [[7.0, 0.0], [20.0, 0.0]]];
        assert_eq!(gaps(&ends, 1.0), [[[3.0, 0.0], [6.0, 0.0]]]);
        let point = [[4.0, 0.0], [4.0, 0.0]];
        let around = [[[0.0, 0.0], [3.0, 0.0]], [[5.0, 0.0], [10.0, 0.0]]];
        assert_eq!(gaps(&[point], 1.0), around);
    }

    /// The distance to a line beside this one counts everywhere, not only at
    /// the vertices and in the middle.
    #[test]
    fn the_offset_is_measured_all_along_the_line() {
        let offset = |onto: &[Point], snap, limit| {
            let onto = Edges::new([onto], false);
            onto.index().offset(&[[0.0, 0.0], [8.0, 0.0]], snap, limit)
        };
        let straight = [[-1.0, 1.0], [9.0, 1.0]];
        assert_eq!(offset(&straight, 1.5, 3.0), Some(1.0));
        assert_eq!(offset(&straight, 0.9, 3.0), None);
        // It turns away by 2.5 a quarter of the way along.
        let away = [
            [-1.0, 0.0],
            [0.0, 0.0],
            [0.0, 9.0],
            [4.0, 9.0],
            [4.0, 0.0],
            [9.0, 0.0],
        ];
        let d = offset(&away, 0.5, 3.0).unwrap();
        assert!((d - 2.0).abs() < 1e-6, "{d}");
        assert_eq!(offset(&away, 0.5, 1.9), None);
    }

    /// Outside the area a line is not away from the perimeter, at a notch that
    /// goes into the area. At a bay that belongs to the area it is.
    #[test]
    fn a_line_leaves_the_perimeter_only_inside_the_area() {
        for (depth, found) in [(9.0, Some(0.0)), (-9.0, None)] {
            let wall = [[20.0, 0.0], [20.0, depth], [28.0, depth], [28.0, 0.0]];
            let mut ring = vec![[0.0, 0.0]];
            ring.extend(wall);
            ring.extend([[80.0, 0.0], [80.0, 80.0], [0.0, 80.0]]);
            let rings = [ring];
            let edges = Edges::new(rings.iter().map(Vec::as_slice), true);
            let line = [[1.0, 0.0], [79.0, 0.0]];
            assert_eq!(edges.round(&rings).offset(&line, 0.5, 1.0), found);
            assert_eq!(edges.index().offset(&line, 0.5, 1.0), None);
        }
    }

    /// The limits follow the face length down to where the tolerance is a large
    /// part of it.
    #[test]
    fn limits_scale_with_the_faces() {
        assert_eq!(lost_beyond(200.0, 1e-4), 20.0);
        assert_eq!(lost_beyond(200.0, 2.0), 20.0);
        assert_eq!(lost_beyond(10.0, 2.0), 10.0);
        assert!((MOVED_FRACTION - 0.03).abs() < 1e-15);
    }

    /// A segment is cut at the outline; a ring inside another one does not make
    /// a hole, as in the mapping, but edges that go round one the other way do.
    #[test]
    fn segments_are_clipped_to_the_area() {
        let ring = |x0: f64, x1: f64| vec![[x0, x0], [x1, x0], [x1, x1], [x0, x1]];
        let across = [[-5.0, 5.0], [15.0, 5.0]];
        let inside = [[0.0, 5.0], [10.0, 5.0]];
        let total = |parts: &[[Point; 2]]| parts.iter().map(|p| distance(p[0], p[1])).sum::<f64>();
        let rings = [ring(0.0, 10.0), ring(4.0, 6.0)];
        let edges = Edges::new(rings.iter().map(Vec::as_slice), true);
        let parts = edges.round(&rings).clip(across);
        assert_eq!((parts[0][0], total(&parts)), (inside[0], 10.0));
        let mut hole = ring(4.0, 6.0);
        hole.reverse();
        let mut open = [ring(0.0, 10.0), hole];
        open.iter_mut().for_each(|r| r.push(r[0]));
        let edges = Edges::new(open.iter().map(Vec::as_slice), false);
        let parts = edges.outline().clip(across);
        assert_eq!((parts.len(), total(&parts)), (2, 8.0));
    }
}
