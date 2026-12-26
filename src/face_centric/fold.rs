//! Stretches that one line draws twice.
//!
//! A line folds where it turns and runs back along itself within the
//! tolerance: a stretch drawn out and back, a wall or levee drawn as a closed
//! line narrower than the tolerance, a digitizing overshoot. The fix
//! ([`super::fix`]) can lose such a stretch or fail on it. The segments at the
//! turn share a vertex, so it never compares them, and where the sides are
//! digitized differently each vertex splits the other side at its own position.
//! For a line that this happens to, [`unfold`] replaces the two sides by one
//! path before the fix runs again.
//!
//! From the turn (the tip), both sides are followed for as long as the next
//! vertex of one lies on the other. The outer corner of a wall that bends can
//! lie farther out; it belongs to the inner corner whose two legs it closes.
//! The path keeps the vertices of the side drawn first, with an outer corner in
//! place of the inner one beside it.
//!
//! Where the sides part, the path is a branch of the line. A stretch is left
//! out when no point of it is as far from the rest of the line as the shortest
//! branch the caller keeps is long: an overshoot, or a spur that runs back
//! close beside the line.

use super::coverage::MOVED;
use super::predicates::point_segment_distance;
use crate::geom::{Point, distance};

/// Two sides that meet within the tolerance at a tip are followed up to this
/// multiple of it, so that a wall about as wide as the tolerance does not
/// alternate between one line and two.
pub(super) const FOLLOW: f64 = 1.5;
/// Most vertices of an outer corner beside one inner corner.
const CORNER_VERTICES: usize = 3;

/// A line without its folds.
#[derive(Debug, Default, PartialEq)]
pub(super) struct Unfolded {
    /// The line (closed when it starts and ends at one point), then its
    /// branches. Empty when all of the line was too short to keep.
    pub paths: Vec<Vec<Point>>,
    /// Stretches left out because they reach less than `shortest` from it.
    pub short: Vec<Vec<Point>>,
}

/// Replace every folded stretch of `line` by one path. A stretch that reaches
/// less than `shortest` from the rest of the line is left out. `None` when the
/// line has no fold.
///
/// `fixed` tells whether another line is connected to an end of this one; the
/// line keeps such an end. A free end closer to the path than a line can be
/// moved without a report is part of the fold.
pub(super) fn unfold(
    line: &[Point],
    tol: f64,
    shortest: f64,
    fixed: &dyn Fn(Point) -> bool,
) -> Option<Unfolded> {
    let mut f = Folder {
        tol,
        shortest,
        fixed,
        folded: false,
        out: Unfolded::default(),
    };
    let mut tips = f.tips(line);
    if tips.is_empty() {
        return None;
    }
    let mut main = line.to_vec();
    let mut folded = false;
    // Short stretches first: what they leave has fewer branches. Each fold
    // shortens the line and can bring two other stretches together.
    for keep in [false, true] {
        while !tips.is_empty() {
            f.folded = false;
            main = if is_ring(&main) {
                f.ring(main, &tips, keep)
            } else {
                f.sweep(&main, keep)
            };
            tips = f.tips(&main);
            if !f.folded {
                break;
            }
            folded = true;
        }
    }
    if !folded {
        return None;
    }
    if is_ring(&main)
        && let Some(start) = main.iter().position(|p| *p == line[0])
    {
        rotate(&mut main, start);
    }
    let mut out = f.out;
    if length(&main) >= tol {
        out.paths.insert(0, main);
    }
    Some(out)
}

/// `line` runs back along itself within `tol`, over a stretch that [`unfold`]
/// would keep.
pub(super) fn is_folded(line: &[Point], tol: f64, shortest: f64) -> bool {
    let folder = Folder {
        tol,
        shortest,
        fixed: &|_| true,
        folded: false,
        out: Unfolded::default(),
    };
    let n = line.len().saturating_sub(1);
    let ring = is_ring(line);
    // The sides of a tip can run past the point where a ring starts.
    let turn = if ring { n } else { 0 };
    let at = |i: usize| line[if ring { i % n } else { i }];
    folder.tips(line).into_iter().any(|tip| {
        let (u, v) = (|k: usize| at(turn + tip - k), |k: usize| at(tip + k));
        let (ends, most) = match ring {
            true => ((n, n), n - 2),
            false => ((tip, n - tip), usize::MAX),
        };
        let z = folder.zip(&u, &v, ends, most, f64::INFINITY);
        let sides = Sides::new(&z, &u, &v);
        let rest = |points: &mut dyn Iterator<Item = Point>| with_first(sides.part, points);
        let (u_rest, v_rest) = if ring && z.a + z.b == most {
            (Vec::new(), Vec::new()) // the ring is all fold
        } else if ring {
            let mut left = (z.b + 1..n - z.a).map(v).chain([sides.part]);
            (rest(&mut left), Vec::new())
        } else {
            (
                rest(&mut (z.a + 1..=ends.0).map(u)),
                rest(&mut (z.b + 1..=ends.1).map(v)),
            )
        };
        !folder.is_short(&sides, [&u_rest, &v_rest], true)
    })
}

fn is_ring(line: &[Point]) -> bool {
    line.len() > 2 && line[0] == line[line.len() - 1]
}

/// Start a ring (its first point repeated at the end) at vertex `k`.
fn rotate(ring: &mut Vec<Point>, k: usize) {
    ring.pop();
    let n = ring.len();
    ring.rotate_left(k % n);
    ring.push(ring[0]);
}

fn length(line: &[Point]) -> f64 {
    line.windows(2).map(|w| distance(w[0], w[1])).sum()
}

/// Every point of `line` is nearer than `reach` to one of `segments`.
pub(super) fn within(segments: &[[Point; 2]], line: &[Point], reach: f64) -> bool {
    let n = segments.len();
    let mut at = 0;
    line.windows(2).all(|w| {
        let point = |t: f64| [0, 1].map(|c| w[0][c] + t * (w[1][c] - w[0][c]));
        let on = |t: f64, k: usize| {
            point_segment_distance(point(t), segments[k][0], segments[k][1]) < reach
        };
        // The part of `w` near one segment is an interval, so each segment
        // comes up once at most.
        let mut t = 0.0;
        loop {
            let Some(k) = (at..n).chain(0..at).find(|&k| on(t, k)) else {
                return false;
            };
            at = k;
            if on(1.0, k) {
                return true;
            }
            let mut last = t;
            t = 1.0;
            for _ in 0..50 {
                let middle = 0.5 * (last + t);
                if on(middle, k) {
                    last = middle;
                } else {
                    t = middle;
                }
            }
        }
    })
}

/// Some point of `line` is nearer than `reach` to one of `segments`.
pub(super) fn touches(segments: &[[Point; 2]], line: &[Point], reach: f64) -> bool {
    let near = |p: Point, [a, b]: [Point; 2]| point_segment_distance(p, a, b) < reach;
    let line = self::segments(line);
    segments.iter().any(|&s| {
        (line.iter()).any(|&t| s.iter().any(|&p| near(p, t)) || t.iter().any(|&p| near(p, s)))
    })
}

pub(super) fn segments(path: &[Point]) -> Vec<[Point; 2]> {
    path.windows(2).map(|w| [w[0], w[1]]).collect()
}

/// `p`, then `rest`.
fn with_first(p: Point, rest: impl Iterator<Item = Point>) -> Vec<Point> {
    std::iter::once(p).chain(rest).collect()
}

/// How far two sides that leave one tip run together.
#[derive(Default)]
struct Zip {
    /// Vertices of each side, counted from the tip, that lie on the other side.
    a: usize,
    b: usize,
    /// They part at a vertex of the first side, `u`.
    at_u: bool,
    /// Outer corners: (inner corner on the other side, first vertex, count).
    u_corners: Vec<(usize, usize, usize)>,
    v_corners: Vec<(usize, usize, usize)>,
}

/// Both sides of a fold, from the tip to the vertex where they part.
struct Sides {
    u: Vec<Point>,
    v: Vec<Point>,
    part: Point,
}

impl Sides {
    fn new(z: &Zip, u: &dyn Fn(usize) -> Point, v: &dyn Fn(usize) -> Point) -> Self {
        let mut s = Self {
            u: (0..=z.a).map(u).collect(),
            v: (0..=z.b).map(v).collect(),
            part: if z.at_u { u(z.a) } else { v(z.b) },
        };
        if z.at_u {
            s.v.push(s.part);
        } else {
            s.u.push(s.part);
        }
        s
    }

    fn length(&self) -> f64 {
        length(&self.u).max(length(&self.v))
    }

    /// The stretch as it is drawn: the first side to the tip, and the second back.
    fn drawn(&self) -> Vec<Point> {
        (self.u.iter().rev().chain(&self.v[1..])).copied().collect()
    }
}

struct Folder<'a> {
    tol: f64,
    shortest: f64,
    fixed: &'a dyn Fn(Point) -> bool,
    /// The last sweep changed the line.
    folded: bool,
    out: Unfolded,
}

impl Folder<'_> {
    fn on(&self, p: Point, a: Point, b: Point) -> bool {
        point_segment_distance(p, a, b) < FOLLOW * self.tol
    }

    /// `tip` is the far end of a fold, between the points `before` it (nearest
    /// first) and `after` it.
    fn is_tip<'p>(
        &self,
        before: impl Iterator<Item = &'p Point> + Clone,
        tip: &'p Point,
        mut after: impl Iterator<Item = &'p Point> + Clone,
    ) -> bool {
        if !self.folds(before.clone(), tip, after.clone()) {
            return false;
        }
        // Not if the line goes on from here to a tip that lies farther out.
        let from = before.clone().find(|p| distance(**p, *tip) >= self.tol);
        let (Some(from), Some(next)) = (from, after.next()) else {
            return true;
        };
        let (d, step) = (
            [tip[0] - from[0], tip[1] - from[1]],
            [next[0] - tip[0], next[1] - tip[1]],
        );
        d[0] * step[0] + d[1] * step[1] <= 0.1 * self.tol * distance(*from, *tip)
            || !self.folds(std::iter::once(tip).chain(before), next, after)
    }

    /// The line turns back along itself at `tip`, seen from the first points
    /// before and after it that are not next to it.
    fn folds<'p>(
        &self,
        mut before: impl Iterator<Item = &'p Point>,
        tip: &Point,
        mut after: impl Iterator<Item = &'p Point>,
    ) -> bool {
        let away = |p: &&Point| distance(**p, *tip) >= self.tol;
        let (Some(&a), Some(&b)) = (before.find(away), after.find(away)) else {
            return false;
        };
        // Beyond a right angle neither point can be beside the other's segment.
        let (u, v) = (
            [a[0] - tip[0], a[1] - tip[1]],
            [b[0] - tip[0], b[1] - tip[1]],
        );
        u[0] * v[0] + u[1] * v[1] > 0.0
            && (point_segment_distance(b, a, *tip) < self.tol
                || point_segment_distance(a, *tip, b) < self.tol)
    }

    /// The vertices where `line` folds.
    fn tips(&self, line: &[Point]) -> Vec<usize> {
        let n = line.len();
        // A ring goes on past the point where it starts and ends.
        let ring = if is_ring(line) { &line[1..n - 1] } else { &[] };
        (usize::from(ring.is_empty())..n.saturating_sub(1))
            .filter(|&i| {
                let before = line[..i].iter().rev().chain(ring.iter().rev());
                let after = line[i + 1..].iter().chain(ring);
                self.is_tip(before, &line[i], after)
            })
            .collect()
    }

    /// Every point of `line` is on `path`.
    fn covers(&self, path: &[Point], line: &[Point]) -> bool {
        within(&segments(path), line, FOLLOW * self.tol)
    }

    /// Follow two sides, `u` and `v`, from their common tip (vertex 0) up to
    /// vertices `ends`, at most `most` vertices in all, until one of them is
    /// `cap` long.
    fn zip(
        &self,
        u: &dyn Fn(usize) -> Point,
        v: &dyn Fn(usize) -> Point,
        ends: (usize, usize),
        most: usize,
        cap: f64,
    ) -> Zip {
        let mut z = Zip::default();
        let mut len = (0.0, 0.0);
        while z.a < ends.0 && z.b < ends.1 && z.a + z.b < most && f64::max(len.0, len.1) < cap {
            let (a, b) = (z.a, z.b);
            let (pu, pv) = (u(a + 1), v(b + 1));
            let (u_on, v_on) = (self.on(pu, v(b), pv), self.on(pv, u(a), pu));
            // Of two, the one after which the other is still on its side, or
            // else the one nearer to the tip.
            let u_first = || {
                let after_u = a + 2 <= ends.0 && self.on(pv, pu, u(a + 2));
                let after_v = b + 2 <= ends.1 && self.on(pu, pv, v(b + 2));
                let nearer = len.0 + distance(u(a), pu) < len.1 + distance(v(b), pv);
                if after_u == after_v { nearer } else { after_u }
            };
            if u_on && (!v_on || u_first()) {
                len.0 += distance(u(a), pu);
                z.a += 1;
                z.at_u = true;
            } else if v_on {
                len.1 += distance(v(b), pv);
                z.b += 1;
                z.at_u = false;
            } else if let Some(k) = self.corner(u, (a, ends.0), v, (b, ends.1), most - a - b) {
                z.v_corners.push((a, b + 1, k));
                z.b += k;
            } else if let Some(k) = self.corner(v, (b, ends.1), u, (a, ends.0), most - a - b) {
                z.u_corners.push((b, a + 1, k));
                z.a += k;
            } else {
                break;
            }
        }
        // Where both have a vertex, the one drawn first.
        z.at_u |= distance(u(z.a), v(z.b)) < self.tol;
        z
    }

    /// The number of vertices after `v(b)` that go round an outer corner
    /// beside the inner corner `u(a)`, after which both sides run on together.
    fn corner(
        &self,
        u: &dyn Fn(usize) -> Point,
        (a, u_end): (usize, usize),
        v: &dyn Fn(usize) -> Point,
        (b, v_end): (usize, usize),
        room: usize,
    ) -> Option<usize> {
        let inner = u(a);
        if a == u_end || b == v_end || !self.on(inner, v(b), v(b + 1)) {
            return None;
        }
        let beyond = u(a + 1);
        (1..=CORNER_VERTICES)
            .take_while(|&k| b + k < v_end && k <= room)
            .take_while(|&k| {
                let p = v(b + k);
                !self.on(p, inner, beyond) && !(a > 0 && self.on(p, u(a - 1), inner))
            })
            .find(|&k| {
                let (first, last, next) = (v(b + 1), v(b + k), v(b + k + 1));
                self.on(inner, last, next)
                    && (k == room || self.on(beyond, last, next) || self.on(next, inner, beyond))
                    // The outer corner can stand in for the inner one.
                    && self.on(inner, last, beyond)
                    && (a == 0 || self.on(inner, u(a - 1), first))
            })
    }

    /// `side` with each outer corner of the other side in place of the inner
    /// corner beside it, if that covers both.
    fn path(
        &self,
        side: &[Point],
        other: &[Point],
        corners: &[(usize, usize, usize)],
    ) -> Option<Vec<Point>> {
        let mut path: Vec<Point> = Vec::with_capacity(side.len());
        for (i, &p) in side.iter().enumerate() {
            let mut outer = corners.iter().filter(|c| c.0 == i).peekable();
            if outer.peek().is_none() {
                path.push(p);
            }
            for &(_, first, count) in outer {
                path.extend(&other[first..first + count]);
            }
        }
        path.dedup();
        (path.len() > 1 && self.covers(&path, side) && self.covers(&path, other)).then_some(path)
    }

    /// The line without its folds: `line` is read once, and a tip at the end of
    /// what is read so far takes its other side from the rest.
    fn sweep(&mut self, line: &[Point], keep: bool) -> Vec<Point> {
        let mut path = vec![line[0]];
        let mut next = 1;
        while next < line.len() {
            let (top, rest) = (path.len() - 1, &line[next..]);
            if self.is_tip(path[..top].iter().rev(), &path[top], rest.iter())
                && let Some(read) = self.collapse(&mut path, rest, keep)
            {
                next += read;
                continue;
            }
            if rest[0] != path[top] || next + 1 == line.len() {
                path.push(rest[0]);
            }
            next += 1;
        }
        path
    }

    /// Fold the end of `path`, a tip, with the points that follow it. Returns
    /// how many of those are used; `None` leaves the fold as it is.
    fn collapse(&mut self, path: &mut Vec<Point>, rest: &[Point], keep: bool) -> Option<usize> {
        let tip = path.len() - 1;
        let u = |k: usize| path[tip - k];
        let v = |k: usize| if k == 0 { path[tip] } else { rest[k - 1] };
        let cap = if keep { f64::INFINITY } else { self.shortest };
        let z = self.zip(&u, &v, (tip, rest.len()), usize::MAX, cap);
        let sides = Sides::new(&z, &u, &v);
        let part = sides.part;
        // What is left of the line on each side, from the vertex where they part.
        let u_rest = with_first(part, (0..tip - z.a).rev().map(|k| path[k]));
        let v_rest = with_first(part, rest[z.b..].iter().copied());
        if self.is_short(&sides, [&u_rest, &v_rest], keep) {
            self.leave_out_fold(&sides, [&u_rest, &v_rest]);
            path.truncate(tip - z.a);
            path.push(part);
            self.folded = true;
            return Some(z.b);
        }
        if !keep {
            return None;
        }
        // A side that ends here, or almost here with nothing connected to its
        // end, is given up: the line goes on along the other side.
        let (u_len, v_len) = (length(&u_rest), length(&v_rest));
        let free = |len: f64, end: Point| len < MOVED * self.shortest && !(self.fixed)(end);
        let (u_free, v_free) = (free(u_len, path[0]), free(v_len, rest[rest.len() - 1]));
        let (u_ends, v_ends) = (u_free || u_len < self.tol, v_free || v_len < self.tol);
        if u_ends && (u_len <= v_len || !v_ends) {
            let next = v_rest.get(1).copied();
            let side = self.side(&sides, &z, false, u_free, next)?;
            self.leave_out(u_rest);
            *path = side;
        } else if v_ends {
            let next = u_rest.get(1).copied();
            let side = self.side(&sides, &z, true, v_free, next)?;
            self.leave_out(v_rest);
            path.truncate(tip - z.a);
            path.extend(side.iter().rev());
            self.folded = true;
            return Some(rest.len());
        } else {
            let side = self.branch(&sides, &z)?;
            self.out.paths.push(side);
            path.truncate(tip - z.a);
            path.push(part);
        }
        self.folded = true;
        Some(z.b)
    }

    /// The stretch between the tip and `rest`, the line on both sides of it, is
    /// left out: all of it is less than the shortest one kept from the line.
    fn is_short(&self, sides: &Sides, rest: [&[Point]; 2], keep: bool) -> bool {
        sides.length() < self.shortest
            || (keep && (rest.iter()).any(|r| within(&segments(r), &sides.u, self.shortest)))
    }

    fn leave_out(&mut self, stretch: Vec<Point>) {
        if length(&stretch) >= self.tol {
            self.out.short.push(stretch);
        }
    }

    /// Leave out the stretch between the tip and `rest`, unless that runs on
    /// along it.
    fn leave_out_fold(&mut self, sides: &Sides, rest: [&[Point]; 2]) {
        if length(&sides.u) >= self.tol && !rest.iter().any(|r| self.covers(r, &sides.u)) {
            self.out.short.push(sides.drawn());
        }
    }

    /// The path for both sides, from where they part to the tip.
    fn branch(&self, sides: &Sides, z: &Zip) -> Option<Vec<Point>> {
        let mut side = self
            .path(&sides.u, &sides.v, &z.v_corners)
            .or_else(|| self.path(&sides.v, &sides.u, &z.u_corners))?;
        side.reverse();
        Some(side)
    }

    /// The path for both sides, from the tip, along the first (`on_u`) or the
    /// second, which goes on to `next`. The end of the other one, if `free`, is
    /// left out where the path passes it.
    fn side(
        &self,
        sides: &Sides,
        z: &Zip,
        on_u: bool,
        free: bool,
        next: Option<Point>,
    ) -> Option<Vec<Point>> {
        let (own, own_corners, other, other_corners) = if on_u {
            (&sides.u, &z.u_corners, &sides.v, &z.v_corners)
        } else {
            (&sides.v, &z.v_corners, &sides.u, &z.u_corners)
        };
        let to_next = |mut line: Vec<Point>| {
            line.extend(next);
            line
        };
        let mut found = None;
        if free && next.is_some() && z.at_u != on_u {
            let bare = own[..own.len() - 1].to_vec();
            found = self.path(&to_next(bare), other, other_corners);
        }
        let mut path = found
            .or_else(|| self.path(&to_next(own.clone()), other, other_corners))
            .or_else(|| self.path(&to_next(other.clone()), own, own_corners))?;
        if next.is_some() {
            path.pop();
        }
        Some(path)
    }

    /// Fold a ring at its tips. Both sides of a tip can run past the point where
    /// the ring starts, so it is made to start at the tip.
    fn ring(&mut self, mut ring: Vec<Point>, tips: &[usize], keep: bool) -> Vec<Point> {
        if keep {
            rotate(&mut ring, tips[0]);
            ring = self.sweep(&ring, true);
            return if is_ring(&ring) {
                self.seam(ring, true)
            } else {
                ring
            };
        }
        let mut start = 0;
        for &tip in tips {
            rotate(&mut ring, tip - start);
            start = tip;
            ring = self.seam(ring, false);
            if self.folded {
                break;
            }
        }
        ring
    }

    /// Fold the start of a ring, a tip, whose sides are the two ends of it.
    fn seam(&mut self, ring: Vec<Point>, keep: bool) -> Vec<Point> {
        let n = ring.len() - 1;
        let inner = &ring[1..n];
        if n < 2 || !self.is_tip(inner.iter().rev(), &ring[0], inner.iter()) {
            return ring;
        }
        let u = |k: usize| ring[n - k];
        let v = |k: usize| ring[k];
        let cap = if keep { f64::INFINITY } else { self.shortest };
        let z = self.zip(&u, &v, (n, n), n - 2, cap);
        let mut sides = Sides::new(&z, &u, &v);
        // With one vertex left, that is the far tip: the ring is all fold.
        let whole = z.a + z.b == n - 2;
        if whole {
            let far = ring[z.b + 1];
            sides.u.truncate(z.a + 1);
            sides.v.truncate(z.b + 1);
            sides.u.push(far);
            sides.v.push(far);
        }
        let rest: Vec<Point> = if whole {
            Vec::new()
        } else {
            let left = ring[z.b + 1..n - z.a].iter().copied();
            with_first(sides.part, left.chain([sides.part]))
        };
        if self.is_short(&sides, [&rest, &[]], keep) {
            self.leave_out_fold(&sides, [&rest, &[]]);
        } else if !keep {
            return ring;
        } else {
            let Some(side) = self.branch(&sides, &z) else {
                return ring;
            };
            if whole {
                self.folded = true;
                return side;
            }
            self.out.paths.push(side);
        }
        self.folded = true;
        rest
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn near(p: Point, paths: &[Vec<Point>], tol: f64) -> bool {
        paths
            .iter()
            .flat_map(|l| l.windows(2))
            .any(|w| point_segment_distance(p, w[0], w[1]) < tol)
    }

    /// Points every foot or so along a line.
    fn along(line: &[Point]) -> Vec<Point> {
        line.windows(2)
            .flat_map(|w| {
                let n = distance(w[0], w[1]).ceil().max(1.0) as usize;
                (0..=n).map(move |i| {
                    let t = i as f64 / n as f64;
                    [0, 1].map(|k| w[0][k] + t * (w[1][k] - w[0][k]))
                })
            })
            .collect()
    }

    #[test]
    fn lines_without_a_fold_are_left_alone() {
        for line in [
            vec![[0.0, 0.0], [500.0, 0.0]],
            vec![[0.0, 0.0], [500.0, 0.0], [0.0, 60.0]],
            vec![[0.0, 0.0], [500.0, 0.0], [500.0, 500.0], [0.0, 0.0]],
            // A wall wider than the tolerance.
            vec![
                [0.0, 0.0],
                [500.0, 0.0],
                [500.0, 2.5],
                [0.0, 2.5],
                [0.0, 0.0],
            ],
            // A line that runs back beside itself without turning at one vertex.
            vec![
                [0.0, 0.0],
                [500.0, 0.0],
                [500.0, 40.0],
                [250.0, 1.0],
                [0.0, 1.0],
            ],
        ] {
            assert_eq!(unfold(&line, 2.0, 10.0, &|_| false), None, "{line:?}");
        }
    }

    #[test]
    fn folded_stretches_become_one_path() {
        type Case = (&'static str, Vec<Point>, Vec<Vec<Point>>, usize);
        let tip = [300.0, 250.0];
        let cases: Vec<Case> = vec![
            (
                "out and back",
                vec![[0.0, 0.0], [500.0, 0.0], [0.0, 0.0]],
                vec![vec![[0.0, 0.0], [500.0, 0.0]]],
                0,
            ),
            (
                "part of the way back",
                vec![[300.0, 0.0], [800.0, 0.0], [500.0, 0.0]],
                vec![vec![[300.0, 0.0], [800.0, 0.0]]],
                0,
            ),
            (
                "back past the start",
                vec![[500.0, 0.0], [800.0, 0.0], [300.0, 0.0]],
                vec![vec![[800.0, 0.0], [300.0, 0.0]]],
                0,
            ),
            (
                "back after a bend",
                vec![[300.0, 0.0], [500.0, 0.0], [700.0, 200.0], [600.0, 100.0]],
                vec![vec![[300.0, 0.0], [500.0, 0.0], [700.0, 200.0]]],
                0,
            ),
            (
                "a spur",
                vec![[0.0, 0.0], [300.0, 0.0], tip, [300.0, 0.0], [600.0, 0.0]],
                vec![
                    vec![[0.0, 0.0], [300.0, 0.0], [600.0, 0.0]],
                    vec![[300.0, 0.0], tip],
                ],
                0,
            ),
            (
                "a spur at the start of a ring",
                vec![
                    tip,
                    [300.0, 0.0],
                    [600.0, 0.0],
                    [600.0, -400.0],
                    [300.0, 0.0],
                    tip,
                ],
                vec![
                    vec![[300.0, 0.0], [600.0, 0.0], [600.0, -400.0], [300.0, 0.0]],
                    vec![[300.0, 0.0], tip],
                ],
                0,
            ),
            (
                "an overshoot",
                vec![[0.0, 0.0], [203.0, 0.0], [200.0, 0.0], [200.0, 300.0]],
                vec![vec![[0.0, 0.0], [200.0, 0.0], [200.0, 300.0]]],
                1,
            ),
            (
                "an overshoot at an end",
                vec![[0.0, 0.0], [203.0, 0.0], [200.0, 0.0]],
                vec![vec![[0.0, 0.0], [200.0, 0.0]]],
                1,
            ),
            (
                "a spur close beside the line",
                vec![
                    [0.0, 0.0],
                    [300.0, 0.0],
                    [100.0, 9.0],
                    [300.0, 0.0],
                    [300.0, 200.0],
                ],
                vec![vec![[0.0, 0.0], [300.0, 0.0], [300.0, 200.0]]],
                1,
            ),
            (
                "backed up while drawing",
                vec![[0.0, 0.0], [100.0, 0.0], [80.0, 0.0], [300.0, 0.0]],
                vec![vec![[0.0, 0.0], [80.0, 0.0], [300.0, 0.0]]],
                0,
            ),
            (
                "all of it short",
                vec![[0.0, 0.0], [8.0, 0.0], [0.0, 0.0]],
                vec![],
                1,
            ),
        ];
        for (name, line, paths, short) in cases {
            let out = unfold(&line, 2.0, 10.0, &|_| false).expect(name);
            assert_eq!(out.paths, paths, "{name}");
            assert_eq!(out.short.len(), short, "{name}");
        }
        // An end that is drawn once stays, unless it is almost at the path.
        for (end, last) in [([95.0, -4.0], [95.0, -4.0]), ([99.0, -1.6], [100.0, 0.0])] {
            let line = [[0.0, 0.0], [100.0, 0.0], [100.0, 300.0], [100.0, 0.0], end];
            let out = unfold(&line, 1.0, 10.0, &|_| false).unwrap();
            let mut main = vec![[0.0, 0.0], [100.0, 0.0]];
            main.extend((end == last).then_some(end));
            assert!(out.short.len() == usize::from(end != last), "{out:?}");
            let branch = vec![[100.0, 0.0], [100.0, 300.0]];
            let joined = vec![[0.0, 0.0], [100.0, 0.0], [100.0, 300.0]];
            let paths = if end == last {
                vec![main, branch]
            } else {
                vec![joined]
            };
            assert_eq!(out.paths, paths);
        }
        // Another line is connected to the end, so there is a vertex for it.
        let line = [[300.0, 0.0], [800.0, 0.0], [500.0, 0.0]];
        let out = unfold(&line, 2.0, 10.0, &|_| true).unwrap();
        assert_eq!(out.paths, [[[300.0, 0.0], [500.0, 0.0], [800.0, 0.0]]]);
    }

    /// A line counts as folded where [`unfold`] would keep what is drawn twice.
    #[test]
    fn a_short_or_covered_stretch_is_no_fold() {
        let a = [0.0, 0.0];
        for (line, folded) in [
            (vec![a, [500.0, 0.0], [0.0, 1.0]], true),
            (vec![a, [500.0, 0.0], [500.0, 1.5], [0.0, 1.5], a], true),
            (vec![a, [500.0, 0.0], [485.0, 1.0]], true),
            // Past the end by less than 10, though the way back is longer.
            (vec![a, [500.0, 0.0], [499.0, 1.5], [491.0, 1.0]], false),
            // Backed up while drawing: the line itself covers the stretch.
            (vec![a, [300.0, 0.0], [200.0, 0.5], [500.0, 0.0]], false),
            (vec![a, [500.0, 0.0], [500.0, 300.0], a], false),
        ] {
            assert_eq!(is_folded(&line, 2.0, 10.0), folded, "{line:?}");
        }
    }

    /// Both sides of a wall 1.5 wide, however each is digitized, become one
    /// path; so does a wall that bends by any angle, outer corners included. No
    /// point of either side is farther from it than sides are followed.
    #[test]
    fn a_wall_narrower_than_the_tolerance_becomes_one_path() {
        let straight = |bottom: &[f64], top: &[f64]| -> Vec<Point> {
            let b = bottom.iter().map(|&x| [x, 0.0]);
            let t = top.iter().rev().map(|&x| [x, 1.5]);
            b.chain(t).chain([[bottom[0], 0.0]]).collect()
        };
        let mut walls = vec![
            straight(&[0.0, 500.0], &[0.0, 500.0]),
            straight(&[0.0, 250.0, 500.0], &[0.0, 500.0]),
            straight(&[0.0, 500.0], &[0.0, 120.0, 250.0, 330.0, 500.0]),
            straight(&[0.0, 99.0, 101.5, 500.0], &[0.0, 100.0, 499.0]),
        ];
        // Legs of 300 at an interior angle, drawn from the outer or inner end.
        for degrees in [135.0f64, 90.0, 60.0, 45.0, 30.0, 15.0] {
            let half = 0.5 * degrees.to_radians();
            let mitre = 1.5 / half.sin();
            // The bend is at the origin and opens along x.
            let leg = |side: f64, r: f64, off: f64| -> Point {
                let (s, c) = (side * half).sin_cos();
                [r * c - off * s * side, r * s + off * c * side]
            };
            let (outer, inner) = ([-0.5 * mitre, 0.0], [0.5 * mitre, 0.0]);
            let mut ring = vec![
                leg(1.0, 300.0, 0.75),
                outer,
                leg(-1.0, 300.0, 0.75),
                leg(-1.0, 300.0, -0.75),
                inner,
                leg(1.0, 300.0, -0.75),
                leg(1.0, 300.0, 0.75),
            ];
            walls.push(ring.clone());
            ring.reverse();
            walls.push(ring);
        }
        for wall in walls {
            let out = unfold(&wall, 2.0, 10.0, &|_| false).unwrap_or_else(|| panic!("{wall:?}"));
            assert_eq!(
                (out.paths.len(), out.short.len()),
                (1, 0),
                "{wall:?} {out:?}"
            );
            assert!(!is_ring(&out.paths[0]));
            for p in along(&wall) {
                assert!(near(p, &out.paths, FOLLOW * 2.0), "{p:?} {wall:?} {out:?}");
            }
        }
    }

    /// A wall with a branch, and a pond at the end of a ditch.
    #[test]
    fn branches_and_rings_beside_a_fold_stay() {
        let tee = [
            [0.0, 0.0],
            [200.0, 0.0],
            [200.0, -150.0],
            [201.5, -150.0],
            [201.5, 0.0],
            [500.0, 0.0],
            [500.0, 1.5],
            [0.0, 1.5],
            [0.0, 0.0],
        ];
        let out = unfold(&tee, 2.0, 10.0, &|_| false).unwrap();
        assert!(out.short.is_empty(), "{out:?}");
        let total: f64 = out.paths.iter().map(|p| length(p)).sum();
        assert!((total - 650.0).abs() < 5.0, "{total} {out:?}");
        let pond = [
            [0.0, 0.0],
            [300.0, 0.0],
            [300.0, -100.0],
            [450.0, -100.0],
            [450.0, 100.0],
            [300.0, 100.0],
            [300.0, 1.5],
            [0.0, 1.5],
            [0.0, 0.0],
        ];
        let out = unfold(&pond, 2.0, 10.0, &|_| false).unwrap();
        assert_eq!(out.paths.len(), 2, "{out:?}");
        assert!(is_ring(&out.paths[0]), "{out:?}");
        assert!((length(&out.paths[1]) - 300.0).abs() < 2.0, "{out:?}");
    }
}
