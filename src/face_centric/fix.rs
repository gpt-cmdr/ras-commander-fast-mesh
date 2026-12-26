//! Opt-in "Fix Conceptual Mesh" (`options.fix_conceptual`, v5).
//!
//! RAS2025 rebuilds a conceptual mesh from its arc polylines by splitting
//! them at every intersection, snapping nodes that are closer than a
//! tolerance and dropping degenerate pieces (its default import tolerance is
//! 1e-4 input units for node snapping and for the shortest arc; a split point
//! within 0.1% of a segment end snaps to that vertex). This module is an
//! independent implementation of that behavior, written from a prose
//! specification. Without the option, every problem it fixes is a typed
//! error (`FcError`).
//!
//! Steps, in order:
//! 1. Nodes closer than the tolerance merge into the first of them. Arc
//!    vertices closer than the tolerance to the previous vertex, and arcs
//!    shorter than it, are dropped.
//! 2. Every pair of arc segments is intersected: crossings, touching
//!    endpoints (T-junctions) and collinear overlaps give split points, all
//!    snapped to one shared point per location (within the tolerance).
//! 3. Arcs are split there. Each piece keeps its arc's controls; the first
//!    keeps the arc's id, the others get new ids. A count arc's count is
//!    shared by length (at least 1 per piece).
//! 4. Pieces that duplicate an earlier piece (an overlap) are dropped.
//! 5. Hanging arcs (no region on either side) and nodes no arc touches are
//!    removed, repeatedly, until none is left.
//!
//! The fixed input must then pass the exact planarity check; a configuration
//! the fix cannot resolve still fails with the typed error.
//!
//! **Stretches drawn twice.** These steps lose a stretch that one arc draws out
//! and back, or as the two sides of a wall narrower than the tolerance, leave
//! its two sides beside each other, or fail on it. The arcs concerned are then
//! reduced to one path (the private module `fold`) and the steps run again on
//! the original input. An input with no such arc has one run, and its result is
//! what these steps give. A stretch that ends less than 10% of the arc's face
//! length (or 5 tolerances) from the rest of the line is left out, as before.
//! It is also left alone where another arc runs along it within 2 tolerances,
//! and outside the regions.

use super::FcError;
use super::arrangement::{self, ArcGeom};
use super::coverage::{Edges, lost_beyond};
use super::fold::{self, Unfolded};
use super::input::{ArcSpec, FaceCentricInput, NodeSpec};
use super::tagmap::Role;
use super::tags::TagError;
use crate::geom::Point;
use std::collections::{HashMap, HashSet};

/// RAS2025's default import tolerance (input units): node snapping and the
/// shortest arc kept.
pub const RAS2025_TOLERANCE: f64 = 1e-4;

/// What the fix changed.
#[derive(Debug, Clone, Default, PartialEq, serde::Serialize)]
pub struct FixReport {
    pub tolerance: f64,
    pub snapped_nodes: usize,
    pub dropped_vertices: usize,
    /// Arcs shorter than the tolerance, and stretches drawn out and back that
    /// are left out (see [`fix_conceptual`]).
    pub dropped_short_arcs: usize,
    pub crossings: usize,
    pub t_junctions: usize,
    /// Interior polyline vertices shared by two arcs (or two non-adjacent
    /// segments of one arc), registered as split points.
    pub shared_vertices: usize,
    pub overlaps: usize,
    /// Passes of steps 1 to 4 run (the last one changed nothing, unless
    /// [`MAX_PASSES`] was reached).
    pub passes: usize,
    pub split_arcs: usize,
    pub new_nodes: usize,
    /// Pieces that repeat another one, and arcs that draw a stretch twice.
    pub duplicate_pieces: usize,
    pub hanging_arcs_removed: usize,
    pub isolated_nodes_removed: usize,
    pub arcs_in: usize,
    pub arcs_out: usize,
}

impl FixReport {
    pub fn changed(&self) -> bool {
        self.snapped_nodes
            + self.dropped_vertices
            + self.dropped_short_arcs
            + self.crossings
            + self.t_junctions
            + self.shared_vertices
            + self.overlaps
            + self.duplicate_pieces
            + self.hanging_arcs_removed
            + self.isolated_nodes_removed
            > 0
    }
}

fn dist(a: Point, b: Point) -> f64 {
    let (dx, dy) = (a[0] - b[0], a[1] - b[1]);
    (dx * dx + dy * dy).sqrt()
}

fn length_of(line: &[Point]) -> f64 {
    line.windows(2).map(|w| dist(w[0], w[1])).sum()
}

/// `x` to 4 significant digits, for messages.
pub(crate) fn rounded(x: f64) -> f64 {
    format!("{x:.3e}").parse().unwrap_or(x)
}

/// Shared points: every location within the tolerance of an existing point
/// resolves to that point.
struct Registry {
    tol: f64,
    cell: f64,
    grid: HashMap<(i64, i64), Vec<usize>>,
    pts: Vec<Point>,
}

impl Registry {
    fn new(tol: f64) -> Self {
        Self {
            tol,
            cell: (tol * 4.0).max(1e-12),
            grid: HashMap::new(),
            pts: Vec::new(),
        }
    }
    fn key(&self, p: Point) -> (i64, i64) {
        (
            (p[0] / self.cell).floor() as i64,
            (p[1] / self.cell).floor() as i64,
        )
    }
    fn find(&self, p: Point) -> Option<usize> {
        let (kx, ky) = self.key(p);
        let mut best: Option<(f64, usize)> = None;
        for x in kx - 1..=kx + 1 {
            for y in ky - 1..=ky + 1 {
                for &i in self.grid.get(&(x, y)).into_iter().flatten() {
                    let d = dist(self.pts[i], p);
                    if d < self.tol && best.is_none_or(|b| d < b.0 || (d == b.0 && i < b.1)) {
                        best = Some((d, i));
                    }
                }
            }
        }
        best.map(|b| b.1)
    }
    fn get_or_add(&mut self, p: Point) -> usize {
        if let Some(i) = self.find(p) {
            return i;
        }
        let i = self.pts.len();
        self.pts.push(p);
        let k = self.key(p);
        self.grid.entry(k).or_default().push(i);
        i
    }
    /// No later location resolves to point `i`.
    fn retire(&mut self, i: usize) {
        let k = self.key(self.pts[i]);
        if let Some(cell) = self.grid.get_mut(&k) {
            cell.retain(|&j| j != i);
        }
    }
}

/// A split of an arc: segment index, fraction and shared point.
#[derive(Debug, Clone, Copy)]
struct Split {
    seg: usize,
    t: f64,
    pid: usize,
}

/// Parameter of `p` projected on segment `a -> b`, and its distance.
fn project(p: Point, a: Point, b: Point) -> (f64, f64) {
    let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
    let l2 = dx * dx + dy * dy;
    if l2 == 0.0 {
        return (0.0, dist(p, a));
    }
    let t = (((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / l2).clamp(0.0, 1.0);
    (t, dist(p, [a[0] + t * dx, a[1] + t * dy]))
}

/// Most passes of steps 1 to 4 (see [`fix_conceptual`]).
pub const MAX_PASSES: usize = 8;

/// The role and tag label of a derived arc. Split pieces inherit both.
#[derive(Clone, Copy)]
pub(crate) struct ArcRole<'a> {
    pub role: &'a Role,
    pub tag: Option<&'a str>,
}

pub(crate) type ArcRoles<'a> = HashMap<u32, ArcRole<'a>>;

/// What is done about a stretch that one arc draws twice, where the fix loses
/// it, fails on it or leaves its two sides beside each other.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Folds {
    /// The arc is reduced to one path and the fix runs again.
    Keep,
    /// Nothing: the fix as it was up to 0.2.0. The fallback for a mesh that
    /// fails with the path in it.
    Drop,
}

/// What the fix did with each input arc.
#[derive(Debug, Default)]
pub(crate) struct Trace {
    /// Some arc was reduced to one path ([`Folds::Keep`]).
    pub folded: bool,
    /// The input arcs an arc stands for, unless that is the one with its id.
    origins: HashMap<u32, Vec<u32>>,
    pub left_out: Vec<LeftOut>,
    /// Arcs, or pieces of them, that had no region on either side.
    pub hanging: Vec<LeftOut>,
}

/// A stretch of input arc `arc` that the fix left out.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct LeftOut {
    pub arc: u32,
    pub line: Vec<Point>,
    /// The rule that left it out. Empty: none did, and the line is lost there.
    pub reason: String,
}

impl Trace {
    /// The input arcs that arc `id` of the fixed input stands for: the one it is
    /// a piece of, and those whose pieces it replaces.
    pub fn origins(&self, id: u32) -> Vec<u32> {
        self.origins.get(&id).cloned().unwrap_or_else(|| vec![id])
    }

    fn leave_out(&mut self, arc: u32, line: &[Point], reason: &str) {
        for arc in self.origins(arc) {
            self.left_out.push(LeftOut {
                arc,
                line: line.to_vec(),
                reason: reason.into(),
            });
        }
    }
}

/// Length of the faces planned along `arc`, which is `length` long; 0 when
/// nothing in the input gives one.
fn face_length(input: &FaceCentricInput, arc: &ArcSpec, length: f64) -> f64 {
    let region = || {
        let sizes = input.regions.iter().filter_map(|r| r.max_size.or(r.dx));
        sizes.min_by(f64::total_cmp)
    };
    arc.count
        .map(|n| length / f64::from(n.max(1)))
        .or(arc.spacing)
        .or(input.options.default_spacing)
        .or_else(region)
        .filter(|h| h.is_finite())
        .unwrap_or(0.0)
}

/// Run the fix on `input` with tolerance `tol`.
///
/// Steps 1 to 4 are repeated until a pass changes nothing (at most
/// [`MAX_PASSES`]): a split point snapped to a shared point within the
/// tolerance moves a piece end slightly, and the moved piece can meet a
/// neighboring arc that the previous pass did not see.
///
/// A stretch that one arc draws twice (out and back, or as the two sides of a
/// wall narrower than `tol`) becomes one path when it reaches at least 10% of the
/// arc's face length, and 5 `tol`, from the rest of the arc. A shorter one is
/// left out and counted in [`FixReport::dropped_short_arcs`], and so is every
/// one of them if the result is not planar otherwise.
pub fn fix_conceptual(
    input: &FaceCentricInput,
    tol: f64,
) -> Result<(FaceCentricInput, FixReport), FcError> {
    let run = |folds, folded: &mut bool| {
        let mut trace = Trace::default();
        let fixed = fix_traced(input, tol, folds, None, &mut trace);
        *folded = trace.folded;
        fixed
    };
    with_folds(run, |_| true).map(|(fixed, _)| fixed)
}

/// Run `f` with every stretch that an arc draws twice kept once. If that fails,
/// or its result is not `good`, and `f` met such a stretch, run it as the fix
/// worked up to 0.2.0, without the stretch, and return the first error too.
pub(crate) fn with_folds<T, E>(
    mut f: impl FnMut(Folds, &mut bool) -> Result<T, E>,
    good: impl Fn(&T) -> bool,
) -> Result<(T, Option<E>), E> {
    let mut folded = false;
    let kept = f(Folds::Keep, &mut folded);
    if folded
        && !kept.as_ref().is_ok_and(&good)
        && let Ok(t) = f(Folds::Drop, &mut folded)
        && good(&t)
    {
        return Ok((t, kept.err()));
    }
    kept.map(|t| (t, None))
}

/// An arc within this many tolerances all along a stretch stands for it. The
/// mapping merges two lines up to the same distance from each other.
const BESIDE: f64 = 2.0;

/// Most runs of the fix, each with more arcs reduced to one path first.
const MAX_RUNS: usize = 4;

/// [`fix_conceptual`] with the roles of tagged arcs. `trace` tells where the
/// result comes from; its `folded` is set on failure too.
///
/// The first run is the fix as it was up to 0.2.0, and it stands when nothing
/// is wrong with it. Otherwise the arcs that lost a stretch drawn twice, or
/// still run back along themselves, are reduced to one path and it is run again.
pub(crate) fn fix_traced(
    input: &FaceCentricInput,
    tol: f64,
    folds: Folds,
    mut roles: Option<&mut ArcRoles<'_>>,
    trace: &mut Trace,
) -> Result<(FaceCentricInput, FixReport), FcError> {
    let mut unfold: HashSet<u32> = HashSet::new();
    for run in 1.. {
        let mut run_roles = roles.as_deref().cloned();
        *trace = Trace {
            folded: !unfold.is_empty(),
            ..Trace::default()
        };
        let mut wrong = HashSet::new();
        let fixed = fix_run(input, tol, &unfold, run_roles.as_mut(), trace, &mut wrong);
        if folds == Folds::Keep && run < MAX_RUNS {
            let lost = trace.left_out.iter().filter(|l| l.reason.is_empty());
            wrong.extend(lost.map(|l| l.arc));
            if fixed.is_err() {
                let folded = (input.arcs.iter().zip(drawn_lines(input, None)))
                    .filter(|(_, line)| fold::is_folded(line, tol, tol));
                wrong.extend(folded.map(|(a, _)| a.id));
            }
            if !wrong.is_subset(&unfold) {
                unfold.extend(wrong);
                continue;
            }
        }
        if let (Some(roles), Some(run)) = (&mut roles, run_roles) {
            **roles = run;
        }
        return fixed;
    }
    unreachable!("the last run returns")
}

/// The polyline of every arc, its ends at the given points or at its nodes.
fn drawn_lines(input: &FaceCentricInput, ends: Option<&HashMap<u32, Point>>) -> Vec<Vec<Point>> {
    let nodes: HashMap<u32, Point> = match ends {
        Some(ends) => ends.clone(),
        None => input.nodes.iter().map(|n| (n.id, [n.x, n.y])).collect(),
    };
    (input.arcs.iter())
        .map(|a| {
            let mut line = vec![nodes[&a.from]];
            line.extend(&a.vertices);
            line.push(nodes[&a.to]);
            line
        })
        .collect()
}

/// Shortest stretch of each arc kept when the arc draws it twice.
fn shortest_kept(input: &FaceCentricInput, lines: &[Vec<Point>], tol: f64) -> Vec<f64> {
    (input.arcs.iter().zip(lines))
        .map(|(a, line)| lost_beyond(face_length(input, a, length_of(line)), tol))
        .collect()
}

fn too_short(shortest: f64) -> String {
    let least = rounded(shortest);
    format!("folds back along itself and ends less than {least} from the rest of the line")
}

/// The fix, with the arcs `unfold` reduced to one path first. `wrong` gets the
/// arcs that still run back along themselves.
fn fix_run(
    input: &FaceCentricInput,
    tol: f64,
    unfold: &HashSet<u32>,
    mut roles: Option<&mut ArcRoles<'_>>,
    trace: &mut Trace,
    wrong: &mut HashSet<u32>,
) -> Result<(FaceCentricInput, FixReport), FcError> {
    let mut rep = FixReport {
        tolerance: tol,
        arcs_in: input.arcs.len(),
        ..Default::default()
    };
    let mut out = fix_pass(input, tol, unfold, &mut rep, roles.as_deref_mut(), trace)?;
    rep.passes = 1;
    let shape = |i: &FaceCentricInput| {
        (
            i.nodes
                .iter()
                .map(|n| (n.id, n.x.to_bits(), n.y.to_bits()))
                .collect::<Vec<_>>(),
            i.arcs
                .iter()
                .map(|a| {
                    let v: Vec<(u64, u64)> = a
                        .vertices
                        .iter()
                        .map(|p| (p[0].to_bits(), p[1].to_bits()))
                        .collect();
                    (a.id, a.from, a.to, v)
                })
                .collect::<Vec<_>>(),
        )
    };
    while rep.passes < MAX_PASSES {
        let before = rep.clone();
        let next = fix_pass(&out, tol, unfold, &mut rep, roles.as_deref_mut(), trace)?;
        rep.passes += 1;
        if shape(&next) == shape(&out) {
            // A pass that changes nothing adds nothing to the report.
            rep = FixReport {
                passes: rep.passes,
                ..before
            };
            break;
        }
        out = next;
    }
    // 5. Hanging arcs and isolated nodes, until none is left.
    let mut outline: Vec<Vec<Point>> = Vec::new();
    loop {
        let used: std::collections::HashSet<u32> =
            out.arcs.iter().flat_map(|a| [a.from, a.to]).collect();
        let before = out.nodes.len();
        out.nodes.retain(|n| used.contains(&n.id));
        rep.isolated_nodes_removed += before - out.nodes.len();
        if out.arcs.is_empty() {
            break;
        }
        let pts: Vec<Point> = out.nodes.iter().map(|n| [n.x, n.y]).collect();
        let idx2: HashMap<u32, usize> = out
            .nodes
            .iter()
            .enumerate()
            .map(|(i, n)| (n.id, i))
            .collect();
        let geoms: Vec<ArcGeom> = out
            .arcs
            .iter()
            .map(|a| {
                let (f, t) = (idx2[&a.from], idx2[&a.to]);
                let mut p = vec![pts[f]];
                p.extend(a.vertices.iter().copied());
                p.push(pts[t]);
                ArcGeom {
                    id: a.id,
                    from: f,
                    to: t,
                    points: p,
                }
            })
            .collect();
        arrangement::check_planar(&geoms, false)?;
        let ar = arrangement::build(&pts, &geoms)?;
        let hanging: Vec<usize> = (0..geoms.len())
            .filter(|&a| ar.he_face[2 * a].is_none() && ar.he_face[2 * a + 1].is_none())
            .collect();
        if hanging.is_empty() {
            // The outline of the regions, with them on one side of it.
            let sides = |a: usize| [2 * a, 2 * a + 1].map(|h| ar.he_face[h].is_some());
            for (a, mut arc) in geoms.into_iter().enumerate() {
                match sides(a) {
                    [true, true] => continue,
                    [true, false] => {}
                    _ => arc.points.reverse(),
                }
                outline.push(arc.points);
            }
            break;
        }
        rep.hanging_arcs_removed += hanging.len();
        for g in hanging.iter().map(|&a| &geoms[a]) {
            for arc in trace.origins(g.id) {
                trace.hanging.push(LeftOut {
                    arc,
                    line: g.points.clone(),
                    reason: "it has no region on either side".into(),
                });
            }
        }
        let drop: std::collections::HashSet<u32> = hanging.iter().map(|&a| geoms[a].id).collect();
        out.arcs.retain(|a| !drop.contains(&a.id));
    }
    rep.arcs_out = out.arcs.len();
    check_folds(input, &out, &outline, tol, trace, wrong);
    Ok((out, rep))
}

/// Settle what became of each stretch that was left out by no rule: one that is
/// lost keeps an empty reason. `wrong` gets the arcs that still run back along
/// themselves. `outline` goes round the regions of `fixed`.
fn check_folds(
    input: &FaceCentricInput,
    fixed: &FaceCentricInput,
    outline: &[Vec<Point>],
    tol: f64,
    trace: &mut Trace,
    wrong: &mut HashSet<u32>,
) {
    let lines = drawn_lines(fixed, None);
    let folded = (fixed.arcs.iter().zip(&lines))
        .zip(shortest_kept(fixed, &lines, tol))
        .filter(|((_, line), shortest)| fold::is_folded(line, tol, *shortest));
    wrong.extend(folded.flat_map(|((a, _), _)| trace.origins(a.id)));
    if trace.left_out.iter().all(|l| !l.reason.is_empty()) {
        return;
    }
    let arcs: Vec<(u32, Vec<[Point; 2]>)> = (fixed.arcs.iter().zip(&lines))
        .map(|(a, line)| (a.id, fold::segments(line)))
        .collect();
    let mut own: HashMap<u32, Vec<[Point; 2]>> = HashMap::new();
    for (id, segments) in &arcs {
        for given in trace.origins(*id) {
            own.entry(given).or_default().extend(segments);
        }
    }
    let shortest: HashMap<u32, f64> = (input.arcs.iter().map(|a| a.id))
        .zip(shortest_kept(input, &drawn_lines(input, None), tol))
        .collect();
    let outline = Edges::new(outline.iter().map(Vec::as_slice), false);
    let regions = outline.outline();
    for mut l in std::mem::take(&mut trace.left_out) {
        let own = own.get(&l.arc).map_or(&[][..], Vec::as_slice);
        if l.reason.is_empty() && fold::within(own, &l.line, shortest[&l.arc]) {
            l.reason = too_short(shortest[&l.arc]);
        } else if l.reason.is_empty() {
            // Another arc can run along it, and then stands for it.
            let reach = BESIDE * tol;
            let along: Vec<&(u32, Vec<[Point; 2]>)> = (arcs.iter())
                .filter(|(_, s)| fold::touches(s, &l.line, reach))
                .collect();
            let all: Vec<[Point; 2]> = along.iter().flat_map(|(_, s)| s).copied().collect();
            if fold::within(&all, &l.line, reach) {
                for (id, _) in along {
                    let mut given = trace.origins(*id);
                    given.push(l.arc);
                    given.sort_unstable();
                    given.dedup();
                    trace.origins.insert(*id, given);
                }
                continue;
            }
            // Outside the regions its path would be a hanging arc.
            let inside = (l.line.windows(2))
                .flat_map(|w| regions.clip([w[0], w[1]]))
                .any(|part| dist(part[0], part[1]) >= tol);
            if !inside {
                l.reason = "has no region on either side".into();
            }
        }
        trace.left_out.push(l);
    }
}

/// Steps 1 to 4 once.
fn fix_pass(
    input: &FaceCentricInput,
    tol: f64,
    unfold: &HashSet<u32>,
    rep: &mut FixReport,
    roles: Option<&mut ArcRoles<'_>>,
    trace: &mut Trace,
) -> Result<FaceCentricInput, FcError> {
    let mut reg = Registry::new(tol);
    // 1. Nodes, in input order; a node within the tolerance of an earlier one
    //    merges into it.
    let mut node_pid: HashMap<u32, usize> = HashMap::new();
    let mut node_at: HashMap<u32, Point> = HashMap::new();
    for n in &input.nodes {
        let before = reg.pts.len();
        let pid = reg.get_or_add([n.x, n.y]);
        if pid < before {
            rep.snapped_nodes += 1;
        }
        node_pid.insert(n.id, pid);
        node_at.insert(n.id, [n.x, n.y]);
    }
    // Arc polylines with snapped ends, no near-duplicate vertices and, for the
    // arcs `unfold`, no stretch drawn twice.
    let snapped: HashMap<u32, Point> = (node_pid.iter())
        .map(|(&id, &pid)| (id, reg.pts[pid]))
        .collect();
    let drawn = drawn_lines(input, Some(&snapped));
    let shortest = shortest_kept(input, &drawn, tol);
    let to_unfold: Vec<bool> = (input.arcs.iter())
        .map(|a| {
            !unfold.is_empty()
                && trace
                    .origins(a.id)
                    .iter()
                    .any(|given| unfold.contains(given))
        })
        .collect();
    let unfolded: Vec<Option<Unfolded>> = (0..drawn.len())
        .map(|ai| {
            // Another arc meets this one at `p`, an end of it.
            let connected = |p: Point| {
                let mut others = drawn.iter().enumerate().filter(|(k, _)| *k != ai);
                others.any(|(_, l)| l.windows(2).any(|w| project(p, w[0], w[1]).1 < tol))
            };
            to_unfold[ai]
                .then(|| fold::unfold(&drawn[ai], tol, shortest[ai], &connected))
                .flatten()
        })
        .collect();
    // An end that a fold gives up no longer attracts anything.
    let ends_of = |a: &ArcSpec| [node_pid[&a.from], node_pid[&a.to]];
    let folded_ends: Vec<usize> = (input.arcs.iter().zip(&unfolded))
        .filter(|(_, u)| u.is_some())
        .flat_map(|(a, _)| ends_of(a))
        .collect();
    if !folded_ends.is_empty() {
        let used: HashSet<usize> = (input.arcs.iter().zip(&unfolded))
            .filter(|(_, u)| u.is_none())
            .flat_map(|(a, _)| ends_of(a))
            .collect();
        let end_of_path = |i: usize| {
            let mut paths = unfolded.iter().flatten().flat_map(|u| &u.paths);
            paths.any(|p| p[0] == reg.pts[i] || p[p.len() - 1] == reg.pts[i])
        };
        let given_up: Vec<usize> = (folded_ends.into_iter())
            .filter(|&i| !used.contains(&i) && !end_of_path(i))
            .collect();
        given_up.into_iter().for_each(|i| reg.retire(i));
    }
    struct Line {
        arc: usize,
        pts: Vec<Point>,
        ends: [usize; 2],
    }
    let mut lines: Vec<Line> = Vec::new();
    // Length of each arc as drawn; its pieces share its face count by length.
    let mut arc_len = vec![0.0; input.arcs.len()];
    for (ai, a) in input.arcs.iter().enumerate() {
        let paths: Vec<(&[Point], [usize; 2])> = match &unfolded[ai] {
            None => vec![(&drawn[ai], ends_of(a))],
            Some(u) => {
                for stretch in &u.short {
                    rep.dropped_short_arcs += 1;
                    trace.leave_out(a.id, stretch, &too_short(shortest[ai]));
                }
                rep.duplicate_pieces += usize::from(!u.paths.is_empty());
                arc_len[ai] = length_of(&drawn[ai]);
                (u.paths.iter())
                    .map(|p| {
                        (
                            &p[..],
                            [p[0], p[p.len() - 1]].map(|end| reg.get_or_add(end)),
                        )
                    })
                    .collect()
            }
        };
        for (path, ends) in paths {
            let mut pts = vec![reg.pts[ends[0]]];
            for &v in &path[1..path.len() - 1] {
                if dist(v, pts[pts.len() - 1]) < tol {
                    rep.dropped_vertices += 1;
                    continue;
                }
                pts.push(v);
            }
            let end = reg.pts[ends[1]];
            while pts.len() > 1 && dist(pts[pts.len() - 1], end) < tol {
                pts.pop();
                rep.dropped_vertices += 1;
            }
            pts.push(end);
            let (length, closed) = (length_of(&pts), ends[0] == ends[1]);
            if length < tol || (closed && pts.len() < 4) {
                rep.dropped_short_arcs += 1;
                if length < tol {
                    // As drawn: snapping can have put all of it at one point.
                    let mut line = path.to_vec();
                    if unfolded[ai].is_none() {
                        line[0] = node_at[&a.from];
                        *line.last_mut().expect("two ends") = node_at[&a.to];
                    }
                    let reason = format!("fits within the fix tolerance, {}", rounded(tol));
                    trace.leave_out(a.id, &line, &reason);
                } else {
                    trace.leave_out(a.id, path, "");
                }
                continue;
            }
            if unfolded[ai].is_none() {
                arc_len[ai] = length;
            }
            lines.push(Line { arc: ai, pts, ends });
        }
    }
    // 2. Intersections of every pair of segments whose boxes, grown by the
    //    tolerance, meet. The boxes are swept in x, so that one long segment
    //    does not bring all others together.
    let mut segs: Vec<(usize, usize, Point, Point)> = Vec::new();
    for (li, l) in lines.iter().enumerate() {
        for k in 0..l.pts.len() - 1 {
            segs.push((li, k, l.pts[k], l.pts[k + 1]));
        }
    }
    let mut boxes: Vec<(usize, Point, Point)> = (segs.iter().enumerate())
        .map(|(i, (_, _, a, b))| {
            let lo = [0, 1].map(|k| a[k].min(b[k]) - tol);
            (i, lo, [0, 1].map(|k| a[k].max(b[k]) + tol))
        })
        .collect();
    boxes.sort_unstable_by(|a, b| a.1[0].total_cmp(&b.1[0]));
    let mut pairs: Vec<(usize, usize)> = Vec::new();
    for (k, &(i, lo, hi)) in boxes.iter().enumerate() {
        let near = boxes[k + 1..].iter().take_while(|b| b.1[0] <= hi[0]);
        for &(j, ..) in near.filter(|b| b.1[1] <= hi[1] && b.2[1] >= lo[1]) {
            pairs.push((i.min(j), i.max(j)));
        }
    }
    pairs.sort_unstable();
    let mut splits: Vec<Vec<Split>> = vec![Vec::new(); lines.len()];
    let mut add = |reg: &mut Registry, li: usize, seg: usize, t: f64, p: Point| -> usize {
        let pid = reg.get_or_add(p);
        splits[li].push(Split { seg, t, pid });
        pid
    };
    for (i, j) in pairs {
        let (la, ka, a0, a1) = segs[i];
        let (lb, kb, b0, b1) = segs[j];
        if la == lb && (ka + 1 == kb || kb + 1 == ka) {
            continue; // consecutive segments of one arc share a vertex
        }
        if la == lb && lines[la].ends[0] == lines[la].ends[1] {
            let last = lines[la].pts.len() - 2;
            if (ka == 0 && kb == last) || (kb == 0 && ka == last) {
                continue; // the closing vertex of a closed arc
            }
        }
        // Endpoints of each segment that lie on the other (T-junctions,
        // touching ends, overlap ends).
        let mut touched = 0usize;
        for (p, (lo, ko, o0, o1)) in [
            (a0, (lb, kb, b0, b1)),
            (a1, (lb, kb, b0, b1)),
            (b0, (la, ka, a0, a1)),
            (b1, (la, ka, a0, a1)),
        ] {
            let (t, d) = project(p, o0, o1);
            if d < tol {
                touched += 1;
                if t > 0.0 && t < 1.0 && dist(p, o0) >= tol && dist(p, o1) >= tol {
                    add(&mut reg, lo, ko, t, p);
                }
            }
        }
        // A vertex shared by both segments (within the tolerance) that is not
        // already a node or split point: two polylines meeting or crossing
        // at a common interior vertex. Registering it makes step 3 end a
        // piece there on both lines.
        for p in [a0, a1] {
            if (dist(p, b0) < tol || dist(p, b1) < tol) && reg.find(p).is_none() {
                reg.get_or_add(p);
                rep.shared_vertices += 1;
            }
        }
        let d1 = super::predicates::orient(a0, a1, b0);
        let d2 = super::predicates::orient(a0, a1, b1);
        let d3 = super::predicates::orient(b0, b1, a0);
        let d4 = super::predicates::orient(b0, b1, a1);
        if touched >= 2 {
            let shared_ends = [a0, a1]
                .iter()
                .filter(|p| dist(**p, b0) < tol || dist(**p, b1) < tol)
                .count();
            // One shared end touching twice (each end on the other segment)
            // is a shared vertex, not an overlap.
            let shared_vertex = shared_ends == 1 && touched == 2;
            if shared_ends < 2
                && !shared_vertex
                && d1.abs() <= tol * dist(a0, a1)
                && d2.abs() <= tol * dist(a0, a1)
            {
                rep.overlaps += 1;
            } else if shared_ends == 0 {
                rep.t_junctions += 1;
            }
        } else if touched == 1 {
            let at_vertex = [a0, a1]
                .iter()
                .any(|p| dist(*p, b0) < tol || dist(*p, b1) < tol);
            if !at_vertex {
                rep.t_junctions += 1;
            }
        } else if ((d1 > 0.0 && d2 < 0.0) || (d1 < 0.0 && d2 > 0.0))
            && ((d3 > 0.0 && d4 < 0.0) || (d3 < 0.0 && d4 > 0.0))
        {
            let t = d1 / (d1 - d2);
            let p = [b0[0] + t * (b1[0] - b0[0]), b0[1] + t * (b1[1] - b0[1])];
            let (ta, _) = project(p, a0, a1);
            add(&mut reg, la, ka, ta, p);
            add(&mut reg, lb, kb, t, p);
            rep.crossings += 1;
        }
    }
    // 3. Split arcs into pieces between shared points.
    struct Piece {
        arc: usize,
        pts: Vec<Point>,
        ends: [usize; 2],
        length: f64,
    }
    let mut pieces: Vec<Piece> = Vec::new();
    for (li, l) in lines.iter().enumerate() {
        let mut sp = std::mem::take(&mut splits[li]);
        sp.sort_by(|a, b| a.seg.cmp(&b.seg).then(a.t.total_cmp(&b.t)));
        sp.dedup_by(|a, b| a.pid == b.pid);
        if !sp.is_empty() {
            rep.split_arcs += 1;
        }
        let mut cur = vec![l.pts[0]];
        let mut start = l.ends[0];
        let mut k = 0usize;
        let mut flush = |reg: &mut Registry,
                         pieces: &mut Vec<Piece>,
                         cur: &mut Vec<Point>,
                         start: &mut usize,
                         end: usize,
                         p: Point| {
            if end == *start && cur.len() < 3 {
                // Out to a vertex and back, where snapping brought the two ends
                // together: two copies of one segment.
                if let [from, tip] = cur[..] {
                    if to_unfold[l.arc] && dist(from, tip) >= shortest[l.arc] {
                        let pid = reg.get_or_add(tip);
                        let tip = reg.pts[pid];
                        pieces.push(Piece {
                            arc: l.arc,
                            pts: vec![from, tip],
                            ends: [end, pid],
                            length: dist(from, tip),
                        });
                        rep.duplicate_pieces += 1;
                    } else {
                        rep.dropped_short_arcs += 1;
                        trace.leave_out(input.arcs[l.arc].id, &[from, tip, from], "");
                    }
                }
                cur.clear();
                cur.push(p);
                return;
            }
            cur.push(p);
            let length = cur.windows(2).map(|w| dist(w[0], w[1])).sum::<f64>();
            pieces.push(Piece {
                arc: l.arc,
                pts: std::mem::take(cur),
                ends: [*start, end],
                length,
            });
            cur.push(p);
            *start = end;
        };
        for seg in 0..l.pts.len() - 1 {
            while k < sp.len() && sp[k].seg == seg {
                let p = reg.pts[sp[k].pid];
                if dist(p, cur[cur.len() - 1]) >= tol {
                    flush(&mut reg, &mut pieces, &mut cur, &mut start, sp[k].pid, p);
                }
                k += 1;
            }
            let v = l.pts[seg + 1];
            if seg + 1 == l.pts.len() - 1 {
                let p = reg.pts[l.ends[1]];
                flush(&mut reg, &mut pieces, &mut cur, &mut start, l.ends[1], p);
            } else if let Some(pid) = reg.find(v) {
                // A vertex that is a shared point of another arc (or of this
                // arc: a line passing through its own end node) ends a piece.
                if dist(v, cur[cur.len() - 1]) >= tol {
                    let p = reg.pts[pid];
                    flush(&mut reg, &mut pieces, &mut cur, &mut start, pid, p);
                }
            } else if dist(v, cur[cur.len() - 1]) >= tol {
                cur.push(v);
            }
        }
    }
    // 4. Duplicate pieces (overlaps): same ends and every vertex within the
    //    tolerance of the other piece.
    let close_to = |a: &[Point], b: &[Point]| {
        a.iter()
            .all(|&p| b.windows(2).any(|w| project(p, w[0], w[1]).1 < tol))
    };
    // The piece kept instead of each duplicate.
    let mut kept: Vec<Option<usize>> = vec![None; pieces.len()];
    for i in 0..pieces.len() {
        if kept[i].is_some() {
            continue;
        }
        for j in i + 1..pieces.len() {
            let same_ends = (pieces[i].ends == pieces[j].ends)
                || (pieces[i].ends == [pieces[j].ends[1], pieces[j].ends[0]]);
            if kept[j].is_none()
                && same_ends
                && close_to(&pieces[j].pts, &pieces[i].pts)
                && close_to(&pieces[i].pts, &pieces[j].pts)
            {
                rep.duplicate_pieces += 1;
                if let Some(roles) = &roles {
                    let a = &input.arcs[pieces[i].arc];
                    let b = &input.arcs[pieces[j].arc];
                    let lhs = roles
                        .get(&a.id)
                        .and_then(|r| r.tag.map(|name| (r.role, name)));
                    let rhs = roles
                        .get(&b.id)
                        .and_then(|r| r.tag.map(|name| (r.role, name)));
                    match (lhs, rhs) {
                        (None, Some(_)) => {
                            kept[i] = Some(j);
                            break;
                        }
                        (Some((role_a, name_a)), Some((role_b, name_b)))
                            if role_a != role_b
                                || a.spacing != b.spacing
                                || a.count != b.count
                                || a.follow_exactly != b.follow_exactly =>
                        {
                            return Err(FcError::Tag(TagError::new(
                                "tag-conflict",
                                "line",
                                name_a,
                                format!(
                                    "overlapping tagged arc {name_b:?} has incompatible controls or role"
                                ),
                            )));
                        }
                        _ => {}
                    }
                }
                kept[j] = Some(i);
            }
        }
    }
    // The input arcs each piece stands for: its own, and those of the pieces it
    // is kept for.
    let mut origins: Vec<Vec<u32>> = vec![Vec::new(); pieces.len()];
    for (j, p) in pieces.iter().enumerate() {
        let mut i = j;
        while let Some(k) = kept[i] {
            i = k;
        }
        origins[i].extend(trace.origins(input.arcs[p.arc].id));
    }
    trace.origins.clear();
    // Nodes: original nodes keep their ids, new shared points get new ids.
    let mut max_node = input.nodes.iter().map(|n| n.id).max().unwrap_or(0);
    let mut pid_node: HashMap<usize, u32> = HashMap::new();
    for n in &input.nodes {
        pid_node.entry(node_pid[&n.id]).or_insert(n.id);
    }
    let mut node_of = |pid: usize, rep: &mut FixReport| -> u32 {
        *pid_node.entry(pid).or_insert_with(|| {
            max_node += 1;
            rep.new_nodes += 1;
            max_node
        })
    };
    let mut max_arc = input.arcs.iter().map(|a| a.id).max().unwrap_or(0);
    let mut first_piece = vec![true; input.arcs.len()];
    let mut next_roles = roles.as_ref().map(|_| ArcRoles::new());
    let mut arcs: Vec<ArcSpec> = Vec::new();
    for ((p, kept), mut from) in pieces.iter().zip(&kept).zip(origins) {
        if kept.is_some() {
            continue;
        }
        let src = &input.arcs[p.arc];
        let id = if std::mem::take(&mut first_piece[p.arc]) {
            src.id
        } else {
            max_arc += 1;
            max_arc
        };
        if let Some(next) = &mut next_roles
            && let Some(role) = roles.as_ref().and_then(|roles| roles.get(&src.id))
        {
            next.insert(id, *role);
        }
        from.sort_unstable();
        from.dedup();
        if from != [id] {
            trace.origins.insert(id, from);
        }
        let total = arc_len[p.arc];
        let mut a = src.clone();
        a.id = id;
        a.from = node_of(p.ends[0], rep);
        a.to = node_of(p.ends[1], rep);
        a.vertices = p.pts[1..p.pts.len() - 1].to_vec();
        if let Some(c) = src.count
            && p.length < total
        {
            a.count = Some(((c as f64 * p.length / total).round() as u32).max(1));
        }
        arcs.push(a);
    }
    let mut nodes: Vec<NodeSpec> = Vec::new();
    let mut pid_sorted: Vec<(u32, usize)> = pid_node.iter().map(|(&p, &n)| (n, p)).collect();
    pid_sorted.sort_unstable();
    for (id, pid) in pid_sorted {
        nodes.push(NodeSpec {
            id,
            x: reg.pts[pid][0],
            y: reg.pts[pid][1],
        });
    }
    let mut out = input.clone();
    out.options.fix_conceptual = false;
    out.nodes = nodes;
    out.arcs = arcs;
    if let (Some(roles), Some(next)) = (roles, next_roles) {
        *roles = next;
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn input(nodes: &[(u32, f64, f64)], arcs: &[(u32, u32, u32)]) -> FaceCentricInput {
        let n: Vec<String> = nodes
            .iter()
            .map(|(i, x, y)| format!(r#"{{"id":{i},"x":{x},"y":{y}}}"#))
            .collect();
        let a: Vec<String> = arcs
            .iter()
            .map(|(i, f, t)| format!(r#"{{"id":{i},"from":{f},"to":{t}}}"#))
            .collect();
        let text = format!(
            r#"{{"schema":"face-centric-input/v0","options":{{"default_spacing":10,"fix_conceptual":true}},"nodes":[{}],"arcs":[{}],"regions":[]}}"#,
            n.join(","),
            a.join(",")
        );
        FaceCentricInput::from_json(&text).unwrap()
    }

    /// A square whose diagonal-free bottom arc is crossed by a vertical arc
    /// overshooting both sides: the crossing splits both arcs, and the two
    /// overshoots outside the square hang and are removed.
    #[test]
    fn crossing_split_and_hanging_removed() {
        let i = input(
            &[
                (1, 0.0, 0.0),
                (2, 100.0, 0.0),
                (3, 100.0, 100.0),
                (4, 0.0, 100.0),
                (5, 50.0, -20.0),
                (6, 50.0, 120.0),
            ],
            &[(1, 1, 2), (2, 2, 3), (3, 3, 4), (4, 4, 1), (5, 5, 6)],
        );
        let (out, r) = fix_conceptual(&i, RAS2025_TOLERANCE).unwrap();
        assert_eq!(r.crossings, 2);
        assert_eq!(r.hanging_arcs_removed, 2);
        assert_eq!(r.new_nodes, 2);
        // Bottom, top and the vertical are split: 4 sides + 2 extra + 1 inside.
        assert_eq!(out.arcs.len(), 7);
        assert!(out.nodes.iter().all(|n| n.id != 5 && n.id != 6));
    }

    fn input_with_vertices(
        nodes: &[(u32, f64, f64)],
        arcs: &[(u32, u32, u32, &[[f64; 2]])],
    ) -> FaceCentricInput {
        let mut i = input(
            nodes,
            &arcs.iter().map(|a| (a.0, a.1, a.2)).collect::<Vec<_>>(),
        );
        for (spec, a) in i.arcs.iter_mut().zip(arcs) {
            spec.vertices = a.3.to_vec();
        }
        i
    }

    fn geoms(out: &FaceCentricInput) -> Vec<ArcGeom> {
        let p = |id: u32| {
            out.nodes
                .iter()
                .find(|n| n.id == id)
                .map(|n| [n.x, n.y])
                .unwrap()
        };
        out.arcs
            .iter()
            .map(|a| {
                let mut points = vec![p(a.from)];
                points.extend(a.vertices.iter().copied());
                points.push(p(a.to));
                ArcGeom {
                    id: a.id,
                    from: 0,
                    to: 0,
                    points,
                }
            })
            .collect()
    }

    fn planar(out: &FaceCentricInput) -> bool {
        arrangement::check_planar(&geoms(out), false).is_ok()
    }

    /// A stretch one line walks out and back is a segment drawn twice. One copy
    /// is kept, as for two arcs that overlap, wherever the line turns.
    #[test]
    fn a_stretch_walked_out_and_back_is_kept_once() {
        // From (20, 50) through these vertices to node 5, the start, or node 6:
        // out and back, a spur, and a return part of the way.
        let cases: [(u32, &[[f64; 2]], f64); 3] = [
            (5, &[[80.0, 50.0]], 60.0),
            (6, &[[40.0, 50.0], [40.0, 80.0], [40.0, 50.0]], 90.0),
            (
                6,
                &[[40.0, 50.0], [40.0, 80.0], [40.0, 60.0], [80.0, 60.0]],
                100.0,
            ),
        ];
        for (to, vertices, length) in cases {
            let i = input_with_vertices(
                &[
                    (1, 0.0, 0.0),
                    (2, 100.0, 0.0),
                    (3, 100.0, 100.0),
                    (4, 0.0, 100.0),
                    (5, 20.0, 50.0),
                    (6, 80.0, 50.0),
                ],
                &[
                    (1, 1, 2, &[]),
                    (2, 2, 3, &[]),
                    (3, 3, 4, &[]),
                    (4, 4, 1, &[]),
                    (5, 5, to, vertices),
                ],
            );
            let (out, r) = fix_conceptual(&i, RAS2025_TOLERANCE).unwrap();
            assert!(planar(&out), "{r:?}");
            let total: f64 = geoms(&out)
                .iter()
                .flat_map(|g| g.points.windows(2))
                .map(|w| dist(w[0], w[1]))
                .sum();
            // The square's sides are 400.
            assert!(
                (total - 400.0 - length).abs() < 1e-9,
                "{vertices:?}: {total}, {r:?}"
            );
        }
    }

    /// A square of 100 with 10 long faces, and `lines` in it as arcs 5, 6, ...
    fn square_with<L: AsRef<[Point]>>(lines: &[L]) -> FaceCentricInput {
        let corners = [(0.0, 0.0), (100.0, 0.0), (100.0, 100.0), (0.0, 100.0)];
        let mut nodes: Vec<(u32, f64, f64)> =
            (1..).zip(corners).map(|(i, (x, y))| (i, x, y)).collect();
        let mut arcs: Vec<(u32, u32, u32, &[Point])> =
            (1..=4).map(|i| (i, i, i % 4 + 1, &[][..])).collect();
        for (id, line) in (5..).zip(lines.iter().map(L::as_ref)) {
            let last = line.len() - 1;
            let mut node = |p: Point| {
                let new = nodes.len() as u32 + 1;
                nodes.push((new, p[0], p[1]));
                new
            };
            let from = node(line[0]);
            let to = if line[last] == line[0] {
                from
            } else {
                node(line[last])
            };
            arcs.push((id, from, to, &line[1..last]));
        }
        input_with_vertices(&nodes, &arcs)
    }

    /// The fix now, and as it was up to 0.2.0.
    fn now_and_before(
        i: &FaceCentricInput,
        tol: f64,
    ) -> [Result<(FaceCentricInput, Trace), FcError>; 2] {
        [Folds::Keep, Folds::Drop].map(|folds| {
            let mut trace = Trace::default();
            fix_traced(i, tol, folds, None, &mut trace).map(|(out, _)| (out, trace))
        })
    }

    /// Lines that run back along themselves in every way of drawing them, with
    /// the tolerance of the join (1% of a face) and without it. The fix used to
    /// fail, to lose the line, or to leave both sides beside each other.
    #[test]
    fn a_folded_line_becomes_one_path_however_it_is_drawn() {
        let (join, fine) = (0.1, RAS2025_TOLERANCE);
        let w = 0.075;
        // Two legs of 40 and 30, 90 degrees apart.
        let bent = [
            [20.0, 20.0],
            [60.0, 20.0],
            [60.0, 50.0],
            [60.0 - w, 50.0],
            [60.0 - w, 20.0 + w],
            [20.0, 20.0 + w],
            [20.0, 20.0],
        ];
        let (a, b) = ([20.0, 40.0], [70.0, 40.0]);
        let cases: [(&str, f64, &[Point], f64); 8] = [
            (
                "a wall with more vertices on one side",
                join,
                &[a, [45.0, 40.0], b, [70.0, 40.0 + w], [20.0, 40.0 + w], a],
                50.0,
            ),
            (
                "the same, open",
                join,
                &[a, [45.0, 40.0], b, [70.0, 40.0 + w], [20.0, 40.0 + w]],
                50.0,
            ),
            (
                "back part of the way beside itself",
                join,
                &[a, b, [70.0, 40.0 + w], [40.0, 40.0 + w]],
                50.0,
            ),
            ("a wall that bends", join, &bent, 70.0),
            ("out and back", fine, &[a, b, a], 50.0),
            ("back part of the way", fine, &[a, b, [40.0, 40.0]], 50.0),
            (
                "back part of the way after a bend",
                fine,
                &[a, [40.0, 40.0], [60.0, 60.0], [50.0, 50.0]],
                20.0 + 20.0 * 2f64.sqrt(),
            ),
            (
                "a spur",
                fine,
                &[a, [40.0, 40.0], [40.0, 70.0], [40.0, 40.0], b],
                80.0,
            ),
        ];
        for (name, tol, line, length) in cases {
            let i = square_with(&[line]);
            let [now, before] = now_and_before(&i, tol);
            let covered = |out: &FaceCentricInput| {
                let arcs = geoms(out);
                let segments: Vec<_> = arcs
                    .iter()
                    .flat_map(|g| fold::segments(&g.points))
                    .collect();
                fold::within(&segments, line, 1.5 * tol)
            };
            let (out, trace) = now.expect(name);
            assert!(planar(&out) && covered(&out), "{name}");
            assert_eq!(trace.left_out, [], "{name}");
            // All of it once, in arcs no shorter than those drawn.
            let lengths: Vec<f64> = geoms(&out)[4..]
                .iter()
                .map(|g| length_of(&g.points))
                .collect();
            let total: f64 = lengths.iter().sum();
            assert!((total - length).abs() < 1.5 * tol, "{name}: {lengths:?}");
            assert!(lengths.iter().all(|&l| l > 19.0), "{name}: {lengths:?}");
            // Before, only the open wall drawn unevenly was all there: twice.
            let twice = |out: &FaceCentricInput| {
                geoms(out)[4..]
                    .iter()
                    .map(|g| length_of(&g.points))
                    .sum::<f64>()
                    > length + 1.0
            };
            let wrong = before.map_or(true, |(b, _)| !covered(&b) || twice(&b));
            assert!(wrong, "{name}");
        }
    }

    /// The sides of a spike start 1.6 tolerances apart, so the line does not fold
    /// there, but both snap to the end of another arc.
    #[test]
    fn a_spike_that_snapping_folds_is_kept_once() {
        let (left, right) = ([44.92, 40.0], [45.08, 40.0]);
        let spike = vec![[20.0, 40.0], left, [45.0, 60.0], right, [70.0, 40.0]];
        let i = square_with(&[spike, vec![[45.0, 40.0], [45.0, 20.0]]]);
        let [now, before] = now_and_before(&i, 0.1).map(|r| r.unwrap());
        let total = |out: &FaceCentricInput| -> f64 {
            let arcs = geoms(out);
            arcs[4..].iter().map(|g| length_of(&g.points)).sum()
        };
        assert!((total(&before.0) - 70.0).abs() < 0.1);
        assert!((total(&now.0) - 90.0).abs() < 0.1);
        assert!(planar(&now.0));
        assert_eq!(now.1.left_out, []);
    }

    /// What the fix up to 0.2.0 cleaned away, or kept, without losing a stretch
    /// stays exactly as it was.
    #[test]
    fn nothing_changes_where_no_stretch_is_lost() {
        let (a, b, m) = ([20.0, 40.0], [70.0, 40.0], [45.0, 40.0]);
        let (join, fine) = (0.1, RAS2025_TOLERANCE);
        let wall = vec![a, b, [70.0, 40.075], [20.0, 40.075], a];
        let across = vec![[40.0, 20.0], [50.0, 60.0]];
        let out = vec![a, [100.0, 40.0], [130.0, 40.0], [100.0, 40.0]];
        let cases = [
            ("a line", join, vec![vec![a, m, b]]),
            ("two lines that cross", join, vec![vec![a, b], across]),
            (
                "0.0005 too far and back",
                fine,
                vec![vec![a, m, [45.0005, 40.0], m, b]],
            ),
            (
                "0.0002 to the side",
                fine,
                vec![vec![a, m, [45.0, 40.0002], m, b]],
            ),
            (
                "0.9 back along itself",
                fine,
                vec![vec![a, m, [44.1, 40.0], b]],
            ),
            (
                "0.9 past a corner",
                fine,
                vec![vec![a, [70.9, 40.0], b, [70.0, 60.0]]],
            ),
            ("a hook of 0.9", join, vec![vec![a, b, [69.1, 40.09]]]),
            // Another arc stands for the wall, or it lies outside the square.
            (
                "a wall beside a line",
                join,
                vec![wall, vec![[10.0, 40.16], [80.0, 40.16]]],
            ),
            ("outside", fine, vec![out]),
            (
                "outside, with its end back inside",
                join,
                vec![vec![a, [130.0, 40.0], [99.5, 40.05]]],
            ),
        ];
        for (name, tol, lines) in cases {
            let [now, before] = now_and_before(&square_with(&lines), tol).map(|r| r.expect(name));
            let json = |(i, _): &(FaceCentricInput, Trace)| serde_json::to_string(i).unwrap();
            assert_eq!(json(&now), json(&before), "{name}");
            let unnamed = now.1.left_out.iter().any(|l| l.reason.is_empty());
            assert!(!unnamed, "{name}: {:?}", now.1.left_out);
        }
        // This failed. What is left out is less than a tenth of a face.
        let i = square_with(&[[a, [70.9, 40.0], b]]);
        let [now, before] = now_and_before(&i, fine);
        assert!(matches!(before, Err(FcError::ArcSelfIntersection { .. })));
        let (out, trace) = now.unwrap();
        assert!(planar(&out));
        let left_out: Vec<_> = (trace.left_out.iter())
            .map(|l| (l.arc, &*l.reason))
            .collect();
        assert_eq!(left_out, [(5, &*too_short(1.0))]);
        // It is recorded as it is drawn, out and back.
        let drawn: f64 = (trace.left_out[0].line.windows(2))
            .map(|w| dist(w[0], w[1]))
            .sum();
        assert!((drawn - 1.8).abs() < 1e-9, "{drawn}");
    }

    /// An arc stands for every line whose piece it replaces, here a wall that
    /// is folded flat beside another line.
    #[test]
    fn an_arc_knows_the_lines_it_stands_for() {
        let wall = [
            [20.0, 40.0],
            [70.0, 40.0],
            [70.0, 40.075],
            [20.0, 40.075],
            [20.0, 40.0],
        ];
        let i = square_with(&[&wall[..], &[[20.0, 40.0], [90.0, 40.0]]]);
        let [now, before] = now_and_before(&i, 0.1).map(Result::unwrap);
        for (out, trace) in [now, before] {
            let of = |id: u32| {
                let arcs = out
                    .arcs
                    .iter()
                    .filter(|a| trace.origins(a.id).contains(&id));
                arcs.count()
            };
            assert!(of(5) >= 1 && of(6) >= 1, "{:?}", out.arcs);
            assert_eq!(trace.left_out, []);
        }
    }

    /// Two lines crossing exactly at a vertex both carry (snapped digitizing
    /// in BLE breakline networks): no segment pair crosses properly, so
    /// only the shared vertex can split them.
    #[test]
    fn crossing_at_a_shared_interior_vertex_is_split() {
        let i = input_with_vertices(
            &[
                (1, 0.0, 0.0),
                (2, 100.0, 0.0),
                (3, 100.0, 100.0),
                (4, 0.0, 100.0),
                (5, 10.0, 10.0),
                (6, 90.0, 90.0),
                (7, 10.0, 90.0),
                (8, 90.0, 10.0),
            ],
            &[
                (1, 1, 2, &[]),
                (2, 2, 3, &[]),
                (3, 3, 4, &[]),
                (4, 4, 1, &[]),
                (5, 5, 6, &[[50.0, 50.0]]),
                (6, 7, 8, &[[50.0, 50.0]]),
            ],
        );
        let (out, r) = fix_conceptual(&i, RAS2025_TOLERANCE).unwrap();
        assert_eq!(r.shared_vertices, 1, "{r:?}");
        assert_eq!(r.crossings, 0);
        assert!(planar(&out));
        // Both diagonals now meet at a node in the middle: four halves,
        // kept as internal arcs of the square.
        assert!(out.nodes.iter().any(|n| (n.x, n.y) == (50.0, 50.0)));
        assert_eq!(out.arcs.len(), 8);
    }

    /// A line that passes back through its own start node: the vertex
    /// equal to the node splits the line into a loop and a tail.
    #[test]
    fn line_through_its_own_end_node_is_split() {
        let i = input_with_vertices(
            &[
                (1, 0.0, 0.0),
                (2, 100.0, 0.0),
                (3, 100.0, 100.0),
                (4, 0.0, 100.0),
                (5, 20.0, 20.0),
                (6, 80.0, 50.0),
            ],
            &[
                (1, 1, 2, &[]),
                (2, 2, 3, &[]),
                (3, 3, 4, &[]),
                (4, 4, 1, &[]),
                (5, 5, 6, &[[40.0, 20.0], [40.0, 40.0], [20.0, 20.0]]),
            ],
        );
        let (out, r) = fix_conceptual(&i, RAS2025_TOLERANCE).unwrap();
        assert!(planar(&out), "{r:?}");
        assert!(r.passes >= 1 && r.passes <= MAX_PASSES);
    }

    /// The fix is idempotent: a second run changes nothing and stops after
    /// one pass.
    #[test]
    fn passes_stop_when_nothing_changes() {
        let i = input(
            &[
                (1, 0.0, 0.0),
                (2, 100.0, 0.0),
                (3, 100.0, 100.0),
                (4, 0.0, 100.0),
                (5, 50.0, -20.0),
                (6, 50.0, 120.0),
            ],
            &[(1, 1, 2), (2, 2, 3), (3, 3, 4), (4, 4, 1), (5, 5, 6)],
        );
        let (out, r) = fix_conceptual(&i, RAS2025_TOLERANCE).unwrap();
        assert_eq!(r.passes, 2, "{r:?}");
        let (again, r2) = fix_conceptual(&out, RAS2025_TOLERANCE).unwrap();
        // One pass, plus the pass that confirms nothing changes.
        assert_eq!(r2.passes, 2);
        assert!(!r2.changed(), "{r2:?}");
        assert_eq!(again.arcs.len(), out.arcs.len());
    }

    /// An arc whose ends stop half a tolerance short of the two sides, in x and
    /// in y, still splits them.
    #[test]
    fn ends_a_hair_short_of_other_arcs_split_them() {
        let (near, far) = (0.00005, 99.99995);
        for [a, b] in [[[near, 50.0], [far, 50.0]], [[50.0, near], [50.0, far]]] {
            let i = square_with(&[[a, b]]);
            let (out, r) = fix_conceptual(&i, RAS2025_TOLERANCE).unwrap();
            assert_eq!((r.t_junctions, out.arcs.len()), (2, 7), "{r:?}");
            assert!(planar(&out));
        }
    }

    /// A T-junction (an arc ending on another arc's interior), nodes within
    /// the tolerance, and an overlapping duplicate arc.
    #[test]
    fn t_junction_snap_and_overlap() {
        let i = input(
            &[
                (1, 0.0, 0.0),
                (2, 100.0, 0.0),
                (3, 100.0, 100.0),
                (4, 0.0, 100.0),
                (5, 50.0, 0.00001),
                (6, 50.0, 100.0),
                (7, 100.00005, 0.0),
            ],
            &[
                (1, 1, 2),
                (2, 7, 3),
                (3, 3, 4),
                (4, 4, 1),
                (5, 5, 6),
                (6, 1, 2),
            ],
        );
        let (out, r) = fix_conceptual(&i, RAS2025_TOLERANCE).unwrap();
        assert_eq!(r.snapped_nodes, 1);
        assert!(r.duplicate_pieces >= 1, "{r:?}");
        // The square plus the divider; bottom and top split at the divider.
        assert_eq!(
            out.arcs.len(),
            7,
            "{:?}",
            out.arcs
                .iter()
                .map(|a| (a.id, a.from, a.to))
                .collect::<Vec<_>>()
        );
        assert!(
            arrangement::check_planar(
                &out.arcs
                    .iter()
                    .map(|a| {
                        let p = |id: u32| {
                            out.nodes
                                .iter()
                                .find(|n| n.id == id)
                                .map(|n| [n.x, n.y])
                                .unwrap()
                        };
                        ArcGeom {
                            id: a.id,
                            from: 0,
                            to: 0,
                            points: vec![p(a.from), p(a.to)],
                        }
                    })
                    .collect::<Vec<_>>(),
                false
            )
            .is_ok()
        );
    }
}
