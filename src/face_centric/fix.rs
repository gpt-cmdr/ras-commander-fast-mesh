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
//! 1. Nodes closer than the tolerance merge into the first of them; arc
//!    vertices closer than the tolerance to the previous vertex, and arcs
//!    shorter than it, are dropped.
//! 2. Every pair of arc segments is intersected: crossings, touching
//!    endpoints (T-junctions) and collinear overlaps give split points, all
//!    snapped to one shared point per location (within the tolerance).
//! 3. Arcs are split there. Each piece keeps its arc's controls; the first
//!    keeps the arc's id, the others get new ids. A count arc's count is
//!    shared by length (at least 1 per piece).
//! 4. Pieces that duplicate an earlier piece (an overlap) are dropped. A
//!    stretch that one arc walks out and back is kept once.
//! 5. Hanging arcs (no region on either side) and nodes no arc touches are
//!    removed, repeatedly, until none is left.
//!
//! The fixed input must then pass the exact planarity check; a configuration
//! the fix cannot resolve still fails with the typed error.

use super::FcError;
use super::arrangement::{self, ArcGeom};
use super::input::{ArcSpec, FaceCentricInput, NodeSpec};
use super::tagmap::Role;
use super::tags::TagError;
use crate::geom::Point;
use std::collections::HashMap;

/// RAS2025's default import tolerance (input units): node snapping and the
/// shortest arc kept.
pub const RAS2025_TOLERANCE: f64 = 1e-4;

/// What the fix changed.
#[derive(Debug, Clone, Default, PartialEq, serde::Serialize)]
pub struct FixReport {
    pub tolerance: f64,
    pub snapped_nodes: usize,
    pub dropped_vertices: usize,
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
            + self.hanging_arcs_removed
            + self.isolated_nodes_removed
            > 0
    }
}

fn dist(a: Point, b: Point) -> f64 {
    let (dx, dy) = (a[0] - b[0], a[1] - b[1]);
    (dx * dx + dy * dy).sqrt()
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

/// Run the fix on `input` with tolerance `tol`.
///
/// Steps 1 to 4 are repeated until a pass changes nothing (at most
/// [`MAX_PASSES`]): a split point snapped to a shared point within the
/// tolerance moves a piece end slightly, and the moved piece can meet a
/// neighboring arc that the previous pass did not see.
pub fn fix_conceptual(
    input: &FaceCentricInput,
    tol: f64,
) -> Result<(FaceCentricInput, FixReport), FcError> {
    fix_with_roles(input, tol, None)
}

pub(crate) fn fix_with_roles(
    input: &FaceCentricInput,
    tol: f64,
    mut roles: Option<&mut ArcRoles<'_>>,
) -> Result<(FaceCentricInput, FixReport), FcError> {
    let mut rep = FixReport {
        tolerance: tol,
        arcs_in: input.arcs.len(),
        ..Default::default()
    };
    let mut out = fix_pass(input, tol, &mut rep, roles.as_deref_mut())?;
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
        let next = fix_pass(&out, tol, &mut rep, roles.as_deref_mut())?;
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
            break;
        }
        rep.hanging_arcs_removed += hanging.len();
        let drop: std::collections::HashSet<u32> = hanging.iter().map(|&a| geoms[a].id).collect();
        out.arcs.retain(|a| !drop.contains(&a.id));
    }
    rep.arcs_out = out.arcs.len();
    Ok((out, rep))
}

/// Steps 1 to 4 once.
fn fix_pass(
    input: &FaceCentricInput,
    tol: f64,
    rep: &mut FixReport,
    roles: Option<&mut ArcRoles<'_>>,
) -> Result<FaceCentricInput, FcError> {
    let mut reg = Registry::new(tol);
    // 1. Nodes, in input order; a node within the tolerance of an earlier one
    //    merges into it.
    let mut node_pid: HashMap<u32, usize> = HashMap::new();
    for n in &input.nodes {
        let before = reg.pts.len();
        let pid = reg.get_or_add([n.x, n.y]);
        if pid < before {
            rep.snapped_nodes += 1;
        }
        node_pid.insert(n.id, pid);
    }
    // Arc polylines with snapped ends and no near-duplicate vertices.
    struct Line {
        arc: usize,
        pts: Vec<Point>,
        ends: [usize; 2],
    }
    let mut lines: Vec<Line> = Vec::new();
    for (ai, a) in input.arcs.iter().enumerate() {
        let (s, e) = (node_pid[&a.from], node_pid[&a.to]);
        let mut pts = vec![reg.pts[s]];
        for &v in &a.vertices {
            if dist(v, pts[pts.len() - 1]) < tol {
                rep.dropped_vertices += 1;
                continue;
            }
            pts.push(v);
        }
        let end = reg.pts[e];
        while pts.len() > 1 && dist(pts[pts.len() - 1], end) < tol {
            pts.pop();
            rep.dropped_vertices += 1;
        }
        pts.push(end);
        let length: f64 = pts.windows(2).map(|w| dist(w[0], w[1])).sum();
        let closed = s == e;
        if length < tol || (closed && pts.len() < 3) || (!closed && pts.len() < 2) {
            rep.dropped_short_arcs += 1;
            continue;
        }
        lines.push(Line {
            arc: ai,
            pts,
            ends: [s, e],
        });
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
                // Out to a vertex and back: two copies of one segment. Keep
                // one, as step 4 does.
                if let [from, tip] = cur[..] {
                    let pid = reg.get_or_add(tip);
                    let tip = reg.pts[pid];
                    pieces.push(Piece {
                        arc: l.arc,
                        pts: vec![from, tip],
                        ends: [end, pid],
                        length: dist(from, tip),
                    });
                    rep.duplicate_pieces += 1;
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
    let mut keep = vec![true; pieces.len()];
    for i in 0..pieces.len() {
        if !keep[i] {
            continue;
        }
        for j in i + 1..pieces.len() {
            let same_ends = (pieces[i].ends == pieces[j].ends)
                || (pieces[i].ends == [pieces[j].ends[1], pieces[j].ends[0]]);
            if keep[j]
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
                            keep[i] = false;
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
                keep[j] = false;
            }
        }
    }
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
    let arc_len: Vec<f64> = lines
        .iter()
        .map(|l| l.pts.windows(2).map(|w| dist(w[0], w[1])).sum())
        .collect();
    let line_of: HashMap<usize, usize> =
        lines.iter().enumerate().map(|(i, l)| (l.arc, i)).collect();
    let mut next_roles = roles.as_ref().map(|_| ArcRoles::new());
    let mut arcs: Vec<ArcSpec> = Vec::new();
    for (p, k) in pieces.iter().zip(&keep) {
        if !k {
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
        let total = arc_len[line_of[&p.arc]];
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
}
