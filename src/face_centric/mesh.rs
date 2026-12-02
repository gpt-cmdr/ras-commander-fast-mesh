//! Constrained Delaunay triangulation of the discretized arcs (spade), region
//! classification by flood fill, size-function refinement and smoothing.
//!
//! Every arc segment is a constraint and is never split, so the final cell
//! faces along arcs are exactly the discretized arc faces.

use super::FcError;
use super::predicates::{circumcenter, point_segment_distance};
use crate::geom::{self, Point};
use spade::handles::{FixedFaceHandle, FixedVertexHandle, InnerTag};
use spade::{ConstrainedDelaunayTriangulation, Point2, PositionInTriangulation, Triangulation};
use std::collections::{HashMap, HashSet};

pub type Cdt = ConstrainedDelaunayTriangulation<Point2<f64>>;

/// Where a mesh vertex came from.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum VKind {
    /// On a discretized arc, or a structured (Cartesian/quad) grid vertex.
    Fixed,
    /// Inserted by refinement inside planar face `0`; may be smoothed.
    Free(usize),
    /// Paving seed (lattice or front apex) inside planar face `0`: placed at
    /// its RAS2025 raw-paving position, so internal smoothing leaves it; recipe
    /// operations may move it.
    Seed(usize),
}

/// How triangles of a planar face are meshed.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FaceMode {
    /// Not meshed (hole or exterior).
    None,
    /// Triangles refined by the size function.
    Refine,
    /// Triangles are halves of structured quads, except a refined transition band.
    Structured,
    /// Paved by the RAS2025 paver (v4): vertices are final, no refinement.
    Paved,
}

/// Mesh vertices, constraints and per-face sizing, shared by all stages.
pub struct MeshInput {
    pub points: Vec<Point>,
    pub kind: Vec<VKind>,
    pub constraints: Vec<[usize; 2]>,
    /// Barrier constraints with the planar face on their left and right (the arc segments).
    pub barriers: Vec<([usize; 2], Option<usize>, Option<usize>)>,
    pub face_mode: Vec<FaceMode>,
    pub sizing: Vec<SizeField>,
    /// Structured quads (CCW vertex indexes) and their planar face.
    pub quads: Vec<([usize; 4], usize)>,
    /// Structured triangles (sorted vertex indexes): quad-region transition and
    /// split cells, never refined.
    pub fixed_tris: HashSet<[usize; 3]>,
}

/// Gradation-limited size function h(x) = min(cap, min_v h_v + g |x - v|).
///
/// `samples`, `growth` and `cap` are set before the first [`SizeField::eval`];
/// the first call builds a k-d tree over the samples ([`SampleTree`]).
#[derive(Debug, Clone, Default)]
pub struct SizeField {
    pub samples: Vec<(Point, f64)>,
    pub growth: f64,
    pub cap: f64,
    pub h_min: f64,
    /// Search tree over `samples`, built on first use.
    pub tree: std::sync::OnceLock<SampleTree>,
}

impl SizeField {
    /// The size at `x`: the same value as [`SizeField::eval_brute`], found by
    /// a branch-and-bound search of the sample tree.
    pub fn eval(&self, x: Point) -> f64 {
        if !(self.growth >= 0.0 && self.growth.is_finite()) || self.samples.len() < 2 * LEAF {
            return self.eval_brute(x);
        }
        let tree = self.tree.get_or_init(|| SampleTree::build(&self.samples));
        if tree.len != self.samples.len() {
            return self.eval_brute(x);
        }
        tree.min(&self.samples, x, self.growth, self.cap)
            .max(self.h_min)
    }

    /// Reference evaluation: every sample in order.
    pub fn eval_brute(&self, x: Point) -> f64 {
        let mut h = self.cap;
        for &(p, hv) in &self.samples {
            let d = geom::distance(x, p);
            if hv + self.growth * d < h {
                h = hv + self.growth * d;
            }
        }
        h.max(self.h_min)
    }
}

/// Samples per k-d tree leaf.
const LEAF: usize = 16;

/// Static k-d tree over size samples. Each node keeps its bounding box and
/// the smallest sample size inside it.
///
/// The bound of a node, `min_hv + g * dist(x, box)`, uses only rounding-
/// monotone operations (subtraction, `hypot`, multiplication by `g >= 0`,
/// addition), so it never exceeds the computed `hv + g * dist(x, p)` of a
/// sample in the box (a 1e-12 relative margin also covers a `hypot` that is
/// only nearly monotone). A node whose bound is not below the current minimum
/// therefore holds no sample that the sequential scan would take, and the
/// search returns the scan's value bit for bit.
#[derive(Debug, Clone)]
pub struct SampleTree {
    len: usize,
    /// Sample indexes, permuted so every node owns a contiguous range.
    order: Vec<u32>,
    nodes: Vec<KdNode>,
}

#[derive(Debug, Clone)]
struct KdNode {
    lo: Point,
    hi: Point,
    min_hv: f64,
    start: u32,
    end: u32,
    /// Child node indexes (`u32::MAX` for a leaf).
    left: u32,
    right: u32,
}

impl SampleTree {
    fn build(samples: &[(Point, f64)]) -> Self {
        let mut tree = SampleTree {
            len: samples.len(),
            order: (0..samples.len() as u32).collect(),
            nodes: Vec::with_capacity(2 * samples.len() / LEAF + 1),
        };
        tree.node(samples, 0, samples.len());
        tree
    }

    fn node(&mut self, s: &[(Point, f64)], start: usize, end: usize) -> u32 {
        let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
        let mut min_hv = f64::INFINITY;
        for &i in &self.order[start..end] {
            let (p, hv) = s[i as usize];
            for k in 0..2 {
                lo[k] = lo[k].min(p[k]);
                hi[k] = hi[k].max(p[k]);
            }
            // A NaN size never wins the sequential scan; it is not a bound.
            if hv < min_hv {
                min_hv = hv;
            }
        }
        let id = self.nodes.len() as u32;
        self.nodes.push(KdNode {
            lo,
            hi,
            min_hv,
            start: start as u32,
            end: end as u32,
            left: u32::MAX,
            right: u32::MAX,
        });
        if end - start > LEAF && (hi[0] > lo[0] || hi[1] > lo[1]) {
            let k = if hi[0] - lo[0] >= hi[1] - lo[1] { 0 } else { 1 };
            let mid = start + (end - start) / 2;
            self.order[start..end].select_nth_unstable_by(mid - start, |&a, &b| {
                s[a as usize].0[k].total_cmp(&s[b as usize].0[k])
            });
            let l = self.node(s, start, mid);
            let r = self.node(s, mid, end);
            self.nodes[id as usize].left = l;
            self.nodes[id as usize].right = r;
        }
        id
    }

    fn bound(&self, n: &KdNode, x: Point, g: f64) -> f64 {
        let dx = if x[0] < n.lo[0] {
            n.lo[0] - x[0]
        } else if x[0] > n.hi[0] {
            x[0] - n.hi[0]
        } else {
            0.0
        };
        let dy = if x[1] < n.lo[1] {
            n.lo[1] - x[1]
        } else if x[1] > n.hi[1] {
            x[1] - n.hi[1]
        } else {
            0.0
        };
        n.min_hv + g * dx.hypot(dy)
    }

    /// `min(cap, min_i hv_i + g |x - p_i|)` with the sequential scan's
    /// comparison (`<`), so NaN values are skipped as there.
    fn min(&self, s: &[(Point, f64)], x: Point, g: f64, cap: f64) -> f64 {
        let mut h = cap;
        let mut stack: Vec<u32> = Vec::with_capacity(64);
        stack.push(0);
        while let Some(id) = stack.pop() {
            let n = &self.nodes[id as usize];
            // `bound >= h` (or NaN) means no sample here is below `h`. The
            // 1e-12 margin covers a `hypot` that is not exactly monotone.
            let b = self.bound(n, x, g);
            if (b - b.abs() * 1e-12).partial_cmp(&h) != Some(std::cmp::Ordering::Less) {
                continue;
            }
            if n.left == u32::MAX {
                for &i in &self.order[n.start as usize..n.end as usize] {
                    let (p, hv) = s[i as usize];
                    let d = geom::distance(x, p);
                    if hv + g * d < h {
                        h = hv + g * d;
                    }
                }
                continue;
            }
            // Visit the nearer child first (pushed last).
            let (l, r) = (&self.nodes[n.left as usize], &self.nodes[n.right as usize]);
            if self.bound(l, x, g) <= self.bound(r, x, g) {
                stack.push(n.right);
                stack.push(n.left);
            } else {
                stack.push(n.left);
                stack.push(n.right);
            }
        }
        h
    }
}

#[derive(Debug, Clone, Default, PartialEq)]
pub struct RefineStats {
    pub passes: u32,
    pub inserted: usize,
    pub rejected_candidates: usize,
    pub smoothing_moves: usize,
}

fn p2(p: Point) -> Point2<f64> {
    Point2::new(p[0], p[1])
}

fn pt(p: Point2<f64>) -> Point {
    [p.x, p.y]
}

/// Bulk-load the CDT; every constraint must be inserted and no vertex merged.
pub fn build_cdt(points: &[Point], constraints: &[[usize; 2]]) -> Result<Cdt, FcError> {
    let mut conflicts = Vec::new();
    let cdt = Cdt::try_bulk_load_cdt(
        points.iter().map(|&p| p2(p)).collect(),
        constraints.to_vec(),
        |e| conflicts.push(e),
    )
    .map_err(|e| FcError::Triangulation(format!("{e:?}")))?;
    if cdt.num_vertices() != points.len() {
        return Err(FcError::Triangulation(format!(
            "{} duplicate vertices were merged",
            points.len() - cdt.num_vertices()
        )));
    }
    if let Some(c) = conflicts.first() {
        return Err(FcError::Triangulation(format!(
            "constraint {c:?} conflicts with another constraint ({} conflicts)",
            conflicts.len()
        )));
    }
    if cdt.num_constraints() != constraints.len() {
        return Err(FcError::Triangulation(format!(
            "{} of {} constraints inserted (a constraint passes through a vertex)",
            cdt.num_constraints(),
            constraints.len()
        )));
    }
    Ok(cdt)
}

fn vh(i: usize) -> FixedVertexHandle {
    FixedVertexHandle::from_index(i)
}

fn ukey(a: usize, b: usize) -> (usize, usize) {
    if a < b { (a, b) } else { (b, a) }
}

/// Label every inner triangle with its planar face by flood fill from the
/// barrier (arc) segments; fill crosses every non-barrier edge.
/// Index = spade face index; `None` = exterior or unreached.
pub fn classify(cdt: &Cdt, input: &MeshInput) -> Result<Vec<Option<usize>>, FcError> {
    classify_with(cdt, input, &barrier_set(input))
}

/// The barrier segments as unordered vertex pairs.
fn barrier_set(input: &MeshInput) -> HashSet<(usize, usize)> {
    input
        .barriers
        .iter()
        .map(|(e, _, _)| ukey(e[0], e[1]))
        .collect()
}

/// [`classify`] with a prebuilt [`barrier_set`].
fn classify_with(
    cdt: &Cdt,
    input: &MeshInput,
    barrier: &HashSet<(usize, usize)>,
) -> Result<Vec<Option<usize>>, FcError> {
    let mut label: Vec<Option<usize>> = vec![None; cdt.num_all_faces()];
    let mut stack: Vec<(FixedFaceHandle<InnerTag>, usize)> = Vec::new();
    for &([a, b], left, right) in &input.barriers {
        let e = cdt
            .get_edge_from_neighbors(vh(a), vh(b))
            .ok_or_else(|| FcError::Internal(format!("arc segment {a}-{b} missing from CDT")))?;
        for (side, f) in [(e, left), (e.rev(), right)] {
            if let (Some(f), Some(face)) = (f, side.face().as_inner()) {
                stack.push((face.fix(), f));
            }
        }
    }
    while let Some((fh, f)) = stack.pop() {
        let idx = fh.index();
        match label[idx] {
            Some(g) if g == f => continue,
            Some(g) => {
                return Err(FcError::Internal(format!(
                    "triangle {idx} reached from planar faces {g} and {f}"
                )));
            }
            None => label[idx] = Some(f),
        }
        let face = cdt.face(fh);
        for e in face.adjacent_edges() {
            // Barriers are constraints: only constraint edges can block.
            if cdt.is_constraint_edge(e.as_undirected().fix()) {
                let (u, v) = (e.from().fix().index(), e.to().fix().index());
                if barrier.contains(&ukey(u, v)) {
                    continue;
                }
            }
            if let Some(n) = e.rev().face().as_inner()
                && label[n.fix().index()].is_none()
            {
                stack.push((n.fix(), f));
            }
        }
    }
    Ok(label)
}

/// Quad lookup: every 3-vertex subset of a structured quad maps to that quad.
pub fn quad_lookup(quads: &[([usize; 4], usize)]) -> HashMap<[usize; 3], usize> {
    let mut m = HashMap::with_capacity(quads.len() * 4);
    for (qi, (q, _)) in quads.iter().enumerate() {
        for skip in 0..4 {
            let mut t: Vec<usize> = (0..4).filter(|&k| k != skip).map(|k| q[k]).collect();
            t.sort_unstable();
            m.insert([t[0], t[1], t[2]], qi);
        }
    }
    m
}

pub fn tri_key(v: [usize; 3]) -> [usize; 3] {
    let mut t = v;
    t.sort_unstable();
    t
}

fn refinable(
    input: &MeshInput,
    label: Option<usize>,
    verts: [usize; 3],
    ql: &HashMap<[usize; 3], usize>,
) -> Option<usize> {
    let f = label?;
    match input.face_mode[f] {
        FaceMode::Refine => Some(f),
        FaceMode::Structured
            if !ql.contains_key(&tri_key(verts)) && !input.fixed_tris.contains(&tri_key(verts)) =>
        {
            Some(f)
        }
        _ => None,
    }
}

struct Candidate {
    priority: f64,
    p: Point,
    h: f64,
    face: usize,
    /// A vertex of the triangle that produced the candidate (walk start).
    hint: FixedVertexHandle,
}

/// Refine refinable triangles until each has circumradius <= `size_ratio` x h
/// and a bounded radius-edge ratio, subject to spacing guards that keep the
/// process finite. Returns the final CDT.
pub fn refine(
    input: &mut MeshInput,
    max_passes: u32,
    max_points: usize,
    stats: &mut RefineStats,
) -> Result<Cdt, FcError> {
    // R <= 0.75 h (equilateral side h has R = 0.577 h). Chosen against the RAS2025
    // references: lower values over-refine graded zones, higher ones lose orthogonality.
    const SIZE_RATIO: f64 = 0.75;
    const RADIUS_EDGE: f64 = 1.0; // ~30 degree minimum angle target
    const VERTEX_GAP: f64 = 0.45; // minimum distance to existing vertices, x h
    const SEGMENT_GAP: f64 = 0.30; // minimum distance to constraints, x h
    let ql = quad_lookup(&input.quads);
    let mut cdt = build_cdt(&input.points, &input.constraints)?;
    // Triangles found acceptable (no candidate) in an earlier pass, by spade
    // face index with their vertices. That verdict depends only on the
    // vertices, the triangle's planar face (fixed while the triangle exists:
    // barriers never change), the face modes and the sizing, and insertion
    // keeps the index of every untouched face. Triangles with a candidate are
    // always re-evaluated (their point location depends on the current CDT).
    let mut good: Vec<Option<[usize; 3]>> = Vec::new();
    // Barriers never change during refinement.
    let barrier = barrier_set(input);
    for _ in 0..max_passes {
        let label = classify_with(&cdt, input, &barrier)?;
        let mut cands: Vec<Candidate> = Vec::new();
        for face in cdt.inner_faces() {
            let vs = face.vertices();
            let ids = [
                vs[0].fix().index(),
                vs[1].fix().index(),
                vs[2].fix().index(),
            ];
            let fi = face.fix().index();
            if good.get(fi).copied().flatten() == Some(ids) {
                continue;
            }
            let mark = |good: &mut Vec<Option<[usize; 3]>>| {
                if good.len() <= fi {
                    good.resize(fi + 1, None);
                }
                good[fi] = Some(ids);
            };
            let Some(f) = refinable(input, label[fi], ids, &ql) else {
                mark(&mut good);
                continue;
            };
            let [a, b, c] = [
                pt(vs[0].position()),
                pt(vs[1].position()),
                pt(vs[2].position()),
            ];
            let centroid = [(a[0] + b[0] + c[0]) / 3.0, (a[1] + b[1] + c[1]) / 3.0];
            let h = input.sizing[f].eval(centroid);
            let Some(cc) = circumcenter(a, b, c) else {
                mark(&mut good);
                continue;
            };
            let r = geom::distance(cc, a);
            let lmin = geom::distance(a, b)
                .min(geom::distance(b, c))
                .min(geom::distance(c, a));
            let bad_size = r > SIZE_RATIO * h;
            let bad_shape = r / lmin > RADIUS_EDGE && lmin > VERTEX_GAP * h;
            if !(bad_size || bad_shape) {
                mark(&mut good);
                continue;
            }
            if let Some(g) = good.get_mut(fi) {
                *g = None;
            }
            // Circumcenter if it lies in the same refinable face, else the centroid.
            // Hinted locate: same result (a point strictly inside a triangle
            // has one containing face; other results are not used), shorter walk.
            let in_face = match cdt.locate_with_hint(p2(cc), vs[0].fix()) {
                PositionInTriangulation::OnFace(fh) => {
                    let fv = cdt.face(fh).vertices();
                    let fids = [
                        fv[0].fix().index(),
                        fv[1].fix().index(),
                        fv[2].fix().index(),
                    ];
                    refinable(input, label[fh.index()], fids, &ql) == Some(f)
                }
                _ => false,
            };
            let p = if in_face { cc } else { centroid };
            cands.push(Candidate {
                priority: r / h,
                p,
                h: input.sizing[f].eval(p),
                face: f,
                hint: vs[0].fix(),
            });
        }
        if cands.is_empty() {
            break;
        }
        stats.passes += 1;
        cands.sort_by(|x, y| {
            y.priority
                .total_cmp(&x.priority)
                .then(x.p[0].total_cmp(&y.p[0]))
                .then(x.p[1].total_cmp(&y.p[1]))
        });
        let mut inserted = 0usize;
        for cand in cands {
            if !accept(
                &cdt,
                cand.p,
                cand.hint,
                cand.h * VERTEX_GAP,
                cand.h * SEGMENT_GAP,
            ) {
                stats.rejected_candidates += 1;
                continue;
            }
            if input.points.len() >= max_points {
                return Err(FcError::Budget {
                    what: "mesh vertices",
                    limit: max_points,
                });
            }
            // `accept` found `p` strictly inside a triangle, so the hinted
            // insert splits the same triangle as an unhinted one.
            let handle = cdt
                .insert_with_hint(p2(cand.p), cand.hint)
                .map_err(|e| FcError::Triangulation(format!("{e:?}")))?;
            if handle.index() != input.points.len() {
                return Err(FcError::Internal("unexpected vertex handle order".into()));
            }
            input.points.push(cand.p);
            input.kind.push(VKind::Free(cand.face));
            inserted += 1;
        }
        stats.inserted += inserted;
        if inserted == 0 {
            break;
        }
    }
    if cdt.num_constraints() != input.constraints.len() {
        return Err(FcError::Internal("refinement split a constraint".into()));
    }
    Ok(cdt)
}

/// Spacing guard: `p` must be strictly inside a triangle, at least `vgap` from
/// that triangle's and its neighbors' vertices and `sgap` from their constraint edges.
fn accept(cdt: &Cdt, p: Point, hint: FixedVertexHandle, vgap: f64, sgap: f64) -> bool {
    let PositionInTriangulation::OnFace(fh) = cdt.locate_with_hint(p2(p), hint) else {
        return false;
    };
    let face = cdt.face(fh);
    let mut faces = vec![face];
    for e in face.adjacent_edges() {
        if let Some(n) = e.rev().face().as_inner() {
            faces.push(n);
        }
    }
    for f in faces {
        for v in f.vertices() {
            if geom::distance(p, pt(v.position())) < vgap {
                return false;
            }
        }
        for e in f.adjacent_edges() {
            if cdt.is_constraint_edge(e.as_undirected().fix())
                && point_segment_distance(p, pt(e.from().position()), pt(e.to().position())) < sgap
            {
                return false;
            }
        }
    }
    true
}

/// Damped Laplacian smoothing of refinement vertices ([`VKind::Free`]); each move must keep the vertex
/// in a refinable triangle of its own face, away from constraints. Rebuilds the
/// CDT after each pass.
pub fn smooth(
    input: &mut MeshInput,
    mut cdt: Cdt,
    iterations: u32,
    stats: &mut RefineStats,
) -> Result<Cdt, FcError> {
    const OMEGA: f64 = 0.6;
    const SEGMENT_GAP: f64 = 0.25;
    let ql = quad_lookup(&input.quads);
    // Paving seeds (lattice points and front apexes) are RAS2025 raw-paving
    // positions: only refinement vertices are smoothed here. RAS2025's own
    // smoothing is a post-processing recipe (`cleanup`).
    for _ in 0..iterations {
        let label = classify(&cdt, input)?;
        let mut moves: Vec<(usize, Point)> = Vec::new();
        for (i, k) in input.kind.iter().enumerate() {
            let VKind::Free(f) = *k else { continue };
            let v = cdt.vertex(vh(i));
            let (mut sx, mut sy, mut n) = (0.0, 0.0, 0usize);
            for e in v.out_edges() {
                let q = e.to().position();
                sx += q.x;
                sy += q.y;
                n += 1;
            }
            if n == 0 {
                continue;
            }
            let p = input.points[i];
            let target = [
                p[0] + OMEGA * (sx / n as f64 - p[0]),
                p[1] + OMEGA * (sy / n as f64 - p[1]),
            ];
            // Hinted at the vertex itself: same face, shorter walk.
            let PositionInTriangulation::OnFace(fh) = cdt.locate_with_hint(p2(target), vh(i))
            else {
                continue;
            };
            let face = cdt.face(fh);
            let fids = face.vertices().map(|x| x.fix().index());
            if refinable(input, label[fh.index()], fids, &ql) != Some(f) {
                continue;
            }
            let h = input.sizing[f].eval(target);
            let near_constraint = face.adjacent_edges().iter().any(|e| {
                cdt.is_constraint_edge(e.as_undirected().fix())
                    && point_segment_distance(
                        target,
                        pt(e.from().position()),
                        pt(e.to().position()),
                    ) < SEGMENT_GAP * h
            });
            if !near_constraint && target != p {
                moves.push((i, target));
            }
        }
        if moves.is_empty() {
            break;
        }
        let saved: Vec<(usize, Point)> = moves.iter().map(|&(i, _)| (i, input.points[i])).collect();
        for &(i, p) in &moves {
            input.points[i] = p;
        }
        match build_cdt(&input.points, &input.constraints) {
            Ok(c) => {
                stats.smoothing_moves += moves.len();
                cdt = c;
            }
            Err(_) => {
                // A move collided with another vertex or constraint: undo the pass.
                for (i, p) in saved {
                    input.points[i] = p;
                }
                break;
            }
        }
    }
    Ok(cdt)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn square_input() -> MeshInput {
        // Unit-4 square, 4 faces per side, one planar face (0).
        let mut points = Vec::new();
        for k in 0..16 {
            let s = (k % 4) as f64;
            points.push(match k / 4 {
                0 => [s, 0.0],
                1 => [4.0, s],
                2 => [4.0 - s, 4.0],
                _ => [0.0, 4.0 - s],
            });
        }
        let constraints: Vec<[usize; 2]> = (0..16).map(|k| [k, (k + 1) % 16]).collect();
        let barriers = constraints.iter().map(|&e| (e, Some(0), None)).collect();
        MeshInput {
            kind: vec![VKind::Fixed; 16],
            points,
            constraints,
            barriers,
            face_mode: vec![FaceMode::Refine],
            sizing: vec![SizeField {
                samples: vec![([0.0, 0.0], 1.0)],
                growth: 0.0,
                cap: 1.0,
                h_min: 1.0,
                tree: Default::default(),
            }],
            quads: Vec::new(),
            fixed_tris: HashSet::new(),
        }
    }

    #[test]
    fn classify_left_side_and_refine() {
        let mut input = square_input();
        let cdt = build_cdt(&input.points, &input.constraints).unwrap();
        let label = classify(&cdt, &input).unwrap();
        let inner: Vec<_> = cdt.inner_faces().map(|f| label[f.fix().index()]).collect();
        assert!(inner.iter().all(|l| *l == Some(0)), "{inner:?}");
        let mut stats = RefineStats::default();
        let cdt = refine(&mut input, 50, 10_000, &mut stats).unwrap();
        assert!(stats.inserted > 0);
        assert_eq!(cdt.num_constraints(), 16);
        let cdt = smooth(&mut input, cdt, 3, &mut stats).unwrap();
        // Every triangle now satisfies the size target or the spacing guard.
        for f in cdt.inner_faces() {
            let v = f.vertices().map(|x| pt(x.position()));
            let r = geom::distance(circumcenter(v[0], v[1], v[2]).unwrap(), v[0]);
            assert!(r < 1.0, "circumradius {r}");
        }
    }

    #[test]
    fn rejects_crossing_constraints() {
        let pts = vec![[0.0, 0.0], [2.0, 2.0], [0.0, 2.0], [2.0, 0.0]];
        let e = build_cdt(&pts, &[[0, 1], [2, 3]]).unwrap_err();
        assert!(matches!(e, FcError::Triangulation(_)));
    }

    /// The k-d tree search returns the sequential scan's value bit for bit,
    /// with ties, duplicate samples, zero growth and an infinite cap.
    #[test]
    fn size_field_tree_matches_scan() {
        let mut seed = 0x9E37_79B9_7F4A_7C15u64;
        let mut rnd = move || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            (seed >> 11) as f64 / (1u64 << 53) as f64
        };
        for (n, growth, cap) in [
            (40, 0.15, f64::INFINITY),
            (500, 0.3, 50.0),
            (3000, 0.0, 80.0),
            (2000, 0.12, f64::INFINITY),
        ] {
            let mut samples: Vec<(Point, f64)> = (0..n)
                .map(|_| ([rnd() * 2000.0, rnd() * 1000.0], 5.0 + rnd() * 40.0))
                .collect();
            // Ties and duplicates.
            for k in 0..n / 10 {
                samples.push((samples[k].0, samples[k].1));
                samples.push(([samples[k].0[0], 500.0], 20.0));
            }
            let f = SizeField {
                samples,
                growth,
                cap,
                h_min: 4.0,
                tree: Default::default(),
            };
            for _ in 0..4000 {
                let x = [rnd() * 2600.0 - 300.0, rnd() * 1600.0 - 300.0];
                assert_eq!(f.eval(x).to_bits(), f.eval_brute(x).to_bits(), "{x:?}");
            }
            for &(p, _) in f.samples.iter().take(200) {
                assert_eq!(f.eval(p).to_bits(), f.eval_brute(p).to_bits());
            }
        }
    }
}
