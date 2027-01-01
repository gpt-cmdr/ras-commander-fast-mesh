//! `face_centric` mesher (v0): an independent implementation of the RAS2025
//! conceptual-mesh *behavior* that produces HEC-RAS 7.x mesh topology.
//!
//! RAS2025 is an algorithm reference only; output is the shared
//! [`MeshTopology`]. See `docs/face-centric.md` for the documented-versus-
//! inferred breakdown and the JSON input schema.
//!
//! Pipeline:
//! 1. Validate the input (`input`), translate near the origin.
//! 2. Planar arrangement of arcs (`arrangement`): crossing/overlap/T-junction
//!    detection, faces by half-edge traversal, nested components as holes.
//! 3. Region assignment by seed point; unassigned faces get the default type.
//! 4. Arc discretization (`discretize`): spacing or count, bias, corner
//!    retention. Quad regions first equalize opposite side counts.
//! 5. Structured interiors (`structured`): Cartesian blocks (rotated and
//!    stretched grid clipped to the region with a buffer) and quad regions by
//!    transfinite interpolation.
//! 6. Constrained Delaunay triangulation of all facepoints with every arc
//!    segment and structured edge as a constraint (`mesh`); size-function
//!    refinement and smoothing of triangular regions and transition bands.
//! 7. Cells (`cells`): triangles, recombined structured quads, optional merged
//!    triangle pairs; computational centers; [`MeshTopology`] (faces on arcs
//!    are exactly the discretized arc chords).
//! 8. Quality metrics (`quality`).

pub mod arrangement;
pub mod boundary;
pub mod cells;
pub mod cleanup;
pub mod compare;
pub(crate) mod coverage;
pub mod curved;
pub mod discretize;
pub mod fix;
mod fold;
pub mod from701;
pub mod input;
pub mod laplace;
pub mod mesh;
pub mod predicates;
pub mod quality;
pub mod ras;
#[cfg(feature = "hdf5")]
pub mod ras2025_project;
pub mod structured;
pub mod tagmap;
pub mod tags;

use crate::geom::{self, Point};
use crate::topology::{MeshTopology, TopologyError};
use arrangement::{ArcGeom, Arrangement, HalfEdge, he_points, he_tail};
use cells::CellKind;
use discretize::{ArcControls, DEFAULT_CORNER_ANGLE_DEG};
pub use input::{FaceCentricInput, RegionType};
use mesh::{FaceMode, MeshInput, RefineStats, SizeField, VKind};
use std::collections::{BTreeMap, HashMap};
use std::fmt;

#[derive(Debug, Clone, PartialEq)]
pub enum FcError {
    Json(String),
    InvalidInput(String),
    Tag(tags::TagError),
    NonFinite {
        what: &'static str,
        id: u32,
    },
    DuplicateId {
        what: &'static str,
        id: u32,
    },
    DuplicateNodePosition {
        node_a: u32,
        node_b: u32,
    },
    UnknownNode {
        arc: u32,
        node: u32,
    },
    InvalidArcControl {
        arc: u32,
        detail: String,
    },
    InvalidRegion {
        region: usize,
        detail: String,
    },
    DegenerateArc {
        arc: u32,
        detail: String,
    },
    ArcSelfIntersection {
        arc: u32,
    },
    ArcIntersection {
        arc_a: u32,
        arc_b: u32,
    },
    /// Discretized arc chords cross although the arcs themselves do not.
    DiscretizationCrossing {
        arc_a: u32,
        arc_b: u32,
    },
    DegenerateRegion {
        detail: String,
    },
    SeedOnArc {
        region: usize,
        arc: u32,
    },
    SeedOutsideRegions {
        region: usize,
    },
    DuplicateAssignment {
        first: usize,
        second: usize,
    },
    NoMeshedRegion,
    /// A node not used by any arc (HEC: "Nodes must be connected to at least one arc").
    IsolatedNode {
        node: u32,
    },
    /// An arc outside every region (HEC: hanging arcs "are not currently allowed").
    HangingArc {
        arc: u32,
    },
    QuadRegion {
        region: usize,
        detail: String,
    },
    Budget {
        what: &'static str,
        limit: usize,
    },
    Triangulation(String),
    Topology(TopologyError),
    Internal(String),
}

impl fmt::Display for FcError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{self:?}")
    }
}

impl std::error::Error for FcError {}

impl From<TopologyError> for FcError {
    fn from(e: TopologyError) -> Self {
        Self::Topology(e)
    }
}

/// One planar region (bounded face of the arc arrangement).
#[derive(Debug, Clone, serde::Serialize)]
pub struct RegionInfo {
    pub name: Option<String>,
    #[serde(rename = "type")]
    pub kind: &'static str,
    /// Index into the input `regions`, if assigned explicitly.
    pub spec: Option<usize>,
    /// Area enclosed by the outer boundary (inner boundaries not subtracted).
    pub outer_area: f64,
    pub inner_boundaries: usize,
    pub cells: usize,
}

#[derive(Debug, Clone, Default, serde::Serialize, PartialEq)]
pub struct BuildStats {
    /// What `options.fix_conceptual` changed (absent without the option).
    pub fix: Option<fix::FixReport>,
    pub nodes: usize,
    pub isolated_nodes: usize,
    pub arcs: usize,
    pub arcs_discretized: usize,
    /// Arcs without spacing or count whose sizes were inherited.
    pub inherited_arcs: usize,
    /// Triangular regions whose size was inferred (RAS2025 size inference).
    pub inferred_regions: usize,
    /// Blank arcs whose size line was inferred (RAS2025 size inference).
    pub inferred_arcs: usize,
    pub planar_faces: usize,
    pub arc_faces: usize,
    pub cartesian_quads: usize,
    pub quad_region_cells: usize,
    /// Transition triangles inserted where a quad region's count across changes.
    pub quad_transition_triangles: usize,
    /// Non-convex elliptic quads split into two triangles.
    pub quad_split_cells: usize,
    /// Quad regions whose bank arcs were re-discretized by the sliding elliptic grid.
    pub quad_bank_slides: usize,
    /// Quad regions whose along-channel count was set by the harmonic-mean rule.
    pub quad_harmonic_counts: usize,
    /// Quad regions meshed by transfinite interpolation after the elliptic grid failed.
    pub quad_tfi_fallbacks: usize,
    pub count_adjustments: usize,
    pub refine_passes: u32,
    pub inserted_vertices: usize,
    pub rejected_candidates: usize,
    pub smoothing_moves: usize,
    /// Equilateral-lattice seed points placed in triangular regions.
    pub lattice_seeds: usize,
    /// Front seeds (equilateral apexes on boundary faces) of triangular regions.
    pub front_seeds: usize,
    pub merged_pairs: usize,
    pub vertices: usize,
    /// Faces carrying intermediate points (arc-following or curvilinear).
    pub curved_faces: usize,
    /// Faces whose intermediate points were dropped to keep the mesh planar.
    pub straightened_faces: usize,
    /// Effect of `options.recipe`.
    pub recipe: cleanup::CleanupStats,
    /// Triangular regions paved by the RAS2025 paver (v4).
    pub ras_paved_regions: usize,
    /// Quad regions whose banks were placed by RAS2025's bank march on its
    /// own harmonic map (v5).
    pub ras_quad_banks: usize,
    /// Quad regions meshed by RAS2025's quad patch (v5), and failures (those
    /// fall back to the elliptic grid).
    pub ras_quad_patches: usize,
    pub ras_quad_patch_failures: usize,
    /// Triangular regions where the RAS2025 paver failed (fallback used).
    pub ras_paver_failures: usize,
    /// Unset arcs re-marched with the RAS2025 global size function.
    pub ras_size_function_arcs: usize,
    /// Cartesian regions meshed by the RAS2025 Cartesian path (v5).
    pub ras_cartesian_regions: usize,
    /// Cartesian regions where the RAS2025 path failed (fallback used).
    pub ras_cartesian_failures: usize,
}

#[derive(Debug, Clone)]
pub struct FaceCentricMesh {
    pub topology: MeshTopology,
    /// Planar region of each real cell (index into `regions`).
    pub cell_region: Vec<usize>,
    pub cell_kind: Vec<CellKind>,
    pub regions: Vec<RegionInfo>,
    pub stats: BuildStats,
    pub quality: quality::Quality,
    /// Controls and execution paths outside the RAS2025 equivalence claim.
    pub equivalence_reasons: Vec<&'static str>,
}

fn type_label(t: RegionType) -> &'static str {
    match t {
        RegionType::Triangular => "triangular",
        RegionType::Cartesian => "cartesian",
        RegionType::Quad => "quad",
        RegionType::Hole => "hole",
    }
}

/// Discretized polyline of a half-edge.
fn he_disc(disc: &[Option<Vec<Point>>], h: HalfEdge) -> Result<Vec<Point>, FcError> {
    let mut p = disc[h / 2]
        .clone()
        .ok_or_else(|| FcError::Internal(format!("arc index {} not discretized", h / 2)))?;
    if h % 2 == 1 {
        p.reverse();
    }
    Ok(p)
}

fn chain_points(disc: &[Option<Vec<Point>>], chain: &[HalfEdge]) -> Result<Vec<Point>, FcError> {
    let mut out: Vec<Point> = Vec::new();
    for &h in chain {
        let p = he_disc(disc, h)?;
        let skip = usize::from(!out.is_empty());
        out.extend_from_slice(&p[skip..]);
    }
    Ok(out)
}

fn ring_points(disc: &[Option<Vec<Point>>], cycle: &[HalfEdge]) -> Result<Vec<Point>, FcError> {
    let mut out: Vec<Point> = Vec::new();
    for &h in cycle {
        let p = he_disc(disc, h)?;
        out.extend_from_slice(&p[..p.len() - 1]);
    }
    Ok(out)
}

/// The four sides (half-edge chains, CCW from corner 0) of a quad region.
fn quad_sides(
    ar: &Arrangement,
    arcs: &[ArcGeom],
    face: usize,
    corners: Option<[usize; 4]>,
    region: usize,
) -> Result<[Vec<HalfEdge>; 4], FcError> {
    let qerr = |d: String| FcError::QuadRegion { region, detail: d };
    let f = &ar.faces[face];
    if !f.holes.is_empty() {
        return Err(qerr(
            "quad regions cannot contain inner boundaries or internal arcs".into(),
        ));
    }
    let cyc = &f.outer_cycle;
    let tails: Vec<usize> = cyc.iter().map(|&h| he_tail(arcs, h)).collect();
    let pos: Vec<usize> = match corners {
        None => {
            if cyc.len() < 4 {
                return Err(qerr(format!(
                    "boundary has {} arcs; quad regions need at least 4",
                    cyc.len()
                )));
            }
            // HEC: with more than 4 arcs, the 4 nodes with the smallest interior
            // angles become the corners (ties: boundary order).
            let mut by_angle: Vec<(f64, usize)> = (0..cyc.len())
                .map(|k| {
                    let prev = he_points(arcs, cyc[(k + cyc.len() - 1) % cyc.len()]);
                    let next = he_points(arcs, cyc[k]);
                    let v = next[0];
                    let p = prev[prev.len() - 2];
                    let q = next[1];
                    let (u, w) = ([q[0] - v[0], q[1] - v[1]], [p[0] - v[0], p[1] - v[1]]);
                    let mut ang = (u[0] * w[1] - u[1] * w[0])
                        .atan2(u[0] * w[0] + u[1] * w[1])
                        .to_degrees();
                    if ang < 0.0 {
                        ang += 360.0;
                    }
                    (ang, k)
                })
                .collect();
            by_angle.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
            let mut pos: Vec<usize> = by_angle[..4].iter().map(|x| x.1).collect();
            pos.sort_unstable();
            pos
        }
        Some(c) => {
            let mut pos = Vec::with_capacity(4);
            for node in c {
                let hits: Vec<usize> = (0..tails.len()).filter(|&k| tails[k] == node).collect();
                if hits.len() != 1 {
                    return Err(qerr(format!(
                        "corner node index {node} appears {} times on the boundary",
                        hits.len()
                    )));
                }
                pos.push(hits[0]);
            }
            let rel: Vec<usize> = pos
                .iter()
                .map(|&p| (p + tails.len() - pos[0]) % tails.len())
                .collect();
            if !(rel[0] < rel[1] && rel[1] < rel[2] && rel[2] < rel[3]) {
                return Err(qerr(
                    "corners are not in counter-clockwise boundary order".into(),
                ));
            }
            pos
        }
    };
    let n = cyc.len();
    let mut sides: [Vec<HalfEdge>; 4] = Default::default();
    for (k, side) in sides.iter_mut().enumerate() {
        let (s, e) = (pos[k], pos[(k + 1) % 4]);
        let mut i = s;
        loop {
            side.push(cyc[i]);
            i = (i + 1) % n;
            if i == e {
                break;
            }
        }
    }
    Ok(sides)
}

/// Face polylines (facepoints plus intermediate arc points) along a chain of
/// half-edges, in chain order.
fn side_face_polylines(
    disc: &[Option<Vec<Point>>],
    disc_interior: &[Vec<Vec<Point>>],
    side: &[HalfEdge],
) -> Result<Vec<Vec<Point>>, FcError> {
    let mut out = Vec::new();
    for &h in side {
        let a = h / 2;
        let d = disc[a]
            .as_ref()
            .ok_or_else(|| FcError::Internal(format!("arc index {a} not discretized")))?;
        let mut faces: Vec<Vec<Point>> = (0..d.len() - 1)
            .map(|i| {
                let mut p = vec![d[i]];
                if let Some(ip) = disc_interior[a].get(i) {
                    p.extend_from_slice(ip);
                }
                p.push(d[i + 1]);
                p
            })
            .collect();
        if h % 2 == 1 {
            faces.reverse();
            for f in &mut faces {
                f.reverse();
            }
        }
        out.extend(faces);
    }
    Ok(out)
}

fn reversed_faces(mut v: Vec<Vec<Point>>) -> Vec<Vec<Point>> {
    v.reverse();
    for f in &mut v {
        f.reverse();
    }
    v
}

/// Size of a region for inherited arc sizes: triangular `max_size`, Cartesian
/// `min(dx, dy)`; none for quad regions and holes.
fn region_size(input: &FaceCentricInput, spec: Option<usize>) -> Option<f64> {
    let r = &input.regions[spec?];
    match r.kind {
        RegionType::Triangular => r.max_size,
        RegionType::Cartesian => r.dx.map(|dx| dx.min(r.dy.unwrap_or(dx))),
        RegionType::Quad | RegionType::Hole => None,
    }
}

/// Region cell size as written to the RAS2025 references (`max_size`, else
/// the default arc spacing).
fn ras_region_size(input: &FaceCentricInput, spec: Option<usize>) -> Option<f64> {
    let r = &input.regions[spec?];
    match r.kind {
        RegionType::Triangular => r.max_size.or(input.options.default_spacing),
        _ => region_size(input, spec),
    }
}

/// Global size function for inherited arc sizes: the faces of arcs with their
/// own spacing or count, each contributing `length + growth * distance`.
/// Searched through a bucket grid, ring by ring, until no farther source can
/// be smaller.
struct SizeSources {
    cell: f64,
    min_len: f64,
    max_len: f64,
    lo: (i64, i64),
    hi: (i64, i64),
    buckets: HashMap<(i64, i64), Vec<usize>>,
    faces: Vec<(Point, Point, f64)>,
    tree: SegTree,
}

impl SizeSources {
    /// `min_i (len_i + g * dist(p, face_i))`, infinite without sources: the
    /// value of [`SizeSources::eval_rings`], found through the segment tree.
    fn eval(&self, p: Point, g: f64) -> f64 {
        if self.faces.is_empty() {
            return f64::INFINITY;
        }
        if !(g >= 0.0 && g.is_finite() && p[0].is_finite() && p[1].is_finite()) {
            return self.eval_rings(p, g);
        }
        self.tree.min(&self.faces, p, g)
    }

    fn new(faces: Vec<(Point, Point, f64)>) -> Self {
        let mut lens: Vec<f64> = faces.iter().map(|f| f.2).collect();
        lens.sort_by(f64::total_cmp);
        let cell = lens.get(lens.len() / 2).copied().unwrap_or(1.0).max(1e-9);
        let min_len = lens.first().copied().unwrap_or(0.0);
        let max_len = lens.last().copied().unwrap_or(0.0);
        let key = |p: Point| ((p[0] / cell).floor() as i64, (p[1] / cell).floor() as i64);
        let mut buckets: HashMap<(i64, i64), Vec<usize>> = HashMap::new();
        let (mut lo, mut hi) = ((i64::MAX, i64::MAX), (i64::MIN, i64::MIN));
        for (i, &(a, b, _)) in faces.iter().enumerate() {
            let m = [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])];
            let k = key(m);
            lo = (lo.0.min(k.0), lo.1.min(k.1));
            hi = (hi.0.max(k.0), hi.1.max(k.1));
            buckets.entry(k).or_default().push(i);
        }
        let tree = SegTree::build(&faces);
        Self {
            cell,
            min_len,
            max_len,
            lo,
            hi,
            buckets,
            faces,
            tree,
        }
    }

    /// `min_i (len_i + g * dist(p, face_i))`, infinite without sources.
    fn eval_rings(&self, p: Point, g: f64) -> f64 {
        if self.faces.is_empty() {
            return f64::INFINITY;
        }
        let c = (
            (p[0] / self.cell).floor() as i64,
            (p[1] / self.cell).floor() as i64,
        );
        let reach = [
            (c.0 - self.lo.0).abs(),
            (self.hi.0 - c.0).abs(),
            (c.1 - self.lo.1).abs(),
            (self.hi.1 - c.1).abs(),
        ]
        .into_iter()
        .max()
        .unwrap_or(0)
            + 1;
        let mut best = f64::INFINITY;
        for r in 0..=reach {
            // Faces are bucketed by midpoint: a face in ring r is at least
            // (r - 1) cells minus half its length away.
            let bound =
                self.min_len + g * ((r - 1) as f64 * self.cell - 0.5 * self.max_len).max(0.0);
            if g > 0.0 && bound >= best {
                break;
            }
            // The border of the square, where there are faces at all.
            let mut visit = |x: i64, y: i64| {
                for &i in self.buckets.get(&(x, y)).into_iter().flatten() {
                    let (a, b, l) = self.faces[i];
                    best = best.min(l + g * predicates::point_segment_distance(p, a, b));
                }
            };
            let (bottom, top) = (c.1 - r, c.1 + r);
            for x in self.lo.0.max(c.0 - r)..=self.hi.0.min(c.0 + r) {
                if (x - c.0).abs() == r {
                    (self.lo.1.max(bottom)..=self.hi.1.min(top)).for_each(|y| visit(x, y));
                } else {
                    for y in [bottom, top] {
                        if (self.lo.1..=self.hi.1).contains(&y) {
                            visit(x, y);
                        }
                    }
                }
            }
        }
        best
    }
}

/// Static k-d tree over size-source faces (by midpoint), each node with the
/// bounding box of its faces and their smallest length.
///
/// A node's bound `min_len + g * dist(p, box)` is at most the computed
/// `len + g * point_segment_distance(p, a, b)` of each face in it, up to the
/// rounding of the projection point; the search prunes a node only when its
/// bound exceeds the current minimum by more than that rounding (a few ulps
/// of the coordinates), so it returns the true minimum over all faces, as the
/// ring search does.
struct SegTree {
    order: Vec<u32>,
    nodes: Vec<SegNode>,
    /// Largest coordinate magnitude of the faces (rounding scale).
    scale: f64,
}

struct SegNode {
    lo: Point,
    hi: Point,
    min_len: f64,
    start: u32,
    end: u32,
    left: u32,
    right: u32,
}

const SEG_LEAF: usize = 8;

impl SegTree {
    fn build(faces: &[(Point, Point, f64)]) -> Self {
        let scale = faces
            .iter()
            .flat_map(|f| [f.0[0], f.0[1], f.1[0], f.1[1]])
            .fold(0.0f64, |m, v| m.max(v.abs()));
        let mut tree = SegTree {
            order: (0..faces.len() as u32).collect(),
            nodes: Vec::with_capacity(2 * faces.len() / SEG_LEAF + 1),
            scale,
        };
        if !faces.is_empty() {
            tree.node(faces, 0, faces.len());
        }
        tree
    }

    fn node(&mut self, f: &[(Point, Point, f64)], start: usize, end: usize) -> u32 {
        let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
        let mut min_len = f64::INFINITY;
        for &i in &self.order[start..end] {
            let (a, b, l) = f[i as usize];
            for k in 0..2 {
                lo[k] = lo[k].min(a[k]).min(b[k]);
                hi[k] = hi[k].max(a[k]).max(b[k]);
            }
            if l < min_len {
                min_len = l;
            }
        }
        let id = self.nodes.len() as u32;
        self.nodes.push(SegNode {
            lo,
            hi,
            min_len,
            start: start as u32,
            end: end as u32,
            left: u32::MAX,
            right: u32::MAX,
        });
        if end - start > SEG_LEAF && (hi[0] > lo[0] || hi[1] > lo[1]) {
            let k = if hi[0] - lo[0] >= hi[1] - lo[1] { 0 } else { 1 };
            let mid = start + (end - start) / 2;
            let m = |i: u32| 0.5 * (f[i as usize].0[k] + f[i as usize].1[k]);
            self.order[start..end]
                .select_nth_unstable_by(mid - start, |&x, &y| m(x).total_cmp(&m(y)));
            let l = self.node(f, start, mid);
            let r = self.node(f, mid, end);
            self.nodes[id as usize].left = l;
            self.nodes[id as usize].right = r;
        }
        id
    }

    fn bound(n: &SegNode, p: Point, g: f64) -> f64 {
        let dx = (n.lo[0] - p[0]).max(p[0] - n.hi[0]).max(0.0);
        let dy = (n.lo[1] - p[1]).max(p[1] - n.hi[1]).max(0.0);
        n.min_len + g * dx.hypot(dy)
    }

    fn min(&self, f: &[(Point, Point, f64)], p: Point, g: f64) -> f64 {
        // Projection rounding: far below any face length or distance.
        let slack = g * 1e-9 * (self.scale.max(p[0].abs()).max(p[1].abs()) + 1.0);
        let mut best = f64::INFINITY;
        let mut stack: Vec<u32> = vec![0];
        while let Some(id) = stack.pop() {
            let n = &self.nodes[id as usize];
            let b = Self::bound(n, p, g);
            if b - (b.abs() * 1e-12 + slack) >= best {
                continue;
            }
            if n.left == u32::MAX {
                for &i in &self.order[n.start as usize..n.end as usize] {
                    let (a, c, l) = f[i as usize];
                    let d = predicates::point_segment_distance(p, a, c);
                    best = best.min(l + g * d);
                }
                continue;
            }
            let (l, r) = (&self.nodes[n.left as usize], &self.nodes[n.right as usize]);
            if Self::bound(l, p, g) <= Self::bound(r, p, g) {
                stack.push(n.right);
                stack.push(n.left);
            } else {
                stack.push(n.left);
                stack.push(n.right);
            }
        }
        best
    }
}

/// Plan arcs that have neither spacing nor count (and no default spacing),
/// RAS2025 "Unset" arcs (observed rule, exact on the reference set): a global
/// size function `h(x) = min(cap, min_i (len_i + g * dist(x, face_i)))` over
/// the faces of the arcs with their own spacing or count, capped by the
/// adjacent region size (`max_size`, or `min(dx, dy)`), with `g` the adjacent
/// region growth (stretch rate). Each unsized arc is then marched from its
/// start node ([`discretize::march`], RAS2025's arithmetic). Planned arcs get
/// an exact `count`; the returned discretizations are their facepoints.
fn plan_inherited_sizes(
    input: &FaceCentricInput,
    ar: &Arrangement,
    arcs: &[ArcGeom],
    face_type: &[RegionType],
    face_spec: &[Option<usize>],
    ctl: &mut [ArcControls],
) -> Result<Vec<Option<discretize::Discretization>>, FcError> {
    let o = &input.options;
    let unset: Vec<bool> = input
        .arcs
        .iter()
        .map(|a| a.spacing.is_none() && a.count.is_none() && o.default_spacing.is_none())
        .collect();
    let mut planned: Vec<Option<discretize::Discretization>> = vec![None; arcs.len()];
    if !unset.iter().any(|&u| u) {
        return Ok(planned);
    }
    let adjacent = |a: usize| [ar.he_face[2 * a], ar.he_face[2 * a + 1]];
    let cap_of = |a: usize| -> f64 {
        adjacent(a)
            .into_iter()
            .flatten()
            .filter(|&f| face_type[f] != RegionType::Hole)
            .filter_map(|f| region_size(input, face_spec[f]))
            .fold(f64::INFINITY, f64::min)
    };
    let growth_of = |a: usize| -> f64 {
        adjacent(a)
            .into_iter()
            .flatten()
            .map(|f| {
                face_spec[f]
                    .and_then(|ri| input.regions[ri].growth)
                    .unwrap_or(o.growth)
            })
            .fold(f64::INFINITY, f64::min)
            .min(1e3)
    };
    let mut faces: Vec<(Point, Point, f64)> = Vec::new();
    for (a, g) in arcs.iter().enumerate() {
        if unset[a] {
            continue;
        }
        let d = discretize::discretize(g, &ctl[a], o.max_points)?;
        faces.extend(
            d.points
                .windows(2)
                .map(|w| (w[0], w[1], geom::distance(w[0], w[1]))),
        );
        if faces.len() > o.max_points {
            return Err(FcError::Budget {
                what: "arc faces",
                limit: o.max_points,
            });
        }
    }
    let sources = SizeSources::new(faces);
    for (a, g) in arcs.iter().enumerate() {
        if !unset[a] {
            continue;
        }
        // RAS2025 stores region sizes and stretch rates as float32.
        let cap = as_f32(cap_of(a));
        let gr = as_f32(growth_of(a));
        let len = arc_length(&g.points);
        let svx = {
            let mut v = vec![0.0];
            for w in g.points.windows(2) {
                v.push(v[v.len() - 1] + discretize::ras_dist(w[0], w[1]));
            }
            v
        };
        let h =
            |s: f64| cap.min(sources.eval(discretize::point_at_distance(&g.points, &svx, s), gr));
        if !h(0.0).is_finite() {
            return Err(FcError::InvalidArcControl {
                arc: g.id,
                detail: "no size to inherit: no sized arc or region size reaches this arc".into(),
            });
        }
        let (points, pos) = discretize::march(&g.points, h, g.is_closed(), o.max_points)?;
        let n = points.len() - 1;
        ctl[a].count = Some(u32::try_from(n).map_err(|_| FcError::Budget {
            what: "arc faces",
            limit: u32::MAX as usize,
        })?);
        ctl[a].spacing = len / n as f64;
        planned[a] = Some(discretize::with_points(
            g,
            &svx,
            points,
            pos,
            ctl[a].follow_exactly,
        )?);
    }
    Ok(planned)
}

/// RAS2025 per-arc discretization options, with the defaults of
/// `options.arc_rules` for options the arc does not set. RAS2025 stores the
/// magnetism and the area weight as float32.
fn arc_line_opts(input: &FaceCentricInput, a: &input::ArcSpec) -> discretize::LineOpts {
    let ras = input.options.arc_rules == input::ArcRules::Ras2025;
    discretize::LineOpts {
        straight: a.distance_straight_line.unwrap_or(ras),
        magnetism: as_f32(a.magnetism.unwrap_or(if ras { 0.1 } else { 0.0 })),
        area_weight: as_f32(a.area_weight.unwrap_or(0.0)),
    }
}

/// Whether an arc is discretized from the global size function (RAS2025
/// "Floating"): arcs without a size, and sized arcs set to floating.
fn is_floating(input: &FaceCentricInput, a: usize, unset: &[bool]) -> bool {
    unset[a] || input.arcs[a].constrain_stretching == Some(input::ConstrainStretching::Floating)
}

/// A value rounded through float32, as RAS2025 stores conceptual-mesh sizes.
fn as_f32(v: f64) -> f64 {
    v as f32 as f64
}

fn arc_length(points: &[Point]) -> f64 {
    points.windows(2).map(|w| geom::distance(w[0], w[1])).sum()
}

/// Fine-grid subdivisions per quad-region cell (curvilinear faces carry
/// `QUAD_REFINE - 1` intermediate points).
const QUAD_REFINE: usize = 4;

/// Lattice seeds keep this fraction of the lattice spacing from region boundaries.
const LATTICE_GAP: f64 = 0.6;
/// Size ratio between consecutive seed lattices (graded zones).
const LATTICE_RATIO: f64 = 1.2;
/// At most this many lattice levels per region.
const LATTICE_MAX_LEVELS: usize = 24;
/// A seed keeps at least this fraction of the local size from accepted seeds.
const LATTICE_SEED_GAP: f64 = 0.7;
/// Size-function gradient of triangular regions over the region stretch rate.
/// RAS2025 paves graded zones in rows that each grow by the stretch rate, and
/// rows are about `sqrt(3) / 2` of a size apart, so its size grows faster
/// with distance than the stretch rate (at least `2 / sqrt(3)` times). The
/// value is calibrated on the RAS2025 0.1.0.5048 graded references (cell
/// counts within -4% to +13% over eleven cases, from +11% to +33% at 1.0).
const PAVING_GROWTH_FACTOR: f64 = 1.3;
/// Relative tolerance under which two anchor-candidate faces count as equal.
const ANCHOR_FACE_TOL: f64 = 1e-6;
/// Front apexes keep at least this fraction of their face length from the boundary.
const APEX_GAP: f64 = 0.5;

/// Anchor point and edge direction of the seed lattice of a triangular region.
/// RAS2025 grows its equilateral lattice from one arc of the region (observed
/// on build 0.1.0.5048: the lattice is aligned with that arc and passes
/// through its facepoints). Among the arcs at the topmost node of the outer
/// boundary, the arc with the longest mean face is taken (relative
/// tolerance 1e-6), then the longest arc, then the arc whose own direction at
/// that node is closest to straight down, then the lowest arc index. This
/// matches the rectangle (50 ft faces over 48.67 ft), the triangle (49.93 over
/// 49.57), the channel floodplains (40 ft faces over a 25 ft bank; the long
/// outer arc over the short end arcs), the rotated, reversed and node-order
/// squares and the square at region size 50. Between exactly
/// equal faces RAS2025 also depends on the region size (the square at sizes 25
/// and 100 anchors on its top arc), which is not reproduced.
fn lattice_anchor(
    ar: &Arrangement,
    disc: &[Option<Vec<Point>>],
    f: usize,
) -> Option<(Point, Point)> {
    let cycle = &ar.faces[f].outer_cycle;
    let ends = |a: usize| -> Option<[Point; 2]> {
        let d = disc[a].as_ref()?;
        Some([d[0], d[d.len() - 1]])
    };
    let top = cycle
        .iter()
        .filter_map(|&h| ends(h / 2))
        .flatten()
        .map(|p| p[1])
        .fold(f64::NEG_INFINITY, f64::max);
    let mut best: Option<(f64, f64, f64, usize, Point, Point)> = None;
    for &h in cycle {
        let a = h / 2;
        let Some(d) = disc[a].as_ref() else { continue };
        let n = d.len();
        let len = arc_length(d);
        for (node, seg) in [(d[0], (d[0], d[1])), (d[n - 1], (d[n - 2], d[n - 1]))] {
            if node[1] != top {
                continue;
            }
            let ls = geom::distance(seg.0, seg.1);
            if ls.is_nan() || ls <= 0.0 {
                continue;
            }
            let dir = [(seg.1[0] - seg.0[0]) / ls, (seg.1[1] - seg.0[1]) / ls];
            let l = len / (n - 1) as f64;
            let better = match &best {
                None => true,
                Some((bl, blen, bd, ba, _, _)) => {
                    if (l - bl).abs() > ANCHOR_FACE_TOL * bl.max(l) {
                        l > *bl
                    } else if (len - blen).abs() > ANCHOR_FACE_TOL * blen.max(len) {
                        len > *blen
                    } else if (-dir[1] - bd).abs() > 1e-12 {
                        -dir[1] > *bd
                    } else {
                        a < *ba
                    }
                }
            };
            if better {
                best = Some((l, len, -dir[1], a, node, dir));
            }
        }
    }
    best.map(|(_, _, _, _, p, d)| (p, d))
}

/// Global coordinates of a half-edge's facepoints.
fn he_exact(exact: &[Option<Vec<Point>>], h: HalfEdge) -> Option<Vec<Point>> {
    let mut p = exact[h / 2].clone()?;
    if h % 2 == 1 {
        p.reverse();
    }
    Some(p)
}

/// RAS2025's global size function over the conceptual mesh, when the mesh is
/// one RAS2025's triangle path reproduces (v4): only triangular regions and
/// holes, every triangular region with a size, every needed arc discretized
/// in input coordinates.
#[allow(clippy::too_many_arguments)]
fn ras_size_function(
    input: &FaceCentricInput,
    ar: &Arrangement,
    arcs_g: &[ArcGeom],
    face_type: &[RegionType],
    face_spec: &[Option<usize>],
    unset: &[bool],
    ctl: &[ArcControls],
    exact: &[Option<Vec<Point>>],
    inferred: &[Option<ras::sizefn::ArcSize>],
) -> Option<ras::sizefn::SizeFunction> {
    use ras::sizefn::{ArcSize, CellKind, SfArc, SfRegion};
    let o = &input.options;
    let mut regions = Vec::with_capacity(face_type.len());
    for (f, t) in face_type.iter().enumerate() {
        let kind = match t {
            RegionType::Triangular => CellKind::Triangle,
            RegionType::Cartesian => CellKind::Cartesian,
            RegionType::Quad => CellKind::Quad,
            RegionType::Hole => CellKind::Empty,
        };
        let spec = face_spec[f].map(|ri| &input.regions[ri]);
        let (size, secondary) = match kind {
            CellKind::Triangle => {
                let s = ras_region_size(input, face_spec[f])? as f32;
                (s, s)
            }
            CellKind::Cartesian => {
                let dx = spec.and_then(|r| r.dx).unwrap_or(f64::NAN) as f32;
                (dx, spec.and_then(|r| r.dy).map_or(dx, |d| d as f32))
            }
            _ => (f32::NAN, f32::NAN),
        };
        // RAS2025 references store the region growth (or the global one).
        let growth = spec.and_then(|r| r.growth).unwrap_or(o.growth) as f32;
        let stretch = if growth.is_nan() || growth < 0.0 {
            if kind == CellKind::Triangle { 0.3 } else { 0.0 }
        } else {
            growth
        };
        // RAS2025 infers a quad region's nominal size from its sides: the
        // total length of the discretized sides over their face count, or a
        // quarter of the raw ring length when none is discretized (v5).
        let nominal = if kind == CellKind::Quad {
            let (mut raw, mut len, mut segs) = (0.0, 0.0, 0usize);
            let face = &ar.faces[f];
            for cyc in std::iter::once(&face.outer_cycle).chain(&face.hole_cycles) {
                for &h in cyc {
                    let a = h / 2;
                    match &exact[a] {
                        Some(pts) if pts.len() > 1 => {
                            len += pts
                                .windows(2)
                                .map(|w| ras::tin::dist(w[0], w[1]))
                                .sum::<f64>();
                            segs += pts.len() - 1;
                        }
                        _ => {
                            raw += arcs_g[a]
                                .points
                                .windows(2)
                                .map(|w| ras::tin::dist(w[0], w[1]))
                                .sum::<f64>()
                        }
                    }
                }
            }
            if segs > 0 {
                len / segs as f64
            } else {
                raw / 4.0
            }
        } else {
            f64::NAN
        };
        regions.push(SfRegion {
            kind,
            size,
            secondary,
            stretch,
            nominal,
        });
    }
    let mut arcs = Vec::with_capacity(arcs_g.len());
    for (a, g) in arcs_g.iter().enumerate() {
        let cells = [ar.he_face[2 * a], ar.he_face[2 * a + 1]];
        let meshed = cells
            .iter()
            .flatten()
            .any(|&f| face_type[f] == RegionType::Triangular);
        if meshed && !unset[a] && exact[a].is_none() {
            return None;
        }
        let size = if unset[a] {
            inferred[a].unwrap_or(ArcSize::Unset)
        } else if let Some(n) = ctl[a].count.filter(|_| input.arcs[a].count.is_some()) {
            // A sized arc keeps its own rule even where a quad region's
            // count matching or bank march fixed its face count (v5).
            ArcSize::Count {
                faces: n as usize,
                bias: ctl[a].bias,
            }
        } else {
            ArcSize::Constant {
                h: ctl[a].spacing,
                bias: ctl[a].bias,
            }
        };
        arcs.push(SfArc {
            from: g.from,
            to: g.to,
            line: g.points.clone(),
            cells,
            size,
            constrained: !is_floating(input, a, unset),
        });
    }
    let nodes: Vec<Point> = input.nodes.iter().map(|n| [n.x, n.y]).collect();
    let mut next_in_cell = HashMap::new();
    for face in &ar.faces {
        for cyc in std::iter::once(&face.outer_cycle).chain(&face.hole_cycles) {
            for (k, &h) in cyc.iter().enumerate() {
                let n = cyc[(k + 1) % cyc.len()];
                next_in_cell.insert((h / 2, h % 2), (n / 2, n % 2));
            }
        }
    }
    ras::sizefn::SizeFunction::build(&nodes, &arcs, &regions, &next_in_cell).ok()
}

/// A triangular region paved by the RAS2025 paver (input coordinates).
struct PavedRegion {
    /// TIN points before post-processing (indexes `0..8` are the octagon).
    original: Vec<Point>,
    /// Final point positions (after the recipe, if any).
    points: Vec<Point>,
    /// First paver-inserted point.
    first_new: usize,
    /// Final cells as rings of TIN point indexes.
    cells: Vec<Vec<usize>>,
}

/// Whether `recipe` is RAS2025's default recipe.
fn is_default_recipe(recipe: &str) -> bool {
    let r: String = recipe.chars().filter(|c| !c.is_whitespace()).collect();
    r.eq_ignore_ascii_case("Default()")
}

/// Arc polyline in input coordinates (start node, vertices, end node).
fn arc_line(input: &FaceCentricInput, a: usize) -> Vec<Point> {
    let arc = &input.arcs[a];
    let node = |id: u32| {
        input
            .nodes
            .iter()
            .find(|n| n.id == id)
            .map_or([f64::NAN, f64::NAN], |n| [n.x, n.y])
    };
    let mut v = vec![node(arc.from)];
    v.extend(arc.vertices.iter().copied());
    v.push(node(arc.to));
    v
}

/// Rings of triangular planar face `f` in RAS2025's convention (v4): the
/// outer ring clockwise (the region's counter-clockwise boundary reversed, so
/// the meshed side is on the right), starting where RAS2025's cell ring
/// starts (its lowest-index arc); then islands counter-clockwise, largest
/// first, each starting at its lowest-index arc. Arcs with the region on both
/// sides (breaklines, bridges to a hole) are not ring arcs, so a hole tied to
/// the boundary by a bridge is an island like a free one. Also returns the
/// outer ring's half-edges and the island arcs in RAS2025's order.
#[allow(clippy::type_complexity)]
fn ras_rings(
    ar: &Arrangement,
    exact: &[Option<Vec<Point>>],
    f: usize,
) -> Result<(Vec<Vec<Point>>, Vec<HalfEdge>, Vec<usize>), String> {
    let face = &ar.faces[f];
    let pts_of = |h: HalfEdge| he_exact(exact, h).ok_or("arc without exact facepoints");
    let key = |p: Point| (p[0].to_bits(), p[1].to_bits());
    // Split the outer cycle at bridge arcs into closed cycles.
    let n = face.outer_cycle.len();
    let is_bridge = |h: HalfEdge| ar.he_face[h ^ 1] == Some(f);
    let first_bridge = (0..n).find(|&k| is_bridge(face.outer_cycle[k]));
    let mut pieces: Vec<Vec<HalfEdge>> = Vec::new();
    match first_bridge {
        None => pieces.push(face.outer_cycle.clone()),
        Some(k0) => {
            let mut cur: Vec<HalfEdge> = Vec::new();
            for i in 1..=n {
                let h = face.outer_cycle[(k0 + i) % n];
                if is_bridge(h) {
                    if !cur.is_empty() {
                        pieces.push(std::mem::take(&mut cur));
                    }
                } else {
                    cur.push(h);
                }
            }
            if !cur.is_empty() {
                pieces.push(cur);
            }
        }
    }
    let ends = |piece: &[HalfEdge]| -> Result<((u64, u64), (u64, u64)), String> {
        let a = pts_of(piece[0])?;
        let b = pts_of(piece[piece.len() - 1])?;
        Ok((key(a[0]), key(b[b.len() - 1])))
    };
    let mut cycles: Vec<Vec<HalfEdge>> = Vec::new();
    let mut used = vec![false; pieces.len()];
    for i in 0..pieces.len() {
        if used[i] {
            continue;
        }
        used[i] = true;
        let mut cyc = pieces[i].clone();
        let (start, mut end) = ends(&cyc)?;
        while end != start {
            let Some(j) =
                (0..pieces.len()).find(|&j| !used[j] && ends(&pieces[j]).is_ok_and(|e| e.0 == end))
            else {
                return Err("region ring does not close".into());
            };
            used[j] = true;
            cyc.extend(pieces[j].iter().copied());
            end = ends(&pieces[j])?.1;
        }
        cycles.push(cyc);
    }
    let ring_points = |cyc: &[HalfEdge]| -> Result<Vec<Point>, String> {
        let mut l: Vec<Point> = Vec::new();
        for &h in cyc {
            let seq = pts_of(h)?;
            if !l.is_empty() {
                l.pop();
            }
            l.extend(seq);
        }
        l.pop();
        Ok(l)
    };
    let mut outer: Option<(f64, Vec<HalfEdge>)> = None;
    let mut island_cycles: Vec<Vec<HalfEdge>> = face.hole_cycles.clone();
    for cyc in cycles {
        let area = geom::signed_area(&ring_points(&cyc)?);
        if area > 0.0 && outer.as_ref().is_none_or(|o| area > o.0) {
            if let Some((_, old)) = outer.take() {
                island_cycles.push(old);
            }
            outer = Some((area, cyc));
        } else {
            island_cycles.push(cyc);
        }
    }
    let (_, mut ring_hes) = outer.ok_or("region without an outer ring")?;
    let lowest = |cyc: &[HalfEdge]| {
        (0..cyc.len())
            .min_by_key(|&k| (cyc[k] / 2, cyc[k] % 2))
            .unwrap_or(0)
    };
    let k = lowest(&ring_hes);
    ring_hes.rotate_left(k);
    let mut l = ring_points(&ring_hes)?;
    l.reverse();
    let mut rings = vec![l];
    // Islands, largest first.
    let mut islands: Vec<(f64, Vec<HalfEdge>)> = Vec::new();
    for mut cyc in island_cycles {
        let k = lowest(&cyc);
        cyc.rotate_left(k);
        let area = geom::signed_area(&ring_points(&cyc)?).abs();
        islands.push((area, cyc));
    }
    islands.sort_by(|a, b| b.0.total_cmp(&a.0));
    let mut island_arcs = Vec::new();
    for (_, cyc) in &islands {
        let mut pts: Vec<Point> = Vec::new();
        for &h in cyc {
            let seq = pts_of(h)?;
            pts.extend_from_slice(&seq[1..]);
            if !island_arcs.contains(&(h / 2)) {
                island_arcs.push(h / 2);
            }
        }
        pts.reverse();
        rings.push(pts);
    }
    Ok((rings, ring_hes, island_arcs))
}

/// Pave triangular planar face `f` with the RAS2025 paver, and apply
/// RAS2025's `Default()` recipe when requested.
#[allow(clippy::too_many_arguments)]
fn ras_pave_face(
    input: &FaceCentricInput,
    ar: &Arrangement,
    face_spec: &[Option<usize>],
    exact: &[Option<Vec<Point>>],
    f: usize,
    sf: &ras::sizefn::SizeFunction,
    face_type: &[RegionType],
    unset: &[bool],
) -> Result<PavedRegion, String> {
    let o = &input.options;
    let (rings, ring_hes, island_arcs) = ras_rings(ar, exact, f)?;
    let breakline_arcs: Vec<usize> = (0..exact.len())
        .filter(|&a| ar.he_face[2 * a] == Some(f) && ar.he_face[2 * a + 1] == Some(f))
        .collect();
    let breaklines: Vec<Vec<Point>> = breakline_arcs
        .iter()
        .map(|&a| exact[a].clone().ok_or("breakline without exact facepoints"))
        .collect::<Result<_, _>>()?;
    let has_size = ras_region_size(input, face_spec[f]).is_some_and(|s| s > 0.0);
    let growth = face_spec[f]
        .and_then(|ri| input.regions[ri].growth)
        .unwrap_or(o.growth) as f32;
    let stretch = if !has_size {
        0.0
    } else if growth.is_nan() || growth < 0.0 {
        0.3
    } else {
        growth
    };
    let mut paver = ras::paver::Paver::new(&rings, &breaklines, stretch, sf)?;
    paver.run()?;
    let original = paver.tin.pts.clone();
    let first_new = paver.boundary_points;
    if !is_default_recipe(&o.recipe) {
        let cells = paver.triangles().into_iter().map(|t| t.to_vec()).collect();
        return Ok(PavedRegion {
            points: original.clone(),
            original,
            first_new,
            cells,
        });
    }
    // Constraints in RAS2025 order: ring arcs, islands, breaklines.
    // Constrained arcs are fixed; floating ones (unsized, or set to
    // floating) slide on the domain boundary, along a breakline or next to a
    // hole.
    let slides = |a: usize| -> bool {
        if !is_floating(input, a, unset) {
            return false;
        }
        let (l, r) = (ar.he_face[2 * a], ar.he_face[2 * a + 1]);
        let empty = |x: Option<usize>| x.is_some_and(|g| face_type[g] == RegionType::Hole);
        l.is_none() || r.is_none() || l == r || empty(l) || empty(r)
    };
    let order: Vec<usize> = ring_hes
        .iter()
        .map(|h| h / 2)
        .chain(island_arcs.iter().copied())
        .chain(breakline_arcs.iter().copied())
        .collect();
    let arcs: Vec<ras::recipe::ArcConstraint> = order
        .iter()
        .map(|&a| {
            Ok(ras::recipe::ArcConstraint {
                nodes: exact[a].clone().ok_or("arc without exact facepoints")?,
                line: arc_line(input, a),
                slide: slides(a),
            })
        })
        .collect::<Result<_, String>>()?;
    let mut sm = ras::recipe::EditMesh::from_tin(&paver.tin, &arcs, sf)?;
    sm.default_recipe()?;
    Ok(PavedRegion {
        points: sm.pts.clone(),
        original,
        first_new,
        cells: sm.cells(),
    })
}

/// The RAS2025 Cartesian path's view of Cartesian planar face `f` (v5):
/// the region's ring half-edges in RAS2025's cell order (starting at the
/// lowest-index arc), its islands (largest first) and breaklines, each arc
/// with its raw polyline and current facepoints in input coordinates.
#[allow(clippy::too_many_arguments)]
fn ras_cartesian_input(
    input: &FaceCentricInput,
    ar: &Arrangement,
    arcs_g: &[ArcGeom],
    exact: &[Option<Vec<Point>>],
    unset: &[bool],
    ctl: &[ArcControls],
    face_spec: &[Option<usize>],
    f: usize,
) -> Result<ras::cartesian::CartInput, String> {
    let spec = &input.regions[face_spec[f].ok_or("Cartesian face without a region")?];
    let face = &ar.faces[f];
    let both = |h: HalfEdge| ar.he_face[h] == Some(f) && ar.he_face[h ^ 1] == Some(f);
    let to_he = |h: HalfEdge| -> ras::cartesian::RingHe { (h / 2, h % 2 == 1) };
    let lowest = |cyc: &mut Vec<HalfEdge>| {
        let k = (0..cyc.len())
            .min_by_key(|&k| (cyc[k] / 2, cyc[k] % 2))
            .unwrap_or(0);
        cyc.rotate_left(k);
    };
    if face.outer_cycle.iter().any(|&h| both(h)) {
        return Err("Cartesian region with bridge arcs".into());
    }
    let mut outer: Vec<HalfEdge> = face.outer_cycle.clone();
    if outer.is_empty() {
        return Err("Cartesian region without an outer ring".into());
    }
    lowest(&mut outer);
    let ring_area = |cyc: &[HalfEdge]| -> f64 {
        let mut pts: Vec<Point> = Vec::new();
        for &h in cyc {
            let mut p = arcs_g[h / 2].points.clone();
            if h % 2 == 1 {
                p.reverse();
            }
            pts.extend_from_slice(&p[1..]);
        }
        geom::signed_area(&pts).abs()
    };
    let mut islands: Vec<(f64, Vec<HalfEdge>)> = Vec::new();
    for cyc in &face.hole_cycles {
        if cyc.iter().any(|&h| both(h)) {
            return Err("Cartesian region with a bridged island".into());
        }
        let mut c = cyc.clone();
        lowest(&mut c);
        islands.push((ring_area(&c), c));
    }
    islands.sort_by(|a, b| b.0.total_cmp(&a.0));
    let breaklines: Vec<usize> = (0..arcs_g.len())
        .filter(|&a| ar.he_face[2 * a] == Some(f) && ar.he_face[2 * a + 1] == Some(f))
        .collect();
    // RAS2025 keeps no polyline corners as facepoints: a sized arc the region
    // owns is discretized without corner retention unless the input asks
    // for it.
    let owned = |a: usize| {
        [ar.he_face[2 * a], ar.he_face[2 * a + 1]]
            .iter()
            .all(|x| x.is_none() || *x == Some(f))
    };
    let nodes_of = |a: usize| -> Vec<Point> {
        let base = exact[a].clone().unwrap_or_default();
        if unset[a] || !owned(a) || input.arcs[a].corner_angle_deg.is_some() || base.is_empty() {
            return base;
        }
        let c = ArcControls {
            corner_angle_deg: 180.0,
            ..ctl[a].clone()
        };
        discretize::discretize(&arcs_g[a], &c, input.options.max_points)
            .map(|d| d.points)
            .unwrap_or(base)
    };
    let arcs = (0..arcs_g.len())
        .map(|a| ras::cartesian::CartArc {
            raw: arcs_g[a].points.clone(),
            nodes: nodes_of(a),
            exterior: ar.he_face[2 * a].is_none() || ar.he_face[2 * a + 1].is_none(),
            fixed: !unset[a],
            size: (!unset[a] && ctl[a].count.is_none() && ctl[a].bias == 1.0)
                .then_some(ctl[a].spacing as f32),
        })
        .collect::<Vec<_>>();
    for h in outer.iter().chain(islands.iter().flat_map(|i| i.1.iter())) {
        if arcs[h / 2].nodes.len() < 2 {
            return Err("Cartesian ring arc without facepoints".into());
        }
    }
    let growth = spec.growth.unwrap_or(input.options.growth) as f32;
    let dx = spec.dx.ok_or("Cartesian region without dx")? as f32;
    Ok(ras::cartesian::CartInput {
        arcs,
        outer: outer.iter().map(|&h| to_he(h)).collect(),
        islands: islands
            .iter()
            .map(|i| i.1.iter().map(|&h| to_he(h)).collect())
            .collect(),
        breaklines,
        u: dx,
        v: spec.dy.map_or(dx, |d| d as f32),
        rotation_deg: spec.rotation_deg.unwrap_or(0.0),
        stretch: if growth.is_nan() || growth < 0.0 {
            0.0
        } else {
            growth
        },
    })
}

/// Name given to region entries created for unseeded regions whose size is
/// inferred.
const INFERRED: &str = "(inferred size)";

/// RAS2025's cell-size inference ([`ras::infer`]) for meshes without quad
/// regions, when an arc or a triangular region has no size. Returns an input
/// copy whose blank triangular regions carry their inferred size as
/// `max_size` (unseeded ones get a region entry), and per arc the inferred
/// size of blank arcs.
#[allow(clippy::type_complexity)]
fn infer_sizes(
    input: &FaceCentricInput,
    ar: &Arrangement,
    arcs_g: &[ArcGeom],
    face_type: &[RegionType],
    face_spec: &mut [Option<usize>],
) -> Result<
    (
        Option<FaceCentricInput>,
        Vec<Option<ras::sizefn::ArcSize>>,
        usize,
    ),
    FcError,
> {
    use ras::infer::{IArc, IRegion};
    use ras::sizefn::{ArcSize, CellKind};
    let o = &input.options;
    let n = arcs_g.len();
    let none = || Ok((None, vec![None; n], 0));
    let unset_arc = |a: &input::ArcSpec| {
        a.spacing.is_none() && a.count.is_none() && o.default_spacing.is_none()
    };
    // A triangular region without `max_size` when no `default_spacing`
    // gives it one (unseeded regions included).
    let blank_region = |f: usize| {
        face_type[f] == RegionType::Triangular
            && o.default_spacing.is_none()
            && face_spec[f].is_none_or(|ri| input.regions[ri].max_size.is_none())
    };
    let any_blank_arc = input.arcs.iter().any(unset_arc);
    let any_blank_region = (0..face_type.len()).any(blank_region);
    if !any_blank_arc && !any_blank_region {
        return none();
    }
    let arcs: Vec<IArc> = input
        .arcs
        .iter()
        .zip(arcs_g)
        .enumerate()
        .map(|(a, (spec, g))| IArc {
            from: g.from,
            to: g.to,
            line: g.points.clone(),
            cells: [ar.he_face[2 * a], ar.he_face[2 * a + 1]],
            size: if unset_arc(spec) {
                ArcSize::Unset
            } else if let Some(c) = spec.count {
                ArcSize::Count {
                    faces: c as usize,
                    bias: spec.bias.map_or(1.0, as_f32),
                }
            } else {
                ArcSize::Constant {
                    h: spec.spacing.or(o.default_spacing).map_or(f64::NAN, as_f32),
                    bias: spec.bias.map_or(1.0, as_f32),
                }
            },
        })
        .collect();
    let regions: Vec<IRegion> = ar
        .faces
        .iter()
        .enumerate()
        .map(|(f, face)| {
            let spec = face_spec[f].map(|ri| &input.regions[ri]);
            let (kind, size) = match face_type[f] {
                RegionType::Triangular => (
                    CellKind::Triangle,
                    ras_region_size(input, face_spec[f]).map_or(f32::NAN, |s| s as f32),
                ),
                RegionType::Cartesian => (
                    CellKind::Cartesian,
                    spec.and_then(|r| r.dx).map_or(f32::NAN, |d| d as f32),
                ),
                RegionType::Quad => (
                    CellKind::Quad,
                    spec.and_then(|r| r.max_size).map_or(f32::NAN, |s| s as f32),
                ),
                RegionType::Hole => (CellKind::Empty, f32::NAN),
            };
            let secondary = match face_type[f] {
                RegionType::Quad => spec
                    .and_then(|r| r.dy.or(r.max_size))
                    .map_or(f32::NAN, |s| s as f32),
                _ => f32::NAN,
            };
            // Quad sides in ring order, as the quad mesher splits them.
            let sides = (face_type[f] == RegionType::Quad)
                .then(|| {
                    let ri = face_spec[f]?;
                    let corners = input.regions[ri].corners.as_ref().map(|c| {
                        let idx = |id: u32| {
                            input
                                .nodes
                                .iter()
                                .position(|n| n.id == id)
                                .unwrap_or(usize::MAX)
                        };
                        [idx(c[0]), idx(c[1]), idx(c[2]), idx(c[3])]
                    });
                    let s = quad_sides(ar, arcs_g, f, corners, ri).ok()?;
                    Some(s.map(|v| v.iter().map(|&h| (h / 2, h % 2)).collect::<Vec<_>>()))
                })
                .flatten();
            let he = |h: HalfEdge| (h / 2, h % 2);
            let mut inner: Vec<usize> = face.hole_cycles.iter().flatten().map(|&h| h / 2).collect();
            inner.extend(
                (0..n)
                    .filter(|&a| ar.he_face[2 * a] == Some(f) && ar.he_face[2 * a + 1] == Some(f)),
            );
            inner.sort_unstable();
            inner.dedup();
            IRegion {
                kind,
                size,
                ring: face.outer_cycle.iter().map(|&h| he(h)).collect(),
                inner,
                area: face.outer_area,
                secondary,
                sides,
            }
        })
        .collect();
    let nodes: Vec<Point> = input.nodes.iter().map(|n| [n.x, n.y]).collect();
    // Without any size (RAS2025: "No cell sizes are set") the v4 rules report
    // their own typed error for the arc or region concerned.
    let Ok(inf) = ras::infer::infer(&nodes, &arcs, &regions) else {
        return none();
    };
    // Blank arcs of quad regions: RAS2025 gives them a constant size with
    // bias ("SetSizes"), which the quad mesher then uses like a user size.
    let quad_side = |a: usize| {
        [ar.he_face[2 * a], ar.he_face[2 * a + 1]]
            .into_iter()
            .flatten()
            .any(|g| face_type[g] == RegionType::Quad)
    };
    let quad_inferred: Vec<(usize, ArcSize)> = (0..n)
        .filter(|&a| quad_side(a) && unset_arc(&input.arcs[a]))
        .filter_map(|a| inf.arcs[a].map(|s| (a, s)))
        .collect();
    let quad_blank: Vec<(usize, f32, Option<f32>)> = (0..face_type.len())
        .filter(|&f| face_type[f] == RegionType::Quad)
        .filter_map(|f| {
            let ri = face_spec[f]?;
            if input.regions[ri].max_size.is_some() {
                return None;
            }
            inf.regions[f].map(|s| (ri, s, inf.secondary[f]))
        })
        .collect();
    if !any_blank_region && quad_inferred.is_empty() && quad_blank.is_empty() {
        return Ok((None, inf.arcs, 0));
    }
    let mut count = 0;
    let blank: Vec<bool> = (0..face_type.len()).map(blank_region).collect();
    let mut owned = input.clone();
    let mut arcs_out = inf.arcs.clone();
    for &(a, s) in &quad_inferred {
        if let ArcSize::Constant { h, bias } = s {
            owned.arcs[a].spacing = Some(h);
            owned.arcs[a].bias = (bias != 1.0).then_some(bias);
            arcs_out[a] = None;
        }
    }
    for &(ri, s, sec) in &quad_blank {
        owned.regions[ri].max_size = Some(s as f64);
        owned.regions[ri].dy = sec.map(|v| v as f64);
        count += 1;
    }
    for f in 0..face_type.len() {
        let Some(size) = inf.regions[f].filter(|_| blank[f]) else {
            continue;
        };
        count += 1;
        match face_spec[f] {
            Some(ri) => owned.regions[ri].max_size = Some(size as f64),
            None => {
                owned.regions.push(input::RegionSpec {
                    name: Some(INFERRED.into()),
                    seed: [f64::NAN, f64::NAN],
                    kind: RegionType::Triangular,
                    max_size: Some(size as f64),
                    growth: None,
                    dx: None,
                    dy: None,
                    rotation_deg: None,
                    origin: None,
                    buffer: None,
                    corners: None,
                    multipoint: None,
                    size_tolerance: None,
                });
                face_spec[f] = Some(owned.regions.len() - 1);
            }
        }
    }
    Ok((Some(owned), arcs_out, count))
}

/// RAS2025's own discretization rule of input arc `a` (v5).
fn ras_disc(input: &FaceCentricInput, a: usize) -> Option<ras::quadbank::Disc> {
    let arc = &input.arcs[a];
    let bias = arc.bias.unwrap_or(1.0) as f32 as f64;
    if let Some(c) = arc.count {
        return Some(ras::quadbank::Disc::Count {
            nodes: c as usize + 1,
            bias,
        });
    }
    arc.spacing
        .or(input.options.default_spacing)
        .map(|sz| ras::quadbank::Disc::Constant {
            size: sz as f32 as f64,
            bias,
        })
}

/// RAS2025's bank march of a quad region (v5): the bank node strings (input
/// coordinates, arc direction) of single-arc banks `sides[0]` and `sides[2]`,
/// and the region's harmonic map. The ends must be sized (they are fixed
/// before the march).
#[allow(clippy::type_complexity)]
fn ras_quad_banks(
    input: &FaceCentricInput,
    sides: &[Vec<HalfEdge>; 4],
) -> Result<(ras::quadmap::QuadMap, Vec<Point>, Vec<Point>), String> {
    use ras::quadbank::{Piece, discretize_line};
    let piece = |h: HalfEdge, fixed: bool| -> Result<Piece, String> {
        let a = h / 2;
        let disc = ras_disc(input, a).ok_or("quad side arc without a size")?;
        let line = arc_line(input, a);
        let nodes = fixed.then(|| {
            let mut v = discretize_line(&line, disc);
            if h % 2 == 1 {
                v.reverse();
            }
            v
        });
        Ok(Piece {
            line,
            reversed: h % 2 == 1,
            disc,
            nodes,
        })
    };
    let pieces: Vec<Vec<Piece>> = sides
        .iter()
        .enumerate()
        .map(|(k, s)| s.iter().map(|&h| piece(h, k % 2 == 1)).collect())
        .collect::<Result<_, _>>()?;
    let map_sides: Vec<ras::quadmap::MapSide> = pieces
        .iter()
        .map(|ps| {
            let mut smooth: Vec<Point> = Vec::new();
            let mut strings = Vec::new();
            for p in ps {
                if !smooth.is_empty() {
                    smooth.pop();
                }
                let mut l = p.line.clone();
                if p.reversed {
                    l.reverse();
                }
                smooth.extend(l);
                // Node strings in arc direction.
                strings.push(discretize_line(&p.line, p.disc));
            }
            ras::quadmap::MapSide {
                smooth,
                pieces: strings,
            }
        })
        .collect();
    let map_sides: [ras::quadmap::MapSide; 4] = map_sides
        .try_into()
        .map_err(|_| "quad region without four sides".to_string())?;
    let ri_multipoint = true;
    let map = ras::quadmap::QuadMap::build(&map_sides, ri_multipoint, 1.0)?;
    let mut it = pieces.into_iter();
    let south = it.next().unwrap_or_default();
    let _ = it.next();
    let north = it.next().unwrap_or_default();
    let (mut s, mut n) = ras::quadbank::march(&map, south, north)?;
    if sides[0][0] % 2 == 1 {
        s.reverse();
    }
    if sides[2][0] % 2 == 1 {
        n.reverse();
    }
    Ok((map, s, n))
}

/// Generate a face-centric mesh.
pub fn generate(input: &FaceCentricInput) -> Result<FaceCentricMesh, FcError> {
    generate_noted(input).map(|(mesh, _)| mesh)
}

/// Where the mesh does not follow an arc of the input.
#[derive(Debug, Default)]
pub(crate) struct Notes {
    /// Stretches that "Fix Conceptual Mesh" left out.
    pub left_out: Vec<fix::LeftOut>,
    /// Arcs, or pieces of them, that it removed for having no region beside them.
    pub hanging: Vec<fix::LeftOut>,
    /// Faces drawn straight because their arc's bends would cross another face.
    pub straightened: Vec<Straightened>,
    /// The facepoints on each arc of the mesh, after the input arcs it is of.
    pub on_arcs: Vec<(Vec<u32>, Vec<u32>)>,
}

#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Straightened {
    /// The input arcs the face is on.
    pub arcs: Vec<u32>,
    pub face_length: f64,
    /// The farthest the arc is from the face, and where.
    pub distance: f64,
    pub at: Point,
}

/// [`generate`], and where the mesh does not follow the arcs.
pub(crate) fn generate_noted(
    input: &FaceCentricInput,
) -> Result<(FaceCentricMesh, Notes), FcError> {
    match generate_impl(input, false)? {
        Generated::Mesh(m) => Ok(*m),
        Generated::Crossings(_) => Err(FcError::Internal("unexpected probe result".into())),
    }
}

/// The pairs of arc ids (smaller first; equal for an arc meeting itself)
/// whose discretized chords meet other than at shared facepoints, the pairs
/// [generate] rejects with [FcError::DiscretizationCrossing] (it reports
/// the first). Runs steps 1 to 4 of [generate] only; empty when the
/// discretization is planar.
pub fn discretization_crossings(input: &FaceCentricInput) -> Result<Vec<(u32, u32)>, FcError> {
    match generate_impl(input, true)? {
        Generated::Crossings(v) => Ok(v),
        Generated::Mesh(_) => Err(FcError::Internal("unexpected mesh result".into())),
    }
}

/// Pairs of arc ids `(a, b)` (smaller first) where a facepoint of arc `b`
/// lies strictly inside a lens of arc `a`: the polygon between one of `a`'s
/// discretized chords and the stretch of `a`'s polyline it replaces. The
/// chords are the triangulation's barriers, so such a facepoint ends up on
/// the wrong side of `a` (its arc can be a dangling breakline that the chord
/// jumps over without crossing) and the region flood fill leaks.
fn chord_lens_conflicts(
    arcs: &[ArcGeom],
    disc: &[Option<Vec<Point>>],
    disc_interior: &[Vec<Vec<Point>>],
) -> Vec<(u32, u32)> {
    // Grid of every discretized point, with its arc.
    let pts: Vec<(Point, usize)> = disc
        .iter()
        .enumerate()
        .filter_map(|(a, d)| d.as_ref().map(|d| (a, d)))
        .flat_map(|(a, d)| d.iter().map(move |&p| (p, a)))
        .collect();
    if pts.is_empty() {
        return Vec::new();
    }
    let (mut lo, mut hi) = ([f64::MAX; 2], [f64::MIN; 2]);
    for (p, _) in &pts {
        for k in 0..2 {
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
        }
    }
    let cell = ((hi[0] - lo[0]).max(hi[1] - lo[1]) / (pts.len() as f64).sqrt()).max(1e-9);
    let key = |p: Point| {
        (
            ((p[0] - lo[0]) / cell) as i64,
            ((p[1] - lo[1]) / cell) as i64,
        )
    };
    let mut grid: HashMap<(i64, i64), Vec<usize>> = HashMap::new();
    for (i, (p, _)) in pts.iter().enumerate() {
        grid.entry(key(*p)).or_default().push(i);
    }
    let mut out = Vec::new();
    for (a, d) in disc.iter().enumerate() {
        let Some(d) = d else { continue };
        for (k, interior) in disc_interior[a].iter().enumerate() {
            if interior.is_empty() || k + 1 >= d.len() {
                continue;
            }
            let mut lens = vec![d[k]];
            lens.extend(interior.iter().copied());
            lens.push(d[k + 1]);
            let (mut l, mut h) = ([f64::MAX; 2], [f64::MIN; 2]);
            for p in &lens {
                for j in 0..2 {
                    l[j] = l[j].min(p[j]);
                    h[j] = h[j].max(p[j]);
                }
            }
            let (k0, k1) = (key(l), key(h));
            for gx in k0.0..=k1.0 {
                for gy in k0.1..=k1.1 {
                    for &i in grid.get(&(gx, gy)).into_iter().flatten() {
                        let (p, b) = pts[i];
                        if p[0] < l[0] || p[0] > h[0] || p[1] < l[1] || p[1] > h[1] {
                            continue;
                        }
                        if lens.contains(&p) {
                            continue;
                        }
                        if predicates::winding_inside(p, &lens) == Some(true) {
                            let (x, y) = (arcs[a].id, arcs[b].id);
                            out.push((x.min(y), x.max(y)));
                        }
                    }
                }
            }
        }
    }
    out
}

enum Generated {
    Mesh(Box<(FaceCentricMesh, Notes)>),
    Crossings(Vec<(u32, u32)>),
}

fn generate_impl(input: &FaceCentricInput, probe: bool) -> Result<Generated, FcError> {
    input.validate()?;
    let reasons = equivalence_controls(input);
    if !input.options.fix_conceptual {
        return generate_fixed(input, None, reasons, probe);
    }
    // Opt-in RAS2025 "Fix Conceptual Mesh" (v5): repair, then mesh the result.
    let tol = (input.options.fix_tolerance).unwrap_or(fix::RAS2025_TOLERANCE);
    let run = |folds, folded: &mut bool| {
        let mut trace = fix::Trace::default();
        let fixed = fix::fix_traced(input, tol, folds, None, &mut trace);
        *folded = trace.folded;
        let (fixed, report) = fixed?;
        generate_fixed(&fixed, Some((report, trace)), reasons.clone(), probe)
    };
    let good = |g: &Generated| !matches!(g, Generated::Crossings(v) if !v.is_empty());
    let (mut generated, error) = fix::with_folds(run, good)?;
    if let (Generated::Mesh(m), Some(e)) = (&mut generated, error) {
        for l in m.1.left_out.iter_mut().filter(|l| l.reason.is_empty()) {
            l.reason = format!("drawn out and back; the mesh fails with it ({e})");
        }
    }
    Ok(generated)
}

/// Mesh an input whose arcs are planar. `fix` is what made them so.
fn generate_fixed(
    input: &FaceCentricInput,
    fix: Option<(fix::FixReport, fix::Trace)>,
    mut equivalence_reasons: Vec<&'static str>,
    probe: bool,
) -> Result<Generated, FcError> {
    let (fix_report, trace) = fix.unzip();
    let trace = trace.unwrap_or_default();
    let o = &input.options;
    if input.nodes.is_empty() || input.arcs.is_empty() {
        return Err(FcError::NoMeshedRegion);
    }
    let mut stats = BuildStats {
        nodes: input.nodes.len(),
        arcs: input.arcs.len(),
        fix: fix_report,
        ..Default::default()
    };

    // 1. Translate near the origin.
    let origin = input
        .nodes
        .iter()
        .fold([f64::MAX, f64::MAX], |m, n| [m[0].min(n.x), m[1].min(n.y)]);
    let tr = |p: Point| [p[0] - origin[0], p[1] - origin[1]];
    let node_index: HashMap<u32, usize> = input
        .nodes
        .iter()
        .enumerate()
        .map(|(i, n)| (n.id, i))
        .collect();
    let nodes: Vec<Point> = input.nodes.iter().map(|n| tr([n.x, n.y])).collect();
    {
        let mut order: Vec<usize> = (0..nodes.len()).collect();
        order.sort_by(|&a, &b| {
            nodes[a][0]
                .total_cmp(&nodes[b][0])
                .then(nodes[a][1].total_cmp(&nodes[b][1]))
        });
        for w in order.windows(2) {
            if nodes[w[0]] == nodes[w[1]] {
                let (a, b) = (input.nodes[w[0]].id, input.nodes[w[1]].id);
                return Err(FcError::DuplicateNodePosition {
                    node_a: a.min(b),
                    node_b: a.max(b),
                });
            }
        }
    }
    let mut arcs: Vec<ArcGeom> = Vec::with_capacity(input.arcs.len());
    for a in &input.arcs {
        let (from, to) = (node_index[&a.from], node_index[&a.to]);
        if from == to && a.vertices.len() < 2 {
            return Err(FcError::DegenerateArc {
                arc: a.id,
                detail: "a closed arc needs at least 2 intermediate vertices".into(),
            });
        }
        let mut points = Vec::with_capacity(a.vertices.len() + 2);
        points.push(nodes[from]);
        points.extend(a.vertices.iter().map(|&v| tr(v)));
        points.push(nodes[to]);
        arcs.push(ArcGeom {
            id: a.id,
            from,
            to,
            points,
        });
    }

    // The same arcs in input (global) coordinates: arcs are discretized there
    // so their facepoints reproduce RAS2025's arithmetic bit for bit.
    let arcs_g: Vec<ArcGeom> = input
        .arcs
        .iter()
        .zip(&arcs)
        .map(|(a, l)| {
            let n = |i: usize| [input.nodes[i].x, input.nodes[i].y];
            let mut points = Vec::with_capacity(l.points.len());
            points.push(n(l.from));
            points.extend(a.vertices.iter().copied());
            points.push(n(l.to));
            ArcGeom {
                points,
                ..l.clone()
            }
        })
        .collect();

    // 2. Planar arrangement.
    arrangement::check_planar(&arcs, false)?;
    let ar = arrangement::build(&nodes, &arcs)?;
    stats.planar_faces = ar.faces.len();
    stats.isolated_nodes = ar.isolated_nodes;
    // HEC validity rules: every node touches an arc; no arc hangs outside all regions.
    if let Some(n) = ar.first_isolated_node {
        return Err(FcError::IsolatedNode {
            node: input.nodes[n].id,
        });
    }
    if let Some(a) =
        (0..arcs.len()).find(|&a| ar.he_face[2 * a].is_none() && ar.he_face[2 * a + 1].is_none())
    {
        return Err(FcError::HangingArc { arc: arcs[a].id });
    }

    // 3. Region assignment.
    let mut face_spec: Vec<Option<usize>> = vec![None; ar.faces.len()];
    for (ri, r) in input.regions.iter().enumerate() {
        let f = ar.locate(&arcs, tr(r.seed), ri)?;
        if let Some(prev) = face_spec[f] {
            return Err(FcError::DuplicateAssignment {
                first: prev,
                second: ri,
            });
        }
        face_spec[f] = Some(ri);
    }
    let face_type: Vec<RegionType> = face_spec
        .iter()
        .map(|s| s.map_or(o.default_region_type, |ri| input.regions[ri].kind))
        .collect();
    if !face_type.iter().any(|t| *t != RegionType::Hole) {
        return Err(FcError::NoMeshedRegion);
    }

    // RAS2025 size inference (v5): sizes for blank arcs and regions.
    let (owned, inferred_arc, inferred_regions) =
        infer_sizes(input, &ar, &arcs_g, &face_type, &mut face_spec)?;
    let input: &FaceCentricInput = owned.as_ref().unwrap_or(input);
    let o = &input.options;
    stats.inferred_regions = inferred_regions;
    let meshed = |f: Option<usize>| f.filter(|&f| face_type[f] != RegionType::Hole);

    // 4. Arc controls and discretization.
    let mut ctl: Vec<ArcControls> = input
        .arcs
        .iter()
        .zip(&arcs)
        .map(|(a, g)| {
            let len = arc_length(&g.points);
            ArcControls {
                // RAS2025 stores arc sizes and biases as float32.
                spacing: a
                    .spacing
                    .or(o.default_spacing)
                    .map(as_f32)
                    .unwrap_or_else(|| len / a.count.unwrap_or(1).max(1) as f64),
                count: a.count,
                bias: a.bias.map_or(1.0, as_f32),
                corner_angle_deg: a.corner_angle_deg.unwrap_or(DEFAULT_CORNER_ANGLE_DEG),
                follow_exactly: a.follow_exactly.unwrap_or(true),
                line: arc_line_opts(input, a),
                ras_rules: o.arc_rules == input::ArcRules::Ras2025,
            }
        })
        .collect();
    // Arcs without spacing or count inherit graded sizes (RAS2025 "Unset").
    let planned = plan_inherited_sizes(input, &ar, &arcs_g, &face_type, &face_spec, &mut ctl)?;
    stats.inherited_arcs = planned.iter().filter(|p| p.is_some()).count();
    let mut quad_faces: Vec<(usize, usize, [Vec<HalfEdge>; 4])> = Vec::new();
    for (f, t) in face_type.iter().enumerate() {
        if *t != RegionType::Quad {
            continue;
        }
        let ri = face_spec[f].ok_or_else(|| FcError::Internal("quad face without spec".into()))?;
        let corners = input.regions[ri].corners.as_ref().map(|c| {
            [
                node_index[&c[0]],
                node_index[&c[1]],
                node_index[&c[2]],
                node_index[&c[3]],
            ]
        });
        let mut sides = quad_sides(&ar, &arcs, f, corners, ri)?;
        // The longer pair of opposite sides runs along the channel (sides 0 and 2);
        // the other pair crosses it and may change its cell count.
        let len =
            |s: &[HalfEdge]| -> f64 { s.iter().map(|&h| arc_length(&arcs[h / 2].points)).sum() };
        if len(&sides[1]) + len(&sides[3]) > len(&sides[0]) + len(&sides[2]) {
            sides.rotate_left(1);
        }
        quad_faces.push((f, ri, sides));
    }
    if !quad_faces.is_empty() {
        let user_fixed: Vec<bool> = input.arcs.iter().map(|a| a.count.is_some()).collect();
        // Quad-side arcs use exact counts so corner retention cannot change them.
        for (_, _, sides) in &quad_faces {
            for side in sides {
                for &h in side {
                    let a = h / 2;
                    let n = discretize::base_count(
                        arc_length(&arcs[a].points),
                        &ctl[a],
                        arcs[a].is_closed(),
                    );
                    ctl[a].count = Some(u32::try_from(n).map_err(|_| FcError::Budget {
                        what: "arc faces",
                        limit: u32::MAX as usize,
                    })?);
                }
            }
        }
        let side_count = |ctl: &[ArcControls], side: &[HalfEdge]| -> usize {
            side.iter()
                .map(|&h| ctl[h / 2].count.unwrap_or(1) as usize)
                .sum()
        };
        let mut converged = false;
        for _ in 0..(4 * quad_faces.len() + 16) {
            let mut changed = false;
            for (_, ri, sides) in &quad_faces {
                // Along-channel counts are matched; counts across may differ
                // (transition triangles).
                for (s0, s1) in [(0, 2)] {
                    let (n0, n1) = (side_count(&ctl, &sides[s0]), side_count(&ctl, &sides[s1]));
                    if n0 == n1 {
                        continue;
                    }
                    let (small, target, have) = if n0 < n1 {
                        (&sides[s0], n1, n0)
                    } else {
                        (&sides[s1], n0, n1)
                    };
                    let adjustable: Vec<usize> = small
                        .iter()
                        .map(|&h| h / 2)
                        .filter(|&a| !user_fixed[a])
                        .collect();
                    let Some(&a) = adjustable.first() else {
                        return Err(FcError::QuadRegion {
                            region: *ri,
                            detail: format!(
                                "opposite sides have {n0} and {n1} faces and the smaller side's arc counts are fixed"
                            ),
                        });
                    };
                    let c = ctl[a].count.unwrap_or(1) as usize + (target - have);
                    if c > o.max_points {
                        return Err(FcError::Budget {
                            what: "arc faces",
                            limit: o.max_points,
                        });
                    }
                    ctl[a].count = Some(c as u32);
                    stats.count_adjustments += 1;
                    changed = true;
                }
            }
            if !changed {
                converged = true;
                break;
            }
        }
        if !converged {
            return Err(FcError::QuadRegion {
                region: quad_faces[0].1,
                detail: "side count matching did not converge".into(),
            });
        }
    }
    let needed: Vec<bool> = (0..arcs.len())
        .map(|a| meshed(ar.he_face[2 * a]).is_some() || meshed(ar.he_face[2 * a + 1]).is_some())
        .collect();
    let mut disc: Vec<Option<Vec<Point>>> = vec![None; arcs.len()];
    let mut disc_interior: Vec<Vec<Vec<Point>>> = vec![Vec::new(); arcs.len()];
    // Global coordinates of arc facepoints discretized in input coordinates.
    let mut disc_exact: Vec<Option<Vec<Point>>> = vec![None; arcs.len()];
    let mut total = 0usize;
    for a in 0..arcs.len() {
        if !needed[a] {
            continue;
        }
        let limit = o.max_points.saturating_sub(total);
        let d = match &planned[a] {
            Some(pd) if Some(pd.points.len() as u32 - 1) == ctl[a].count => pd.clone(),
            _ => discretize::discretize(&arcs_g[a], &ctl[a], limit)?,
        };
        total += d.points.len() + d.interior.iter().map(Vec::len).sum::<usize>();
        let local = |v: &Vec<Point>| v.iter().map(|&p| tr(p)).collect::<Vec<Point>>();
        disc[a] = Some(local(&d.points));
        disc_interior[a] = d.interior.iter().map(local).collect();
        disc_exact[a] = Some(d.points);
    }
    // RAS2025 harmonic maps of quad regions whose banks it placed (v5), by
    // the first half-edge of side 0.
    let mut ras_quad_maps: HashMap<HalfEdge, ras::quadmap::QuadMap> = HashMap::new();
    // Quad regions place the facepoints of single-arc banks where the elliptic
    // grid lines meet the banks orthogonally (RAS2025 "Quad region discretization").
    for (_, ri, sides) in &quad_faces {
        if sides[0].len() != 1 || sides[2].len() != 1 {
            continue;
        }
        let (h0, h2) = (sides[0][0], sides[2][0]);
        let (a0, a2) = (h0 / 2, h2 / 2);
        let shared_with_quad =
            |h: HalfEdge| ar.he_face[h ^ 1].is_some_and(|g| face_type[g] == RegionType::Quad);
        if a0 == a2 || shared_with_quad(h0) || shared_with_quad(h2) {
            continue;
        }
        let ep = structured::EllipticParams {
            refine: QUAD_REFINE,
            multipoint: input.regions[*ri].multipoint.unwrap_or(1.0),
            max_iterations: 4000,
            max_fine_nodes: o.max_points.saturating_mul(16).min(8_000_000),
        };
        // Bottom runs along side 0; top runs against side 2.
        let along = |h: HalfEdge, f: Vec<f64>, forward: bool| -> Vec<f64> {
            let mut v: Vec<f64> = if h.is_multiple_of(2) == forward {
                f
            } else {
                f.iter().map(|x| 1.0 - x).collect()
            };
            v.sort_by(f64::total_cmp);
            v
        };
        // RAS2025's own bank march on its harmonic map (v5).
        if let Ok((map, s0, s2)) = ras_quad_banks(input, sides) {
            let with = |a: usize, pts: Vec<Point>| -> Result<discretize::Discretization, FcError> {
                let s = discretize::cumulative(&arcs_g[a].points);
                let pos: Vec<f64> = pts
                    .iter()
                    .map(|&p| {
                        let q = ras::quadbank::nearest(&arcs_g[a].points, p);
                        (if q.seg > 0 { s[q.seg] } else { 0.0 })
                            + (s[q.seg + 1] - s[q.seg]) * q.frac
                    })
                    .collect();
                discretize::with_points(&arcs_g[a], &s, pts, pos, ctl[a].follow_exactly)
            };
            if let (Ok(d0), Ok(d2)) = (with(a0, s0), with(a2, s2)) {
                let n = d0.points.len() - 1;
                let local = |v: &Vec<Point>| v.iter().map(|&p| tr(p)).collect::<Vec<Point>>();
                for (a, d) in [(a0, d0), (a2, d2)] {
                    disc[a] = Some(local(&d.points));
                    disc_interior[a] = d.interior.iter().map(local).collect();
                    disc_exact[a] = Some(d.points);
                    ctl[a].count = u32::try_from(n).ok();
                }
                stats.quad_harmonic_counts += 1;
                stats.quad_bank_slides += 1;
                stats.ras_quad_banks += 1;
                ras_quad_maps.insert(sides[0][0], map);
                continue;
            }
        }
        // Banks with a spacing: RAS2025's bank march places both banks (v4).
        if input.arcs[a0].count.is_none() && input.arcs[a2].count.is_none() {
            let faces = |k: usize| side_face_polylines(&disc, &disc_interior, &sides[k]);
            let march = structured::bank_march_fractions(
                &faces(0)?,
                &faces(1)?,
                &reversed_faces(faces(2)?),
                &reversed_faces(faces(3)?),
                &ep,
                ctl[a0].spacing,
                ctl[a2].spacing,
                o.max_points,
            );
            if let Ok((fb, ft)) = march {
                let n = fb.len() - 1;
                let new0 = discretize::discretize_at(
                    &arcs[a0],
                    &along(h0, fb, true),
                    ctl[a0].follow_exactly,
                );
                let new2 = discretize::discretize_at(
                    &arcs[a2],
                    &along(h2, ft, false),
                    ctl[a2].follow_exactly,
                );
                if let (Ok(d0), Ok(d2)) = (new0, new2) {
                    disc[a0] = Some(d0.points);
                    disc_interior[a0] = d0.interior;
                    disc[a2] = Some(d2.points);
                    disc_interior[a2] = d2.interior;
                    disc_exact[a0] = None;
                    disc_exact[a2] = None;
                    for a in [a0, a2] {
                        ctl[a].count = u32::try_from(n).ok();
                    }
                    stats.quad_harmonic_counts += 1;
                    stats.quad_bank_slides += 1;
                    continue;
                }
            }
        }
        let faces = |k: usize| side_face_polylines(&disc, &disc_interior, &sides[k]);
        let Ok((fb, ft)) = structured::sliding_bank_fractions(
            &faces(0)?,
            &faces(1)?,
            &reversed_faces(faces(2)?),
            &reversed_faces(faces(3)?),
            &ep,
        ) else {
            continue;
        };
        let new0 =
            discretize::discretize_at(&arcs[a0], &along(h0, fb, true), ctl[a0].follow_exactly);
        let new2 =
            discretize::discretize_at(&arcs[a2], &along(h2, ft, false), ctl[a2].follow_exactly);
        if let (Ok(d0), Ok(d2)) = (new0, new2) {
            disc[a0] = Some(d0.points);
            disc_interior[a0] = d0.interior;
            disc[a2] = Some(d2.points);
            disc_interior[a2] = d2.interior;
            disc_exact[a0] = None;
            disc_exact[a2] = None;
            stats.quad_bank_slides += 1;
        }
    }
    stats.arcs_discretized = disc.iter().filter(|d| d.is_some()).count();
    // RAS2025's global size function (v4) and, with it, the unset arcs
    // re-marched in face order (each march queries the function from the
    // arc's start node, after its two end sizes).
    let unset: Vec<bool> = input
        .arcs
        .iter()
        .map(|a| a.spacing.is_none() && a.count.is_none() && o.default_spacing.is_none())
        .collect();
    // Arcs placed by the quad and Cartesian code: global coordinates from
    // their local ones (what the output writes anyway).
    let exact_real: Vec<bool> = disc_exact.iter().map(Option::is_some).collect();
    for a in 0..arcs.len() {
        if disc_exact[a].is_none()
            && let Some(d) = &disc[a]
        {
            disc_exact[a] = Some(
                d.iter()
                    .map(|p| [p[0] + origin[0], p[1] + origin[1]])
                    .collect(),
            );
        }
    }
    let ras_sf = ras_size_function(
        input,
        &ar,
        &arcs_g,
        &face_type,
        &face_spec,
        &unset,
        &ctl,
        &disc_exact,
        &inferred_arc,
    );
    stats.inferred_arcs = (0..arcs.len())
        .filter(|&a| unset[a] && inferred_arc[a].is_some())
        .count();
    if let Some(sf) = &ras_sf {
        for a in 0..arcs.len() {
            if !is_floating(input, a, &unset) || !needed[a] {
                continue;
            }
            let g = &arcs_g[a];
            let svx = {
                let mut v = vec![0.0];
                for w in g.points.windows(2) {
                    v.push(v[v.len() - 1] + discretize::ras_dist(w[0], w[1]));
                }
                v
            };
            sf.query(g.points[0]);
            sf.query(g.points[g.points.len() - 1]);
            let h = |s: f64| sf.query(discretize::point_at_distance(&g.points, &svx, s));
            let Ok((mut points, pos)) = discretize::ras_line(
                &g.points,
                &h,
                ctl[a].line,
                g.is_closed(),
                ctl[a].bias,
                o.max_points,
            ) else {
                continue;
            };
            let d = if ctl[a].line.area_weight > 0.0 {
                discretize::optimize_boundary(
                    &g.points,
                    &mut points,
                    &|p, _| sf.query(p),
                    ctl[a].line.area_weight,
                );
                discretize::with_points_moved(g, &svx, points, ctl[a].follow_exactly)
            } else {
                discretize::with_points(g, &svx, points, pos, ctl[a].follow_exactly)
            };
            let Ok(d) = d else {
                continue;
            };
            let local = |v: &Vec<Point>| v.iter().map(|&p| tr(p)).collect::<Vec<Point>>();
            disc[a] = Some(local(&d.points));
            disc_interior[a] = d.interior.iter().map(local).collect();
            disc_exact[a] = Some(d.points);
            stats.ras_size_function_arcs += 1;
        }
    }
    let floating_count = (0..arcs.len())
        .filter(|&a| needed[a] && is_floating(input, a, &unset))
        .count();
    if stats.ras_size_function_arcs < floating_count {
        equivalence_reasons.push("ras2025-floating-arc-fallback");
    }
    // RAS2025's Cartesian regions (v5) are meshed before the mesh vertices:
    // the arcs they own (bordering only the region or the exterior) take the
    // region's final facepoints.
    let mut ras_cart: HashMap<usize, ras::cartesian::CartMesh> = HashMap::new();
    if let Some(sf) = ras_sf.as_ref() {
        for (f, t) in face_type.iter().enumerate() {
            if *t != RegionType::Cartesian {
                continue;
            }
            let res = ras_cartesian_input(
                input,
                &ar,
                &arcs_g,
                &disc_exact,
                &unset,
                &ctl,
                &face_spec,
                f,
            )
            .and_then(|ci| ras::cartesian::generate(&ci, sf));
            match res {
                Ok(cm) => {
                    let changed: Vec<(usize, &Vec<Point>)> = cm
                        .arc_chains
                        .iter()
                        .enumerate()
                        .filter_map(|(a, ch)| ch.as_ref().map(|ch| (a, ch)))
                        .filter(|&(a, ch)| {
                            [ar.he_face[2 * a], ar.he_face[2 * a + 1]]
                                .iter()
                                .all(|x| x.is_none() || *x == Some(f))
                                && disc_exact[a].as_ref() != Some(ch)
                        })
                        .collect();
                    // Re-placed arcs must stay planar against every other
                    // arc; otherwise the region falls back to the v4 path.
                    let trial: Vec<ArcGeom> = (0..arcs.len())
                        .filter_map(|a| {
                            let pts = match changed.iter().find(|x| x.0 == a) {
                                Some((_, ch)) => Some(ch.iter().map(|&p| tr(p)).collect()),
                                None => disc[a].clone(),
                            };
                            pts.map(|points| ArcGeom {
                                points,
                                ..arcs[a].clone()
                            })
                        })
                        .collect();
                    if arrangement::check_planar(&trial, true).is_err() {
                        stats.ras_cartesian_failures += 1;
                        continue;
                    }
                    for (a, ch) in changed {
                        disc[a] = Some(ch.iter().map(|&p| tr(p)).collect());
                        disc_interior[a] = ras::cartesian::chain_interiors(&arcs_g[a].points, ch)
                            .into_iter()
                            .map(|v| v.into_iter().map(tr).collect())
                            .collect();
                        disc_exact[a] = Some(ch.clone());
                    }
                    ras_cart.insert(f, cm);
                }
                Err(_) => stats.ras_cartesian_failures += 1,
            }
        }
    }
    let disc_arcs: Vec<ArcGeom> = (0..arcs.len())
        .filter_map(|a| {
            disc[a].as_ref().map(|p| ArcGeom {
                points: p.clone(),
                ..arcs[a].clone()
            })
        })
        .collect();
    if probe {
        let pairs = arrangement::planar_violations(&disc_arcs, true)?;
        let mut ids: Vec<(u32, u32)> = pairs
            .into_iter()
            .map(|(a, b)| {
                let (x, y) = (disc_arcs[a].id, disc_arcs[b].id);
                (x.min(y), x.max(y))
            })
            .collect();
        ids.extend(chord_lens_conflicts(&arcs, &disc, &disc_interior));
        ids.sort_unstable();
        ids.dedup();
        return Ok(Generated::Crossings(ids));
    }
    arrangement::check_planar(&disc_arcs, true)?;

    // 5. Mesh vertices and constraints.
    let n_faces = ar.faces.len();
    let mut mi = MeshInput {
        points: Vec::new(),
        kind: Vec::new(),
        constraints: Vec::new(),
        barriers: Vec::new(),
        face_mode: face_type
            .iter()
            .map(|t| match t {
                RegionType::Triangular => FaceMode::Refine,
                RegionType::Cartesian | RegionType::Quad => FaceMode::Structured,
                RegionType::Hole => FaceMode::None,
            })
            .collect(),
        sizing: vec![SizeField::default(); n_faces],
        quads: Vec::new(),
        fixed_tris: std::collections::HashSet::new(),
    };
    let mut exact: Vec<Option<Point>> = Vec::new(); // original node coordinates
    // Face intermediate points keyed by mesh vertex pair (polyline order).
    let mut face_points: HashMap<(usize, usize), Vec<Point>> = HashMap::new();
    let mut node_vertex: Vec<Option<usize>> = vec![None; nodes.len()];
    let mut arc_vertices: Vec<Vec<usize>> = vec![Vec::new(); arcs.len()];
    for a in 0..arcs.len() {
        let Some(pts) = &disc[a] else { continue };
        let last = pts.len() - 1;
        let mut ids = Vec::with_capacity(pts.len());
        for (k, &p) in pts.iter().enumerate() {
            let node = if k == 0 {
                Some(arcs[a].from)
            } else if k == last {
                Some(arcs[a].to)
            } else {
                None
            };
            let id = match node.and_then(|n| node_vertex[n]) {
                Some(id) => id,
                None => {
                    let id = mi.points.len();
                    mi.points.push(p);
                    mi.kind.push(VKind::Fixed);
                    exact.push(
                        node.map(|n| [input.nodes[n].x, input.nodes[n].y])
                            .or_else(|| disc_exact[a].as_ref().map(|g| g[k])),
                    );
                    if let Some(n) = node {
                        node_vertex[n] = Some(id);
                    }
                    id
                }
            };
            ids.push(id);
        }
        let (left, right) = (meshed(ar.he_face[2 * a]), meshed(ar.he_face[2 * a + 1]));
        let mut face_h: BTreeMap<(usize, usize), (f64, usize)> = BTreeMap::new();
        for (k, w) in ids.windows(2).enumerate() {
            if let Some(ip) = disc_interior[a].get(k).filter(|v| !v.is_empty()) {
                face_points.insert((w[0], w[1]), ip.clone());
            }
            mi.constraints.push([w[0], w[1]]);
            mi.barriers.push(([w[0], w[1]], left, right));
            let l = geom::distance(mi.points[w[0]], mi.points[w[1]]);
            for f in [left, right].into_iter().flatten() {
                for v in [w[0], w[1]] {
                    let e = face_h.entry((f, v)).or_insert((0.0, 0));
                    e.0 += l;
                    e.1 += 1;
                }
            }
        }
        for ((f, v), (s, n)) in face_h {
            mi.sizing[f].samples.push((mi.points[v], s / n as f64));
        }
        stats.arc_faces += ids.len() - 1;
        arc_vertices[a] = ids;
    }
    if mi.points.len() > o.max_points {
        return Err(FcError::Budget {
            what: "mesh vertices",
            limit: o.max_points,
        });
    }

    // Structured regions.
    // (face, cells, structured-grid flags when known)
    let mut paved_cells: Vec<(usize, Vec<Vec<usize>>, Vec<bool>)> = Vec::new();
    // Edges of RAS2025 Cartesian cells: recipe operations keep them.
    let mut ras_cart_edges: std::collections::HashSet<(usize, usize)> =
        std::collections::HashSet::new();
    for (f, t) in face_type.iter().enumerate() {
        if *t != RegionType::Cartesian {
            continue;
        }
        // RAS2025's Cartesian path (v5).
        if let Some(cm) = ras_cart.get(&f) {
            {
                {
                    let by_coord: HashMap<(u64, u64), usize> = exact
                        .iter()
                        .enumerate()
                        .filter_map(|(v, e)| e.map(|p| ((p[0].to_bits(), p[1].to_bits()), v)))
                        .collect();
                    let map: Vec<usize> = cm
                        .pts
                        .iter()
                        .map(|&p| match by_coord.get(&(p[0].to_bits(), p[1].to_bits())) {
                            Some(&v) => v,
                            None => {
                                mi.points.push(tr(p));
                                mi.kind.push(VKind::Fixed);
                                exact.push(Some(p));
                                mi.points.len() - 1
                            }
                        })
                        .collect();
                    let cells: Vec<Vec<usize>> = cm
                        .cells
                        .iter()
                        .map(|c| c.iter().map(|&i| map[i]).collect())
                        .collect();
                    for c in &cells {
                        for k in 0..c.len() {
                            let (a, b) = (c[k], c[(k + 1) % c.len()]);
                            ras_cart_edges.insert((a.min(b), a.max(b)));
                        }
                    }
                    paved_cells.push((f, cells, cm.grid_cells.clone()));
                    mi.face_mode[f] = FaceMode::Paved;
                    stats.ras_cartesian_regions += 1;
                    stats.cartesian_quads += cm.grid_cells.iter().filter(|&&g| g).count();
                    continue;
                }
            }
        }
        let spec = &input.regions[face_spec[f]
            .ok_or_else(|| FcError::Internal("cartesian face without spec".into()))?];
        let outer = ring_points(&disc, &ar.faces[f].outer_cycle)?;
        let holes: Vec<Vec<Point>> = ar.faces[f]
            .hole_cycles
            .iter()
            .map(|c| ring_points(&disc, c))
            .collect::<Result<_, _>>()?;
        let mut boundary = Vec::new();
        for (a, d) in disc.iter().enumerate() {
            let Some(d) = d else { continue };
            if ar.he_face[2 * a] == Some(f) || ar.he_face[2 * a + 1] == Some(f) {
                boundary.extend(d.windows(2).map(|w| (w[0], w[1])));
            }
        }
        let dx = spec.dx.unwrap_or(1.0);
        let params = structured::CartesianParams {
            dx,
            dy: spec.dy.unwrap_or(dx),
            rotation_deg: spec.rotation_deg.unwrap_or(0.0),
            origin: spec.origin.map(tr).unwrap_or_else(|| {
                structured::cartesian_origin(
                    &outer,
                    dx,
                    spec.dy.unwrap_or(dx),
                    spec.rotation_deg.unwrap_or(0.0),
                )
            }),
            buffer: spec.buffer.unwrap_or(0.5),
        };
        let limit = o.max_points.saturating_sub(mi.points.len());
        let block = structured::cartesian_block(&outer, &holes, &boundary, &params, limit)?;
        let base = mi.points.len();
        mi.points.extend_from_slice(&block.points);
        mi.kind
            .extend(std::iter::repeat_n(VKind::Fixed, block.points.len()));
        exact.extend(std::iter::repeat_n(None, block.points.len()));
        let mut vh: BTreeMap<usize, (f64, usize)> = BTreeMap::new();
        for e in &block.edges {
            mi.constraints.push([base + e[0], base + e[1]]);
            let l = geom::distance(block.points[e[0]], block.points[e[1]]);
            for v in *e {
                let x = vh.entry(v).or_insert((0.0, 0));
                x.0 += l;
                x.1 += 1;
            }
        }
        for (v, (s, n)) in vh {
            mi.sizing[f].samples.push((block.points[v], s / n as f64));
        }
        for q in &block.quads {
            mi.quads
                .push(([base + q[0], base + q[1], base + q[2], base + q[3]], f));
        }
        stats.cartesian_quads += block.quads.len();
    }
    // Quad regions meshed by RAS2025's quad patch (v5): cells as rings of
    // mesh vertexes.
    let mut ras_quad_cells: Vec<(usize, Vec<Vec<usize>>)> = Vec::new();
    for (f, ri, sides) in &quad_faces {
        let Some(map) = ras_quad_maps.get(&sides[0][0]) else {
            continue;
        };
        let side_ids = |k: usize| -> Vec<usize> {
            let mut ids: Vec<usize> = Vec::new();
            for &h in &sides[k] {
                let mut v = arc_vertices[h / 2].clone();
                if h % 2 == 1 {
                    v.reverse();
                }
                let skip = usize::from(!ids.is_empty());
                ids.extend_from_slice(&v[skip..]);
            }
            ids
        };
        let oriented = |h: HalfEdge, v: &[Point]| {
            let mut v = v.to_vec();
            if h % 2 == 1 {
                v.reverse();
            }
            v
        };
        let mut psides: Vec<ras::quadpatch::Side> = Vec::new();
        let mut ok = true;
        for side in sides.iter() {
            let (mut smooth, mut nodes): (Vec<Point>, Vec<Point>) = (Vec::new(), Vec::new());
            for &h in side {
                let Some(ex) = disc_exact[h / 2].as_ref() else {
                    ok = false;
                    break;
                };
                if !smooth.is_empty() {
                    smooth.pop();
                    nodes.pop();
                }
                smooth.extend(oriented(h, &arc_line(input, h / 2)));
                nodes.extend(oriented(h, ex));
            }
            psides.push(ras::quadpatch::Side { smooth, nodes });
        }
        if !ok {
            continue;
        }
        let mut ring: Vec<ras::quadpatch::RingArc> = sides
            .iter()
            .enumerate()
            .flat_map(|(k, s)| s.iter().map(move |&h| (k, h)))
            .map(|(k, h)| ras::quadpatch::RingArc {
                nodes: oriented(h, disc_exact[h / 2].as_ref().unwrap()),
                reversed: h % 2 == 1,
                side: k,
            })
            .collect();
        let hes: Vec<HalfEdge> = sides.iter().flatten().copied().collect();
        if let Some(start) = (0..hes.len()).min_by_key(|&i| hes[i] / 2) {
            ring.rotate_left(start);
        }
        let Ok(psides) = <[ras::quadpatch::Side; 4]>::try_from(psides) else {
            continue;
        };
        let tol = input.regions[*ri].size_tolerance.unwrap_or(0.3) as f32;
        let made = ras::quadpatch::generate(map, &psides, &ring, tol).and_then(|mut p| {
            if is_default_recipe(&o.recipe) {
                ras::quadpatch::default_recipe(map, &psides, &mut p)?;
            }
            Ok(p)
        });
        match made {
            Ok(patch) => {
                let ids: Vec<Vec<usize>> = (0..4).map(side_ids).collect();
                let mut vid = vec![usize::MAX; patch.mesh.pts.len()];
                for (n, b) in patch.boundary.iter().enumerate() {
                    vid[n] = match b {
                        Some((k, i)) => ids[*k][*i],
                        None => {
                            let p = patch.mesh.pts[n];
                            mi.points.push(tr(p));
                            mi.kind.push(VKind::Fixed);
                            exact.push(Some(p));
                            mi.points.len() - 1
                        }
                    };
                }
                let cells: Vec<Vec<usize>> = patch
                    .mesh
                    .rings()
                    .iter()
                    .map(|r| r.iter().map(|&n| vid[n]).collect())
                    .collect();
                stats.quad_region_cells += cells.len();
                stats.quad_transition_triangles += cells.iter().filter(|c| c.len() == 3).count();
                // RAS2025's 10-point interior faces (multipoint regions).
                if input.regions[*ri].multipoint.unwrap_or(1.0) > 0.0 {
                    match ras::quadpatch::interior_face_lines(map, &psides, &patch) {
                        Ok(lines) => {
                            for ((a, b), pts) in lines {
                                face_points
                                    .insert((vid[a], vid[b]), pts.iter().map(|&p| tr(p)).collect());
                            }
                        }
                        Err(_) => {
                            equivalence_reasons.push("ras2025-quad-interior-fallback");
                        }
                    }
                }
                stats.ras_quad_patches += 1;
                mi.face_mode[*f] = FaceMode::Paved;
                ras_quad_cells.push((*f, cells));
            }
            Err(_) => stats.ras_quad_patch_failures += 1,
        }
    }
    for (f, ri, sides) in &quad_faces {
        if mi.face_mode[*f] == FaceMode::Paved {
            continue;
        }
        let side_pts = |k: usize| chain_points(&disc, &sides[k]);
        let side_ids = |k: usize| -> Vec<usize> {
            let mut ids: Vec<usize> = Vec::new();
            for &h in &sides[k] {
                let mut v = arc_vertices[h / 2].clone();
                if h % 2 == 1 {
                    v.reverse();
                }
                let skip = usize::from(!ids.is_empty());
                ids.extend_from_slice(&v[skip..]);
            }
            ids
        };
        let rev = |mut v: Vec<Point>| {
            v.reverse();
            v
        };
        let (bottom, right, top, left) = (
            side_pts(0)?,
            side_pts(1)?,
            rev(side_pts(2)?),
            rev(side_pts(3)?),
        );
        let (bi, ri_ids) = (side_ids(0), side_ids(1));
        let mut ti = side_ids(2);
        ti.reverse();
        let mut li = side_ids(3);
        li.reverse();
        let side_faces = |k: usize| side_face_polylines(&disc, &disc_interior, &sides[k]);
        let rev_faces = reversed_faces;
        let ep = structured::EllipticParams {
            refine: QUAD_REFINE,
            multipoint: input.regions[*ri].multipoint.unwrap_or(1.0),
            max_iterations: 4000,
            max_fine_nodes: o.max_points.saturating_mul(16).min(8_000_000),
        };
        let patch = structured::elliptic_quad(
            &side_faces(0)?,
            &side_faces(1)?,
            &rev_faces(side_faces(2)?),
            &rev_faces(side_faces(3)?),
            &ep,
        );
        match patch {
            Ok(patch) => {
                let mut new_ids = Vec::with_capacity(patch.points.len());
                for p in &patch.points {
                    mi.points.push(*p);
                    mi.kind.push(VKind::Fixed);
                    exact.push(None);
                    new_ids.push(mi.points.len() - 1);
                }
                if mi.points.len() > o.max_points {
                    return Err(FcError::Budget {
                        what: "mesh vertices",
                        limit: o.max_points,
                    });
                }
                use structured::QuadNode;
                let id = |nd: QuadNode| match nd {
                    QuadNode::Bottom(k) => bi[k],
                    QuadNode::Right(j) => ri_ids[j],
                    QuadNode::Top(k) => ti[k],
                    QuadNode::Left(j) => li[j],
                    QuadNode::New(i) => new_ids[i],
                };
                let ukey = |a: usize, b: usize| if a < b { (a, b) } else { (b, a) };
                let existing: std::collections::HashSet<(usize, usize)> =
                    mi.constraints.iter().map(|c| ukey(c[0], c[1])).collect();
                let mut added = std::collections::HashSet::new();
                for cell in &patch.cells {
                    let ids: Vec<usize> = cell.iter().map(|&nd| id(nd)).collect();
                    for t in 0..ids.len() {
                        let (a, b) = (ids[t], ids[(t + 1) % ids.len()]);
                        if !existing.contains(&ukey(a, b)) && added.insert(ukey(a, b)) {
                            mi.constraints.push([a, b]);
                        }
                    }
                    if let [a, b, c, d] = ids[..] {
                        mi.quads.push(([a, b, c, d], *f));
                    } else if let [a, b, c] = ids[..] {
                        mi.fixed_tris.insert(mesh::tri_key([a, b, c]));
                    }
                    stats.quad_region_cells += 1;
                }
                for ((u, v), pts) in &patch.face_points {
                    face_points.insert((id(*u), id(*v)), pts.clone());
                }
                stats.quad_transition_triangles += patch.transition_triangles;
                stats.quad_split_cells += patch.split_quads;
                continue;
            }
            Err(detail) if bottom.len() != top.len() || left.len() != right.len() => {
                return Err(FcError::QuadRegion {
                    region: *ri,
                    detail,
                });
            }
            Err(_) => stats.quad_tfi_fallbacks += 1,
        }
        let (pts, quads, n, m) =
            structured::tfi(&bottom, &right, &top, &left).map_err(|d| FcError::QuadRegion {
                region: *ri,
                detail: d,
            })?;
        let mut gid = vec![usize::MAX; n * m];
        for j in 0..m {
            for i in 0..n {
                let k = j * n + i;
                gid[k] = if j == 0 {
                    bi[i]
                } else if j == m - 1 {
                    ti[i]
                } else if i == 0 {
                    li[j]
                } else if i == n - 1 {
                    ri_ids[j]
                } else {
                    mi.points.push(pts[k]);
                    mi.kind.push(VKind::Fixed);
                    exact.push(None);
                    mi.points.len() - 1
                };
            }
        }
        if mi.points.len() > o.max_points {
            return Err(FcError::Budget {
                what: "mesh vertices",
                limit: o.max_points,
            });
        }
        for j in 0..m {
            for i in 0..n {
                // Horizontal edge (i, j)-(i+1, j) and vertical edge (i, j)-(i, j+1).
                if i + 1 < n && j > 0 && j + 1 < m {
                    mi.constraints.push([gid[j * n + i], gid[j * n + i + 1]]);
                }
                if j + 1 < m && i > 0 && i + 1 < n {
                    mi.constraints.push([gid[j * n + i], gid[(j + 1) * n + i]]);
                }
            }
        }
        for q in &quads {
            mi.quads
                .push(([gid[q[0]], gid[q[1]], gid[q[2]], gid[q[3]]], *f));
        }
        stats.quad_region_cells += quads.len();
    }
    for (f, t) in face_type.iter().enumerate() {
        let s = &mut mi.sizing[f];
        let spec = face_spec[f].map(|ri| &input.regions[ri]);
        let g = spec.and_then(|r| r.growth).unwrap_or(o.growth);
        s.growth = if *t == RegionType::Triangular {
            g * PAVING_GROWTH_FACTOR
        } else {
            g
        };
        s.cap = spec.and_then(|r| r.max_size).unwrap_or(f64::INFINITY);
        s.h_min = s.samples.iter().map(|x| x.1).fold(f64::INFINITY, f64::min);
        if *t != RegionType::Hole && !s.h_min.is_finite() {
            return Err(FcError::Internal(format!(
                "planar face {f} has no boundary samples"
            )));
        }
    }

    // Lattice seeds for the uniform-size zone of triangular regions.
    paved_cells.extend(ras_quad_cells.into_iter().map(|(f, c)| (f, c, Vec::new())));
    // RAS2025 paving of independent regions in parallel. Each region is
    // paved on a fork of the size function; the only state carried from one
    // region to the next is the size function's walk cursor. The results are
    // merged below in face order, as the sequential loop did: a fork's
    // result is used only when `SizeFunction::adopt` shows that its queries
    // are the ones the shared function would answer at that point (no query,
    // the same start cursor, or the same first triangle from the real
    // sequential walk). Otherwise the region is paved again, in order, on
    // the shared function.
    //
    // RAS2025's paver where its input is RAS2025's: every arc of the region
    // discretized exactly, or the region uniform (all its arcs at the region
    // size). Quad-placed banks differ from RAS2025's by millimetres, and a
    // graded front amplifies that; the lattice seeding below is closer there.
    let trusted_face = |f: usize| -> bool {
        let region_arcs: Vec<usize> = (0..arcs.len())
            .filter(|&a| ar.he_face[2 * a] == Some(f) || ar.he_face[2 * a + 1] == Some(f))
            .collect();
        let size_f32 = ras_region_size(input, face_spec[f]).map(|s| s as f32);
        let uniform = region_arcs.iter().all(|&a| {
            input.arcs[a].count.is_none()
                && input.arcs[a]
                    .spacing
                    .or(o.default_spacing)
                    .is_some_and(|sp| size_f32 == Some(sp as f32))
        });
        uniform || region_arcs.iter().all(|&a| exact_real[a])
    };
    let mut paved_pre: Vec<Option<(Result<PavedRegion, String>, ras::sizefn::SizeFunction)>> =
        (0..face_type.len()).map(|_| None).collect();
    if let Some(sf) = ras_sf.as_ref() {
        let jobs: Vec<usize> = (0..face_type.len())
            .filter(|&f| face_type[f] == RegionType::Triangular && trusted_face(f))
            .collect();
        if jobs.len() > 1 && crate::par::threads() > 1 {
            let forks: Vec<std::sync::Mutex<ras::sizefn::SizeFunction>> = jobs
                .iter()
                .map(|_| std::sync::Mutex::new(sf.fork()))
                .collect();
            let (disc_exact, face_spec, face_type, unset, ar) =
                (&disc_exact, &face_spec, &face_type, &unset, &ar);
            let results = crate::par::map(jobs.len(), 1, |k| {
                let fork = forks[k].lock().unwrap_or_else(|e| e.into_inner());
                ras_pave_face(
                    input, ar, face_spec, disc_exact, jobs[k], &fork, face_type, unset,
                )
            });
            for ((f, res), fork) in jobs.iter().zip(results).zip(forks) {
                let fork = fork.into_inner().unwrap_or_else(|e| e.into_inner());
                paved_pre[*f] = Some((res, fork));
            }
        }
    }
    for (f, t) in face_type.iter().enumerate() {
        if *t != RegionType::Triangular {
            continue;
        }
        // RAS2025's paver (v4) where its input is RAS2025's (`trusted_face`).
        let trusted = trusted_face(f);
        if let Some(sf) = ras_sf.as_ref().filter(|_| trusted) {
            let paved = match paved_pre[f].take() {
                Some((res, fork)) if sf.adopt(&fork) => res,
                _ => ras_pave_face(
                    input,
                    &ar,
                    &face_spec,
                    &disc_exact,
                    f,
                    sf,
                    &face_type,
                    &unset,
                ),
            };
            match paved {
                Ok(pr) => {
                    // TIN point -> mesh vertex: boundary points by their
                    // exact coordinates, new points appended.
                    let by_coord: HashMap<(u64, u64), usize> = exact
                        .iter()
                        .enumerate()
                        .filter_map(|(v, e)| e.map(|p| ((p[0].to_bits(), p[1].to_bits()), v)))
                        .collect();
                    let mut map = vec![usize::MAX; pr.points.len()];
                    for (i, (&p, &q)) in pr.original.iter().zip(&pr.points).enumerate() {
                        if i < ras::tin::SUPER {
                            continue;
                        }
                        if i >= pr.first_new {
                            map[i] = mi.points.len();
                            exact.push(Some(q));
                            mi.kind.push(VKind::Seed(f));
                            mi.points.push(tr(q));
                        } else if let Some(&v) = by_coord.get(&(p[0].to_bits(), p[1].to_bits())) {
                            map[i] = v;
                            if q != p {
                                exact[v] = Some(q);
                                mi.points[v] = tr(q);
                            }
                        }
                    }
                    let cells: Option<Vec<Vec<usize>>> = pr
                        .cells
                        .iter()
                        .map(|c| {
                            c.iter()
                                .map(|&i| (map[i] != usize::MAX).then_some(map[i]))
                                .collect()
                        })
                        .collect();
                    if let Some(cells) = cells {
                        paved_cells.push((f, cells, Vec::new()));
                    } else {
                        equivalence_reasons.push("ras2025-paver-boundary-unmapped");
                    }
                    mi.face_mode[f] = FaceMode::Paved;
                    stats.ras_paved_regions += 1;
                    continue;
                }
                Err(_) => stats.ras_paver_failures += 1,
            }
        }
        let sz = &mi.sizing[f];
        let h_top = if sz.cap.is_finite() {
            sz.cap
        } else {
            sz.samples.iter().map(|x| x.1).fold(0.0, f64::max)
        };
        if !(h_top.is_finite() && h_top > 0.0) {
            continue;
        }
        let outer = ring_points(&disc, &ar.faces[f].outer_cycle)?;
        let holes: Vec<Vec<Point>> = ar.faces[f]
            .hole_cycles
            .iter()
            .map(|c| ring_points(&disc, c))
            .collect::<Result<_, _>>()?;
        let mut boundary = Vec::new();
        for (a, d) in disc.iter().enumerate() {
            let Some(d) = d else { continue };
            if ar.he_face[2 * a] == Some(f) || ar.he_face[2 * a + 1] == Some(f) {
                boundary.extend(d.windows(2).map(|w| (w[0], w[1])));
            }
        }
        let (anchor, dir) = lattice_anchor(&ar, &disc, f)
            .ok_or_else(|| FcError::Internal(format!("planar face {f} has no boundary")))?;
        // Front faces with the region on their left, at about the region
        // size (RAS2025 stands one equilateral row on such faces; next to finer
        // arcs its first row is sparser and follows the size function).
        let mut front: Vec<(Point, Point)> = Vec::new();
        let min_front = h_top / (1.0 + sz.growth);
        for (a, d) in disc.iter().enumerate() {
            let Some(d) = d else { continue };
            let wide = |w: &[Point]| geom::distance(w[0], w[1]) >= min_front;
            if ar.he_face[2 * a] == Some(f) {
                front.extend(d.windows(2).filter(|w| wide(w)).map(|w| (w[0], w[1])));
            }
            if ar.he_face[2 * a + 1] == Some(f) {
                front.extend(d.windows(2).rev().filter(|w| wide(w)).map(|w| (w[1], w[0])));
            }
        }
        let apexes = structured::front_apexes(
            &outer,
            &holes,
            &boundary,
            &front,
            APEX_GAP,
            LATTICE_SEED_GAP,
        )?;
        // A hierarchy of lattices (sizes h_top / LATTICE_RATIO^k): each level seeds
        // where the size function is within its band, away from accepted seeds.
        let h_floor = sz.h_min.min(h_top);
        let mut seeds: Vec<Point> = Vec::new();
        let mut buckets: HashMap<(i64, i64), Vec<usize>> = HashMap::new();
        let cell = h_top;
        let key = |q: Point| ((q[0] / cell).floor() as i64, (q[1] / cell).floor() as i64);
        for q in apexes {
            buckets.entry(key(q)).or_default().push(seeds.len());
            seeds.push(q);
        }
        let stats_front_here = seeds.len();
        stats.front_seeds += stats_front_here;
        let band = LATTICE_RATIO.sqrt();
        let mut hk = h_top;
        for level in 0..LATTICE_MAX_LEVELS {
            if hk * band < h_floor {
                break;
            }
            let limit = o.max_points.saturating_sub(mi.points.len() + seeds.len());
            let Ok(level_pts) = structured::lattice_points(
                &outer,
                &holes,
                &boundary,
                &structured::LatticeParams {
                    h: hk,
                    anchor,
                    dir,
                    gap: LATTICE_GAP * hk,
                },
                |q| {
                    let h = sz.eval(q);
                    h >= hk / band && (level == 0 || h < hk * band)
                },
                limit,
            ) else {
                break; // finer levels would exceed the budget; refinement fills in.
            };
            for q in level_pts {
                let h = sz.eval(q);
                let (ci, cj) = key(q);
                let near = (ci - 1..=ci + 1).any(|x| {
                    (cj - 1..=cj + 1).any(|y| {
                        buckets.get(&(x, y)).is_some_and(|v| {
                            v.iter()
                                .any(|&i| geom::distance(seeds[i], q) < LATTICE_SEED_GAP * h)
                        })
                    })
                });
                if !near {
                    buckets.entry((ci, cj)).or_default().push(seeds.len());
                    seeds.push(q);
                }
            }
            hk /= LATTICE_RATIO;
        }
        stats.lattice_seeds += seeds.len() - stats_front_here;
        exact.extend(std::iter::repeat_n(None, seeds.len()));
        mi.kind
            .extend(std::iter::repeat_n(VKind::Seed(f), seeds.len()));
        mi.points.extend(seeds);
    }

    // 6. Triangulate, refine, smooth.
    let mut rs = RefineStats::default();
    let cdt = mesh::refine(&mut mi, o.max_refine_passes, o.max_points, &mut rs)?;
    let cdt = mesh::smooth(&mut mi, cdt, o.smoothing_iterations, &mut rs)?;
    exact.resize(mi.points.len(), None);
    let label = mesh::classify(&cdt, &mi)?;
    stats.refine_passes = rs.passes;
    stats.inserted_vertices = rs.inserted;
    stats.rejected_candidates = rs.rejected_candidates;
    stats.smoothing_moves = rs.smoothing_moves;

    // 7. Cells and topology.
    let cl = cells::build_cells(
        &cdt,
        &label,
        &mi,
        o.merge_triangles.then_some(cells::MergeParams {
            threshold: o.merge_threshold,
            max_angle_deg: o.merge_max_angle_deg,
        }),
    )?;
    let mut cl = cl;
    // Paved regions keep RAS2025's own cells.
    if !paved_cells.is_empty() {
        let paved: std::collections::HashSet<usize> = paved_cells.iter().map(|x| x.0).collect();
        let keep: Vec<usize> = (0..cl.rings.len())
            .filter(|&i| !paved.contains(&cl.face[i]))
            .collect();
        let mut next = cells::Cells {
            rings: keep.iter().map(|&i| cl.rings[i].clone()).collect(),
            face: keep.iter().map(|&i| cl.face[i]).collect(),
            kind: keep.iter().map(|&i| cl.kind[i]).collect(),
            merged_pairs: cl.merged_pairs,
        };
        for (f, cells, grid) in &paved_cells {
            for (i, r) in cells.iter().enumerate() {
                next.kind.push(if grid.get(i).copied().unwrap_or(false) {
                    CellKind::Structured
                } else if r.len() == 3 {
                    CellKind::Triangle
                } else if face_type[*f] == RegionType::Quad {
                    CellKind::Structured
                } else {
                    CellKind::Merged
                });
                next.rings.push(r.clone());
                next.face.push(*f);
            }
        }
        cl = next;
    }
    let ops = cleanup::parse_recipe(&o.recipe).map_err(FcError::InvalidInput)?;
    // RAS2025's own recipe already ran on paved regions.
    let ras_recipe_done = is_default_recipe(&o.recipe)
        && !paved_cells.is_empty()
        && face_type
            .iter()
            .enumerate()
            .all(|(f, t)| *t != RegionType::Triangular || mi.face_mode[f] == FaceMode::Paved);
    if is_default_recipe(&o.recipe)
        && (!ras_recipe_done || face_type.contains(&RegionType::Cartesian))
    {
        equivalence_reasons.push("ras2025-default-recipe-fallback");
    }
    if !ops.is_empty() && !ras_recipe_done {
        let movable: Vec<bool> = mi
            .kind
            .iter()
            .map(|k| matches!(k, VKind::Free(_) | VKind::Seed(_)))
            .collect();
        let constrained: std::collections::HashSet<(usize, usize)> = mi
            .constraints
            .iter()
            .map(|c| (c[0].min(c[1]), c[0].max(c[1])))
            .chain(ras_cart_edges.iter().copied())
            .collect();
        let sizing = mi.sizing.clone();
        let size = move |f: usize, p: Point| sizing.get(f).map_or(f64::INFINITY, |s| s.eval(p));
        let mut ctx = cleanup::Ctx {
            cells: &mut cl,
            points: &mut mi.points,
            movable: &movable,
            constrained: &constrained,
            size: &size,
        };
        stats.recipe = cleanup::apply(&mut ctx, &ops)?;
    }
    stats.merged_pairs = cl.merged_pairs;
    if cl.rings.is_empty() {
        return Err(FcError::NoMeshedRegion);
    }
    let mut used = vec![false; mi.points.len()];
    for r in &cl.rings {
        for &v in r {
            used[v] = true;
        }
    }
    let mut remap = vec![u32::MAX; mi.points.len()];
    let mut facepoints = Vec::new();
    for (v, u) in used.iter().enumerate() {
        if *u {
            remap[v] = u32::try_from(facepoints.len()).map_err(|_| FcError::Budget {
                what: "facepoints",
                limit: u32::MAX as usize,
            })?;
            let p = mi.points[v];
            facepoints.push(exact[v].unwrap_or([p[0] + origin[0], p[1] + origin[1]]));
        }
    }
    stats.vertices = facepoints.len();
    let rings: Vec<Vec<u32>> = cl
        .rings
        .iter()
        .map(|r| r.iter().map(|&v| remap[v]).collect())
        .collect();
    let placeholder = vec![[0.0, 0.0]; rings.len()];
    let mut topology = MeshTopology::from_cells(facepoints, rings, placeholder)?;
    // Intermediate face points (global coordinates), then centers on the true polygons.
    let global = |p: &Point| [p[0] + origin[0], p[1] + origin[1]];
    let fp_map: HashMap<(u32, u32), Vec<Point>> = face_points
        .iter()
        .filter(|((u, v), _)| remap[*u] != u32::MAX && remap[*v] != u32::MAX)
        .map(|(&(u, v), pts)| ((remap[u], remap[v]), pts.iter().map(global).collect()))
        .collect();
    let (cs, straight) = curved::attach_listing(&mut topology, &fp_map);
    stats.curved_faces = cs.curved_faces;
    stats.straightened_faces = cs.straightened_faces;
    let mut straightened = Vec::new();
    if !straight.is_empty() {
        let mut arc_of: HashMap<(u32, u32), usize> = HashMap::new();
        for (a, ids) in arc_vertices.iter().enumerate() {
            let faces = ids.windows(2).map(|w| ((remap[w[0]], remap[w[1]]), a));
            arc_of.extend(faces);
        }
        for (u, v) in straight {
            let Some(&a) = arc_of.get(&(u, v)) else {
                continue; // an interior face of a quad region
            };
            let [p, q] = [u, v].map(|i| topology.facepoints[i as usize]);
            let off = |x: &Point| predicates::point_segment_distance(*x, p, q);
            let bends = fp_map[&(u, v)].iter().copied();
            if let Some(at) = bends.max_by(|x, y| off(x).total_cmp(&off(y))) {
                straightened.push(Straightened {
                    arcs: trace.origins(input.arcs[a].id),
                    face_length: geom::distance(p, q),
                    distance: off(&at),
                    at,
                });
            }
        }
    }
    let faces_of = curved::cell_faces(&topology);
    // Centers are independent per cell (each reads only its own ring and
    // faces): computed in parallel, then stored in cell order.
    let centers: Vec<Point> = {
        let topology = &topology;
        let (faces_of, rings, points, cell_face) = (&faces_of, &cl.rings, &mi.points, &cl.face);
        crate::par::map(rings.len(), 2048, |ci| {
            let r = &rings[ci];
            // RAS2025 (v5): cells with a multipoint face use RAS2025's own
            // formulas (bilinear-patch quads, weighted triangles). Quad-patch
            // regions keep their own center computation below.
            if o.center_rule == input::CenterRule::Ras2025
                && face_type[cell_face[ci]] != RegionType::Quad
                && let Some(c) = curved::ras2025_smooth_center(topology, &faces_of[ci], ci)
            {
                return c;
            }
            let pts: Vec<Point> = r.iter().map(|&v| points[v]).collect();
            let full: Vec<Point> = curved::cell_polygon(topology, &faces_of[ci], ci)
                .iter()
                .map(|p| [p[0] - origin[0], p[1] - origin[1]])
                .collect();
            let c = cells::center(&pts, &full, o.center_margin, o.center_rule);
            global(&c)
        })
    };
    topology.centers = centers;
    let quality = quality::measure(&topology);

    let mut regions: Vec<RegionInfo> = ar
        .faces
        .iter()
        .enumerate()
        .map(|(f, pf)| RegionInfo {
            name: face_spec[f].and_then(|ri| input.regions[ri].name.clone()),
            kind: type_label(face_type[f]),
            spec: face_spec[f],
            outer_area: pf.outer_area,
            inner_boundaries: pf.holes.len(),
            cells: 0,
        })
        .collect();
    for &f in &cl.face {
        regions[f].cells += 1;
    }
    for (kind, native_regions, reason) in [
        (
            RegionType::Triangular,
            stats.ras_paved_regions,
            "ras2025-triangular-fallback",
        ),
        (
            RegionType::Cartesian,
            stats.ras_cartesian_regions,
            "ras2025-cartesian-fallback",
        ),
        (
            RegionType::Quad,
            stats.ras_quad_patches,
            "ras2025-quad-fallback",
        ),
    ] {
        if face_type.iter().filter(|&&t| t == kind).count() > native_regions {
            equivalence_reasons.push(reason);
        }
    }
    if stats.straightened_faces > 0 {
        equivalence_reasons.push("ras2025-face-straightening");
    }
    equivalence_reasons.sort_unstable();
    equivalence_reasons.dedup();
    let mesh = FaceCentricMesh {
        topology,
        cell_region: cl.face,
        cell_kind: cl.kind,
        regions,
        stats,
        quality,
        equivalence_reasons,
    };
    let on_arcs = (arc_vertices.iter().enumerate())
        .map(|(a, ids)| {
            let used = ids.iter().map(|&v| remap[v]).filter(|&v| v != u32::MAX);
            (trace.origins(input.arcs[a].id), used.collect())
        })
        .collect();
    let notes = Notes {
        left_out: trace.left_out,
        hanging: trace.hanging,
        straightened,
        on_arcs,
    };
    Ok(Generated::Mesh(Box::new((mesh, notes))))
}

fn equivalence_controls(input: &FaceCentricInput) -> Vec<&'static str> {
    let options = &input.options;
    let mut reasons = Vec::new();
    if input
        .derivation
        .as_ref()
        .is_some_and(|value| value["mapping"] == from701::MAPPING)
    {
        reasons.push("derived-7x-conceptual-input");
    }
    if options.arc_rules != input::ArcRules::Ras2025 {
        reasons.push("ras2025-legacy-arc-rules");
    }
    if !options.recipe.trim().is_empty() && !is_default_recipe(&options.recipe) {
        reasons.push("ras2025-custom-recipe");
    }
    if options.center_rule != input::CenterRule::Ras2025
        || options.center_margin != input::Options::default().center_margin
    {
        reasons.push("ras2025-center-override");
    }
    if options.fix_conceptual {
        reasons.push("ras2025-conceptual-repair");
    }
    if options.merge_triangles {
        reasons.push("ras2025-triangle-merge-override");
    }
    reasons
}

impl FaceCentricMesh {
    /// JSON dump: topology (same layout as `legacy-compare --dump`) plus
    /// per-cell region/kind, regions, build statistics and quality metrics.
    pub fn to_json(&self) -> serde_json::Value {
        let m = &self.topology;
        let faces: Vec<serde_json::Value> = m
            .faces
            .iter()
            .map(|f| serde_json::json!({"a": f.a, "b": f.b, "cell0": f.cell0, "cell1": f.cell1, "interior": f.interior}))
            .collect();
        serde_json::json!({
            "schema": "face-centric-mesh/v0",
            "output_target": "HEC-RAS 7.x mesh topology (no HDF writer yet)",
            "facepoints": m.facepoints,
            "cells": m.cells,
            "centers": m.centers,
            "faces": faces,
            "cell_region": self.cell_region,
            "cell_kind": self.cell_kind.iter().map(|k| k.label()).collect::<Vec<_>>(),
            "regions": self.regions,
            "stats": self.stats,
            "quality": self.quality,
        })
    }
}

#[cfg(test)]
mod tests;
