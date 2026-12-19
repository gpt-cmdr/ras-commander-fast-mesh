//! `legacy_701` mesher (v2): seed points + perimeter polygon + enforced lines
//! -> HEC-RAS 7.0.1-style cell-centric mesh -> [`MeshTopology`].
//!
//! Evidence and discrepancies against HEC-RAS-written meshes are documented in
//! `docs/legacy-mesher.md`. In the reference corpus every real cell's
//! computational center equals its seed point, so seeds are used as centers.
//!
//! Pipeline:
//! 1. Validate and normalize inputs; translate near the origin.
//! 2. Delaunay triangulation of the seeds (`spade`, robust predicates).
//! 3. Voronoi vertices = triangle circumcenters. Circumcenters joined by a dual
//!    edge shorter than `vertex_merge_rel` x seed distance are merged
//!    (cocircular seeds), and in the HEC pipeline so are those joined by an
//!    edge shorter than `Min Face Length Ratio` x seed distance: HEC-RAS never
//!    builds that face.
//! 4. Each Voronoi edge (a segment, or a ray for convex-hull edges) is clipped
//!    against the perimeter. Crossing points become perimeter facepoints and are
//!    shared by the interior face and the two perimeter faces they bound.
//! 5. The perimeter is split at crossings into perimeter faces; perimeter
//!    vertices between two crossings become the face's intermediate points.
//! 6. Each cell's directed boundary edges are chained into one CCW ring.
//! 7. HEC pipeline ([`hec`], default): facepoint placement, iterative perimeter
//!    split, magnetization onto the enforced lines given to
//!    [`generate_with_lines`], line points on faces, short-face collapse passes.
//!    v1 pipeline (`hec_pipeline = false`): one fitted perimeter split, then a
//!    ratio collapse placed by [`InteriorMerge`] and a side-limit collapse.
//!
//! Seeds come from the caller (HEC-RAS's stored points) or from
//! [`seeds::generate_seeds`] (RAS Mapper 7.0.1 rules by default). HEC's
//! construction order comes from an emulation of its own TIN ([`mesh_tin`]).
//! Not implemented: holes, multi-part perimeters, and cells whose clipped
//! region is disconnected.

pub mod cell_faces;
pub mod clearing_tin;
pub mod clipper;
pub mod compare;
pub mod construction;
mod mesh_numbering;
pub mod mesh_tin;
pub mod netpow;
mod point_clearing;
pub mod predicates;
pub mod ringindex;
pub mod seeds;
pub mod seeds701;
mod tin_geometry;
pub mod x87;

use crate::fxhash::{FxHashMap as HashMap, FxHashSet as HashSet};
use crate::geom::{self, Point};
use crate::settings::LegacyMeshSettings;
use crate::table_layout::LayoutHints;
use crate::topology::{self, MeshTopology, TopologyError};
use predicates::{circumcenter, orient, segments_intersect, side};
use spade::{DelaunayTriangulation, Point2, Triangulation};
use std::collections::BTreeMap;
use std::fmt;
use std::sync::Arc;

#[derive(Debug, Clone)]
pub struct LegacyOptions {
    /// Merge two Voronoi vertices when the face between them is shorter than this
    /// fraction of the distance between the two seeds it separates.
    pub vertex_merge_rel: f64,
    /// The O(n^2) perimeter self-intersection check runs only when the polygon
    /// has at most this many vertices.
    pub max_self_intersection_check: usize,
    /// Split a perimeter face at its farthest outward intermediate vertex when the
    /// area between the face polyline and its chord is at least this fraction of
    /// the cell's chord-ring area. 0 disables. Fitted to HEC-RAS 6.2/6.3 meshes:
    /// bracketed in (0.197, 0.2001]; see `docs/legacy-mesher.md`.
    pub perimeter_split_area_frac: f64,
    /// Collapse an interior face shorter than this fraction of the distance between
    /// the two cell centers it separates. 0 disables. Fitted to HEC-RAS 6.2/6.3
    /// meshes: bracketed in (0.0474, 0.0507) if Muncie's breakline zone is included,
    /// (0.0305, 0.0653) without it; see `docs/legacy-mesher.md`. This is the
    /// area's `Min Face Length Ratio` setting: use [`LegacyOptions::from_settings`].
    pub short_face_rel: f64,
    /// Precomputed effective ratio (`settings::effective_min_face_length_ratio`
    /// applied once to `short_face_rel` by the pipeline, which also carries the
    /// same value to the HDF writer). When set, the HEC pipeline consumes it
    /// verbatim, so an authored `0.0` collapses at the exact `0.05_f64` clamp
    /// floor instead of disabling collapse. `None` (direct API / CLI override)
    /// keeps the raw semantics: `0.0` disables, positive values are widened and
    /// clamped here.
    pub effective_short_face_rel: Option<f64>,
    /// Magnetize facepoints onto the enforced lines given to
    /// [`generate_with_lines`] (HEC-RAS 7.0.1 rule, [`hec`]). On by default.
    pub enforce_breaklines: bool,
    /// Follow HEC-RAS 7.0.1's construction ([`hec`]): short faces are never
    /// built, interior facepoints are placed from the lowest-index cell,
    /// perimeter cells are split iteratively, lines are magnetized and short
    /// faces collapse in passes. `false` selects the v1 fitted pipeline
    /// (`interior_merge`, `max_sides`, single perimeter split).
    pub hec_pipeline: bool,
    /// SI project units: HEC's TIN filter tolerance is 0.03 m instead of 0.1 ft.
    pub si_units: bool,
    /// Placement of a facepoint merged by an interior-only short-face collapse.
    pub interior_merge: InteriorMerge,
    /// v1 pipeline only: cells above this many sides have their shortest
    /// collapsible interior face collapsed. 0 disables. HEC-RAS 7.0.1 itself
    /// rejects a mesh with a cell above 8 sides (`MaxFacesPerCellExceeded`).
    pub max_sides: usize,
    /// Which HEC-RAS program builds the mesh being reproduced. It decides the
    /// floating-point arithmetic of HEC's TIN, and with it the face, facepoint
    /// and fan numbering (never the geometry).
    pub hec_host: TargetHost,
    /// Replay HEC-RAS's face construction and perimeter checks ([`cell_faces`])
    /// on every mesh, not only where a clipped region is disconnected.
    pub hec_face_checks: bool,
}

/// The HEC-RAS 7.0.1 program whose mesh is reproduced.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum TargetHost {
    /// Geometry preprocessing (`Ras.exe`) compiling the area from its text
    /// seeds: what HEC-RAS writes when it rebuilds a mesh. `Ras.exe` is 32-bit
    /// and meshes up to 5500 cells in process at x87 extended precision.
    #[default]
    RasExe,
    /// RAS Mapper (64-bit), including RAS Commander's `GeomMesh.generate`:
    /// double precision for every mesh.
    RasMapper,
}

impl TargetHost {
    /// TIN arithmetic for an area of `cells` cells.
    pub fn tin_arithmetic(self, cells: usize) -> mesh_tin::TinArithmetic {
        match self {
            TargetHost::RasExe if cells <= mesh_tin::RAS_EXE_IN_PROCESS_MAX_CELLS => {
                mesh_tin::TinArithmetic::X87Extended
            }
            _ => mesh_tin::TinArithmetic::Double,
        }
    }
}

/// Where a short-face collapse puts the merged facepoint when neither
/// endpoint is fixed (on the perimeter or a breakline).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum InteriorMerge {
    /// Mean of the merged facepoints (v0 behavior).
    Mean,
    /// The point equidistant (least squares) from the seeds of every cell
    /// around the merged facepoint except one of the two cells the face
    /// separated; of the two choices, the one nearer the face midpoint. This
    /// is the Voronoi vertex the cluster would have if the collapsed face's
    /// cells no longer touched. Reproduces HEC-RAS on LockHaven.
    Equidistant,
}

impl LegacyOptions {
    /// Options for an area: the short-face ratio comes from the area's
    /// `Min Face Length Ratio` setting; the other fields are internal constants
    /// (HEC-RAS stores no setting for them).
    pub fn from_settings(s: &LegacyMeshSettings) -> Self {
        Self {
            short_face_rel: s.min_face_length_ratio.value,
            ..Self::default()
        }
    }
}

impl Default for LegacyOptions {
    fn default() -> Self {
        Self {
            vertex_merge_rel: 1e-9,
            max_self_intersection_check: 4096,
            perimeter_split_area_frac: 0.2,
            short_face_rel: crate::settings::DEFAULT_MIN_FACE_LENGTH_RATIO,
            effective_short_face_rel: None,
            enforce_breaklines: true,
            hec_pipeline: true,
            si_units: false,
            interior_merge: InteriorMerge::Equidistant,
            max_sides: 8,
            hec_host: TargetHost::default(),
            hec_face_checks: false,
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub enum LegacyError {
    NonFinite {
        what: &'static str,
        index: usize,
    },
    TooFewSeeds {
        count: usize,
    },
    DuplicateSeed {
        first: usize,
        second: usize,
    },
    DegeneratePerimeter {
        vertices: usize,
    },
    PerimeterSelfIntersection {
        segment_a: usize,
        segment_b: usize,
    },
    SeedOutsidePerimeter {
        seed: usize,
    },
    Triangulation(String),
    CollinearSeeds,
    DegenerateTriangle {
        face: usize,
    },
    InconsistentClipping {
        detail: String,
    },
    PerimeterNotCrossed,
    EmptyCell {
        cell: usize,
    },
    PinchedCell {
        cell: usize,
    },
    DisconnectedCell {
        cell: usize,
        loops: usize,
    },
    /// HEC-RAS 7.0.1 rejects the mesh: "n face errors detected on the
    /// perimeter of the mesh" (`FacePerimeterConnectionError`), with these
    /// cells ([`cell_faces`]).
    FacePerimeterConnection {
        cells: Vec<u32>,
    },
    /// HEC-RAS 7.0.1 rejects the mesh: "Total area from all cells does not
    /// match the perimeter area" (`CellAreaTotalError`), naming `cell` when it
    /// holds more than 1% of the area. A disconnected clipped cell always
    /// causes it.
    CellAreaTotal {
        cell: Option<u32>,
    },
    /// HEC-RAS 7.0.1 rejects the mesh: seeds within the TIN filter tolerance
    /// of an earlier point (`DuplicatePoints`), with RAS Mapper's bad indexes
    /// ([`mesh_tin::hec_duplicates`]).
    DuplicatePoints {
        seeds: Vec<u32>,
    },
    /// A disconnected clipped cell whose HEC-RAS outcome the replay does not
    /// model ([`cell_faces::Verdict::Unsupported`]).
    UnsupportedPerimeterConnection {
        detail: String,
    },
    /// HEC-RAS 7.0.1 rejects the mesh: "n cell(s) are not connected to the
    /// mesh" (`DisconnectedGraphs`). The cells outside the largest group of
    /// face-connected cells, group by group in order of each group's lowest
    /// cell.
    DisconnectedGraphs {
        cells: Vec<u32>,
    },
    /// A multi-part perimeter is not supported by the v1 clipped construction
    /// (`hec_pipeline = false`).
    MultiPartPerimeter {
        parts: usize,
    },
    /// A perimeter part winds the wrong way for its nesting depth: an outer
    /// part must run counter-clockwise and a hole clockwise (after HEC's
    /// whole-polygon normalization).
    InconsistentPerimeterParts {
        part: usize,
    },
    /// A face of zero length survived construction (never emitted).
    ZeroLengthFace {
        face: usize,
    },
    Topology(TopologyError),
}

impl fmt::Display for LegacyError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{self:?}")
    }
}

impl std::error::Error for LegacyError {}

impl From<TopologyError> for LegacyError {
    fn from(e: TopologyError) -> Self {
        Self::Topology(e)
    }
}

/// Counters describing one generation run.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct BuildStats {
    pub seeds: usize,
    pub triangles: usize,
    pub perimeter_vertices: usize,
    pub perimeter_reversed: bool,
    /// Parts of the perimeter (outer rings and holes).
    pub perimeter_parts: usize,
    pub perimeter_self_intersection_checked: bool,
    /// Triangles whose circumcenter was merged into another class.
    pub merged_circumcenters: usize,
    /// Voronoi edges dropped because both endpoints merged.
    pub collapsed_voronoi_edges: usize,
    pub voronoi_edges: usize,
    pub perimeter_crossings: usize,
    pub interior_faces: usize,
    pub perimeter_faces: usize,
    /// Perimeter faces split at an intermediate perimeter vertex.
    pub perimeter_vertex_splits: usize,
    /// Interior faces removed by short-face collapse.
    pub short_faces_collapsed: usize,
    /// Short faces left in place because collapsing would leave a cell with fewer
    /// than three vertices, or both endpoints lie on the perimeter.
    pub short_faces_kept: usize,
    pub max_sides: usize,
    pub cells_over_8_sides: usize,
    /// Clipped Voronoi intervals of zero length that were not emitted as faces.
    pub zero_length_intervals_dropped: usize,
    /// Perimeter crossings dropped because their Voronoi edge had already left
    /// the area (HEC pipeline; [`drop_reentries`]).
    pub reentries_dropped: usize,
    /// Short faces left in place because an earlier collapse lengthened them.
    pub short_faces_regrown: usize,
    /// Cells whose clipped region is disconnected, built as HEC-RAS does
    /// ([`disconnected_ring`]).
    pub disconnected_cells: usize,
    /// HEC-RAS's verdict on the mesh's perimeter connections, when replayed
    /// ([`cell_faces`]).
    pub hec_face_verdict: Option<cell_faces::Verdict>,
    /// Intermediate points on interior faces (enforced-line vertices).
    pub breakline_interior_points: usize,
    /// Faces collapsed to bring a cell within `max_sides`.
    pub side_limit_collapses: usize,
    /// Voronoi edges whose sides came from the triangulation's orientation
    /// because merged circumcenters moved them off the seeds' bisector.
    pub topological_sides: usize,
    /// Counters of the HEC-RAS 7.0.1 stages ([`hec`]).
    pub hec: construction::ConstructionStats,
    /// Wall time of each construction stage, in milliseconds, in order.
    pub timings_ms: Vec<(&'static str, f64)>,
}

#[derive(Debug, Clone)]
pub struct LegacyMesh {
    pub topology: MeshTopology,
    pub stats: BuildStats,
    /// HEC-RAS's facepoint-fan starts, when the topology carries HEC's
    /// numbering (pass to [`crate::table_layout::derive_with`]).
    pub layout: Option<LayoutHints>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
enum End {
    Node(u32),
    Far,
}

struct Crossing {
    edge: usize,
    seg: usize,
    s: f64,
    t: f64,
    point: Point,
    /// Voronoi edge enters the area here (its start lies outside).
    enters: bool,
    node: u32,
    /// Voronoi vertex class when the crossing is exactly at an edge endpoint
    /// (a circumcenter on the perimeter). The crossing then reuses that vertex's
    /// node, so no zero-length interior face is created.
    at_vertex: Option<u32>,
    /// Moved onto the seeds' bisector (HEC pipeline, merged circumcenter).
    relocated: bool,
}

/// Perimeter face from node `a` to node `b` (CCW), owned by real cell `cell`.
struct PFace {
    a: u32,
    b: u32,
    cell: u32,
    interior: Vec<Point>,
}

struct VEdge {
    p: Point,
    q: Point,
    p_end: End,
    q_end: End,
    left: u32,
    right: u32,
}

fn check_finite(what: &'static str, pts: &[Point]) -> Result<(), LegacyError> {
    match pts
        .iter()
        .position(|p| !p[0].is_finite() || !p[1].is_finite())
    {
        Some(index) => Err(LegacyError::NonFinite { what, index }),
        None => Ok(()),
    }
}

/// Remove a closing duplicate and consecutive duplicates; orient CCW.
fn normalize_perimeter(raw: &[Point]) -> (Vec<Point>, bool) {
    let mut ring: Vec<Point> = Vec::with_capacity(raw.len());
    for &p in raw {
        if ring.last() != Some(&p) {
            ring.push(p);
        }
    }
    while ring.len() > 1 && ring.first() == ring.last() {
        ring.pop();
    }
    let reversed = geom::signed_area(&ring) < 0.0;
    if reversed {
        ring.reverse();
    }
    (ring, reversed)
}

/// The perimeter's parts, one after another, with the successor of each
/// vertex in its part and each part's `[start, end)` range.
pub(crate) struct Parts {
    pub ring: Vec<Point>,
    pub next: Vec<usize>,
    pub ranges: Vec<(usize, usize)>,
    pub reversed: bool,
}

impl Parts {
    /// HEC-RAS's `GetCCWPerimeter` on a polygon of several parts: the whole
    /// polygon is reversed (as a closed point list, parts in reverse order)
    /// when the parts' summed area is clockwise. One part keeps the
    /// single-ring normalization. Each part must then wind counter-clockwise
    /// at even nesting depth and clockwise inside an odd number of other parts
    /// (a hole), or the area's interior is ambiguous.
    fn new(raw: &[Vec<Point>]) -> Result<Self, LegacyError> {
        let mut parts: Vec<Vec<Point>> = Vec::with_capacity(raw.len());
        let mut reversed = false;
        if raw.len() == 1 {
            let (r, rev) = normalize_perimeter(&raw[0]);
            parts.push(r);
            reversed = rev;
        } else {
            for part in raw {
                let mut r: Vec<Point> = Vec::with_capacity(part.len());
                for &p in part {
                    if r.last() != Some(&p) {
                        r.push(p);
                    }
                }
                while r.len() > 1 && r.first() == r.last() {
                    r.pop();
                }
                if r.len() < 3 {
                    return Err(LegacyError::DegeneratePerimeter { vertices: r.len() });
                }
                parts.push(r);
            }
            let total: f64 = parts.iter().map(|r| geom::signed_area(r)).sum();
            if total < 0.0 {
                reversed = true;
                parts.reverse();
                for r in &mut parts {
                    r[1..].reverse();
                }
            }
            for (i, r) in parts.iter().enumerate() {
                let depth = parts
                    .iter()
                    .enumerate()
                    .filter(|&(j, o)| j != i && predicates::inside(r[0], o))
                    .count();
                if (geom::signed_area(r) > 0.0) != (depth % 2 == 0) {
                    return Err(LegacyError::InconsistentPerimeterParts { part: i });
                }
            }
        }
        let mut out = Parts {
            ring: Vec::new(),
            next: Vec::new(),
            ranges: Vec::new(),
            reversed,
        };
        for r in parts {
            let s = out.ring.len();
            out.ring.extend_from_slice(&r);
            let e = out.ring.len();
            out.next
                .extend((s..e).map(|i| if i + 1 == e { s } else { i + 1 }));
            out.ranges.push((s, e));
        }
        Ok(out)
    }

    /// Summed signed (counter-clockwise positive) area of the parts.
    pub(crate) fn area(&self) -> f64 {
        self.ranges
            .iter()
            .map(|&(s, e)| geom::signed_area(&self.ring[s..e]))
            .sum()
    }
}

fn self_intersection(ring: &[Point], next: &[usize]) -> Option<(usize, usize)> {
    let n = ring.len();
    for i in 0..n {
        let (a, b) = (ring[i], ring[next[i]]);
        for j in i + 1..n {
            if next[i] == j || next[j] == i {
                continue; // Adjacent segments.
            }
            let (p, q) = (ring[j], ring[next[j]]);
            if segments_intersect(a, b, p, q) {
                return Some((i, j));
            }
        }
    }
    None
}

struct UnionFind(Vec<u32>);

impl UnionFind {
    fn find(&mut self, mut x: u32) -> u32 {
        while self.0[x as usize] != x {
            let up = self.0[self.0[x as usize] as usize];
            self.0[x as usize] = up;
            x = up;
        }
        x
    }
    fn union(&mut self, a: u32, b: u32) {
        let (ra, rb) = (self.find(a), self.find(b));
        // Smaller index becomes the representative: deterministic.
        if ra < rb {
            self.0[rb as usize] = ra;
        } else if rb < ra {
            self.0[ra as usize] = rb;
        }
    }
}

/// Generate a legacy (cell-centric Voronoi) mesh from seeds and a perimeter.
///
/// `seeds[i]` becomes real cell `i` with computational center `seeds[i]`.
/// The returned mesh is not validated; run [`crate::validate::validate`] on
/// `topology` (`legacy-compare` does).
pub fn generate(
    seeds: &[Point],
    perimeter: &[Point],
    opts: &LegacyOptions,
) -> Result<LegacyMesh, LegacyError> {
    generate_with_lines(seeds, perimeter, &[], opts)
}

/// The construction translation: `p - origin`, with values below 1e-30 set to 0.
fn translated(origin: Point, p: Point) -> Point {
    let snap = |v: f64| if v.abs() < 1e-30 { 0.0 } else { v };
    [snap(p[0] - origin[0]), snap(p[1] - origin[1])]
}

/// What the replay of HEC's face checks reads besides the TIN.
struct ReplayCtx<'a> {
    ring_abs: &'a [Point],
    nxt: &'a [usize],
    /// The perimeter in construction coordinates ([`translated`]).
    ring: &'a [Point],
    origin: Point,
    arith: mesh_tin::TinArithmetic,
    ratio: f64,
    filter_tol: f64,
}

/// HEC-RAS's face construction and perimeter checks on its own TIN
/// ([`cell_faces`]), in absolute coordinates. `rix` indexes `ctx.ring`.
fn replay_verdict(
    ctx: &ReplayCtx,
    rix: &ringindex::RingIndex,
    order: &mesh_tin::TinOrder,
    centers: &[Point],
) -> cell_faces::Verdict {
    let tr = |p: Point| translated(ctx.origin, p);
    let (ring, nxt, filter_tol) = (ctx.ring, ctx.nxt, ctx.filter_tol);
    let inside_buffered =
        |p: Point| rix.inside(p) && rix.farther_than(p, filter_tol / 10.0, seg_point_distance);
    let inputs = cell_faces::Inputs {
        order,
        centers,
        perimeter: ctx.ring_abs,
        perimeter_next: ctx.nxt,
        perimeter_diag: tin_geometry::extent_diagonal(ctx.arith, ctx.ring_abs),
        arith: ctx.arith,
        ratio: ctx.ratio,
        filter_tol,
    };
    let crosses = |a: Point, b: Point| {
        let (a, b) = (tr(a), tr(b));
        let bb = [
            a[0].min(b[0]),
            a[1].min(b[1]),
            a[0].max(b[0]),
            a[1].max(b[1]),
        ];
        rix.any_segment_in(bb, |k| {
            let (c, d) = (ring[k], ring[nxt[k]]);
            side(a, b, c) * side(a, b, d) <= 0 && side(c, d, a) * side(c, d, b) <= 0
        })
    };
    cell_faces::replay(
        &inputs,
        |p| inside_buffered(tr(p)),
        |p| rix.inside(tr(p)),
        crosses,
    )
}

/// A pure computation running on a helper thread. It is only created when
/// [`threads_enabled`]; otherwise the caller computes inline, at the place
/// where it uses the result, exactly as a single-threaded run.
///
/// Observably, a helper run is the same as computing the result inline at the
/// join point:
/// - its `netpow` call counts are kept on the helper ([`netpow::begin_capture`])
///   and added to the process counters only when the result is used, so work
///   that is discarded (an early error return) is not counted;
/// - it runs quietly: a panic on the helper prints nothing, and
///   [`Self::join_or`] then redoes the work on the calling thread, which
///   panics (or returns) as the inline computation would;
/// - dropping it unused waits for the thread, so no work outlives the call.
pub(crate) struct Background<T: Send + 'static> {
    handle: Option<std::thread::JoinHandle<(Option<T>, netpow::Captured)>>,
}

/// Whether helper threads may be used: not with `FAST_MESH_THREADS=0` or `1`,
/// nor on a single processor, nor inside `crate::par::with_threads(1, ...)`.
pub(crate) fn threads_enabled() -> bool {
    crate::par::threads() > 1
}

std::thread_local! {
    /// Set while a helper runs [`run_quietly`]: its panics are not printed.
    static QUIET: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Wrap the process panic hook once so that it stays silent on helper threads
/// inside [`run_quietly`] and calls the previous hook everywhere else.
fn install_quiet_hook() {
    static ONCE: std::sync::Once = std::sync::Once::new();
    ONCE.call_once(|| {
        let previous = std::panic::take_hook();
        std::panic::set_hook(Box::new(move |info| {
            if !QUIET.with(|q| q.get()) {
                previous(info);
            }
        }));
    });
}

/// Run `f` on a helper thread: `None` if it panicked (quietly), with the
/// `netpow` counts it made.
pub(crate) fn run_quietly<T>(f: impl FnOnce() -> T) -> (Option<T>, netpow::Captured) {
    install_quiet_hook();
    QUIET.with(|q| q.set(true));
    netpow::begin_capture();
    let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(f)).ok();
    let counts = netpow::end_capture();
    QUIET.with(|q| q.set(false));
    (r, counts)
}

impl<T: Send + 'static> Background<T> {
    /// `None` when helper threads are off or the thread cannot be created:
    /// the caller then computes inline.
    #[cfg(test)]
    pub(crate) fn spawn(f: impl FnOnce() -> T + Send + 'static) -> Option<Self> {
        Self::spawn_with_threads(crate::par::threads(), f)
    }

    /// Like [`Self::spawn`], capping nested `crate::par` calls on the helper
    /// thread to `helper_threads` so concurrent main-thread work does not
    /// oversubscribe the process budget.
    pub(crate) fn spawn_with_threads(
        helper_threads: usize,
        f: impl FnOnce() -> T + Send + 'static,
    ) -> Option<Self> {
        if crate::par::threads() <= 1 {
            return None;
        }
        install_quiet_hook();
        let cap = helper_threads.max(1);
        let handle = std::thread::Builder::new()
            .name("fast-mesh-helper".into())
            .spawn(move || crate::par::with_threads(cap, || run_quietly(f)))
            .ok()?;
        Some(Self {
            handle: Some(handle),
        })
    }

    /// The helper's result (its `netpow` counts are added now), or, when it
    /// panicked, `redo()` on this thread.
    pub(crate) fn join_or(mut self, redo: impl FnOnce() -> T) -> T {
        let joined = self.handle.take().and_then(|h| h.join().ok());
        match joined {
            Some((Some(v), counts)) => {
                netpow::add_captured(counts);
                v
            }
            _ => redo(),
        }
    }
}

impl<T: Send + 'static> Drop for Background<T> {
    fn drop(&mut self) {
        if let Some(h) = self.handle.take() {
            // Unused: wait for it and discard its result and counts.
            let _ = h.join();
        }
    }
}

type TinOutcome = (
    Result<Arc<mesh_tin::TinOrder>, mesh_tin::MeshTinError>,
    Option<cell_faces::Verdict>,
);

/// Shared handoff slot that returns a moved [`mesh_tin::TinCache`] back to the
/// caller even if helper thread creation fails, the helper is dropped unused on
/// an earlier clipping error, or the helper unwinds.
type CacheSlot = Arc<std::sync::Mutex<Option<mesh_tin::TinCache>>>;

struct RestoreCache {
    slot: CacheSlot,
    cache: Option<mesh_tin::TinCache>,
}

impl Drop for RestoreCache {
    fn drop(&mut self) {
        if let Some(c) = self.cache.take()
            && let Ok(mut guard) = self.slot.lock()
        {
            *guard = Some(c);
        }
    }
}

fn restore_cache_from_slot(cache: &mut Option<&mut mesh_tin::TinCache>, slot: &Option<CacheSlot>) {
    if let (Some(dst), Some(slot)) = (cache.as_deref_mut(), slot.as_ref())
        && let Ok(mut guard) = slot.lock()
        && let Some(c) = guard.take()
    {
        *dst = c;
    }
}

fn take_tin(
    pending: &mut Option<Background<TinOutcome>>,
    cache_slot: &Option<CacheSlot>,
    cache: &mut Option<&mut mesh_tin::TinCache>,
    seeds: &[Point],
    ring_abs: &[Point],
    filter_tol: f64,
    arith: mesh_tin::TinArithmetic,
) -> TinOutcome {
    match pending.take() {
        Some(p) => {
            let outcome = p.join_or(|| {
                let t = mesh_tin::hec_order_with(seeds, ring_abs, filter_tol, arith).map(Arc::new);
                (t, None)
            });
            restore_cache_from_slot(cache, cache_slot);
            outcome
        }
        None => {
            restore_cache_from_slot(cache, cache_slot);
            let tin = match cache.as_deref_mut() {
                Some(c) => c.build_or_reuse(seeds, ring_abs, filter_tol, arith),
                None => mesh_tin::hec_order_with(seeds, ring_abs, filter_tol, arith).map(Arc::new),
            };
            (tin, None)
        }
    }
}

/// [`generate`] with enforced lines: the parts of every breakline, then every
/// structure centerline ([`compare::enforced_lines`]). With `enforce_breaklines` and the HEC pipeline,
/// facepoints are magnetized onto them ([`hec`]).
pub fn generate_with_lines(
    seeds: &[Point],
    perimeter: &[Point],
    lines: &[Vec<Point>],
    opts: &LegacyOptions,
) -> Result<LegacyMesh, LegacyError> {
    generate_with_parts(
        seeds,
        std::slice::from_ref(&perimeter.to_vec()),
        lines,
        opts,
    )
}

/// [`generate_with_lines`] reusing a multi-round [`mesh_tin::TinCache`] (used by
/// `mesh --repair`). Preserves the exact control flow and error precedence of
/// [`generate_with_lines`] while reusing TIN work across repair rounds.
pub fn generate_with_lines_cached(
    seeds: &[Point],
    perimeter: &[Point],
    lines: &[Vec<Point>],
    opts: &LegacyOptions,
    tin_cache: Option<&mut mesh_tin::TinCache>,
) -> Result<LegacyMesh, LegacyError> {
    generate_with_parts_inner(
        seeds,
        std::slice::from_ref(&perimeter.to_vec()),
        lines,
        opts,
        tin_cache,
    )
}

/// [`generate_with_lines`] for a perimeter of several parts: disjoint
/// polygons and holes (a hole winds the other way round). HEC-RAS 7.0.1's
/// construction runs on the polygon as a whole and rejects a mesh whose cells
/// fall into separate groups (`DisconnectedGraphs`).
pub fn generate_with_parts(
    seeds: &[Point],
    perimeter_parts: &[Vec<Point>],
    lines: &[Vec<Point>],
    opts: &LegacyOptions,
) -> Result<LegacyMesh, LegacyError> {
    generate_with_parts_inner(seeds, perimeter_parts, lines, opts, None)
}

fn generate_with_parts_inner(
    seeds: &[Point],
    perimeter_parts: &[Vec<Point>],
    lines: &[Vec<Point>],
    opts: &LegacyOptions,
    mut tin_cache: Option<&mut mesh_tin::TinCache>,
) -> Result<LegacyMesh, LegacyError> {
    check_finite("seed", seeds)?;
    if perimeter_parts.is_empty() {
        return Err(LegacyError::DegeneratePerimeter { vertices: 0 });
    }
    for part in perimeter_parts {
        check_finite("perimeter", part)?;
    }
    if seeds.len() < 3 {
        return Err(LegacyError::TooFewSeeds { count: seeds.len() });
    }
    if seeds.len() > (i32::MAX as usize) / 4 {
        return Err(LegacyError::Topology(TopologyError::TooManyElements {
            what: "seeds",
            count: seeds.len(),
        }));
    }
    let mut stats = BuildStats {
        seeds: seeds.len(),
        ..Default::default()
    };
    let mut clock = std::time::Instant::now();
    let lap = |stats: &mut BuildStats, clock: &mut std::time::Instant, name: &'static str| {
        stats
            .timings_ms
            .push((name, clock.elapsed().as_secs_f64() * 1e3));
        *clock = std::time::Instant::now();
    };

    let parts = Parts::new(perimeter_parts)?;
    if parts.ranges.len() > 1 && !opts.hec_pipeline {
        return Err(LegacyError::MultiPartPerimeter {
            parts: parts.ranges.len(),
        });
    }
    let ring_abs = parts.ring.clone();
    let nxt = parts.next.clone();
    stats.perimeter_reversed = parts.reversed;
    stats.perimeter_vertices = ring_abs.len();
    stats.perimeter_parts = parts.ranges.len();
    if ring_abs.len() < 3 || parts.area() == 0.0 {
        return Err(LegacyError::DegeneratePerimeter {
            vertices: ring_abs.len(),
        });
    }

    // Translate so construction arithmetic runs near the origin.
    let (mut x0, mut y0, mut x1, mut y1) =
        (f64::INFINITY, f64::INFINITY, -f64::INFINITY, -f64::INFINITY);
    for p in ring_abs.iter().chain(seeds) {
        x0 = x0.min(p[0]);
        y0 = y0.min(p[1]);
        x1 = x1.max(p[0]);
        y1 = y1.max(p[1]);
    }
    let origin = [x0, y0];
    let tr = |p: Point| translated(origin, p);
    let ring: Vec<Point> = ring_abs.iter().map(|&p| tr(p)).collect();
    let pts: Vec<Point> = seeds.iter().map(|&p| tr(p)).collect();
    let diag = (x1 - x0).hypot(y1 - y0).max(1.0);
    let center = [0.5 * (x1 - x0), 0.5 * (y1 - y0)];

    if ring.len() <= opts.max_self_intersection_check {
        stats.perimeter_self_intersection_checked = true;
        if let Some((a, b)) = self_intersection(&ring, &nxt) {
            return Err(LegacyError::PerimeterSelfIntersection {
                segment_a: a,
                segment_b: b,
            });
        }
    }

    // Exact duplicate seeds (spade would silently merge them).
    // `+ 0.0` maps -0.0 to +0.0, so numerically equal seeds sort together.
    let canon = |v: f64| v + 0.0;
    let mut order: Vec<usize> = (0..pts.len()).collect();
    order.sort_by(|&a, &b| {
        canon(seeds[a][0])
            .total_cmp(&canon(seeds[b][0]))
            .then(canon(seeds[a][1]).total_cmp(&canon(seeds[b][1])))
            .then(a.cmp(&b))
    });
    for w in order.windows(2) {
        if seeds[w[0]] == seeds[w[1]] {
            return Err(LegacyError::DuplicateSeed {
                first: w[0].min(w[1]),
                second: w[0].max(w[1]),
            });
        }
    }
    let rix = ringindex::RingIndex::with_next(&ring, nxt.iter().map(|&v| v as u32).collect());
    // Exactness: `rix.inside` is pure and read-only; returning the earliest
    // outside seed per ordered chunk preserves `pts.iter().position(...)`.
    let outside_seed = crate::par::map_ranges(pts.len(), 4096, |mut range| {
        range.find(|&i| !rix.inside(pts[i]))
    })
    .into_iter()
    .flatten()
    .next();
    if let Some(seed) = outside_seed {
        return Err(LegacyError::SeedOutsidePerimeter { seed });
    }

    let per_diag = {
        let b = ring.iter().fold(
            [f64::INFINITY, f64::INFINITY, -f64::INFINITY, -f64::INFINITY],
            |b, p| {
                [
                    b[0].min(p[0]),
                    b[1].min(p[1]),
                    b[2].max(p[0]),
                    b[3].max(p[1]),
                ]
            },
        );
        (b[2] - b[0]).hypot(b[3] - b[1])
    };
    let filter_tol = (if opts.si_units { 0.03 } else { 0.1_f64 }).min(per_diag * 1e-4);
    let hec_ratio = match (opts.hec_pipeline, opts.effective_short_face_rel) {
        (true, Some(ratio)) => ratio,
        (true, None) if opts.short_face_rel > 0.0 => {
            crate::settings::effective_min_face_length_ratio(opts.short_face_rel)
        }
        _ => 0.0,
    };
    lap(&mut stats, &mut clock, "validate");

    // HEC's own TIN depends only on the seeds, the perimeter, and the filter
    // tolerance, and so does the replay of HEC's face checks on it (always run
    // with `hec_face_checks`). Start the helper before `spade` so it overlaps
    // both `spade`'s sequential bulk-load and the Voronoi construction; cap it
    // to 1 thread and reserve `nt - 1` threads for the main thread's parallel
    // phases until `take_tin`. If `spade` or circumcenters fail early, dropping
    // `pending_tin` discards its `netpow` counts and restores `TinCache`.
    let arith = opts.hec_host.tin_arithmetic(seeds.len());
    let mut cache_slot: Option<CacheSlot> = None;
    let mut pending_tin: Option<Background<TinOutcome>> = if opts.hec_pipeline && threads_enabled()
    {
        let (s, r, ring_t, nxt_t) = (seeds.to_vec(), ring_abs.clone(), ring.clone(), nxt.clone());
        let with_replay = opts.hec_face_checks;
        let slot_t = tin_cache.as_deref_mut().map(|c| {
            let slot = Arc::new(std::sync::Mutex::new(Some(std::mem::take(c))));
            cache_slot = Some(Arc::clone(&slot));
            slot
        });
        let spawned = Background::spawn_with_threads(1, move || {
            let mut guard = slot_t.map(|slot| {
                let cache = slot.lock().ok().and_then(|mut g| g.take());
                RestoreCache { slot, cache }
            });
            let tin = match guard.as_mut().and_then(|g| g.cache.as_mut()) {
                Some(c) => c.build_or_reuse(&s, &r, filter_tol, arith),
                None => mesh_tin::hec_order_with(&s, &r, filter_tol, arith).map(Arc::new),
            };
            // Return the cache to `cache_slot` right after TIN construction so
            // it is preserved even if replay were ever interrupted.
            drop(guard);
            let verdict = match &tin {
                Ok(order) if with_replay => {
                    let rix_t = ringindex::RingIndex::with_next(
                        &ring_t,
                        nxt_t.iter().map(|&v| v as u32).collect(),
                    );
                    let centers: Vec<Point> = s.iter().map(|&p| order.center(p)).collect();
                    let ctx = ReplayCtx {
                        ring_abs: &r,
                        nxt: &nxt_t,
                        ring: &ring_t,
                        origin,
                        arith,
                        ratio: hec_ratio,
                        filter_tol,
                    };
                    Some(replay_verdict(&ctx, &rix_t, order, &centers))
                }
                _ => None,
            };
            (tin, verdict)
        });
        if spawned.is_none() {
            restore_cache_from_slot(&mut tin_cache, &cache_slot);
        }
        spawned
    } else {
        None
    };
    let pre_tin_threads = if pending_tin.is_some() {
        crate::par::threads().saturating_sub(1).max(1)
    } else {
        crate::par::threads()
    };

    let out = (|| -> Result<LegacyMesh, LegacyError> {
        // Delaunay triangulation; bulk_load_stable keeps vertex index == seed index.
        let tri = DelaunayTriangulation::<Point2<f64>>::bulk_load_stable(
            pts.iter().map(|p| Point2::new(p[0], p[1])).collect(),
        )
        .map_err(|e| LegacyError::Triangulation(e.to_string()))?;
        if tri.num_vertices() != pts.len() {
            return Err(LegacyError::Triangulation(format!(
                "{} vertices for {} seeds",
                tri.num_vertices(),
                pts.len()
            )));
        }
        if tri.num_inner_faces() == 0 {
            return Err(LegacyError::CollinearSeeds);
        }
        stats.triangles = tri.num_inner_faces();
        let n_faces = tri.num_all_faces();
        // Extract flat triangle and edge lists once in spade's exact iteration
        // order, then drop `tri` to release its DCEL before Voronoi stages run.
        let inner_tris: Vec<(u32, u32, u32, u32)> = tri
            .inner_faces()
            .map(|f| {
                let [a, b, c] = f.vertices().map(|v| v.fix().index() as u32);
                (f.fix().index() as u32, a, b, c)
            })
            .collect();
        let raw_edges: Vec<(u32, u32, u32, u32)> = tri
            .undirected_edges()
            .map(|e| {
                let de = e.as_directed();
                let i = de.from().fix().index() as u32;
                let j = de.to().fix().index() as u32;
                let fl = de.face();
                let fr = de.rev().face();
                (
                    i,
                    j,
                    if fl.is_outer() {
                        u32::MAX
                    } else {
                        fl.fix().index() as u32
                    },
                    if fr.is_outer() {
                        u32::MAX
                    } else {
                        fr.fix().index() as u32
                    },
                )
            })
            .collect();
        drop(tri);

        lap(&mut stats, &mut clock, "triangulate");
        // Circumcenters indexed by spade face index (0 is the outer face).
        // Exactness: each triangle's circumcenter is independent; chunks merge
        // in `inner_tris` order so the earliest degenerate face wins.
        let cc_chunks: Vec<(Vec<Point>, Option<usize>)> =
            crate::par::with_threads(pre_tin_threads, || {
                crate::par::map_ranges(inner_tris.len(), 4096, |range| {
                    let mut out = Vec::with_capacity(range.len());
                    for &(fi, a, b, c) in &inner_tris[range] {
                        match circumcenter(pts[a as usize], pts[b as usize], pts[c as usize]) {
                            Some(p) => out.push(p),
                            None => return (out, Some(fi as usize)),
                        }
                    }
                    (out, None)
                })
            });
        let mut cc: Vec<Point> = vec![[f64::NAN, f64::NAN]; n_faces];
        let mut cc_idx = 0usize;
        for (chunk, err) in cc_chunks {
            if let Some(face) = err {
                return Err(LegacyError::DegenerateTriangle { face });
            }
            for p in chunk {
                cc[inner_tris[cc_idx].0 as usize] = p;
                cc_idx += 1;
            }
        }

        // Merge circumcenters joined by (near) zero-length dual edges. In the HEC
        // pipeline a Voronoi edge shorter than the face-length ratio x the seed
        // distance, with both circumcenters inside the (inward-buffered)
        // perimeter, is not built either (RAS Mapper's cell and face construction).
        let inside_buffered =
            |p: Point| rix.inside(p) && rix.farther_than(p, filter_tol / 10.0, seg_point_distance);
        // HEC-RAS's face construction and perimeter checks on its own TIN
        // ([`cell_faces`]), in absolute coordinates.
        let replay_ctx = ReplayCtx {
            ring_abs: &ring_abs,
            nxt: &nxt,
            ring: &ring,
            origin,
            arith,
            ratio: hec_ratio,
            filter_tol,
        };
        let replay = |order: &mesh_tin::TinOrder, centers: &[Point]| -> cell_faces::Verdict {
            replay_verdict(&replay_ctx, &rix, order, centers)
        };
        // The clipped construction can fail where HEC-RAS, which never clips,
        // rejects the mesh anyway: report HEC's rejection instead.
        // It uses the helper's TIN (and replay) when there is one.
        let mut hec_or = |e: LegacyError| -> LegacyError {
            if !opts.hec_pipeline {
                return e;
            }
            let (tin, verdict) = take_tin(
                &mut pending_tin,
                &cache_slot,
                &mut tin_cache,
                seeds,
                &ring_abs,
                filter_tol,
                arith,
            );
            let Ok(order) = tin else {
                return e;
            };
            let centers: Vec<Point> = seeds.iter().map(|&s| order.center(s)).collect();
            match verdict.unwrap_or_else(|| replay(&order, &centers)) {
                cell_faces::Verdict::Rejected(cells) => {
                    LegacyError::FacePerimeterConnection { cells }
                }
                _ => e,
            }
        };
        // Exactness: the per-edge merge predicate is pure and read-only; pairs
        // are collected in `raw_edges` order and unioned sequentially.
        let merge_pairs: Vec<Vec<(u32, u32)>> = crate::par::with_threads(pre_tin_threads, || {
            crate::par::map_ranges(raw_edges.len(), 4096, |range| {
                let mut pairs = Vec::new();
                for &(i, j, fl, fr) in &raw_edges[range] {
                    if fl == u32::MAX || fr == u32::MAX {
                        continue;
                    }
                    let (a, b) = (fl as usize, fr as usize);
                    let (len, d) = (
                        geom::distance(cc[a], cc[b]),
                        geom::distance(pts[i as usize], pts[j as usize]),
                    );
                    if len <= opts.vertex_merge_rel * d
                        || (len < hec_ratio * d && inside_buffered(cc[a]) && inside_buffered(cc[b]))
                    {
                        pairs.push((fl, fr));
                    }
                }
                pairs
            })
        });
        let mut uf = UnionFind((0..n_faces as u32).collect());
        for pairs in merge_pairs {
            for (a, b) in pairs {
                uf.union(a, b);
            }
        }
        // Accumulate class sums in exact `inner_tris` order so floating-point
        // sums are bit-identical to the sequential loop; store in flat arrays
        // indexed by face ID so downstream stages avoid hash lookups.
        let mut root_of: Vec<u32> = vec![u32::MAX; n_faces];
        let mut class_sum: Vec<Point> = vec![[0.0, 0.0]; n_faces];
        let mut class_count: Vec<u32> = vec![0; n_faces];
        let mut n_classes = 0usize;
        for &(fi, _, _, _) in &inner_tris {
            let r = uf.find(fi);
            root_of[fi as usize] = r;
            let ru = r as usize;
            if class_count[ru] == 0 {
                n_classes += 1;
            }
            class_sum[ru][0] += cc[fi as usize][0];
            class_sum[ru][1] += cc[fi as usize][1];
            class_count[ru] += 1;
        }
        stats.merged_circumcenters = stats.triangles - n_classes;
        let mut class_pos: Vec<Point> = vec![[0.0, 0.0]; n_faces];
        for r in 0..n_faces {
            let n = class_count[r];
            if n > 0 {
                let s = class_sum[r];
                class_pos[r] = [s[0] / n as f64, s[1] / n as f64];
            }
        }
        drop(inner_tris);
        drop(cc);
        drop(uf);
        drop(class_sum);

        lap(&mut stats, &mut clock, "circumcenters");
        // Voronoi edges.
        // Exactness: each undirected Delaunay edge's dual is independent given
        // immutable `root_of`/`class_pos`; chunks flatten in `raw_edges` order
        // and the earliest non-separating edge triggers `InconsistentClipping`.
        let vedge_chunks = crate::par::with_threads(pre_tin_threads, || {
            crate::par::map_ranges(raw_edges.len(), 4096, |range| {
                let mut out = Vec::with_capacity(range.len());
                let mut collapsed = 0usize;
                let mut topo_sides = 0usize;
                for &(i, j, fl, fr) in &raw_edges[range] {
                    let left_outer = fl == u32::MAX;
                    let right_outer = fr == u32::MAX;
                    let (p, p_end, q, q_end) = match (left_outer, right_outer) {
                        (false, false) => {
                            let ra = root_of[fr as usize];
                            let rb = root_of[fl as usize];
                            if ra == rb {
                                collapsed += 1;
                                continue;
                            }
                            (
                                class_pos[ra as usize],
                                End::Node(ra),
                                class_pos[rb as usize],
                                End::Node(rb),
                            )
                        }
                        (true, true) => continue,
                        (left_outer, _) => {
                            let inner = if left_outer { fr } else { fl };
                            let ra = root_of[inner as usize];
                            let pa = class_pos[ra as usize];
                            let (si, sj) = (pts[i as usize], pts[j as usize]);
                            let (dx, dy) = (sj[0] - si[0], sj[1] - si[1]);
                            let len = dx.hypot(dy);
                            // Outward normal points to the outer face side of i->j.
                            let (nx, ny) = if left_outer {
                                (-dy / len, dx / len)
                            } else {
                                (dy / len, -dx / len)
                            };
                            let reach = geom::distance(pa, center) + 4.0 * diag;
                            (
                                pa,
                                End::Node(ra),
                                [pa[0] + nx * reach, pa[1] + ny * reach],
                                End::Far,
                            )
                        }
                    };
                    let (si, sj) = (pts[i as usize], pts[j as usize]);
                    let (oi, oj) = (orient(p, q, si), orient(p, q, sj));
                    // The dual of directed edge i->j runs from its right face to its left
                    // face, so i is on its left. Geometry agrees unless merged circumcenter
                    // classes moved the edge off the seeds' bisector (slivers); then the
                    // topological side is used.
                    // A hull ray starts at the inner face, so with the right face outer
                    // it runs left to right and i is on its right.
                    let topo = if right_outer { (j, i) } else { (i, j) };
                    let (left, right) = if oi > 0.0 && oj < 0.0 {
                        (i, j)
                    } else if oj > 0.0 && oi < 0.0 {
                        (j, i)
                    } else if opts.hec_pipeline {
                        topo_sides += 1;
                        topo
                    } else {
                        return (out, collapsed, topo_sides, Some((i, j)));
                    };
                    out.push(VEdge {
                        p,
                        q,
                        p_end,
                        q_end,
                        left,
                        right,
                    });
                }
                (out, collapsed, topo_sides, None)
            })
        });
        let mut vedges: Vec<VEdge> = Vec::with_capacity(raw_edges.len());
        for (chunk, collapsed, topo_sides, err) in vedge_chunks {
            if let Some((i, j)) = err {
                return Err(hec_or(LegacyError::InconsistentClipping {
                    detail: format!(
                        "Voronoi edge between seeds {i} and {j} does not separate them"
                    ),
                }));
            }
            stats.collapsed_voronoi_edges += collapsed;
            stats.topological_sides += topo_sides;
            vedges.extend(chunk);
        }
        drop(raw_edges);
        drop(root_of);
        stats.voronoi_edges = vedges.len();

        lap(&mut stats, &mut clock, "voronoi edges");
        // Clip against the perimeter.
        let n_ring = ring.len();
        let seg_bbox: Vec<[f64; 4]> = (0..n_ring)
            .map(|k| {
                let (a, b) = (ring[k], ring[nxt[k]]);
                [
                    a[0].min(b[0]),
                    a[1].min(b[1]),
                    a[0].max(b[0]),
                    a[1].max(b[1]),
                ]
            })
            .collect();
        // Exactness: each Voronoi edge clips independently against the
        // read-only perimeter and `RingIndex`; `segments_in_into` visits
        // candidate segments in ascending `k` order and chunks flatten in
        // ascending `ei` order, so `crossings` is identical to the sequential
        // scan and contiguous per edge `ei`.
        let merged_end = |e: End| matches!(e, End::Node(c) if class_count[c as usize] > 1);
        let mut crossings: Vec<Crossing> = crate::par::with_threads(pre_tin_threads, || {
            crate::par::map_ranges(vedges.len(), 4096, |range| {
                let mut segs_buf: Vec<usize> = Vec::with_capacity(64);
                let mut local: Vec<Crossing> = Vec::new();
                for ei in range {
                    let ve = &vedges[ei];
                    let bb = [
                        ve.p[0].min(ve.q[0]),
                        ve.p[1].min(ve.q[1]),
                        ve.p[0].max(ve.q[0]),
                        ve.p[1].max(ve.q[1]),
                    ];
                    rix.segments_in_into(bb, &mut segs_buf);
                    for &k in &segs_buf {
                        let sb = seg_bbox[k];
                        if sb[0] > bb[2] || sb[2] < bb[0] || sb[1] > bb[3] || sb[3] < bb[1] {
                            continue;
                        }
                        let (c, d) = (ring[k], ring[nxt[k]]);
                        let (sp, sq) = (side(c, d, ve.p), side(c, d, ve.q));
                        if sp == sq {
                            continue;
                        }
                        let (sc, sd) = (side(ve.p, ve.q, c), side(ve.p, ve.q, d));
                        if sc == sd {
                            continue;
                        }
                        let (op, oq) = (orient(c, d, ve.p).abs(), orient(c, d, ve.q).abs());
                        let (oc, od) = (orient(ve.p, ve.q, c).abs(), orient(ve.p, ve.q, d).abs());
                        let t = if op + oq > 0.0 { op / (op + oq) } else { 0.5 };
                        let s = if oc + od > 0.0 { oc / (oc + od) } else { 0.5 };
                        // A Voronoi vertex exactly on the perimeter line is the crossing itself.
                        let at_vertex = match (op == 0.0, oq == 0.0, ve.p_end, ve.q_end) {
                            (true, _, End::Node(class), _) => Some((class, ve.p)),
                            (_, true, _, End::Node(class)) => Some((class, ve.q)),
                            _ => None,
                        };
                        let (mut s, mut seg_k, mut relocated) = (s, k, false);
                        // An edge from a merged circumcenter class does not lie on the seed
                        // pair's bisector. HEC places the facepoint at the first perimeter
                        // crossing of the ray from the seeds' midpoint along their bisector
                        // (the projection onto the perimeter).
                        if at_vertex.is_none()
                            && opts.hec_pipeline
                            && (merged_end(ve.p_end) || merged_end(ve.q_end))
                        {
                            let (sl, sr) = (pts[ve.left as usize], pts[ve.right as usize]);
                            let m = [0.5 * (sl[0] + sr[0]), 0.5 * (sl[1] + sr[1])];
                            let approx = [c[0] + s * (d[0] - c[0]), c[1] + s * (d[1] - c[1])];
                            let mut dir = [-(sr[1] - sl[1]), sr[0] - sl[0]];
                            if (approx[0] - m[0]) * dir[0] + (approx[1] - m[1]) * dir[1] < 0.0 {
                                dir = [-dir[0], -dir[1]];
                            }
                            let cross = |u: Point, v: Point| u[0] * v[1] - u[1] * v[0];
                            let mut best: Option<(f64, usize, f64)> = None;
                            for kk in 0..n_ring {
                                let (c2, d2) = (ring[kk], ring[nxt[kk]]);
                                let e = [d2[0] - c2[0], d2[1] - c2[1]];
                                let den = cross(dir, e);
                                if den == 0.0 {
                                    continue;
                                }
                                let q = [c2[0] - m[0], c2[1] - m[1]];
                                let tt = cross(q, e) / den;
                                let uu = cross(q, dir) / den;
                                if tt >= 0.0
                                    && (0.0..=1.0).contains(&uu)
                                    && best.is_none_or(|b| tt < b.0)
                                {
                                    best = Some((tt, kk, uu));
                                }
                            }
                            if let Some((_, kk, uu)) = best {
                                seg_k = kk;
                                s = uu;
                                relocated = true;
                            }
                        }
                        let (c, d) = (ring[seg_k], ring[nxt[seg_k]]);
                        let point = match at_vertex {
                            Some((_, v)) => v,
                            None => [c[0] + s * (d[0] - c[0]), c[1] + s * (d[1] - c[1])],
                        };
                        local.push(Crossing {
                            edge: ei,
                            seg: seg_k,
                            s,
                            t,
                            point,
                            enters: sp < 0,
                            node: u32::MAX,
                            at_vertex: at_vertex.map(|(class, _)| class),
                            relocated: seg_k != k || relocated,
                        });
                    }
                }
                local
            })
        })
        .into_iter()
        .flatten()
        .collect();
        drop(class_count);
        if opts.hec_pipeline {
            stats.reentries_dropped = drop_reentries(&mut crossings);
        }
        stats.perimeter_crossings = crossings.len();
        if crossings.is_empty() {
            return Err(LegacyError::PerimeterNotCrossed);
        }

        lap(&mut stats, &mut clock, "clip");
        // Precompute `rix.inside` once per Voronoi vertex class that starts an
        // uncrossed Voronoi edge (avoiding duplicate queries across edges that
        // share a circumcenter class).
        let mut need_inside = vec![false; n_faces];
        let mut c_scan = 0usize;
        for (ei, ve) in vedges.iter().enumerate() {
            let has_c = c_scan < crossings.len() && crossings[c_scan].edge == ei;
            while c_scan < crossings.len() && crossings[c_scan].edge == ei {
                c_scan += 1;
            }
            if !has_c && let End::Node(r) = ve.p_end {
                need_inside[r as usize] = true;
            }
        }
        let class_inside: Vec<bool> = crate::par::with_threads(pre_tin_threads, || {
            crate::par::map(n_faces, 4096, |r| {
                need_inside[r] && rix.inside(class_pos[r])
            })
        });
        drop(need_inside);
        drop(class_pos);

        // Interior faces: inside pieces of each Voronoi edge.
        struct IFace {
            a: u32,
            b: u32,
            left: u32,
            right: u32,
        }
        let mut nodes: Vec<Point> = Vec::with_capacity(n_classes + crossings.len());
        let mut class_node: Vec<u32> = vec![u32::MAX; n_faces];
        let mut ifaces: Vec<IFace> = Vec::with_capacity(vedges.len());
        let mut node_of = |end: End, pos: Point, nodes: &mut Vec<Point>| -> Option<u32> {
            match end {
                End::Far => None,
                End::Node(class) => {
                    let slot = &mut class_node[class as usize];
                    if *slot == u32::MAX {
                        let id = nodes.len() as u32;
                        nodes.push(pos);
                        *slot = id;
                    }
                    Some(*slot)
                }
            }
        };
        // Reuse scratch buffers across Voronoi edges so this loop makes zero
        // per-edge heap allocations. `crossings` is ordered by `edge`, so each
        // edge's crossings occupy a contiguous slice `[start_c..cur_c)`.
        let mut c_idx: Vec<usize> = Vec::with_capacity(8);
        let mut seq: Vec<(End, Point, Option<usize>)> = Vec::with_capacity(4);
        let mut ids: Vec<Option<u32>> = Vec::with_capacity(4);
        let mut cur_c = 0usize;
        for (ei, ve) in vedges.iter().enumerate() {
            let start_c = cur_c;
            while cur_c < crossings.len() && crossings[cur_c].edge == ei {
                cur_c += 1;
            }
            if start_c == cur_c {
                let inside = match ve.p_end {
                    End::Node(r) => class_inside[r as usize],
                    End::Far => false,
                };
                if !inside {
                    continue;
                }
                let a = node_of(ve.p_end, ve.p, &mut nodes).ok_or_else(|| {
                    LegacyError::InconsistentClipping {
                        detail: format!("Voronoi edge {ei} is inside at its far end"),
                    }
                })?;
                let b = node_of(ve.q_end, ve.q, &mut nodes).ok_or_else(|| {
                    LegacyError::InconsistentClipping {
                        detail: format!("Voronoi edge {ei} is inside at its far end"),
                    }
                })?;
                if a == b || nodes[a as usize] == nodes[b as usize] {
                    stats.zero_length_intervals_dropped += 1;
                    continue;
                }
                ifaces.push(IFace {
                    a,
                    b,
                    left: ve.left,
                    right: ve.right,
                });
                continue;
            }
            c_idx.clear();
            c_idx.extend(start_c..cur_c);
            c_idx.sort_by(|&a, &b| {
                crossings[a]
                    .t
                    .total_cmp(&crossings[b].t)
                    .then(crossings[a].seg.cmp(&crossings[b].seg))
            });
            let mut status = !crossings[c_idx[0]].enters;
            // Sequence of (end, position) along the edge.
            seq.clear();
            seq.push((ve.p_end, ve.p, None));
            for &ci in &c_idx {
                seq.push((End::Far, crossings[ci].point, Some(ci)));
            }
            seq.push((ve.q_end, ve.q, None));
            ids.clear();
            for &(_, pos, ci) in &seq {
                ids.push(match ci {
                    Some(ci) => {
                        if crossings[ci].node == u32::MAX {
                            crossings[ci].node = match crossings[ci].at_vertex {
                                Some(class) => node_of(End::Node(class), pos, &mut nodes)
                                    .expect("a vertex class always has a node"),
                                None => {
                                    nodes.push(pos);
                                    (nodes.len() - 1) as u32
                                }
                            };
                        }
                        Some(crossings[ci].node)
                    }
                    None => None,
                });
            }
            for k in 0..seq.len() - 1 {
                if k > 0 {
                    let ci = seq[k].2.expect("interior sequence entries are crossings");
                    if crossings[ci].enters == status {
                        return Err(hec_or(LegacyError::InconsistentClipping {
                            detail: format!("crossings along Voronoi edge {ei} do not alternate"),
                        }));
                    }
                    status = !status;
                }
                if !status {
                    continue;
                }
                let a = match ids[k] {
                    Some(n) => n,
                    None => node_of(seq[k].0, seq[k].1, &mut nodes).ok_or_else(|| {
                        LegacyError::InconsistentClipping {
                            detail: format!("Voronoi edge {ei} is inside at its far end"),
                        }
                    })?,
                };
                let b = match ids[k + 1] {
                    Some(n) => n,
                    None => node_of(seq[k + 1].0, seq[k + 1].1, &mut nodes).ok_or_else(|| {
                        LegacyError::InconsistentClipping {
                            detail: format!("Voronoi edge {ei} is inside at its far end"),
                        }
                    })?,
                };
                // A clipped interval of zero length (a vertex on the perimeter) is
                // not a face.
                if a == b || nodes[a as usize] == nodes[b as usize] {
                    stats.zero_length_intervals_dropped += 1;
                    continue;
                }
                ifaces.push(IFace {
                    a,
                    b,
                    left: ve.left,
                    right: ve.right,
                });
            }
        }
        drop(class_inside);
        drop(class_node);
        stats.interior_faces = ifaces.len();

        lap(&mut stats, &mut clock, "interior faces");
        // Perimeter faces: walk the CCW perimeter through its crossings.
        let mut per_seg: Vec<Vec<usize>> = vec![Vec::new(); n_ring];
        for (ci, c) in crossings.iter().enumerate() {
            per_seg[c.seg].push(ci);
        }
        // Events: Ok(vertex index) or Err(crossing index), in perimeter order.
        for list in per_seg.iter_mut() {
            list.sort_by(|&a, &b| {
                crossings[a]
                    .s
                    .total_cmp(&crossings[b].s)
                    .then(crossings[a].edge.cmp(&crossings[b].edge))
            });
        }
        let after = |ci: usize| -> (u32, u32) {
            let c = &crossings[ci];
            let ve = &vedges[c.edge];
            // The perimeter just beyond the crossing: the segment's end, or the
            // next vertex's when the crossing is that end (a relocated crossing
            // can land on a perimeter vertex).
            let mut d = ring[nxt[c.seg]];
            if d == c.point {
                d = ring[nxt[nxt[c.seg]]];
            }
            // A relocated crossing lies on the seeds' bisector: the perimeter beyond
            // it belongs to the seed nearer that point.
            let left_after = if c.relocated {
                geom::distance(d, pts[ve.left as usize]) < geom::distance(d, pts[ve.right as usize])
            } else {
                side(ve.p, ve.q, d) > 0
            };
            if left_after {
                (ve.left, ve.right)
            } else {
                (ve.right, ve.left)
            }
        };
        let mut pfaces: Vec<PFace> = Vec::new();
        for (pi, &(ps, pe)) in parts.ranges.iter().enumerate() {
            let mut events: Vec<Result<usize, usize>> = Vec::with_capacity(pe - ps);
            for (k, list) in per_seg.iter().enumerate().take(pe).skip(ps) {
                events.push(Ok(k));
                events.extend(list.iter().map(|&c| Err(c)));
            }
            let Some(first) = events.iter().position(|e| e.is_err()) else {
                // A part no Voronoi edge crosses lies within one cell.
                return Err(LegacyError::UnsupportedPerimeterConnection {
                    detail: format!("perimeter part {pi} meets no Voronoi edge"),
                });
            };
            events.rotate_left(first);
            let mut k = 0;
            while k < events.len() {
                let Err(ca) = events[k] else {
                    unreachable!("loop advances from crossing to crossing")
                };
                let mut interior = Vec::new();
                let mut m = k + 1;
                let cb = loop {
                    match events[m % events.len()] {
                        Ok(v) => interior.push(ring[v]),
                        Err(cb) => break cb,
                    }
                    m += 1;
                };
                // Several Voronoi edges leaving through one perimeter vertex give
                // crossings that share a node; the piece between them is empty.
                if crossings[ca].node == crossings[cb].node && interior.is_empty() {
                    k = m;
                    continue;
                }
                let (cell, _) = after(ca);
                let (_, before_b) = after(cb);
                if cell != before_b {
                    return Err(hec_or(LegacyError::InconsistentClipping {
                        detail: format!(
                            "perimeter between crossings {ca} and {cb} assigned to cells {cell} and {before_b}"
                        ),
                    }));
                }
                pfaces.push(PFace {
                    a: crossings[ca].node,
                    b: crossings[cb].node,
                    cell,
                    interior,
                });
                k = m;
            }
        }
        stats.perimeter_faces = pfaces.len();

        lap(&mut stats, &mut clock, "perimeter faces");
        // Directed boundary edges per cell stored in flat CSR, chained into
        // rings in parallel.
        let n_cells = pts.len();
        let mut out_start = vec![0u32; n_cells + 1];
        for f in &ifaces {
            out_start[f.left as usize + 1] += 1;
            out_start[f.right as usize + 1] += 1;
        }
        for f in &pfaces {
            out_start[f.cell as usize + 1] += 1;
        }
        for i in 1..=n_cells {
            out_start[i] += out_start[i - 1];
        }
        let mut cursor = out_start[..n_cells].to_vec();
        let mut out_edges = vec![(0u32, 0u32); out_start[n_cells] as usize];
        for f in &ifaces {
            let l = f.left as usize;
            out_edges[cursor[l] as usize] = (f.a, f.b);
            cursor[l] += 1;
            let r = f.right as usize;
            out_edges[cursor[r] as usize] = (f.b, f.a);
            cursor[r] += 1;
        }
        for f in &pfaces {
            let c = f.cell as usize;
            out_edges[cursor[c] as usize] = (f.a, f.b);
            cursor[c] += 1;
        }
        drop(cursor);

        enum CellRing {
            Ok(Vec<u32>),
            Empty,
            DuplicateA,
            Pinched,
            Disconnected,
        }
        // Exactness: each cell chains its own outgoing edges starting from the
        // smallest source node `a` (identical to `BTreeMap::iter().next()`).
        // If any cell has duplicate outgoing edges from the same node, a
        // sequential replay in `ifaces`-then-`pfaces` order picks the exact
        // same `PinchedCell` as the sequential BTreeMap insert loop.
        let outcomes: Vec<CellRing> = crate::par::with_threads(pre_tin_threads, || {
            crate::par::map_ranges(n_cells, 4096, |range| {
                let mut sorted: Vec<(u32, u32)> = Vec::with_capacity(16);
                let mut res = Vec::with_capacity(range.len());
                for ci in range {
                    let s = out_start[ci] as usize;
                    let e = out_start[ci + 1] as usize;
                    if s == e {
                        res.push(CellRing::Empty);
                        continue;
                    }
                    sorted.clear();
                    sorted.extend_from_slice(&out_edges[s..e]);
                    sorted.sort_unstable_by_key(|x| x.0);
                    if sorted.windows(2).any(|w| w[0].0 == w[1].0) {
                        res.push(CellRing::DuplicateA);
                        continue;
                    }
                    let start = sorted[0].0;
                    let len = sorted.len();
                    let mut ring_nodes = Vec::with_capacity(len);
                    ring_nodes.push(start);
                    let mut cur = sorted[0].1;
                    let mut pinched = false;
                    while cur != start {
                        if ring_nodes.len() > len {
                            pinched = true;
                            break;
                        }
                        ring_nodes.push(cur);
                        let next = if len <= 16 {
                            sorted.iter().find(|&&(a, _)| a == cur).map(|&(_, b)| b)
                        } else {
                            sorted
                                .binary_search_by_key(&cur, |&(a, _)| a)
                                .ok()
                                .map(|idx| sorted[idx].1)
                        };
                        match next {
                            Some(nx) => cur = nx,
                            None => {
                                pinched = true;
                                break;
                            }
                        }
                    }
                    if pinched {
                        res.push(CellRing::Pinched);
                    } else if ring_nodes.len() != len {
                        res.push(CellRing::Disconnected);
                    } else {
                        res.push(CellRing::Ok(ring_nodes));
                    }
                }
                res
            })
        })
        .into_iter()
        .flatten()
        .collect();
        if outcomes.iter().any(|o| matches!(o, CellRing::DuplicateA)) {
            let mut seen: HashSet<(u32, u32)> = HashSet::default();
            for f in &ifaces {
                if !seen.insert((f.left, f.a)) {
                    return Err(LegacyError::PinchedCell {
                        cell: f.left as usize,
                    });
                }
                if !seen.insert((f.right, f.b)) {
                    return Err(LegacyError::PinchedCell {
                        cell: f.right as usize,
                    });
                }
            }
            for f in &pfaces {
                if !seen.insert((f.cell, f.a)) {
                    return Err(LegacyError::PinchedCell {
                        cell: f.cell as usize,
                    });
                }
            }
            unreachable!("DuplicateA flagged without duplicate edge");
        }
        let mut rings: Vec<Vec<u32>> = Vec::with_capacity(n_cells);
        let mut rebuilt: Vec<(u32, Vec<PFace>)> = Vec::new();
        let walk = cell_faces::PartRing::new(&nxt);
        let mut disconnected_area: Vec<(u32, f64)> = Vec::new();
        for (ci, outcome) in outcomes.into_iter().enumerate() {
            match outcome {
                CellRing::Ok(ring_nodes) => rings.push(ring_nodes),
                CellRing::Empty => return Err(LegacyError::EmptyCell { cell: ci }),
                CellRing::Pinched | CellRing::DuplicateA => {
                    return Err(LegacyError::PinchedCell { cell: ci });
                }
                CellRing::Disconnected => {
                    let s = out_start[ci] as usize;
                    let e = out_start[ci + 1] as usize;
                    let out: BTreeMap<u32, u32> = out_edges[s..e].iter().copied().collect();
                    let (&start, _) = out.iter().next().expect("non-empty disconnected cell");
                    let mut ring_nodes = vec![start];
                    let mut cur = out[&start];
                    while cur != start {
                        ring_nodes.push(cur);
                        cur = out[&cur];
                    }
                    // Remaining edges form further loops.
                    let mut seen: std::collections::BTreeSet<u32> =
                        ring_nodes.iter().copied().collect();
                    let mut loops = 1;
                    for &s0 in out.keys() {
                        if seen.insert(s0) {
                            loops += 1;
                            let mut c = out[&s0];
                            while c != s0 && seen.insert(c) {
                                c = out[&c];
                            }
                        }
                    }
                    if !opts.hec_pipeline {
                        return Err(LegacyError::DisconnectedCell { cell: ci, loops });
                    }
                    // HEC-RAS never clips: the cell keeps one face list from its TIN
                    // fan, with one perimeter face per outside run.
                    let cu = ci as u32;
                    let starts: HashSet<u32> = pfaces
                        .iter()
                        .filter(|f| f.cell == cu)
                        .map(|f| f.a)
                        .collect();
                    let mut nb: HashMap<(u32, u32), u32> = HashMap::default();
                    for f in &ifaces {
                        if f.left == cu {
                            nb.insert((f.a, f.b), f.right);
                        } else if f.right == cu {
                            nb.insert((f.b, f.a), f.left);
                        }
                    }
                    let mut at: HashMap<u32, (usize, f64)> = HashMap::default();
                    for c in &crossings {
                        at.entry(c.node).or_insert((c.seg, c.s));
                    }
                    let (ring_nodes, new_pf) =
                        disconnected_ring(cu, &out, &starts, &nb, (&at, &ring, &walk), &pts)
                            .ok_or(LegacyError::DisconnectedCell { cell: ci, loops })?;
                    stats.disconnected_cells += 1;
                    // HEC's polygon of the cell: facepoints and every perimeter
                    // face's intermediate points.
                    let mut poly: Vec<Point> = Vec::new();
                    for (k, &v) in ring_nodes.iter().enumerate() {
                        poly.push(nodes[v as usize]);
                        let w = ring_nodes[(k + 1) % ring_nodes.len()];
                        if let Some(f) = new_pf.iter().find(|f| f.a == v && f.b == w) {
                            poly.extend_from_slice(&f.interior);
                        }
                    }
                    disconnected_area.push((cu, geom::signed_area(&poly)));
                    rebuilt.push((cu, new_pf));
                    rings.push(ring_nodes);
                }
            }
        }
        drop(out_start);
        drop(out_edges);
        if !rebuilt.is_empty() {
            let cells: HashSet<u32> = rebuilt.iter().map(|r| r.0).collect();
            pfaces.retain(|f| !cells.contains(&f.cell));
            pfaces.extend(rebuilt.into_iter().flat_map(|r| r.1));
            stats.perimeter_faces = pfaces.len();
        }

        lap(&mut stats, &mut clock, "rings");
        let mut on_perimeter = vec![false; nodes.len()];
        for c in &crossings {
            on_perimeter[c.node as usize] = true;
        }
        let mut face_interior: HashMap<(u32, u32), Vec<Point>> = HashMap::default();
        let mut numbering: Option<Result<mesh_numbering::Numbering, String>> = None;
        // HEC-RAS's cell centres: the seeds through its TIN translation and back.
        let mut centers: Vec<Point> = seeds.to_vec();
        // The HEC stages run in absolute coordinates, as HEC-RAS computes them.
        let mut nodes_abs = false;
        if opts.hec_pipeline {
            // HEC's own TIN fixes each cell's face-list start and the global face
            // order. When it cannot be emulated (a seed HEC would treat as a
            // duplicate), rings keep their geometric start.
            let (tin, mut early_verdict) = take_tin(
                &mut pending_tin,
                &cache_slot,
                &mut tin_cache,
                seeds,
                &ring_abs,
                filter_tol,
                arith,
            );
            if let Ok(order) = &tin {
                centers = crate::par::map(seeds.len(), 8192, |i| order.center(seeds[i]));
            }
            // HEC-RAS builds faces from the TIN fan and rejects some meshes a
            // clipped construction would accept. Replay its checks wherever the
            // clipped construction is not HEC's (disconnected cells), or always
            // when asked.
            let mut area_error = None;
            if stats.disconnected_cells > 0 || opts.hec_face_checks {
                let order = match tin.as_ref() {
                    Ok(o) => o,
                    Err(mesh_tin::MeshTinError::Duplicate { .. }) => {
                        let dups = mesh_tin::hec_duplicates(
                            seeds,
                            &ring_abs,
                            filter_tol,
                            opts.hec_host.tin_arithmetic(seeds.len()),
                        )
                        .unwrap_or_default();
                        return Err(LegacyError::DuplicatePoints {
                            seeds: dups.into_iter().map(|i| i as u32).collect(),
                        });
                    }
                    Err(e) => {
                        return Err(LegacyError::UnsupportedPerimeterConnection {
                            detail: format!("HEC TIN unavailable: {e:?}"),
                        });
                    }
                };
                // The helper thread's verdict is this replay of the same TIN and centres.
                let verdict = early_verdict
                    .take()
                    .unwrap_or_else(|| replay(order, &centers));
                stats.hec_face_verdict = Some(verdict.clone());
                match verdict {
                    // Each extra outside run adds the perimeter once more to the
                    // cell's polygon, so the area check (cells' total area
                    // within 1e-6 of the perimeter's) always fails; HEC-RAS names
                    // the largest cell when it exceeds 1% of the area.
                    cell_faces::Verdict::Accepted if !disconnected_area.is_empty() => {
                        let area = parts.area().abs();
                        let (cell, a) = disconnected_area
                            .iter()
                            .copied()
                            .max_by(|x, y| x.1.total_cmp(&y.1))
                            .expect("non-empty");
                        area_error = Some(LegacyError::CellAreaTotal {
                            cell: (a > 0.01 * area).then_some(cell),
                        });
                    }
                    cell_faces::Verdict::Accepted => {}
                    cell_faces::Verdict::Rejected(cells) => {
                        return Err(LegacyError::FacePerimeterConnection { cells });
                    }
                    cell_faces::Verdict::Unsupported(detail) => {
                        return Err(LegacyError::UnsupportedPerimeterConnection { detail });
                    }
                }
            }
            // the disconnected-cell check follows the facepoint checks, and the area
            // check follows it.
            let pairs = ifaces.iter().map(|f| (f.left, f.right));
            if let Some(cells) = disconnected_graphs(n_cells, pairs) {
                return Err(LegacyError::DisconnectedGraphs { cells });
            }
            if let Some(e) = area_error {
                return Err(e);
            }
            // Perimeter vertices back to their exact absolute values.
            let abs_of: HashMap<(u64, u64), Point> = ring
                .iter()
                .zip(&ring_abs)
                .map(|(t, &a)| ((t[0].to_bits(), t[1].to_bits()), a))
                .collect();
            let to_abs = |p: Point| {
                abs_of
                    .get(&(p[0].to_bits(), p[1].to_bits()))
                    .copied()
                    .unwrap_or([p[0] + origin[0], p[1] + origin[1]])
            };
            nodes_abs = true;
            let nodes_abs_vec = crate::par::map(nodes.len(), 8192, |i| to_abs(nodes[i]));
            let mut st = construction::Stage {
                seeds: &centers,
                alive: vec![true; nodes_abs_vec.len()],
                perim: on_perimeter,
                nodes: nodes_abs_vec,
                rings,
                perim_edges: pfaces
                    .into_iter()
                    .map(|f| {
                        let int = f.interior.iter().map(|&p| to_abs(p)).collect();
                        ((f.cell, f.a, f.b), int)
                    })
                    .collect(),
                face_interior: HashMap::default(),
                order: None,
                ledger: None,
                perimeter: ring_abs.clone(),
                perimeter_next: nxt.clone(),
                perimeter_diag: tin_geometry::extent_diagonal(
                    opts.hec_host.tin_arithmetic(seeds.len()),
                    &ring_abs,
                ),
                arith: opts.hec_host.tin_arithmetic(seeds.len()),
            };
            let mut hs = construction::ConstructionStats::default();
            // `apply_order` only rotates each ring (preserving every directed
            // edge `(a, b) -> cell`), and `Ledger::new` only reads rings, so
            // one CSR `EdgeOwner` serves `apply_order`, `Ledger::new`, and
            // `place_facepoints`.
            let owner = st.edge_owner();
            match tin {
                Ok(order) => {
                    st.apply_order_with_owner(&order, &owner, &mut hs);
                    if hs.tin_order_unmatched == 0 {
                        let perim = &st.perim;
                        let pe = &st.perim_edges;
                        st.ledger = Some(mesh_numbering::Ledger::new_with_owner(
                            &st.rings,
                            &order,
                            st.nodes.len(),
                            &owner,
                            |c, a, b| {
                                perim[a as usize]
                                    && perim[b as usize]
                                    && pe.contains_key(&(c, a, b))
                            },
                        ));
                    }
                    st.order = Some(order);
                }
                Err(_) => hs.tin_order_unavailable = true,
            }
            lap(&mut stats, &mut clock, "hec order");
            st.place_facepoints_with_owner(&owner, &mut hs);
            drop(owner);
            // With the area rule disabled (0) degenerate cells are still split.
            let split = if opts.perimeter_split_area_frac > 0.0 {
                1.0 + opts.perimeter_split_area_frac
            } else {
                f64::INFINITY
            };
            lap(&mut stats, &mut clock, "place facepoints");
            st.split_perimeter(split, &mut hs);
            lap(&mut stats, &mut clock, "perimeter split");
            if opts.enforce_breaklines && !lines.is_empty() {
                let h = (geom::signed_area(&ring).abs() / pts.len() as f64).sqrt();
                let extent =
                    st.perimeter
                        .iter()
                        .fold([f64::MAX, f64::MAX, f64::MIN, f64::MIN], |e, p| {
                            [
                                e[0].min(p[0]),
                                e[1].min(p[1]),
                                e[2].max(p[0]),
                                e[3].max(p[1]),
                            ]
                        });
                let enforced = construction::Lines::new(lines, 2.0 * h, Some(extent), st.arith);
                hs.line_crossings = enforced.crossing_count();
                hs.line_crossings_thread_dependent = enforced.thread_dependent();
                if !enforced.is_empty() {
                    let (moved, second) = st.magnetize(&enforced, &mut hs);
                    st.enforce_internal_points(&enforced, &moved, &second, &mut hs);
                }
            }
            lap(&mut stats, &mut clock, "lines");
            st.collapse_passes(hec_ratio, &mut hs);
            lap(&mut stats, &mut clock, "collapse passes");
            numbering = st.ledger.as_ref().map(|lg| lg.finish());
            stats.perimeter_vertex_splits = hs.perimeter_splits;
            stats.short_faces_collapsed = hs.collapsed_faces;
            stats.hec = hs;
            pfaces = st
                .perim_edges
                .into_iter()
                .map(|((cell, a, b), interior)| PFace {
                    a,
                    b,
                    cell,
                    interior,
                })
                .collect();
            pfaces.sort_by_key(|f| (f.cell, f.a, f.b));
            nodes = st.nodes;
            rings = st.rings;
            face_interior = st.face_interior;
        } else {
            // Always run: with the area rule disabled (0) it still splits cells whose
            // chord ring is degenerate (fewer than three facepoints), which cannot be
            // represented otherwise.
            pfaces = split_perimeter_faces(
                pfaces,
                &mut nodes,
                &mut on_perimeter,
                &mut rings,
                opts.perimeter_split_area_frac.max(0.0),
                &mut stats,
            );
            let faces: Vec<(u32, u32, u32, u32)> =
                ifaces.iter().map(|f| (f.a, f.b, f.left, f.right)).collect();
            if let Some(map) = collapse_short_faces(
                &faces,
                &pts,
                &mut nodes,
                &on_perimeter,
                &mut rings,
                &mut pfaces,
                opts.short_face_rel.max(0.0),
                opts.max_sides,
                opts.interior_merge,
                &mut stats,
            ) {
                face_interior = face_interior
                    .into_iter()
                    .map(|((a, b), v)| ((map[a as usize], map[b as usize]), v))
                    .filter(|((a, b), _)| a != b)
                    .collect();
            }
        }

        // HEC's numbering when it was replayed and agrees with the final rings;
        // otherwise facepoints in first-appearance order over rings.
        let abs = |p: &Point| -> Point {
            if nodes_abs {
                *p
            } else {
                [p[0] + origin[0], p[1] + origin[1]]
            }
        };
        let mut hec_faces: Option<Vec<topology::Face>> = None;
        let mut fan_start: Option<Vec<u32>> = None;
        let mut renum = vec![u32::MAX; nodes.len()];
        let mut facepoints: Vec<Point> = Vec::with_capacity(nodes.len());
        match numbering.map(|n| n.and_then(|n| check_numbering(n, &rings))) {
            Some(Ok(num)) => {
                for (i, &v) in num.facepoint_nodes.iter().enumerate() {
                    renum[v as usize] = i as u32;
                }
                facepoints = crate::par::map(num.facepoint_nodes.len(), 8192, |i| {
                    abs(&nodes[num.facepoint_nodes[i] as usize])
                });
                rings = num.rings;
                let n_real = rings.len() as u32;
                // Exactness: ghost IDs are a prefix sum of `c1 == u32::MAX` in
                // ascending face order, so chunked prefix sums assign the exact
                // same `cell1` to every face regardless of thread count.
                let ghost_ranges: Vec<(std::ops::Range<usize>, u32)> =
                    crate::par::map_ranges(num.faces.len(), 8192, |range| {
                        let n_ghost = num.faces[range.clone()]
                            .iter()
                            .filter(|&&(_, _, _, c1)| c1 == u32::MAX)
                            .count() as u32;
                        (range, n_ghost)
                    });
                let mut jobs: Vec<(std::ops::Range<usize>, u32)> =
                    Vec::with_capacity(ghost_ranges.len());
                let mut acc = n_real;
                for (range, n_ghost) in ghost_ranges {
                    jobs.push((range, acc));
                    acc += n_ghost;
                }
                let face_chunks: Vec<Vec<topology::Face>> = crate::par::map(jobs.len(), 1, |ji| {
                    let (ref range, mut ghost) = jobs[ji];
                    let mut out = Vec::with_capacity(range.len());
                    for &(a, b, c0, c1) in &num.faces[range.clone()] {
                        let cell1 = if c1 == u32::MAX {
                            let g = ghost;
                            ghost += 1;
                            g
                        } else {
                            c1
                        };
                        out.push(topology::Face {
                            a,
                            b,
                            cell0: c0,
                            cell1,
                            interior: Vec::new(),
                        });
                    }
                    out
                });
                let mut faces = Vec::with_capacity(num.faces.len());
                for ch in face_chunks {
                    faces.extend(ch);
                }
                hec_faces = Some(faces);
                fan_start = Some(num.fan_start);
                stats.hec.hec_numbering = true;
            }
            other => {
                if let Some(Err(e)) = other {
                    stats.hec.numbering_error = Some(e);
                }
                for r in &mut rings {
                    for v in r.iter_mut() {
                        if renum[*v as usize] == u32::MAX {
                            renum[*v as usize] = facepoints.len() as u32;
                            facepoints.push(abs(&nodes[*v as usize]));
                        }
                        *v = renum[*v as usize];
                    }
                }
            }
        }
        for r in &rings {
            stats.max_sides = stats.max_sides.max(r.len());
            if r.len() > 8 {
                stats.cells_over_8_sides += 1;
            }
        }
        let mut interior_of: HashMap<(u32, u32), Vec<Point>> = HashMap::default();
        for f in pfaces {
            let pts_abs = f.interior.iter().map(abs).collect();
            interior_of.insert((renum[f.a as usize], renum[f.b as usize]), pts_abs);
        }
        // In key order: after collapses two edges can renumber to one, and the
        // later insert wins, so the order must not come from the hash map.
        let mut face_interior: Vec<((u32, u32), Vec<Point>)> = face_interior.into_iter().collect();
        face_interior.sort_unstable_by_key(|e| e.0);
        for ((a, b), v) in face_interior {
            let (ra, rb) = (renum[a as usize], renum[b as usize]);
            if ra == u32::MAX || rb == u32::MAX {
                continue;
            }
            let pts_abs = v.iter().map(abs).collect();
            interior_of.insert((ra, rb), pts_abs);
        }
        let mut topology = match hec_faces {
            Some(faces) => MeshTopology::from_faces(facepoints, rings, centers, faces)?,
            None => MeshTopology::from_cells(facepoints, rings, centers)?,
        };
        if !interior_of.is_empty() {
            let mut has_int_fp = vec![false; topology.facepoints.len()];
            for &(a, b) in interior_of.keys() {
                if (a as usize) < has_int_fp.len() {
                    has_int_fp[a as usize] = true;
                }
                if (b as usize) < has_int_fp.len() {
                    has_int_fp[b as usize] = true;
                }
            }
            for f in &mut topology.faces {
                if !(has_int_fp[f.a as usize] && has_int_fp[f.b as usize]) {
                    continue;
                }
                if let Some(int) = interior_of.remove(&(f.a, f.b)) {
                    f.interior = int;
                    if interior_of.is_empty() {
                        break;
                    }
                } else if let Some(mut int) = interior_of.remove(&(f.b, f.a)) {
                    int.reverse();
                    f.interior = int;
                    if interior_of.is_empty() {
                        break;
                    }
                }
            }
        }
        stats.breakline_interior_points = topology
            .faces
            .iter()
            .filter(|f| !topology.is_ghost(f.cell1))
            .map(|f| f.interior.len())
            .sum();
        let zero_face = crate::par::map_ranges(topology.faces.len(), 8192, |mut range| {
            range.find(|&fi| {
                let f = &topology.faces[fi];
                f.interior.is_empty()
                    && topology.facepoints[f.a as usize] == topology.facepoints[f.b as usize]
            })
        })
        .into_iter()
        .flatten()
        .next();
        if let Some(face) = zero_face {
            return Err(LegacyError::ZeroLengthFace { face });
        }
        lap(&mut stats, &mut clock, "topology");
        let layout = fan_start.map(|fan_start| LayoutHints {
            fan_start,
            ..Default::default()
        });
        Ok(LegacyMesh {
            topology,
            stats,
            layout,
        })
    })();
    // Wait for any unused background helper (discarding its netpow counts via
    // `Background::drop`) and recover `TinCache` (including any captured
    // checkpoints or stats) back into the caller.
    drop(pending_tin);
    restore_cache_from_slot(&mut tin_cache, &cache_slot);
    out
}

/// HEC-RAS 7.0.1 makes one face per TIN edge. When exactly one of the edge's
/// circumcentres is inside, the face runs from it to the first perimeter
/// crossing (`Project`: the first crossing of the ray along the seeds'
/// bisector). Where the Voronoi edge comes back into the area and leaves it
/// again, those later crossings make no face: the strip beyond them stays
/// with the neighbouring cell whose perimeter face runs round it.
///
/// Observed on regional-watershed Mermentau (`ME_BACH_011_UG`, HEC-RAS 7.0.1): the edge
/// between cells 11105 and 11106 crosses a perimeter notch three times. HEC's
/// face ends at the first crossing, cell 11105 is an ordinary 6-sided cell,
/// and cell 11106's perimeter face runs round the strip. Clipping kept both
/// inside intervals, so cell 11105 fell apart and the area check failed.
///
/// `crossings` is contiguous per edge. Edges with an even number of crossings
/// (both ends inside, or both outside) are left as they are. Returns the
/// number of crossings removed.
fn drop_reentries(crossings: &mut Vec<Crossing>) -> usize {
    let mut keep = vec![true; crossings.len()];
    let mut dropped = 0;
    let mut i = 0;
    while i < crossings.len() {
        let e = crossings[i].edge;
        let mut j = i + 1;
        while j < crossings.len() && crossings[j].edge == e {
            j += 1;
        }
        let n = j - i;
        if n >= 3 && n % 2 == 1 {
            // The same order as the interior-face pass.
            let mut idx: Vec<usize> = (i..j).collect();
            idx.sort_by(|&a, &b| {
                crossings[a]
                    .t
                    .total_cmp(&crossings[b].t)
                    .then(crossings[a].seg.cmp(&crossings[b].seg))
            });
            // The edge's start is inside when its first crossing leaves.
            let first = if crossings[idx[0]].enters {
                idx[n - 1]
            } else {
                idx[0]
            };
            for k in idx {
                if k != first {
                    keep[k] = false;
                    dropped += 1;
                }
            }
        }
        i = j;
    }
    if dropped > 0 {
        let mut k = 0;
        crossings.retain(|_| {
            k += 1;
            keep[k - 1]
        });
    }
    dropped
}

/// HEC-RAS's face list for a cell whose clipped Voronoi region is
/// disconnected (cell and facepoint construction). HEC-RAS never
/// clips a region: a cell's faces follow its TIN fan counter-clockwise, and a
/// perimeter face follows every face whose counter-clockwise end lies outside.
/// So the interior chains of all pieces are kept in fan order, and each chain's
/// exit is joined to the next chain's entry by one perimeter face whose
/// intermediate points are the perimeter vertices counter-clockwise between them
/// (`Polygon.PointsBetweenExclusive`), however far round that runs.
///
/// `out` is the cell's directed boundary (interior and perimeter edges), `starts`
/// the start nodes of its perimeter edges, `nb` the neighbour across each
/// directed interior edge; then each perimeter node's `(segment, fraction)`,
/// the perimeter and its part successors. `None` when the edges do not form chains (no interior face, or an
/// unknown node).
fn disconnected_ring(
    cell: u32,
    out: &BTreeMap<u32, u32>,
    starts: &HashSet<u32>,
    nb: &HashMap<(u32, u32), u32>,
    (at, ring, walk): (&HashMap<u32, (usize, f64)>, &[Point], &cell_faces::PartRing),
    pts: &[Point],
) -> Option<(Vec<u32>, Vec<PFace>)> {
    let inner: BTreeMap<u32, u32> = out
        .iter()
        .filter(|(a, _)| !starts.contains(a))
        .map(|(&a, &b)| (a, b))
        .collect();
    let targets: HashSet<u32> = inner.values().copied().collect();
    let s = pts[cell as usize];
    let mut chains: Vec<(f64, Vec<u32>)> = Vec::new();
    for &head in inner.keys().filter(|a| !targets.contains(a)) {
        let mut chain = vec![head];
        let mut cur = head;
        while let Some(&nx) = inner.get(&cur) {
            chain.push(nx);
            cur = nx;
            if chain.len() > inner.len() + 1 {
                return None;
            }
        }
        let q = pts[*nb.get(&(chain[0], chain[1]))? as usize];
        chains.push(((q[1] - s[1]).atan2(q[0] - s[0]), chain));
    }
    if chains.len() < 2 || chains.iter().map(|c| c.1.len() - 1).sum::<usize>() != inner.len() {
        return None;
    }
    chains.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut nodes = Vec::new();
    let mut pf = Vec::new();
    for k in 0..chains.len() {
        let c = &chains[k].1;
        let next = &chains[(k + 1) % chains.len()].1;
        nodes.extend_from_slice(&c[..c.len() - 1]);
        let (x, y) = (*c.last().expect("chain"), next[0]);
        nodes.push(x);
        let ((sx, fx), (sy, fy)) = (*at.get(&x)?, *at.get(&y)?);
        let interior: Vec<Point> = walk
            .between((sx, fx), (sy, fy))
            .into_iter()
            .map(|i| ring[i])
            .collect();
        pf.push(PFace {
            a: x,
            b: y,
            cell,
            interior,
        });
    }
    // The chain ends are listed twice (end of one chain, push of x); keep the
    // cyclic node sequence: each chain contributes its nodes once.
    let mut ring_nodes = Vec::with_capacity(nodes.len());
    for v in nodes {
        if ring_nodes.last() != Some(&v) {
            ring_nodes.push(v);
        }
    }
    Some((ring_nodes, pf))
}

/// HEC-RAS's the disconnected-cell check: groups of cells connected through
/// interior faces, numbered in order of their lowest cell. The largest group
/// is kept (the first of equal largest groups); the cells of every other
/// group are returned, group by group, each ascending. `None` when the cells
/// form one group. HEC-RAS numbers groups in a byte, so it stops at 255.
fn disconnected_graphs(
    n: usize,
    pairs: impl Iterator<Item = (u32, u32)> + Clone,
) -> Option<Vec<u32>> {
    let mut start = vec![0u32; n + 1];
    for (a, b) in pairs.clone() {
        if (a as usize) < n && (b as usize) < n {
            start[a as usize + 1] += 1;
            start[b as usize + 1] += 1;
        }
    }
    for i in 1..=n {
        start[i] += start[i - 1];
    }
    let mut cursor = start[..n].to_vec();
    let mut adj = vec![0u32; start[n] as usize];
    for (a, b) in pairs {
        if (a as usize) < n && (b as usize) < n {
            let ia = a as usize;
            adj[cursor[ia] as usize] = b;
            cursor[ia] += 1;
            let ib = b as usize;
            adj[cursor[ib] as usize] = a;
            cursor[ib] += 1;
        }
    }
    drop(cursor);
    let mut group = vec![0u8; n];
    let mut members: Vec<Vec<u32>> = Vec::new();
    let mut stack = Vec::new();
    for s in 0..n {
        if group[s] != 0 {
            continue;
        }
        if members.len() == 255 {
            break;
        }
        let g = members.len() as u8 + 1;
        group[s] = g;
        stack.push(s as u32);
        while let Some(c) = stack.pop() {
            let lo = start[c as usize] as usize;
            let hi = start[c as usize + 1] as usize;
            for &d in &adj[lo..hi] {
                if group[d as usize] == 0 {
                    group[d as usize] = g;
                    stack.push(d);
                }
            }
        }
        members.push(Vec::new());
    }
    if members.len() < 2 {
        return None;
    }
    for (c, &g) in group.iter().enumerate() {
        if g != 0 {
            members[g as usize - 1].push(c as u32);
        }
    }
    let mut keep = 0;
    for (i, m) in members.iter().enumerate() {
        if m.len() > members[keep].len() {
            keep = i;
        }
    }
    Some(
        members
            .into_iter()
            .enumerate()
            .filter(|&(i, _)| i != keep)
            .flat_map(|(_, m)| m)
            .collect(),
    )
}

/// Accept HEC's numbering only when its rings are the stage's final rings
/// (as cyclic sequences of stage nodes).
fn check_numbering(
    num: mesh_numbering::Numbering,
    rings: &[Vec<u32>],
) -> Result<mesh_numbering::Numbering, String> {
    if num.rings.len() != rings.len() {
        return Err("cell count".into());
    }
    // Exactness: each cell's cyclic-equality check is independent; returning
    // the earliest mismatching cell index across ordered ranges matches the
    // sequential scan's error message.
    let bad = crate::par::map_ranges(rings.len(), 4096, |range| {
        for c in range {
            let ours = &num.rings[c];
            let stage = &rings[c];
            let n = stage.len();
            let same = ours.len() == n
                && (0..n).any(|k| {
                    (0..n).all(|i| stage[(i + k) % n] == num.facepoint_nodes[ours[i] as usize])
                });
            if !same {
                return Some(c);
            }
        }
        None
    })
    .into_iter()
    .flatten()
    .next();
    if let Some(c) = bad {
        return Err(format!("ring of cell {c} differs from the stage"));
    }
    Ok(num)
}

/// Split perimeter faces whose polyline bulges outward from its chord by at least
/// `frac` of the owning cell's chord-ring area, at the farthest outward vertex.
/// One split per face: re-examining sub-faces with the same rule adds a split
/// HEC-RAS does not make (193: 243 vs 242 perimeter faces). A cell whose chord
/// ring is degenerate (fewer than three facepoints, or no positive area) is
/// always split, and its sub-faces are re-examined while it stays degenerate.
fn split_perimeter_faces(
    pfaces: Vec<PFace>,
    nodes: &mut Vec<Point>,
    on_perimeter: &mut Vec<bool>,
    rings: &mut [Vec<u32>],
    frac: f64,
    stats: &mut BuildStats,
) -> Vec<PFace> {
    let mut out = Vec::with_capacity(pfaces.len());
    // Worklist in reverse so faces are processed in their original order.
    let mut work: Vec<(PFace, bool)> = pfaces.into_iter().rev().map(|f| (f, false)).collect();
    while let Some((f, only_if_degenerate)) = work.pop() {
        if f.interior.is_empty() {
            out.push(f);
            continue;
        }
        let (a, b) = (nodes[f.a as usize], nodes[f.b as usize]);
        let mut poly = Vec::with_capacity(f.interior.len() + 2);
        poly.push(a);
        poly.extend_from_slice(&f.interior);
        poly.push(b);
        // An outward (right of a->b) bulge makes [a, interior.., b] counter-clockwise:
        // its signed area is the area the chord ring loses against the polyline.
        let gain = geom::signed_area(&poly);
        let ring = &rings[f.cell as usize];
        let ring_pts: Vec<Point> = ring.iter().map(|&v| nodes[v as usize]).collect();
        let area = if ring.len() < 3 {
            0.0
        } else {
            geom::signed_area(&ring_pts)
        };
        let far = f
            .interior
            .iter()
            .enumerate()
            .map(|(j, &q)| (j, -orient(a, b, q)))
            .fold(None::<(usize, f64)>, |best, x| match best {
                Some(bx) if bx.1 >= x.1 => Some(bx),
                _ => Some(x),
            });
        let degenerate = area <= 0.0;
        let split = match far {
            Some((_, dev)) => {
                degenerate
                    || (frac > 0.0 && !only_if_degenerate && dev > 0.0 && gain >= frac * area)
            }
            None => false,
        };
        let pos = ring.iter().position(|&v| v == f.a);
        let (Some((j, _)), true, Some(pos)) = (far, split, pos) else {
            out.push(f);
            continue;
        };
        let q = f.interior[j];
        nodes.push(q);
        on_perimeter.push(true);
        let qn = (nodes.len() - 1) as u32;
        rings[f.cell as usize].insert(pos + 1, qn);
        stats.perimeter_vertex_splits += 1;
        // Push second half first so the first half is examined next.
        let second = PFace {
            a: qn,
            b: f.b,
            cell: f.cell,
            interior: f.interior[j + 1..].to_vec(),
        };
        let first = PFace {
            a: f.a,
            b: qn,
            cell: f.cell,
            interior: f.interior[..j].to_vec(),
        };
        work.push((second, true));
        work.push((first, true));
    }
    out
}

/// Collapse interior faces shorter than `rel` x the distance between their two
/// seeds, shortest (relative) first, then enforce `max_sides`: while a cell has
/// more sides, its shortest collapsible interior face is collapsed (HEC-RAS
/// 7.0.1 does this; BaldEagleDamBrk.g01 cell 84932). A fixed endpoint
/// (perimeter or breakline) keeps its position; otherwise `merge` places the
/// merged facepoint. Returns the facepoint -> representative map when anything
/// was collapsed.
#[allow(clippy::too_many_arguments)]
fn collapse_short_faces(
    faces: &[(u32, u32, u32, u32)],
    seeds: &[Point],
    nodes: &mut [Point],
    fixed: &[bool],
    rings: &mut [Vec<u32>],
    pfaces: &mut [PFace],
    rel: f64,
    max_sides: usize,
    merge: InteriorMerge,
    stats: &mut BuildStats,
) -> Option<Vec<u32>> {
    let mut c = Collapser::new(nodes, fixed, rings, merge);
    let mut cand: Vec<(f64, f64, u32, u32, u32, u32)> = faces
        .iter()
        .filter_map(|&(a, b, l, r)| {
            let len = geom::distance(c.nodes[a as usize], c.nodes[b as usize]);
            let d = geom::distance(seeds[l as usize], seeds[r as usize]);
            (rel > 0.0 && len < rel * d).then_some((len / d, d, a, b, l, r))
        })
        .collect();
    cand.sort_by(|x, y| x.0.total_cmp(&y.0).then((x.2, x.3).cmp(&(y.2, y.3))));
    let mut changed = false;
    for (_, d, a, b, l, r) in cand {
        let (ra, rb) = (c.uf.find(a), c.uf.find(b));
        if ra == rb {
            continue;
        }
        // An earlier collapse may have moved an endpoint: re-measure.
        if geom::distance(c.nodes[ra as usize], c.nodes[rb as usize]) >= rel * d {
            stats.short_faces_regrown += 1;
            continue;
        }
        if c.collapse(ra, rb, l, r, d, seeds) {
            stats.short_faces_collapsed += 1;
            changed = true;
        } else {
            stats.short_faces_kept += 1;
        }
    }
    // Side limit: collapse the shortest face of an over-limit cell.
    if max_sides >= 3 {
        while let Some(cell) = (0..c.ring_len.len())
            .find(|&ci| c.ring_len[ci] > max_sides && !c.stuck.contains(&(ci as u32)))
        {
            let mut best: Option<(f64, u32, u32, u32, u32)> = None;
            for &(a, b, l, r) in faces {
                if l as usize != cell && r as usize != cell {
                    continue;
                }
                let (ra, rb) = (c.uf.find(a), c.uf.find(b));
                if ra == rb || (c.fixed[ra as usize] && c.fixed[rb as usize]) {
                    continue;
                }
                if c.ring_len[l as usize] <= 3 || c.ring_len[r as usize] <= 3 {
                    continue;
                }
                let len = geom::distance(c.nodes[ra as usize], c.nodes[rb as usize]);
                if best.is_none_or(|x| len < x.0) {
                    best = Some((len, ra, rb, l, r));
                }
            }
            match best {
                Some((_, ra, rb, l, r)) => {
                    let d = geom::distance(seeds[l as usize], seeds[r as usize]);
                    if c.collapse(ra, rb, l, r, d, seeds) {
                        stats.side_limit_collapses += 1;
                        changed = true;
                    } else {
                        c.stuck.push(cell as u32);
                    }
                }
                None => c.stuck.push(cell as u32),
            }
        }
    }
    if !changed {
        return None;
    }
    let Collapser { mut uf, .. } = c;
    for ring in rings.iter_mut() {
        let mapped: Vec<u32> = ring.iter().map(|&v| uf.find(v)).collect();
        let n = mapped.len();
        *ring = (0..n)
            .filter(|&i| mapped[i] != mapped[(i + 1) % n])
            .map(|i| mapped[i])
            .collect();
    }
    for f in pfaces.iter_mut() {
        f.a = uf.find(f.a);
        f.b = uf.find(f.b);
    }
    Some((0..nodes.len() as u32).map(|v| uf.find(v)).collect())
}

/// Incremental facepoint merging shared by the ratio and side-limit phases.
struct Collapser<'a> {
    nodes: &'a mut [Point],
    fixed: Vec<bool>,
    uf: UnionFind,
    sum: Vec<(Point, usize)>,
    ring_len: Vec<usize>,
    node_cells: Vec<Vec<u32>>,
    merge: InteriorMerge,
    /// Cells whose side count cannot be reduced further.
    stuck: Vec<u32>,
}

impl<'a> Collapser<'a> {
    fn new(
        nodes: &'a mut [Point],
        fixed: &[bool],
        rings: &[Vec<u32>],
        merge: InteriorMerge,
    ) -> Self {
        let mut node_cells: Vec<Vec<u32>> = vec![Vec::new(); nodes.len()];
        for (ci, ring) in rings.iter().enumerate() {
            for &v in ring {
                if !node_cells[v as usize].contains(&(ci as u32)) {
                    node_cells[v as usize].push(ci as u32);
                }
            }
        }
        Self {
            uf: UnionFind((0..nodes.len() as u32).collect()),
            sum: nodes.iter().map(|&p| (p, 1)).collect(),
            fixed: fixed.to_vec(),
            ring_len: rings.iter().map(Vec::len).collect(),
            node_cells,
            nodes,
            merge,
            stuck: Vec::new(),
        }
    }

    /// Merge representatives `ra` and `rb` (the face between cells `l` and `r`,
    /// whose seeds are `d` apart). Refused when both are fixed or a cell would
    /// drop below three sides.
    fn collapse(&mut self, ra: u32, rb: u32, l: u32, r: u32, d: f64, seeds: &[Point]) -> bool {
        let (pa, pb) = (self.fixed[ra as usize], self.fixed[rb as usize]);
        if (pa && pb) || self.ring_len[l as usize] <= 3 || self.ring_len[r as usize] <= 3 {
            return false;
        }
        let (qa, qb) = (self.nodes[ra as usize], self.nodes[rb as usize]);
        let mut cells: Vec<u32> = self.node_cells[ra as usize].clone();
        for &c in &self.node_cells[rb as usize] {
            if !cells.contains(&c) {
                cells.push(c);
            }
        }
        cells.sort_unstable();
        self.uf.union(ra, rb);
        let rep = self.uf.find(ra);
        let (sa, sb) = (self.sum[ra as usize], self.sum[rb as usize]);
        self.sum[rep as usize] = if pa {
            (qa, 1)
        } else if pb {
            (qb, 1)
        } else {
            let n = sa.1 + sb.1;
            let mean = |k: usize| (sa.0[k] * sa.1 as f64 + sb.0[k] * sb.1 as f64) / n as f64;
            let mean_pos = [mean(0), mean(1)];
            let pos = match self.merge {
                InteriorMerge::Mean => mean_pos,
                InteriorMerge::Equidistant => {
                    let mid = [0.5 * (qa[0] + qb[0]), 0.5 * (qa[1] + qb[1])];
                    [l, r]
                        .iter()
                        .filter_map(|&excl| {
                            let pts: Vec<Point> = cells
                                .iter()
                                .filter(|&&c| c != excl)
                                .map(|&c| seeds[c as usize])
                                .collect();
                            equidistant_point(&pts)
                        })
                        // Guard against a far-off point from a near-degenerate set.
                        .filter(|p| geom::distance(*p, mid) <= 0.5 * d)
                        .min_by(|x, y| geom::distance(*x, mid).total_cmp(&geom::distance(*y, mid)))
                        .unwrap_or(mean_pos)
                }
            };
            (pos, n)
        };
        self.node_cells[rep as usize] = cells;
        self.nodes[rep as usize] = self.sum[rep as usize].0;
        self.fixed[rep as usize] = pa || pb;
        self.ring_len[l as usize] -= 1;
        self.ring_len[r as usize] -= 1;
        true
    }
}

/// Least-squares point equidistant from `pts` (the circumcenter for three
/// points). `None` for fewer than three points or a (near) collinear set.
fn equidistant_point(pts: &[Point]) -> Option<Point> {
    if pts.len() < 3 {
        return None;
    }
    let o = pts[0];
    // Rows 2 (s_j - s_0) . x = |s_j - s_0|^2, with x relative to s_0.
    let (mut a11, mut a12, mut a22, mut b1, mut b2) = (0.0, 0.0, 0.0, 0.0, 0.0);
    let mut scale: f64 = 0.0;
    for s in &pts[1..] {
        let (ux, uy) = (2.0 * (s[0] - o[0]), 2.0 * (s[1] - o[1]));
        let rhs = 0.25 * (ux * ux + uy * uy);
        a11 += ux * ux;
        a12 += ux * uy;
        a22 += uy * uy;
        b1 += ux * rhs;
        b2 += uy * rhs;
        scale = scale.max(ux * ux + uy * uy);
    }
    let det = a11 * a22 - a12 * a12;
    if det.abs().partial_cmp(&(1e-12 * scale * scale)) != Some(std::cmp::Ordering::Greater) {
        return None;
    }
    let x = (b1 * a22 - b2 * a12) / det;
    let y = (a11 * b2 - a12 * b1) / det;
    let p = [o[0] + x, o[1] + y];
    (p[0].is_finite() && p[1].is_finite()).then_some(p)
}

/// Distance from `p` to a closed ring.
/// Distance from `p` to segment a-b (projection clamped to the segment).
fn seg_point_distance(p: Point, a: Point, b: Point) -> f64 {
    let (abx, aby) = (b[0] - a[0], b[1] - a[1]);
    let l2 = abx * abx + aby * aby;
    let t = if l2 > 0.0 {
        (((p[0] - a[0]) * abx + (p[1] - a[1]) * aby) / l2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    geom::distance(p, [a[0] + t * abx, a[1] + t * aby])
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::validate::{self, ValidationOptions};

    #[test]
    fn helper_counts_are_private_until_used_and_panics_are_redone_inline() {
        // Captured counts: what a helper counts stays off the process
        // counters until `add_captured`.
        let (v, counts) = run_quietly(|| {
            (0..1000)
                .map(|i| netpow::square(netpow::NetHost::X64, 1.0 + i as f64 / 7.0))
                .sum::<f64>()
        });
        assert!(v.is_some());
        // A fresh capture on this thread sees nothing of the helper's.
        netpow::begin_capture();
        let _ = netpow::square(netpow::NetHost::X64, 3.0);
        assert_eq!(netpow::end_capture().calls(netpow::NetHost::X64), 1);
        assert_eq!(counts.calls(netpow::NetHost::X64), 1000);
        // A panicking helper prints nothing and is redone by the caller.
        let (none, _) = run_quietly(|| -> u32 { panic!("helper failure") });
        assert!(none.is_none());
        if threads_enabled() {
            let b = Background::spawn(|| -> u32 { panic!("helper failure") }).expect("threads");
            assert_eq!(b.join_or(|| 7), 7);
            let b = Background::spawn(|| 5u32).expect("threads");
            assert_eq!(b.join_or(|| 7), 5);
            // Dropped unused: waits, discards.
            drop(Background::spawn(|| {
                std::thread::sleep(std::time::Duration::from_millis(20))
            }));
        }
    }

    fn grid_seeds(nx: usize, ny: usize, h: f64, o: Point) -> Vec<Point> {
        let mut s = Vec::new();
        for j in 0..ny {
            for i in 0..nx {
                s.push([o[0] + (i as f64 + 0.5) * h, o[1] + (j as f64 + 0.5) * h]);
            }
        }
        s
    }

    #[test]
    fn regular_grid_in_square_gives_square_cells() {
        let o = [2_000_000.0, 300_000.0];
        let seeds = grid_seeds(4, 3, 10.0, o);
        let per = vec![
            o,
            [o[0] + 40.0, o[1]],
            [o[0] + 40.0, o[1] + 30.0],
            [o[0], o[1] + 30.0],
        ];
        let m = generate(&seeds, &per, &LegacyOptions::default()).unwrap();
        let t = &m.topology;
        assert_eq!(t.n_real_cells(), 12);
        assert!(t.cells.iter().all(|r| r.len() == 4), "{:?}", t.cells);
        // 3 interior columns x 3 rows + 4 x 2 rows = 17 interior faces; 14 perimeter faces.
        assert_eq!(t.n_ghost_cells(), 14);
        assert_eq!(t.faces.len(), 31);
        assert!(m.stats.merged_circumcenters > 0);
        let r = validate::validate(t, &ValidationOptions::default());
        assert_eq!(r.error_count(), 0, "{:?}", r.findings);
        // Each corner cell's chord ring would be a triangle losing half its area,
        // so every perimeter corner becomes a facepoint.
        assert_eq!(m.stats.perimeter_vertex_splits, 4);
        assert!(t.faces.iter().all(|f| f.interior.is_empty()));

        // With the split rule disabled the corners stay intermediate points.
        let opts = LegacyOptions {
            perimeter_split_area_frac: 0.0,
            ..Default::default()
        };
        let m = generate(&seeds, &per, &opts).unwrap();
        let t = &m.topology;
        assert_eq!(t.n_ghost_cells(), 10);
        assert_eq!(t.faces.iter().filter(|f| !f.interior.is_empty()).count(), 4);
        assert_eq!(t.cells.iter().filter(|r| r.len() == 3).count(), 4);
    }

    #[test]
    fn short_face_is_collapsed() {
        // A perturbed 2x2 grid: the central Voronoi vertex splits into a short face.
        let seeds = vec![[1.0, 1.0], [3.0, 1.0], [1.0, 3.0], [3.0, 3.02]];
        let per = vec![[0.0, 0.0], [4.0, 0.0], [4.0, 4.0], [0.0, 4.0]];
        let kept = LegacyOptions {
            short_face_rel: 0.0,
            ..Default::default()
        };
        let a = generate(&seeds, &per, &kept).unwrap();
        let b = generate(&seeds, &per, &LegacyOptions::default()).unwrap();
        // HEC-RAS 7.0.1 never builds the short face (its circumcenters merge).
        assert_eq!(b.stats.short_faces_collapsed, 0);
        assert_eq!(
            b.stats.merged_circumcenters,
            a.stats.merged_circumcenters + 1
        );
        let v1 = generate(
            &seeds,
            &per,
            &LegacyOptions {
                hec_pipeline: false,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(v1.stats.short_faces_collapsed, 1);
        assert_eq!(v1.topology.faces.len(), b.topology.faces.len());
        assert_eq!(a.topology.faces.len(), b.topology.faces.len() + 1);
        assert_eq!(a.topology.facepoints.len(), b.topology.facepoints.len() + 1);
        let r = validate::validate(&b.topology, &ValidationOptions::default());
        assert_eq!(r.error_count(), 0, "{:?}", r.findings);
    }

    /// A mesh with HEC's numbering: faces are created cell by cell in HEC's
    /// order with the creating cell first, rings start at face 0, and the
    /// tables derived with the fan hints are valid under both hosts.
    #[test]
    fn hec_numbering_is_replayed() {
        let mut seeds = Vec::new();
        for j in 0..5 {
            for i in 0..6 {
                seeds.push([
                    10.0 * i as f64 + 5.0 + 0.3 * (j % 2) as f64,
                    10.0 * j as f64 + 5.0,
                ]);
            }
        }
        let per = vec![[0.0, 0.0], [60.0, 0.0], [60.0, 50.0], [0.0, 50.0]];
        for host in [TargetHost::RasExe, TargetHost::RasMapper] {
            let opts = LegacyOptions {
                hec_host: host,
                ..Default::default()
            };
            let m = generate(&seeds, &per, &opts).unwrap();
            assert!(
                m.stats.hec.hec_numbering,
                "{:?}",
                m.stats.hec.numbering_error
            );
            let layout = m.layout.as_ref().expect("fan hints");
            assert_eq!(layout.fan_start.len(), m.topology.facepoints.len());
            let t = &m.topology;
            // Every face's first cell is real, and every ring edge is a face
            // (checked by `from_faces`); the derived tables are valid.
            assert!(t.faces.iter().all(|f| !t.is_ghost(f.cell0)));
            let tables = crate::table_layout::derive_with(t, Some(layout)).unwrap();
            assert_eq!(tables.cells_facepoint_indexes.len(), t.n_total_cells());
            let r = validate::validate(t, &ValidationOptions::default());
            assert_eq!(r.error_count(), 0, "{:?}", r.findings);
            // Facepoints are numbered by first appearance over the rings (cells
            // by index, each ring from its face 0); perimeter splits append
            // theirs at the end. Nothing collapses here.
            assert_eq!(m.stats.hec.collapsed_faces, 0);
            let appended = m.stats.hec.perimeter_splits;
            assert!(appended > 0);
            let first = (t.facepoints.len() - appended) as u32;
            let mut seen = vec![false; t.facepoints.len()];
            let mut next = 0u32;
            for ring in &t.cells {
                for &v in ring {
                    if v < first && !seen[v as usize] {
                        assert_eq!(v, next);
                        seen[v as usize] = true;
                        next += 1;
                    }
                }
            }
            assert_eq!(next, first);
        }
    }

    #[test]
    fn clockwise_perimeter_is_reversed_and_deterministic() {
        let seeds = vec![[1.0, 1.0], [3.0, 1.2], [2.1, 3.0], [0.8, 2.6], [3.2, 2.9]];
        let per = vec![[0.0, 0.0], [0.0, 4.0], [4.0, 4.0], [4.0, 0.0]];
        let a = generate(&seeds, &per, &LegacyOptions::default()).unwrap();
        let b = generate(&seeds, &per, &LegacyOptions::default()).unwrap();
        assert!(a.stats.perimeter_reversed);
        assert_eq!(a.topology, b.topology);
        let r = validate::validate(&a.topology, &ValidationOptions::default());
        assert_eq!(r.error_count(), 0, "{:?}", r.findings);
        let area: f64 = (0..a.topology.n_real_cells())
            .map(|c| geom::signed_area(&a.topology.ring_points(c)))
            .sum();
        // HEC's split order may make every corner a facepoint (area 16).
        assert!(area > 0.0 && area <= 16.0 + 1e-9, "{area}");
    }

    #[test]
    fn concave_perimeter_is_clipped() {
        // L-shaped area.
        let per = vec![
            [0.0, 0.0],
            [6.0, 0.0],
            [6.0, 2.0],
            [2.0, 2.0],
            [2.0, 6.0],
            [0.0, 6.0],
        ];
        let mut seeds = Vec::new();
        for (x, y) in [(1.0, 1.0), (3.0, 1.0), (5.0, 1.0), (1.0, 3.0), (1.0, 5.0)] {
            seeds.push([x + 0.01 * y, y]);
        }
        let m = generate(&seeds, &per, &LegacyOptions::default()).unwrap();
        let r = validate::validate(&m.topology, &ValidationOptions::default());
        assert_eq!(r.error_count(), 0, "{:?}", r.findings);
        assert_eq!(m.topology.n_real_cells(), 5);
    }

    #[test]
    fn circumcenter_on_perimeter_gives_no_zero_length_face() {
        // Reviewer's case: the circumcenter (3, 0) of the three seeds lies on the
        // bottom edge, and its downward hull ray crosses the perimeter at t = 0.
        let seeds = vec![[0.0, 4.0], [6.0, 4.0], [3.0, 5.0]];
        let per = vec![[-1.0, 0.0], [7.0, 0.0], [7.0, 6.0], [-1.0, 6.0]];
        for split in [0.0, 0.2] {
            let opts = LegacyOptions {
                perimeter_split_area_frac: split,
                ..Default::default()
            };
            let m = generate(&seeds, &per, &opts).unwrap();
            assert!(m.stats.zero_length_intervals_dropped > 0);
            let r = validate::validate(&m.topology, &ValidationOptions::default());
            assert_eq!(r.error_count(), 0, "{:?}", r.findings);
            assert!(!r.counts.contains_key("zero_length_face"));
            let t = &m.topology;
            for fi in 0..t.faces.len() {
                assert!(t.face_chord_length(fi) > 0.0 || !t.faces[fi].interior.is_empty());
            }
            // The vertex on the perimeter is one shared facepoint.
            let on_vertex = t
                .facepoints
                .iter()
                .filter(|p| (p[0] - 3.0).abs() < 1e-12 && p[1].abs() < 1e-12)
                .count();
            assert_eq!(on_vertex, 1);
        }
    }

    #[test]
    fn signed_zero_duplicates_are_reported() {
        let per = vec![[-4.0, -4.0], [4.0, -4.0], [4.0, 4.0], [-4.0, 4.0]];
        let seeds = [[-0.0, 1.0], [-0.0, 2.0], [0.0, 1.0], [1.0, 2.0]];
        assert_eq!(
            generate(&seeds, &per, &LegacyOptions::default()).unwrap_err(),
            LegacyError::DuplicateSeed {
                first: 0,
                second: 2
            }
        );
    }

    #[test]
    fn touching_perimeter_is_a_self_intersection() {
        // Vertex (3, 0) touches the bottom edge.
        let per = vec![
            [0.0, 0.0],
            [6.0, 0.0],
            [6.0, 6.0],
            [4.0, 6.0],
            [3.0, 0.0],
            [2.0, 6.0],
            [0.0, 6.0],
        ];
        assert!(matches!(
            generate(
                &[[1.0, 3.0], [5.0, 3.0], [1.0, 5.0]],
                &per,
                &LegacyOptions::default()
            ),
            Err(LegacyError::PerimeterSelfIntersection { .. })
        ));
    }

    #[test]
    fn collapse_passes_uses_f32_widened_ratio_at_boundary() {
        // Construct a single interior face where len == 5.0 and sd == 100.0
        // (both exact in f32 and f64):
        //   5.0 >= 100.0 * 0.05_f64 (not collapsed under exact f64 0.05),
        //   5.0 <  100.0 * (0.05_f32 as f64) = 5.000000074505806 (collapsed
        //   under HEC-RAS's f32-widened Min Face Length Ratio).
        let f64_ratio = 0.05_f64;
        let widened = crate::settings::effective_min_face_length_ratio(0.05);
        assert!(5.0_f64 >= 100.0_f64 * f64_ratio);
        assert!(5.0_f64 < 100.0_f64 * widened);

        // Two 4-sided cells sharing interior face (0, 1) of exact length 5.0,
        // with seed distance exact 100.0.
        let make_stage = || {
            let nodes = vec![
                [0.0, 0.0],
                [0.0, 5.0],
                [-100.0, 5.0],
                [-100.0, 0.0],
                [100.0, 0.0],
                [100.0, 5.0],
            ];
            let seeds = vec![[-50.0, 2.5], [50.0, 2.5]];
            let rings = vec![vec![0, 1, 2, 3], vec![1, 0, 4, 5]];
            let is_perim = vec![false, false, true, true, true, true];
            (nodes, seeds, rings, is_perim)
        };

        // Under exact 0.05_f64, len == sd * 0.05 -> NOT collapsed.
        let (mut n1, s1, mut r1, p1) = make_stage();
        let mut st1 = BuildStats::default();
        collapse_short_faces(
            &[(0, 1, 0, 1)],
            &s1,
            &mut n1,
            &p1,
            &mut r1,
            &mut [],
            f64_ratio,
            8,
            InteriorMerge::Mean,
            &mut st1,
        );
        assert_eq!(st1.short_faces_collapsed, 0);

        // Under effective_min_face_length_ratio(0.05) = (0.05_f32 as f64),
        // 5.0 < 100.0 * 0.05000000074505806 -> collapsed.
        let (mut n2, s2, mut r2, p2) = make_stage();
        let mut st2 = BuildStats::default();
        collapse_short_faces(
            &[(0, 1, 0, 1)],
            &s2,
            &mut n2,
            &p2,
            &mut r2,
            &mut [],
            widened,
            8,
            InteriorMerge::Mean,
            &mut st2,
        );
        assert_eq!(st2.short_faces_collapsed, 1);
    }

    #[test]
    fn collapse_rechecks_length_after_endpoint_moves() {
        // Facepoints 0-1 (0.02) and 1-2 (0.0495) are both short against a cutoff
        // of 0.05 x seed distance 1. Collapsing 0-1 first moves the shared point
        // to (1, 0.99), so 1-2 grows to ~0.0505 and must be kept.
        let mut nodes = vec![
            [1.0, 0.98],
            [1.0, 1.0],
            [0.9505, 1.0],
            [0.0, 0.0],
            [2.0, 2.0],
        ];
        let seeds = vec![[0.0, 0.5], [1.0, 0.5], [0.0, 1.5], [1.0, 1.5]];
        let faces = vec![(0, 1, 0, 1), (1, 2, 2, 3)];
        let mut rings = vec![
            vec![0, 1, 2, 3],
            vec![1, 0, 3, 4],
            vec![2, 1, 4, 3],
            vec![1, 2, 3, 4],
        ];
        let mut stats = BuildStats::default();
        collapse_short_faces(
            &faces,
            &seeds,
            &mut nodes,
            &[false; 5],
            &mut rings,
            &mut [],
            0.05,
            8,
            InteriorMerge::Mean,
            &mut stats,
        );
        assert_eq!(stats.short_faces_collapsed, 1);
        assert_eq!(stats.short_faces_regrown, 1);
        assert_eq!(nodes[0], [1.0, 0.99]);
    }

    #[test]
    fn nine_sided_cell_is_reduced_to_eight() {
        // A center seed ringed by 9 seeds gives a 9-sided cell; the side limit
        // collapses its shortest face.
        let mut seeds = vec![[0.0, 0.0]];
        for k in 0..9 {
            let a = k as f64 * std::f64::consts::TAU / 9.0 + if k == 0 { 0.05 } else { 0.0 };
            seeds.push([10.0 * a.cos(), 10.0 * a.sin()]);
        }
        for k in 0..9 {
            let a = (k as f64 + 0.5) * std::f64::consts::TAU / 9.0;
            seeds.push([22.0 * a.cos(), 22.0 * a.sin()]);
        }
        let per = vec![[-40.0, -40.0], [40.0, -40.0], [40.0, 40.0], [-40.0, 40.0]];
        // HEC-RAS 7.0.1 rejects a 9-sided cell; the HEC pipeline keeps it so the
        // validator reports it.
        let hec = generate(&seeds, &per, &LegacyOptions::default()).unwrap();
        assert_eq!(hec.topology.cells[0].len(), 9);
        assert_eq!(hec.stats.cells_over_8_sides, 1);
        let off = LegacyOptions {
            max_sides: 0,
            short_face_rel: 0.0,
            hec_pipeline: false,
            ..Default::default()
        };
        let a = generate(&seeds, &per, &off).unwrap();
        assert_eq!(a.topology.cells[0].len(), 9);
        let on = LegacyOptions {
            short_face_rel: 0.0,
            hec_pipeline: false,
            ..Default::default()
        };
        let b = generate(&seeds, &per, &on).unwrap();
        assert_eq!(b.topology.cells[0].len(), 8);
        assert!(b.stats.side_limit_collapses >= 1);
        assert!(b.topology.cells.iter().all(|r| r.len() <= 8));
        let r = validate::validate(&b.topology, &ValidationOptions::default());
        assert_eq!(r.error_count(), 0, "{:?}", r.findings);
    }

    #[test]
    fn interior_merge_uses_equidistant_point() {
        // LockHaven (BaldEagleDamBrk.g06) cells 985, 986, 1053, 1054 and 1954,
        // translated so the grid vertex (2060100, 351900) is the origin. The raw
        // Voronoi splits that vertex into A, B and E joined by two short faces;
        // HEC-RAS merges them at the grid vertex (the circumcenter of the four
        // grid seeds, ignoring seed 1954).
        let seeds = vec![
            [-100.0, 100.0],
            [100.0, 100.0],
            [-100.0, -100.0],
            [100.0, -100.0],
            [118.0472905, -75.78443017],
        ];
        let raw = vec![
            [-0.737, 0.0],       // 0 A
            [0.0, -6.639],       // 1 B
            [0.0, 0.915],        // 2 E
            [226.765, -175.642], // 3 C
            [217.04, 23.198],    // 4 D
            [-200.0, 0.0],       // 5
            [0.0, 200.0],        // 6
            [-200.0, 200.0],     // 7
            [212.087, 200.0],    // 8
            [-200.0, -224.179],  // 9
            [0.0, -204.393],     // 10
        ];
        let rings0 = vec![
            vec![5, 0, 2, 6, 7],
            vec![6, 2, 4, 8],
            vec![5, 9, 10, 1, 0],
            vec![10, 3, 1],
            vec![0, 1, 3, 4, 2],
        ];
        let faces = vec![
            (0, 2, 0, 4),
            (1, 0, 2, 4),
            (1, 3, 3, 4),
            (2, 4, 1, 4),
            (2, 6, 0, 1),
            (1, 10, 2, 3),
            (0, 5, 0, 2),
        ];
        for (merge, expect_origin) in [
            (InteriorMerge::Equidistant, true),
            (InteriorMerge::Mean, false),
        ] {
            let mut nodes = raw.clone();
            let mut rings = rings0.clone();
            let mut stats = BuildStats::default();
            let map = collapse_short_faces(
                &faces,
                &seeds,
                &mut nodes,
                &[false; 11],
                &mut rings,
                &mut [],
                0.05,
                8,
                merge,
                &mut stats,
            )
            .unwrap();
            assert_eq!(stats.short_faces_collapsed, 2);
            let rep = map[0];
            assert_eq!((map[1], map[2]), (rep, rep));
            let p = nodes[rep as usize];
            assert_eq!(
                p[0].abs() < 1e-9 && p[1].abs() < 1e-9,
                expect_origin,
                "{p:?}"
            );
            assert_eq!(rings[4].len(), 3);
        }
        assert_eq!(equidistant_point(&seeds[..4]), Some([0.0, 0.0]));
        assert_eq!(
            equidistant_point(&[[0.0, 0.0], [1.0, 1.0], [2.0, 2.0]]),
            None
        );
    }

    #[test]
    fn typed_errors_on_bad_input() {
        let per = vec![[0.0, 0.0], [4.0, 0.0], [4.0, 4.0], [0.0, 4.0]];
        let o = LegacyOptions::default();
        assert!(matches!(
            generate(&[[1.0, 1.0]], &per, &o),
            Err(LegacyError::TooFewSeeds { .. })
        ));
        assert!(matches!(
            generate(&[[1.0, 1.0], [2.0, 2.0], [f64::NAN, 1.0]], &per, &o),
            Err(LegacyError::NonFinite {
                what: "seed",
                index: 2
            })
        ));
        assert!(matches!(
            generate(&[[1.0, 1.0], [2.0, 2.0], [1.0, 1.0]], &per, &o),
            Err(LegacyError::DuplicateSeed {
                first: 0,
                second: 2
            })
        ));
        assert!(matches!(
            generate(&[[1.0, 1.0], [2.0, 2.0], [5.0, 1.0]], &per, &o),
            Err(LegacyError::SeedOutsidePerimeter { seed: 2 })
        ));
        assert!(matches!(
            generate(&[[1.0, 1.0], [2.0, 2.0], [3.0, 3.0]], &per, &o),
            Err(LegacyError::CollinearSeeds)
        ));
        let bowtie = vec![[0.0, 0.0], [4.0, 4.0], [4.0, 0.0], [0.0, 3.0]];
        assert!(matches!(
            generate(&[[1.0, 2.0], [3.0, 2.0], [2.0, 1.0]], &bowtie, &o),
            Err(LegacyError::PerimeterSelfIntersection { .. })
        ));
        assert!(matches!(
            generate(&[[1.0, 1.0], [2.0, 2.0], [3.0, 1.0]], &per[..2], &o),
            Err(LegacyError::DegeneratePerimeter { .. })
        ));
    }

    #[test]
    fn rank2_generate_matches_single_threaded_across_features() {
        // Non-convex perimeter, perturbed grid with cocircular and near-short
        // pairs, crossing breaklines, and both HEC hosts + hec_face_checks.
        let per = vec![
            [0.0, 0.0],
            [120.0, 0.0],
            [120.0, 53.0],
            [73.0, 53.0],
            [73.0, 120.0],
            [0.0, 120.0],
        ];
        let mut seeds = Vec::new();
        for j in 0..11 {
            for i in 0..11 {
                let x = 5.0 + 10.0 * i as f64 + if (i + j) % 4 == 0 { 0.4 } else { 0.0 };
                let y = 5.0 + 10.0 * j as f64 + if (i * 3 + j) % 5 == 0 { -0.35 } else { 0.0 };
                if x < 68.0 || y < 48.0 {
                    seeds.push([x, y]);
                }
            }
        }
        let lines = vec![
            vec![[10.0, 15.0], [110.0, 35.0]],
            vec![[25.0, 5.0], [45.0, 110.0]],
        ];
        for host in [TargetHost::RasExe, TargetHost::RasMapper] {
            for face_checks in [false, true] {
                let opts = LegacyOptions {
                    hec_host: host,
                    hec_face_checks: face_checks,
                    short_face_rel: 0.12,
                    ..Default::default()
                };
                let m1 = crate::par::with_threads(1, || {
                    generate_with_lines(&seeds, &per, &lines, &opts).unwrap()
                });
                let m8 = crate::par::with_threads(8, || {
                    generate_with_lines(&seeds, &per, &lines, &opts).unwrap()
                });
                assert_eq!(
                    m1.topology, m8.topology,
                    "host={host:?} checks={face_checks}"
                );
                assert_eq!(m1.layout, m8.layout, "host={host:?} checks={face_checks}");
                assert_eq!(
                    m1.stats.hec, m8.stats.hec,
                    "host={host:?} checks={face_checks}"
                );
                assert_eq!(m1.stats.merged_circumcenters, m8.stats.merged_circumcenters);
                assert_eq!(m1.stats.perimeter_crossings, m8.stats.perimeter_crossings);
                assert_eq!(m1.stats.interior_faces, m8.stats.interior_faces);
                assert_eq!(m1.stats.perimeter_faces, m8.stats.perimeter_faces);
            }
        }
        // Reflex corner on a Voronoi circumcenter: PinchedCell error and exact
        // cell index must match between 1 and 8 threads.
        let pinched_per = vec![
            [0.0, 0.0],
            [120.0, 0.0],
            [120.0, 50.0],
            [70.0, 50.0],
            [70.0, 120.0],
            [0.0, 120.0],
        ];
        let e1 = crate::par::with_threads(1, || {
            generate_with_lines(&seeds, &pinched_per, &lines, &LegacyOptions::default())
                .unwrap_err()
        });
        let e8 = crate::par::with_threads(8, || {
            generate_with_lines(&seeds, &pinched_per, &lines, &LegacyOptions::default())
                .unwrap_err()
        });
        assert_eq!(e1, e8);
    }
}
