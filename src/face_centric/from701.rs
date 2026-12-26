//! Derive a RAS2025 conceptual mesh from a HEC-RAS 7.x 2D flow area
//! (`mesh --mode face_centric` without `--conceptual`).
//!
//! **This mapping is fast-mesh's own.** RAS2025 0.1.0.5048 has no rule that
//! turns HEC-RAS 7.x mesh settings into a conceptual mesh: its importer
//! (`migrate geometry`, with or without `--classic`) copies each area's
//! computed 7.x mesh as a finished mesh, writes an empty conceptual topology
//! and drops breaklines (observed on Muncie `g04`; see
//! `docs/face-centric.md`, "From HEC-RAS 7.x geometry"). What RAS2025 does
//! provide are the defaults of a newly drawn region and arc, and those are
//! used wherever the mapping needs a choice:
//!
//! | 7.x input | RAS2025 conceptual mesh (this mapping) |
//! |---|---|
//! | 2D area perimeter (each ring of it) | one closed arc, face length = area cell size |
//! | area cell size `Spacing dx/dy` | one triangle-paver region (RAS2025's default region type), size = min(dx, dy) |
//! | no positive `Spacing dx` (imported seeds) | the pipeline infers the cell size from the stored seeds' mean cell (`Source::Inferred`) and records it as an approximation |
//! | breakline (each part) | an arc, face length = its near spacing (blank: the area cell size) |
//! | SA/2D connection centerline (each part) | an arc, face length = its near spacing |
//! | refinement region (each ring) | a closed arc at its perimeter spacing around a triangle-paver region of size min(dx, dy) |
//! | breakline / connection far spacing, near repeats, protection radius | no RAS2025 equivalent: recorded as approximations (the region's stretch rate grades from the arc size to the region size) |
//! | boundary-condition lines, lateral structures | not mesh features: they stay in the geometry text; HEC-RAS 7.0.1 assigns them to faces when it preprocesses |
//!
//! Every region gets RAS2025's defaults for a new region: stretch rate 0.3
//! (its triangle-paver default when unset), recipe `Default()`, and RAS2025's
//! arc rules (`arc_rules: "ras2025"`). Arcs that cross, touch or overlap are
//! made planar by "Fix Conceptual Mesh" ([`super::fix`]); pieces outside the
//! area perimeter are removed and counted. A supplied line that is far from
//! the arcs standing for it, or has none, is listed under `lost_lines` or
//! `moved_lines`. Each planar face then gets one region, found by winding
//! number at an interior point: outside every 7.x perimeter ring it is a hole
//! (keyholes), inside a refinement ring it is that region (the smallest
//! containing ring), otherwise the area region.

use super::arrangement::{self, ArcGeom};
use super::coverage::{
    Check, EdgeIndex, Edges, Farthest, Findings, Follows, LINE_DROPPED, Piece, Supplied, Told,
    lost_beyond,
};
use super::fix;
use super::input::{
    ArcRules, ArcSpec, FaceCentricInput, NodeSpec, Options, RegionSpec, RegionType, SCHEMA_V0,
};
use super::predicates::{point_segment_distance, winding_inside};
use super::tagmap::{self, FaceClass, Role, TagOptions};
use super::tags::TagError;
use crate::geom::{self, Point};
use crate::settings::{BreaklineSettings, LegacyMeshSettings, RefinementRegion, Setting, Source};
use serde_json::{Value, json};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::fmt;

/// Schema of the `derivation` record written into a derived input.
pub const DERIVATION_SCHEMA: &str = "fast-mesh-derive-701/v1";

/// Name and statement of the mapping, recorded in every derived input.
pub const MAPPING: &str = "fast-mesh 7.x-to-RAS2025 conceptual-mesh mapping v1";
pub const MAPPING_NOTE: &str = "fast-mesh's own mapping, not RAS2025's: RAS2025 0.1.0.5048 \
    has no 7.x-to-conceptual-mesh mapping (its importer copies the computed 7.x mesh and \
    writes an empty conceptual topology). RAS2025's defaults for a new region and arc are \
    used wherever the mapping needs a choice.";

/// RAS2025's stretch rate for a triangle-paver region whose stretch rate is
/// unset (region stretch rate NaN; observed, v4).
pub const RAS2025_TRIANGLE_STRETCH: f64 = 0.3;
/// RAS2025's default region recipe.
pub const RAS2025_DEFAULT_RECIPE: &str = "Default()";

/// The region type a 7.x area becomes. Only the triangle paver is
/// implemented; the option exists so a per-area choice can be added later.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum AreaRegionType {
    /// RAS2025's default region type (triangle paver).
    #[default]
    TrianglePaver,
}

impl AreaRegionType {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::TrianglePaver => "triangle_paver",
        }
    }

    /// Parse a `--region-type` value. Any other name is a typed error.
    pub fn parse(s: &str) -> Result<Self, DeriveError> {
        match s {
            "triangle_paver" | "triangular" => Ok(Self::TrianglePaver),
            "cartesian" | "quad" => Err(DeriveError::Unsupported {
                feature: "region type".into(),
                detail: format!(
                    "{s:?}: only \"triangle_paver\" is implemented for areas derived from 7.x geometry"
                ),
            }),
            _ => Err(DeriveError::Input(format!(
                "unknown region type {s:?} (supported: triangle_paver)"
            ))),
        }
    }
}

#[derive(Debug, Clone)]
pub struct DeriveOptions {
    pub region_type: AreaRegionType,
    /// "Fix Conceptual Mesh" tolerance (input units).
    pub fix_tolerance: f64,
    /// Unit label recorded in the input (informational).
    pub units: Option<String>,
    /// Mesh tags (`rascmdr-7x`, `docs/mesh-tags.md`). `None` is the v1
    /// mapping, unchanged; names are not read.
    pub tags: Option<TagOptions>,
}

impl Default for DeriveOptions {
    fn default() -> Self {
        Self {
            region_type: AreaRegionType::TrianglePaver,
            fix_tolerance: fix::RAS2025_TOLERANCE,
            units: None,
            tags: None,
        }
    }
}

/// Name of the tag mapping, recorded with the tags.
pub const TAG_MAPPING: &str = "fast-mesh rascmdr-7x tag mapping v0";

/// Why an area could not be derived.
#[derive(Debug, Clone, PartialEq)]
pub enum DeriveError {
    /// A 7.x feature this mapping cannot represent.
    Unsupported { feature: String, detail: String },
    /// Inconsistent or degenerate input.
    Input(String),
    /// The conceptual mesh could not be made planar.
    Topology(String),
    /// A malformed or inconsistent mesh tag (`rascmdr-7x`).
    Tag(TagError),
}

impl fmt::Display for DeriveError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Unsupported { feature, detail } => write!(f, "unsupported {feature}: {detail}"),
            Self::Input(s) => write!(f, "{s}"),
            Self::Topology(s) => write!(f, "derived conceptual mesh: {s}"),
            Self::Tag(e) => write!(f, "mesh tag {e}"),
        }
    }
}

impl std::error::Error for DeriveError {}

/// One 2D flow area as the mapping reads it.
#[derive(Debug, Clone)]
pub struct Area701<'a> {
    pub name: &'a str,
    /// Perimeter rings (one for a 7.x text area), without closing duplicate.
    pub perimeter: Vec<Vec<Point>>,
    pub settings: &'a LegacyMeshSettings,
}

/// A derived conceptual mesh: the input to mesh and its provenance (also
/// stored in `input.derivation`).
#[derive(Debug, Clone)]
pub struct Derived {
    pub input: FaceCentricInput,
    pub provenance: Value,
}

fn source_str(s: Source) -> &'static str {
    match s {
        Source::Text => "text",
        Source::Hdf => "hdf",
        Source::Default => "default",
        Source::Inferred => "inferred",
    }
}

fn setting_json<T: serde::Serialize + Copy>(s: &Setting<T>) -> Value {
    json!({"value": s.value, "source": source_str(s.source)})
}

/// Ring without consecutive duplicates and without a closing duplicate.
fn clean_ring(ring: &[Point]) -> Vec<Point> {
    let mut v: Vec<Point> = Vec::with_capacity(ring.len());
    for &p in ring {
        if v.last() != Some(&p) {
            v.push(p);
        }
    }
    while v.len() > 1 && v.first() == v.last() {
        v.pop();
    }
    v
}

fn clean_line(line: &[Point]) -> Vec<Point> {
    let mut v: Vec<Point> = Vec::with_capacity(line.len());
    for &p in line {
        if v.last() != Some(&p) {
            v.push(p);
        }
    }
    v
}

/// Builder of nodes and arcs with sequential ids.
struct Topo {
    nodes: Vec<NodeSpec>,
    arcs: Vec<ArcSpec>,
}

impl Topo {
    fn node(&mut self, p: Point) -> u32 {
        let id = self.nodes.len() as u32 + 1;
        self.nodes.push(NodeSpec {
            id,
            x: p[0],
            y: p[1],
        });
        id
    }

    fn arc(&mut self, from: u32, to: u32, vertices: Vec<Point>, spacing: f64) -> u32 {
        let id = self.arcs.len() as u32 + 1;
        self.arcs.push(ArcSpec {
            id,
            from,
            to,
            vertices: vertices.into_iter().map(|p| [p[0], p[1]]).collect(),
            spacing: Some(spacing),
            count: None,
            bias: None,
            corner_angle_deg: None,
            follow_exactly: None,
            constrain_stretching: None,
            distance_straight_line: None,
            magnetism: None,
            area_weight: None,
        });
        id
    }

    /// A closed ring as one closed arc.
    fn ring(&mut self, ring: &[Point], spacing: f64) -> u32 {
        let n = self.node(ring[0]);
        self.arc(n, n, ring[1..].to_vec(), spacing)
    }

    /// A closed ring that may visit a vertex more than once (a keyhole: a
    /// slit walked out and back): split into open arcs at every repeated
    /// vertex, so "Fix Conceptual Mesh" can remove the doubled slit. A ring
    /// without repeated vertices is one closed arc.
    fn ring_split(&mut self, ring: &[Point], spacing: f64) -> Vec<u32> {
        let key = |p: Point| (p[0].to_bits(), p[1].to_bits());
        let mut seen: std::collections::HashMap<(u64, u64), usize> =
            std::collections::HashMap::new();
        for &p in ring {
            *seen.entry(key(p)).or_default() += 1;
        }
        let cuts: Vec<usize> = (0..ring.len())
            .filter(|&i| seen[&key(ring[i])] > 1)
            .collect();
        if cuts.is_empty() {
            return vec![self.ring(ring, spacing)];
        }
        let mut node_of: std::collections::HashMap<(u64, u64), u32> =
            std::collections::HashMap::new();
        let mut arcs = Vec::new();
        let n = ring.len();
        for (k, &start) in cuts.iter().enumerate() {
            let end = cuts[(k + 1) % cuts.len()];
            let len = (end + n - start) % n;
            let len = if len == 0 { n } else { len };
            let pts: Vec<Point> = (0..=len).map(|j| ring[(start + j) % n]).collect();
            let mut node = |p: Point, me: &mut Self| -> u32 {
                *node_of.entry(key(p)).or_insert_with(|| me.node(p))
            };
            let a = node(pts[0], self);
            let b = node(pts[pts.len() - 1], self);
            arcs.push(self.arc(a, b, pts[1..pts.len() - 1].to_vec(), spacing));
        }
        arcs
    }

    /// An open polyline as one arc.
    fn line(&mut self, line: &[Point], spacing: f64) -> u32 {
        let a = self.node(line[0]);
        let b = self.node(line[line.len() - 1]);
        self.arc(a, b, line[1..line.len() - 1].to_vec(), spacing)
    }
}

/// A point strictly inside a planar face (outer ring with holes): the middle
/// of the widest inside interval on a horizontal line halfway between two
/// consecutive distinct vertex heights. `None` for a degenerate face.
pub fn interior_point(outer: &[Point], holes: &[Vec<Point>]) -> Option<Point> {
    let rings: Vec<&[Point]> = std::iter::once(outer)
        .chain(holes.iter().map(Vec::as_slice))
        .collect();
    let outer_ys: Vec<f64> = outer.iter().map(|p| p[1]).collect();
    // A height through a hole vertex could put the point on a horizontal
    // internal arc (a dangling breakline), which no crossing reveals: such
    // heights are skipped, and hole vertex heights become candidate bounds
    // only when no other height gives a point.
    let on_hole_vertex = |y: f64| holes.iter().flatten().any(|p| p[1] == y);
    let scan = |mut ys: Vec<f64>| -> Option<(f64, Point)> {
        ys.sort_by(f64::total_cmp);
        ys.dedup();
        let mut best: Option<(f64, Point)> = None;
        for w in ys.windows(2) {
            let y = 0.5 * (w[0] + w[1]);
            if on_hole_vertex(y) {
                continue;
            }
            let mut xs: Vec<f64> = Vec::new();
            for r in &rings {
                let n = r.len();
                for i in 0..n {
                    let (a, b) = (r[i], r[(i + 1) % n]);
                    if (a[1] <= y) != (b[1] <= y) {
                        let t = (y - a[1]) / (b[1] - a[1]);
                        xs.push(a[0] + t * (b[0] - a[0]));
                    }
                }
            }
            xs.sort_by(f64::total_cmp);
            for pair in xs.as_chunks::<2>().0 {
                let width = pair[1] - pair[0];
                // Height margin: the smaller distance to the two bounding heights.
                let score = width.min(4.0 * (w[1] - w[0]));
                if width > 0.0 && best.is_none_or(|(s, _)| score > s) {
                    best = Some((score, [0.5 * (pair[0] + pair[1]), y]));
                }
            }
        }
        best
    };
    let best = scan(outer_ys.clone()).or_else(|| {
        let mut ys = outer_ys;
        ys.extend(holes.iter().flatten().map(|p| p[1]));
        scan(ys)
    });
    best.map(|(_, p)| p)
}

fn approx(list: &mut Vec<Value>, feature: &str, name: &str, what: &str, detail: String) {
    list.push(json!({"feature": feature, "name": name, "setting": what, "detail": detail}));
}

/// Record the breakline-style settings that have no RAS2025 equivalent.
fn line_approximations(out: &mut Vec<Value>, kind: &str, b: &BreaklineSettings, area_size: f64) {
    if b.far_spacing.value != area_size {
        approx(
            out,
            kind,
            &b.name,
            "far spacing",
            format!(
                "{} is not represented: RAS2025 grades from the arc's face length to the region size ({area_size}) at the region stretch rate",
                b.far_spacing.value
            ),
        );
    }
    if b.near_repeats.value > 0 {
        approx(
            out,
            kind,
            &b.name,
            "near repeats",
            format!(
                "{} rows at the near spacing are not represented (RAS2025 arcs have no repeat rows)",
                b.near_repeats.value
            ),
        );
    }
    if b.protection_radius.value {
        approx(
            out,
            kind,
            &b.name,
            "protection radius",
            "on: not represented (RAS2025 arcs have no protection radius)".into(),
        );
    }
}

/// Distance under which a line part is merged into another feature, as a
/// fraction of the area cell size. It applies to the vertices and segment
/// midpoints of the line; in between, it may be up to twice as far from another
/// line.
pub const SNAP_FRACTION: f64 = 0.01;
/// Distance under which a line part is merged into the area perimeter (a
/// connection drawn along the boundary between two areas), as a fraction of
/// the area cell size; in between vertices and midpoints, [`SNAP_FRACTION`]
/// more.
pub const PERIMETER_SNAP_FRACTION: f64 = 0.25;

fn refinement_size(r: &RefinementRegion) -> f64 {
    r.spacing_dx.min(r.spacing_dy)
}

/// Why corridor pruning removed a line piece.
const PRUNED: &str = "ends inside a channel corridor; removed";

/// A quad face is refused when a bank side runs farther than this multiple of
/// its widest end from the other bank.
pub const WANDER_RATIO: f64 = 3.0;

/// Which cross runs of tagged quads get a spacing instead of fixed counts.
///
/// The generator matches face counts on each quad's longer pair of sides. When
/// the cross runs are that pair, every run in a chain linked by shared arcs and
/// by matched pairs must reach one count. Fixed integer counts (`n` or the
/// number of pieces, whichever is larger) can only do that if they already
/// agree, so a chain whose totals differ is made adjustable as a whole. The
/// adjustability spreads to every run that shares an arc with the chain; all
/// other runs keep integer counts. `across` gives a corridor's cross count, or
/// `None` for a cross spacing.
fn adjustable_cross_runs(
    quads: &[(usize, Vec<Vec<usize>>, bool)],
    across: impl Fn(usize) -> Option<u32>,
) -> Vec<Vec<bool>> {
    fn find(parent: &mut [usize], mut i: usize) -> usize {
        while parent[i] != i {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        i
    }
    fn union(parent: &mut [usize], a: usize, b: usize) {
        let (ra, rb) = (find(parent, a), find(parent, b));
        if ra != rb {
            parent[ra.max(rb)] = ra.min(rb);
        }
    }
    let runs: Vec<(usize, usize)> = quads
        .iter()
        .enumerate()
        .flat_map(|(q, (_, cross, _))| (0..cross.len()).map(move |r| (q, r)))
        .collect();
    let mut parent: Vec<usize> = (0..runs.len()).collect();
    // Matched pairs: the cross runs of a quad whose cross runs are its longer sides.
    let mut first = 0;
    for (_, cross, along) in quads {
        if *along {
            for r in 1..cross.len() {
                union(&mut parent, first, first + r);
            }
        }
        first += cross.len();
    }
    // Shared arcs: the same run seen from two neighbouring faces.
    let mut owner: std::collections::BTreeMap<usize, usize> = std::collections::BTreeMap::new();
    for (k, &(q, r)) in runs.iter().enumerate() {
        for &a in &quads[q].1[r] {
            match owner.get(&a) {
                Some(&o) => union(&mut parent, o, k),
                None => {
                    owner.insert(a, k);
                }
            }
        }
    }
    // Fixed totals of the matched runs in each chain: (first total, totals differ).
    let mut totals: std::collections::BTreeMap<usize, (u32, bool)> =
        std::collections::BTreeMap::new();
    for (k, &(q, r)) in runs.iter().enumerate() {
        let (corridor, cross, along) = &quads[q];
        let (true, Some(n)) = (*along, across(*corridor)) else {
            continue;
        };
        let total = n.max(cross[r].len() as u32);
        let root = find(&mut parent, k);
        let e = totals.entry(root).or_insert((total, false));
        e.1 |= e.0 != total;
    }
    let mut out: Vec<Vec<bool>> = quads.iter().map(|(_, c, _)| vec![false; c.len()]).collect();
    for (k, &(q, r)) in runs.iter().enumerate() {
        let root = find(&mut parent, k);
        out[q][r] = totals.get(&root).is_some_and(|t| t.1);
    }
    out
}

fn quad_wanders(geoms: &[ArcGeom], cross_runs: &[Vec<usize>], bank_runs: &[Vec<usize>]) -> bool {
    if bank_runs.len() != 2 {
        return false;
    }
    let pts = |run: &[usize]| -> Vec<Point> {
        run.iter()
            .flat_map(|&a| geoms[a].points.iter().copied())
            .collect()
    };
    let width = cross_runs
        .iter()
        .map(|r| {
            let p = pts(r);
            let mut w = 0.0f64;
            for i in 0..p.len() {
                for j in i + 1..p.len() {
                    w = w.max(geom::distance(p[i], p[j]));
                }
            }
            w
        })
        .fold(0.0f64, f64::max);
    if width <= 0.0 {
        return false;
    }
    let dist_to_run = |q: Point, run: &[usize]| {
        run.iter()
            .map(|&a| tagmap::dist_to_polyline(q, &geoms[a].points))
            .fold(f64::INFINITY, f64::min)
    };
    (0..2).any(|s| {
        pts(&bank_runs[s])
            .into_iter()
            .any(|q| dist_to_run(q, &bank_runs[1 - s]) > WANDER_RATIO * width)
    })
}

#[cfg(test)]
thread_local! {
    static ARC_POLYLINE_BUILDS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// Arc polylines of a planar input in the coordinates `generate` uses
/// (translated to the lowest node): (origin, node points, arcs).
fn planar_geoms(planar: &FaceCentricInput) -> (Point, Vec<Point>, Vec<ArcGeom>) {
    #[cfg(test)]
    ARC_POLYLINE_BUILDS.set(ARC_POLYLINE_BUILDS.get() + 1);
    let origin = planar
        .nodes
        .iter()
        .fold([f64::MAX, f64::MAX], |m, n| [m[0].min(n.x), m[1].min(n.y)]);
    let tr = |p: Point| [p[0] - origin[0], p[1] - origin[1]];
    let index: std::collections::HashMap<u32, usize> = planar
        .nodes
        .iter()
        .enumerate()
        .map(|(i, n)| (n.id, i))
        .collect();
    let nodes: Vec<Point> = planar.nodes.iter().map(|n| tr([n.x, n.y])).collect();
    let geoms = planar
        .arcs
        .iter()
        .map(|a| {
            let (from, to) = (index[&a.from], index[&a.to]);
            let mut points = vec![nodes[from]];
            points.extend(a.vertices.iter().map(|&v| tr(v)));
            points.push(nodes[to]);
            ArcGeom {
                id: a.id,
                from,
                to,
                points,
            }
        })
        .collect();
    (origin, nodes, geoms)
}

/// Derive the conceptual mesh of one 7.x area.
///
/// If the result is not planar with a stretch in it that one line draws twice,
/// the stretch is left out, and `lost_lines` lists the line.
pub fn derive(area: &Area701, opts: &DeriveOptions) -> Result<Derived, DeriveError> {
    without_failing_folds(|folds, folded| derive_with(area, opts, folds, folded)).map(|t| t.derived)
}

/// A derived conceptual mesh and what its arcs stand for.
pub(crate) struct Traced {
    pub derived: Derived,
    pub lines: ArcLines,
}

/// The supplied lines that the arcs of a derived conceptual mesh stand for.
#[derive(Default)]
pub(crate) struct ArcLines {
    lines: Vec<ArcLine>,
    /// Indices into `lines`, by arc id. That of a perimeter arc is the last one.
    of_arc: HashMap<u32, Vec<usize>>,
    perimeter: Vec<Vec<Point>>,
}

struct ArcLine {
    name: String,
    /// Of a line that is merged into another one, whose arcs can go farther than
    /// it does: how far from it they are where they stand for it.
    beside: Option<f64>,
    /// The line, and what is told of it. `None` for an arc of the perimeter.
    supplied: Option<(Vec<Point>, Told)>,
}

impl ArcLines {
    fn add(&mut self, line: ArcLine, arcs: impl IntoIterator<Item = u32>) {
        for arc in arcs {
            self.of_arc.entry(arc).or_default().push(self.lines.len());
        }
        self.lines.push(line);
    }

    /// The names of the lines that `arc` stands for at its point `p`.
    pub fn at(&self, arc: u32, p: Point) -> impl Iterator<Item = &str> {
        let is_at = move |l: &&ArcLine| {
            l.beside
                .zip(l.supplied.as_ref())
                .is_none_or(|(reach, (line, _))| {
                    (line.windows(2)).any(|w| point_segment_distance(p, w[0], w[1]) <= reach)
                })
        };
        let lines = self.of_arc.get(&arc).into_iter().flatten();
        lines
            .map(|&k| &self.lines[k])
            .filter(is_at)
            .map(|l| &*l.name)
    }

    /// The farthest place of each supplied line from the faces that stand for it,
    /// where it is farther from them than a record of the derivation says. `faces`
    /// are those on arcs, with the ids of these. As with the arcs, the ones on the
    /// perimeter stand for every line.
    pub fn off_faces(&self, faces: &[(Vec<u32>, Vec<Point>)]) -> Vec<(String, Farthest)> {
        if self.perimeter.is_empty() {
            return Vec::new(); // a supplied conceptual mesh
        }
        let rings = Edges::new(self.perimeter.iter().map(Vec::as_slice), true);
        let edges = Edges::new(faces.iter().map(|f| f.1.as_slice()), false);
        let (area, edges) = (rings.round(&self.perimeter), edges.index());
        let on_perimeter = |k: &usize| self.lines[*k].supplied.is_none();
        let far = |(k, l): (usize, &ArcLine)| {
            let (line, told) = l.supplied.as_ref()?;
            let mine = |face: usize| {
                let mut lines = faces[face].0.iter().filter_map(|a| self.of_arc.get(a));
                lines.any(|of| of.last().is_some_and(on_perimeter) || of.binary_search(&k).is_ok())
            };
            Some((l.name.clone(), told.farthest(line, [&area, &edges], mine)?))
        };
        self.lines.iter().enumerate().filter_map(far).collect()
    }
}

/// [`fix::with_folds`], recording why it left a stretch out.
fn without_failing_folds(
    f: impl FnMut(fix::Folds, &mut bool) -> Result<Traced, DeriveError>,
) -> Result<Traced, DeriveError> {
    let (mut t, error) = fix::with_folds(f, |_| true)?;
    if let Some(e) = error {
        let d = &mut t.derived;
        d.provenance["folds_left_out"] = json!({"because": e.to_string()});
        d.input.derivation = Some(d.provenance.clone());
    }
    Ok(t)
}

/// What a part of a line is merged into, or ends at.
#[derive(Clone, Copy)]
enum Onto {
    Perimeter,
    Part(usize),
}

/// A part of a breakline or connection, or a line of the tag plan.
struct Part {
    feature: usize,
    line: Vec<Point>,
    spacing: f64,
    merged_into: Option<usize>,
    on_perimeter: bool,
    /// The farthest it is from what it is merged into, or from `across`.
    offset: f64,
    /// A tag-plan line (`rascmdr-7x`): never merged away, keeps its size.
    planned: Option<usize>,
    /// It is a piece of a part that is merged in part ([`merge_parts`]).
    is_piece: bool,
    /// For a piece that is not merged: what is drawn for it, and the line whose
    /// vertices are its ends.
    across: Option<(Vec<Point>, Onto)>,
}

impl Part {
    fn new(feature: usize, line: Vec<Point>, spacing: f64) -> Self {
        Self {
            feature,
            line,
            spacing,
            merged_into: None,
            on_perimeter: false,
            offset: 0.0,
            planned: None,
            is_piece: false,
            across: None,
        }
    }

    fn is_merged(&self) -> bool {
        self.merged_into.is_some() || self.on_perimeter
    }

    fn drawn(&self) -> &[Point] {
        self.across.as_ref().map_or(&self.line, |a| &a.0)
    }
}

/// Follow a chain of merges: the part that is kept, and the number of steps.
fn kept_of(parts: &[Part], mut k: usize) -> (usize, usize) {
    let mut steps = 0;
    while let Some(m) = parts[k].merged_into {
        k = m;
        steps += 1;
    }
    (k, steps)
}

/// Merge the parts that lie on another line part, or on the perimeter (7.x
/// models often carry a breakline along a dam or levee connection): two
/// near-coincident arcs would only make slivers.
///
/// A part that would be merged but for a detour of the other line is cut there,
/// once: the pieces beside the other line are merged, and one across its detour
/// is kept, between the vertices where that begins and ends.
fn merge_parts(parts: &mut Vec<Part>, perimeter: &EdgeIndex, h: f64) {
    let snap = SNAP_FRACTION * h;
    // A line that turns away from the other one between its vertices and
    // midpoints, by another 1% of a cell, is not merged.
    let near = PERIMETER_SNAP_FRACTION * h;
    let (perimeter_limit, line_limit) = (near + snap, 2.0 * snap);
    let own_spacing: Vec<f64> = parts.iter().map(|p| p.spacing).collect();
    let is_planned = |&k: &usize| parts[k].planned.is_some();
    let planned: Vec<usize> = (0..parts.len()).filter(is_planned).collect();
    for cut in [false, true] {
        let part_edges: Vec<Edges> = (parts.iter())
            .map(|p| Edges::new([p.drawn()], false))
            .collect();
        let part_edges: Vec<EdgeIndex> = part_edges.iter().map(Edges::index).collect();
        // Lines beside another one that makes a detour.
        let mut detours: Vec<(usize, Onto)> = Vec::new();
        for k in 0..parts.len() {
            if parts[k].planned.is_some() || parts[k].is_merged() {
                continue;
            }
            match perimeter.follows(&parts[k].line, near, perimeter_limit) {
                Follows::Within(d) => {
                    parts[k].on_perimeter = true;
                    parts[k].offset = d;
                    continue;
                }
                Follows::WithGaps => detours.push((k, Onto::Perimeter)),
                Follows::No => {}
            }
            let tagged_target = planned.iter().find_map(|&m| {
                let offset = part_edges[m].offset(&parts[k].line, snap, snap)?;
                Some((m, offset))
            });
            if let Some((m, offset)) = tagged_target {
                parts[k].offset = offset;
                parts[k].merged_into = Some(m);
                continue;
            }
            for m in 0..parts.len() {
                if m == k || parts[m].planned.is_some() || parts[m].is_merged() {
                    continue;
                }
                let d = match part_edges[m].follows(&parts[k].line, snap, line_limit) {
                    Follows::Within(d) => d,
                    Follows::WithGaps => {
                        detours.push((k, Onto::Part(m)));
                        continue;
                    }
                    Follows::No => continue,
                };
                // Mutually covering parts: the later one merges into the earlier.
                if m < k
                    || part_edges[k]
                        .offset(&parts[m].line, snap, line_limit)
                        .is_none()
                {
                    parts[k].merged_into = Some(m);
                    parts[k].offset = d;
                    parts[m].spacing = parts[m].spacing.min(parts[k].spacing);
                    break;
                }
            }
        }
        if !cut {
            // Only at corners that would make a sliver with the line.
            let pieces = |k: usize, onto| {
                let line = &parts[k].line;
                match onto {
                    Onto::Perimeter => perimeter.pieces(line, snap, near, perimeter_limit),
                    Onto::Part(m) => part_edges[m].pieces(line, snap, snap, line_limit),
                }
            };
            let cuts = cuts_at_detours(parts, &detours, pieces);
            if !cuts.is_empty() {
                cut_parts(parts, cuts, &own_spacing);
                continue;
            }
        }
        // Measure how far away the part is that is kept: each step of a chain of
        // merges adds to the distance.
        for k in 0..parts.len() {
            let (kept, steps) = kept_of(parts, k);
            let last = parts[kept].on_perimeter;
            if steps + usize::from(last) > 1 {
                let most = steps as f64 * line_limit + if last { perimeter_limit } else { 0.0 };
                let edges = if last { perimeter } else { &part_edges[kept] };
                parts[k].offset = edges.offset(&parts[k].line, most, most).unwrap_or(most);
            }
        }
        return;
    }
}

/// The parts to cut at a detour of another line, with that line and the pieces.
/// The other line stays whole, and so does a part that is merged into a whole one.
fn cuts_at_detours(
    parts: &[Part],
    detours: &[(usize, Onto)],
    pieces: impl Fn(usize, Onto) -> Option<Vec<Piece>>,
) -> BTreeMap<usize, (Onto, Vec<Piece>)> {
    let mut cuts = BTreeMap::new();
    for &(k, onto) in detours {
        let is_kept = !matches!(onto, Onto::Part(m) if parts[m].is_merged());
        if is_kept
            && !cuts.contains_key(&k)
            && let Some(pieces) = pieces(k, onto)
        {
            cuts.insert(k, (onto, pieces));
        }
    }
    // What is merged into a line that is cut is cut there as well, if it can be.
    loop {
        let with_it = |k: usize| {
            let (onto, _) = cuts.get(&parts[k].merged_into?)?;
            Some((k, (*onto, pieces(k, *onto)?)))
        };
        let uncut = (0..parts.len()).filter(|k| !cuts.contains_key(k));
        let more: Vec<_> = uncut.filter_map(with_it).collect();
        if more.is_empty() {
            break;
        }
        cuts.extend(more);
    }
    loop {
        let whole = |k: usize| !cuts.contains_key(&k);
        let stays = |k: usize, onto: Onto| {
            parts[k].merged_into.is_some_and(whole) || matches!(onto, Onto::Part(m) if !whole(m))
        };
        let stay: HashSet<usize> = (cuts.iter())
            .filter_map(|(&k, &(onto, _))| stays(k, onto).then_some(k))
            .collect();
        if stay.is_empty() {
            return cuts;
        }
        cuts.retain(|k, _| !stay.contains(k));
    }
}

/// Undo all merges and replace parts by their pieces, the first one in place of
/// the part and the others at the end. Those beside the other line are merged.
fn cut_parts(
    parts: &mut Vec<Part>,
    cuts: BTreeMap<usize, (Onto, Vec<Piece>)>,
    own_spacing: &[f64],
) {
    for (p, &spacing) in parts.iter_mut().zip(own_spacing) {
        (p.spacing, p.offset) = (spacing, 0.0);
        (p.merged_into, p.on_perimeter) = (None, false);
    }
    for (k, (onto, pieces)) in cuts {
        let (feature, spacing) = (parts[k].feature, parts[k].spacing);
        for (i, piece) in pieces.into_iter().enumerate() {
            let mut p = Part {
                offset: piece.offset,
                is_piece: true,
                ..Part::new(feature, piece.line, spacing)
            };
            match (piece.across, onto) {
                (Some(line), _) => p.across = Some((line, onto)),
                (None, Onto::Perimeter) => p.on_perimeter = true,
                (None, Onto::Part(m)) => {
                    p.merged_into = Some(m);
                    parts[m].spacing = parts[m].spacing.min(spacing);
                }
            }
            if i == 0 {
                parts[k] = p;
            } else {
                parts.push(p);
            }
        }
    }
}

fn derive_with(
    area: &Area701,
    opts: &DeriveOptions,
    folds: fix::Folds,
    folded: &mut bool,
) -> Result<Traced, DeriveError> {
    let s = area.settings;
    let AreaRegionType::TrianglePaver = opts.region_type;
    let (dx, dy) = (s.spacing_dx.value, s.spacing_dy.value);
    let h = dx.min(dy);
    if !(h.is_finite() && h > 0.0) {
        return Err(DeriveError::Input(format!(
            "area {:?}: no positive cell size (Spacing dx {dx}, dy {dy})",
            area.name
        )));
    }
    let rings: Vec<Vec<Point>> = area
        .perimeter
        .iter()
        .map(|r| clean_ring(r))
        .filter(|r| r.len() >= 3)
        .collect();
    if rings.is_empty() {
        return Err(DeriveError::Input(format!(
            "area {:?}: the perimeter has fewer than 3 distinct points",
            area.name
        )));
    }
    let mut approximations: Vec<Value> = Vec::new();
    let mut topo = Topo {
        nodes: Vec::new(),
        arcs: Vec::new(),
    };
    let plan = match &opts.tags {
        Some(t) => Some(
            tagmap::plan(
                area.name,
                &s.breaklines,
                &s.refinement_regions,
                [dx, dy],
                &rings,
                t,
            )
            .map_err(DeriveError::Tag)?,
        ),
        None => None,
    };
    let mut arc_roles = plan
        .as_ref()
        .filter(|p| !p.lines.is_empty())
        .map(|_| fix::ArcRoles::new());
    let has_corridors = plan.as_ref().is_some_and(|p| !p.corridors.is_empty());
    let area_use = plan
        .as_ref()
        .map_or(tagmap::RegionUse::Default, |p| p.area_use);
    if dx != dy && !matches!(area_use, tagmap::RegionUse::Cart { .. }) {
        approx(
            &mut approximations,
            "2D area",
            area.name,
            "cell size",
            format!(
                "Spacing dx {dx} and dy {dy} differ; a triangle-paver region has one size, min(dx, dy) = {h}"
            ),
        );
    }
    let perimeter_spacing = match area_use {
        tagmap::RegionUse::Tri { dx, .. } | tagmap::RegionUse::Cart { dx, .. } => dx,
        _ => h,
    };
    let mut features: Vec<Value> = Vec::new();
    let mut perimeter_arcs: Vec<u32> = Vec::new();
    for (k, r) in rings.iter().enumerate() {
        let arcs = topo.ring_split(r, perimeter_spacing);
        perimeter_arcs.extend(&arcs);
        if has_corridors && let Some(roles) = &mut arc_roles {
            for &id in &arcs {
                roles.insert(
                    id,
                    fix::ArcRole {
                        role: &Role::Perimeter,
                        tag: None,
                    },
                );
            }
        }
        features.push(json!({
            "feature": "perimeter", "name": area.name, "ring": k, "points": r.len(),
            "arcs": arcs, "face_length": perimeter_spacing,
        }));
    }
    // Breakline and connection parts.
    let mut parts: Vec<Part> = Vec::new();
    let mut part_features: Vec<(&'static str, &BreaklineSettings, usize)> = Vec::new();
    for (kind, list) in [
        ("breakline", &s.breaklines),
        ("connection", &s.connection_lines),
    ] {
        for (bi, b) in list.iter().enumerate() {
            if kind == "breakline"
                && let Some(p) = &plan
                && p.line_use[bi] != tagmap::LineUse::Default
            {
                continue;
            }
            let fi = part_features.len();
            let mut degenerate = 0usize;
            for &(start, count) in &b.parts {
                let line = b
                    .points
                    .get(start..start + count)
                    .map(clean_line)
                    .unwrap_or_default();
                if line.len() < 2 {
                    degenerate += 1;
                    continue;
                }
                parts.push(Part::new(fi, line, b.near_spacing.value));
            }
            part_features.push((kind, b, degenerate));
        }
    }
    if let Some(p) = &plan {
        for (li, l) in p.lines.iter().enumerate() {
            parts.push(Part {
                planned: Some(li),
                ..Part::new(
                    usize::MAX,
                    l.points.clone(),
                    l.spacing.unwrap_or(f64::INFINITY),
                )
            });
        }
    }
    let ring_edges = Edges::new(rings.iter().map(Vec::as_slice), true);
    let outline = ring_edges.round(&rings);
    merge_parts(&mut parts, &outline, h);
    let snap = SNAP_FRACTION * h;
    let mut part_arcs: Vec<Option<u32>> = vec![None; parts.len()];
    for (k, p) in parts.iter().enumerate() {
        if !p.is_merged() {
            let id = topo.line(p.drawn(), p.spacing);
            part_arcs[k] = Some(id);
            if let (Some(li), Some(pl)) = (p.planned, &plan) {
                let l = &pl.lines[li];
                let a = &mut topo.arcs[id as usize - 1];
                a.spacing = l.spacing;
                a.count = l.count;
                a.follow_exactly = Some(l.follow_exactly);
                arc_roles.as_mut().expect("tagged arc roles").insert(
                    id,
                    fix::ArcRole {
                        role: &l.role,
                        tag: Some(&l.label),
                    },
                );
            }
        }
    }
    let label_of = |p: &Part| -> String {
        match (p.planned, &plan) {
            (Some(li), Some(pl)) => format!("tagged line {:?}", pl.lines[li].label),
            _ => {
                let (qk, qb, _) = part_features[p.feature];
                format!("{qk} {:?}", qb.name)
            }
        }
    };
    let mut merges: Vec<Value> = Vec::new();
    for (k, p) in parts.iter().enumerate() {
        if p.planned.is_some() {
            continue;
        }
        let (kind, b, _) = part_features[p.feature];
        // Of a line that is merged in part, from where to where.
        let merge = |mut record: Value| {
            if p.is_piece {
                record["from"] = json!(p.line[0]);
                record["to"] = json!(p.line[p.line.len() - 1]);
            }
            record
        };
        if p.on_perimeter {
            merges.push(merge(json!({"feature": kind, "name": b.name, "onto": "perimeter", "max_offset": p.offset})));
            if p.spacing < h {
                approx(
                    &mut approximations,
                    kind,
                    &b.name,
                    "near spacing",
                    format!(
                        "lies on the area perimeter (within {:.3}); the perimeter keeps its face length {h} instead of {}",
                        p.offset, p.spacing
                    ),
                );
            }
        } else if p.merged_into.is_some() {
            let q = &parts[kept_of(&parts, k).0];
            merges.push(merge(json!({
                "feature": kind, "name": b.name, "onto": label_of(q),
                "max_offset": p.offset, "face_length": q.spacing,
            })));
        }
    }
    for (fi, (kind, b, degenerate)) in part_features.iter().enumerate() {
        let arcs: Vec<u32> = parts
            .iter()
            .enumerate()
            .filter(|(_, p)| p.feature == fi)
            .filter_map(|(k, _)| part_arcs[k])
            .collect();
        line_approximations(&mut approximations, kind, b, h);
        features.push(json!({
            "feature": kind, "name": b.name, "parts": b.parts.len(),
            "degenerate_parts": degenerate, "arcs": arcs, "face_length": b.near_spacing.value,
            "near_spacing": setting_json(&b.near_spacing),
            "far_spacing": setting_json(&b.far_spacing),
            "near_repeats": setting_json(&b.near_repeats),
            "protection_radius": setting_json(&b.protection_radius),
        }));
    }
    // What stands for each supplied line, to be compared with it below.
    let mut supplied: Vec<Supplied> = Vec::new();
    for (k, p) in parts.iter().enumerate() {
        let (kept, _) = kept_of(&parts, k);
        let planned = p.planned.and_then(|l| Some(&plan.as_ref()?.lines[l]));
        let (feature, name) = match planned {
            Some(l) => ("tagged line", &l.label),
            None => (part_features[p.feature].0, &part_features[p.feature].1.name),
        };
        supplied.push(Supplied {
            feature,
            name,
            line: p.line.clone(),
            arcs: part_arcs[kept].into_iter().collect(),
            merged: if parts[kept].on_perimeter {
                Some("the perimeter".into())
            } else {
                (kept != k).then(|| label_of(&parts[kept]))
            },
            offset: p.offset,
            face_length: (planned.and_then(|l| l.count)).map_or(p.spacing, |n| {
                tagmap::polyline_length(&p.line) / f64::from(n.max(1))
            }),
        });
    }
    let mut refinement: Vec<(usize, Vec<Point>, f64)> = Vec::new();
    for (ri, r) in s.refinement_regions.iter().enumerate() {
        let size = refinement_size(r);
        if !(size.is_finite() && size > 0.0) {
            return Err(DeriveError::Input(format!(
                "area {:?}: refinement region {:?} has no positive cell size",
                area.name, r.name
            )));
        }
        if plan
            .as_ref()
            .is_some_and(|p| p.region_use[ri] == tagmap::RegionUse::Skip)
        {
            features
                .push(json!({"feature": "refinement_region", "name": r.name, "skipped": "[skip]"}));
            continue;
        }
        let mut arcs = Vec::new();
        for ring in r.rings() {
            let ring = clean_ring(&ring);
            if ring.len() < 3 {
                continue;
            }
            let arc = topo.ring(&ring, r.perimeter_spacing);
            arcs.push(arc);
            supplied.push(Supplied {
                feature: "refinement_region",
                name: &r.name,
                line: ring.iter().chain(&ring[..1]).copied().collect(),
                arcs: vec![arc],
                merged: None,
                offset: 0.0,
                face_length: r.perimeter_spacing,
            });
            refinement.push((ri, ring, size));
        }
        if r.spacing_dx != r.spacing_dy {
            approx(
                &mut approximations,
                "refinement region",
                &r.name,
                "cell size",
                format!(
                    "dx {} and dy {} differ; the region uses min = {size}",
                    r.spacing_dx, r.spacing_dy
                ),
            );
        }
        if r.near_repeats > 0 {
            approx(
                &mut approximations,
                "refinement region",
                &r.name,
                "near repeats",
                format!("{} rows are not represented", r.near_repeats),
            );
        }
        if r.far_spacing != h {
            approx(
                &mut approximations,
                "refinement region",
                &r.name,
                "far spacing",
                format!(
                    "{} is not represented: the area region grades at its stretch rate",
                    r.far_spacing
                ),
            );
        }
        if r.protection_radius {
            approx(
                &mut approximations,
                "refinement region",
                &r.name,
                "protection radius",
                "on: not represented".into(),
            );
        }
        features.push(json!({
            "feature": "refinement_region", "name": r.name, "rings": r.rings().len(), "arcs": arcs,
            "face_length": r.perimeter_spacing, "cell_size": size,
            "spacing_dx": r.spacing_dx, "spacing_dy": r.spacing_dy,
        }));
    }

    let options = Options {
        default_spacing: None,
        default_region_type: RegionType::Triangular,
        growth: RAS2025_TRIANGLE_STRETCH,
        recipe: RAS2025_DEFAULT_RECIPE.into(),
        arc_rules: ArcRules::Ras2025,
        fix_conceptual: false,
        fix_tolerance: None,
        ..Options::default()
    };
    let raw = FaceCentricInput {
        schema: SCHEMA_V0.into(),
        name: Some(format!("{} (derived from HEC-RAS 7.x geometry)", area.name)),
        units: opts.units.clone(),
        options,
        nodes: topo.nodes,
        arcs: topo.arcs,
        regions: Vec::new(),
        derivation: None,
    };
    raw.validate()
        .map_err(|e| DeriveError::Topology(e.to_string()))?;
    let mut trace = fix::Trace::default();
    let roles = arc_roles.as_mut();
    let fixed = fix::fix_traced(&raw, opts.fix_tolerance, folds, roles, &mut trace);
    *folded |= trace.folded;
    let (mut planar, fix_report) = fixed.map_err(|e| match e {
        super::FcError::Tag(e) => DeriveError::Tag(e),
        e => DeriveError::Topology(e.to_string()),
    })?;
    let role_of = |id: u32| {
        arc_roles
            .as_ref()
            .and_then(|roles| roles.get(&id))
            .map_or(&Role::Other, |r| r.role)
    };
    // Tags: untagged line pieces that end inside a channel corridor would be
    // internal arcs of a quad region; remove them (recorded) until none is left.
    let mut pruned: Vec<Value> = Vec::new();
    if let Some(p) = plan.as_ref().filter(|_| has_corridors) {
        for _ in 0..32 {
            let (o, ns, gs) = planar_geoms(&planar);
            let Ok(ar) = arrangement::build(&ns, &gs) else {
                break;
            };
            let mut drop = std::collections::BTreeSet::new();
            for face in &ar.faces {
                let Some(q) = interior_point(&face.outer, &face.holes) else {
                    continue;
                };
                let qg = [q[0] + o[0], q[1] + o[1]];
                if !p
                    .corridors
                    .iter()
                    .any(|c| winding_inside(qg, &c.ring) == Some(true))
                {
                    continue;
                }
                for cycle in std::iter::once(&face.outer_cycle).chain(&face.hole_cycles) {
                    let mut seen = std::collections::HashSet::new();
                    for &h in cycle {
                        let a = h / 2;
                        if *role_of(planar.arcs[a].id) == Role::Other && !seen.insert(a) {
                            drop.insert(a);
                        }
                    }
                }
            }
            if drop.is_empty() {
                break;
            }
            for &a in &drop {
                pruned.push(json!({
                    "feature": "line piece", "arc": planar.arcs[a].id,
                    "length": tagmap::polyline_length(&gs[a].points),
                    "reason": PRUNED,
                }));
                let line: Vec<Point> = (gs[a].points.iter())
                    .map(|p| [p[0] + o[0], p[1] + o[1]])
                    .collect();
                for arc in trace.origins(planar.arcs[a].id) {
                    trace.left_out.push(fix::LeftOut {
                        arc,
                        line: line.clone(),
                        reason: PRUNED.into(),
                    });
                }
            }
            let mut k = 0;
            planar.arcs.retain(|_| {
                k += 1;
                !drop.contains(&(k - 1))
            });
            let used: std::collections::HashSet<u32> =
                planar.arcs.iter().flat_map(|a| [a.from, a.to]).collect();
            planar.nodes.retain(|n| used.contains(&n.id));
        }
    }

    // One region per planar face, classified at an interior point. The
    // arrangement is built in the coordinates `generate` uses (translated
    // to the lowest node), so the seeds locate the same faces there.
    let (origin, nodes, geoms) = planar_geoms(&planar);
    let tr = |p: Point| [p[0] - origin[0], p[1] - origin[1]];
    arrangement::check_planar(&geoms, false).map_err(|e| DeriveError::Topology(e.to_string()))?;
    let ar =
        arrangement::build(&nodes, &geoms).map_err(|e| DeriveError::Topology(e.to_string()))?;
    let inside = |q: Point, ring: &[Point]| winding_inside(q, ring) == Some(true);

    // Compare each supplied line with the arcs that stand for it.
    let mut became: HashMap<u32, Vec<usize>> = HashMap::new();
    for (i, a) in planar.arcs.iter().enumerate() {
        for given in trace.origins(a.id) {
            became.entry(given).or_default().push(i);
        }
    }
    let mut perimeter = vec![false; planar.arcs.len()];
    for i in perimeter_arcs
        .iter()
        .filter_map(|a| became.get(a))
        .flatten()
    {
        perimeter[*i] = true;
    }
    let tolerance = opts.fix_tolerance.min(snap);
    let arc_lines: Vec<Vec<Point>> = (geoms.iter())
        .map(|g| {
            (g.points
                .iter()
                .map(|p| [p[0] + origin[0], p[1] + origin[1]]))
            .collect()
        })
        .collect();
    let arc_edges = Edges::new(arc_lines.iter().map(Vec::as_slice), false);
    let check = Check {
        area: outline,
        arcs: arc_edges.index(),
        became,
        perimeter,
        left_out: trace.left_out,
        cell_size: h,
        tolerance,
    };
    let mut lines = ArcLines {
        perimeter: rings.clone(),
        ..ArcLines::default()
    };
    let mut findings = Findings::default();
    // The pieces of a line give one record of how far it is moved: that of the
    // farthest one, or of a merged one that is as far.
    let mut of_pieces: BTreeMap<(usize, &str), Value> = BTreeMap::new();
    let rank = |r: &Value| {
        let merged = r["merged_into"].is_string();
        (r["moved_by"].as_f64()).map(|by| if merged { by * (1.0 + 1e-6) } else { by })
    };
    for (k, s) in supplied.iter().enumerate() {
        let mut found = Findings::default();
        let told = check.line(s, &mut found);
        if let Some(p) = parts.get(k).filter(|p| p.is_piece)
            && let Some(r) = found.moved.pop()
        {
            let line = (p.feature, s.name);
            let farthest = of_pieces.entry(line).or_insert_with(|| r.clone());
            if rank(&r) > rank(farthest) {
                *farthest = r;
            }
        }
        findings.lost.append(&mut found.lost);
        findings.moved.append(&mut found.moved);
        let reach = s.offset + lost_beyond(s.face_length.min(h), tolerance);
        let line = ArcLine {
            name: format!("{} {:?}", s.feature.replace('_', " "), s.name),
            beside: s.merged.is_some().then_some(reach),
            supplied: Some((s.line.clone(), told)),
        };
        let arcs = s.arcs.iter().filter_map(|a| check.became.get(a)).flatten();
        lines.add(line, arcs.map(|&i| planar.arcs[i].id));
    }
    findings.moved.extend(of_pieces.into_values());
    for (a, _) in (planar.arcs.iter().zip(&check.perimeter)).filter(|(_, p)| **p) {
        let line = ArcLine {
            name: format!("perimeter arc {}", a.id),
            beside: None,
            supplied: None,
        };
        lines.add(line, [a.id]);
    }

    let mut regions: Vec<RegionSpec> = Vec::with_capacity(ar.faces.len());
    let mut region_info: Vec<Value> = Vec::new();
    let mut holes = 0usize;
    // Across sizes for cross-run arcs of quad faces: arc index -> (spacing, count).
    let mut cross_size: std::collections::BTreeMap<usize, (Option<f64>, Option<u32>)> =
        std::collections::BTreeMap::new();
    // Cross runs of each quad face: (corridor, runs, runs are the matched pair).
    let mut quad_cross: Vec<(usize, Vec<Vec<usize>>, bool)> = Vec::new();
    let mut tag_record = plan.as_ref().map(|p| {
        let mut r = p.record.clone();
        r.rejected.extend(pruned.iter().cloned());
        r
    });
    let mut without_face: Vec<bool> = vec![true; refinement.len()];
    for (f, face) in ar.faces.iter().enumerate() {
        let q = interior_point(&face.outer, &face.holes).ok_or_else(|| {
            DeriveError::Topology(format!("planar face {f} is degenerate (no interior point)"))
        })?;
        let qg = [q[0] + origin[0], q[1] + origin[1]];
        let in_area = rings.iter().any(|r| inside(qg, r));
        for (k, r) in refinement.iter().enumerate().filter(|_| in_area) {
            without_face[k] = without_face[k] && !inside(qg, &r.1);
        }
        // Corridor faces (rascmdr-7x).
        if in_area && let Some(p) = &plan {
            let members: Vec<usize> = (0..p.corridors.len())
                .filter(|&c| inside(qg, &p.corridors[c].ring))
                .collect();
            if !members.is_empty() {
                let in_hole = |s: Point| face.holes.iter().any(|hr| inside(s, hr));
                let in_seed = p.junction_seeds.iter().any(|(sd, _, _)| {
                    let st = tr(*sd);
                    inside(st, &face.outer) && !in_hole(st)
                });
                let class = tagmap::classify_face(
                    &face.outer_cycle,
                    !face.holes.is_empty(),
                    |h| arrangement::he_tail(&geoms, h),
                    |a| role_of(planar.arcs[a].id).clone(),
                    &members,
                    in_seed,
                );
                // A bank side that wanders far from the other bank (a bank that
                // loops out and back) gives a folded harmonic map: patch instead.
                let class = match class {
                    FaceClass::Quad {
                        ref cross_runs,
                        ref bank_runs,
                        ..
                    } if quad_wanders(&geoms, cross_runs, bank_runs) => FaceClass::Patch {
                        corridors: members.clone(),
                        rule: 3,
                        reason: format!(
                            "a bank side runs more than {WANDER_RATIO} times the corridor end width from the other bank"
                        ),
                    },
                    c => c,
                };
                let rec = tag_record.as_mut().expect("tag record");
                match class {
                    FaceClass::Quad {
                        corridor,
                        corners,
                        cross_runs,
                        bank_runs,
                    } => {
                        let c = &p.corridors[corridor];
                        let run_length = |run: &[usize]| -> f64 {
                            run.iter()
                                .map(|&a| tagmap::polyline_length(&geoms[a].points))
                                .sum()
                        };
                        // The generator matches counts on the longer pair of sides;
                        // remember whether that pair is the cross runs.
                        let along = cross_runs.iter().map(|r| run_length(r)).sum::<f64>()
                            > bank_runs.iter().map(|r| run_length(r)).sum::<f64>();
                        quad_cross.push((corridor, cross_runs, along));
                        *rec.quads.entry(corridor).or_default() += 1;
                        let name = format!("{} quad {}", area.name, c.label);
                        region_info.push(json!({
                            "name": name, "type": "quad", "cell_size": c.dl, "secondary_size": c.across_size(),
                            "seed": qg, "from": c.label, "face_area": face.outer_area,
                        }));
                        regions.push(RegionSpec {
                            name: Some(name),
                            seed: qg,
                            kind: RegionType::Quad,
                            max_size: Some(c.dl),
                            growth: None,
                            dx: None,
                            dy: Some(c.across_size()),
                            rotation_deg: None,
                            origin: None,
                            buffer: None,
                            corners: Some(corners.map(|i| planar.nodes[i].id).to_vec()),
                            multipoint: None,
                            size_tolerance: None,
                        });
                    }
                    FaceClass::Patch {
                        corridors,
                        rule,
                        reason,
                    } => {
                        let mut size = corridors
                            .iter()
                            .map(|&c| p.corridors[c].dl)
                            .fold(f64::INFINITY, f64::min);
                        if rule == 2 {
                            size = p
                                .junction_seeds
                                .iter()
                                .filter(|(sd, _, _)| inside(tr(*sd), &face.outer))
                                .map(|x| x.2)
                                .fold(size, f64::min);
                        }
                        let labels: Vec<&str> = corridors
                            .iter()
                            .map(|&c| p.corridors[c].label.as_str())
                            .collect();
                        rec.patches.push(json!({
                            "corridors": labels, "rule": rule, "reason": reason, "seed": qg, "cell_size": size,
                        }));
                        let name = format!("{} junction patch", area.name);
                        region_info.push(json!({
                            "name": name, "type": "triangle_paver", "cell_size": size, "seed": qg,
                            "from": format!("junction patch (rule {rule}): {reason}"), "face_area": face.outer_area,
                        }));
                        regions.push(RegionSpec {
                            name: Some(name),
                            seed: qg,
                            kind: RegionType::Triangular,
                            max_size: Some(size),
                            growth: Some(RAS2025_TRIANGLE_STRETCH),
                            dx: None,
                            dy: None,
                            rotation_deg: None,
                            origin: None,
                            buffer: None,
                            corners: None,
                            multipoint: None,
                            size_tolerance: None,
                        });
                    }
                }
                continue;
            }
        }
        // Region tags of refinement regions and the area (rascmdr-7x).
        let tagged_use = if !in_area {
            tagmap::RegionUse::Default
        } else if let Some(p) = &plan {
            refinement
                .iter()
                .filter(|(_, ring, _)| inside(qg, ring))
                .min_by(|a, b| {
                    geom::signed_area(&a.1)
                        .abs()
                        .total_cmp(&geom::signed_area(&b.1).abs())
                })
                .map_or(p.area_use, |(ri, _, _)| p.region_use[*ri])
        } else {
            tagmap::RegionUse::Default
        };
        if let tagmap::RegionUse::Cart { dx, dy, rot } = tagged_use {
            let name = format!("{} cartesian", area.name);
            region_info.push(json!({
                "name": name, "type": "cartesian", "dx": dx, "dy": dy, "rotation_deg": rot,
                "seed": qg, "from": "[cart] tag", "face_area": face.outer_area,
            }));
            regions.push(RegionSpec {
                name: Some(name),
                seed: qg,
                kind: RegionType::Cartesian,
                max_size: None,
                growth: None,
                dx: Some(dx),
                dy: Some(dy),
                rotation_deg: Some(rot),
                origin: None,
                buffer: None,
                corners: None,
                multipoint: None,
                size_tolerance: None,
            });
            continue;
        }
        let tri_override = match tagged_use {
            tagmap::RegionUse::Tri { dx, g } => Some((dx, g)),
            _ => None,
        };
        let (name, kind, size, from) = if !in_area {
            holes += 1;
            (
                format!("{} hole {holes}", area.name),
                RegionType::Hole,
                None,
                "outside the 7.x perimeter (keyhole or fix piece)".to_string(),
            )
        } else if let Some((ri, _, size)) = refinement
            .iter()
            .filter(|(_, ring, _)| inside(qg, ring))
            .min_by(|a, b| {
                geom::signed_area(&a.1)
                    .abs()
                    .total_cmp(&geom::signed_area(&b.1).abs())
            })
        {
            let r = &s.refinement_regions[*ri];
            (
                format!("{} refinement {}", area.name, r.name),
                RegionType::Triangular,
                Some(*size),
                format!("refinement region {:?}", r.name),
            )
        } else {
            (
                area.name.to_string(),
                RegionType::Triangular,
                Some(h),
                "2D area".to_string(),
            )
        };
        let (size, growth) = match tri_override {
            Some((dx, g)) => (Some(dx), Some(g)),
            None => (
                size,
                (kind != RegionType::Hole).then_some(RAS2025_TRIANGLE_STRETCH),
            ),
        };
        region_info.push(json!({
            "name": name, "type": if kind == RegionType::Hole { "hole" } else { opts.region_type.as_str() },
            "cell_size": size, "seed": qg, "from": from, "face_area": face.outer_area,
        }));
        regions.push(RegionSpec {
            name: Some(name),
            seed: qg,
            kind,
            max_size: size,
            growth,
            dx: None,
            dy: None,
            rotation_deg: None,
            origin: None,
            buffer: None,
            corners: None,
            multipoint: None,
            size_tolerance: None,
        });
    }
    // A refinement region can end up with no cell although its line is there.
    for (k, (ri, ring, _)) in refinement.iter().enumerate() {
        let name = &s.refinement_regions[*ri].name;
        let named = |l: &Value| l["feature"] == "refinement_region" && l["name"] == **name;
        if without_face[k] && !findings.lost.iter().any(named) {
            let closing = geom::distance(ring[ring.len() - 1], ring[0]);
            findings.lost.push(json!({
                "code": LINE_DROPPED, "feature": "refinement_region", "name": name,
                "length": tagmap::polyline_length(ring) + closing, "near": ring[0],
                "reason": format!(
                    "no cell is inside it: it is narrower than the fix tolerance, {}, or outside \
                     the area",
                    fix::rounded(opts.fix_tolerance)
                ),
            }));
        }
    }
    if !regions.iter().any(|r| r.kind != RegionType::Hole) {
        return Err(DeriveError::Topology(format!(
            "area {:?}: no planar face lies inside the perimeter",
            area.name
        )));
    }
    if let (Some(rec), Some(p)) = (tag_record.as_mut(), &plan) {
        let adjustable = adjustable_cross_runs(&quad_cross, |c| match p.corridors[c].across {
            tagmap::Across::Count(n) => Some(n),
            tagmap::Across::Spacing(_) => None,
        });
        for (q, (corridor, cross_runs, _)) in quad_cross.iter().enumerate() {
            let c = &p.corridors[*corridor];
            for (r, run) in cross_runs.iter().enumerate() {
                let mut pieces: Vec<_> = run.to_vec();
                // Neighbors traverse the same run in opposite directions.
                if pieces.first() > pieces.last() {
                    pieces.reverse();
                }
                let lengths: Vec<_> = pieces
                    .iter()
                    .map(|&a| tagmap::polyline_length(&geoms[a].points))
                    .collect();
                let length: f64 = lengths.iter().sum();
                let mut distance = 0.0;
                let mut assigned = 0;
                for (i, (a, piece_len)) in pieces.into_iter().zip(lengths).enumerate() {
                    let want = match c.across {
                        tagmap::Across::Count(n) if adjustable[q][r] => {
                            (Some(length / f64::from(n.max(1))), None)
                        }
                        tagmap::Across::Count(n) => {
                            // Use cumulative rounded positions, leaving one face
                            // for each remaining piece. If n is too small, give
                            // each piece one face.
                            let total = n.max(run.len() as u32);
                            let remaining = (run.len() - i - 1) as u32;
                            distance += piece_len;
                            let ideal = (distance / length * f64::from(total)).round() as u32;
                            let end = if remaining == 0 {
                                total
                            } else {
                                ideal.clamp(assigned + 1, total - remaining)
                            };
                            let count = end - assigned;
                            assigned = end;
                            (None, Some(count))
                        }
                        tagmap::Across::Spacing(d) => (Some(d), None),
                    };
                    if *role_of(planar.arcs[a].id) == Role::Constraint {
                        let arc = &planar.arcs[a];
                        if (arc.spacing, arc.count) != want {
                            rec.cross_conflicts += 1;
                        }
                        continue;
                    }
                    match cross_size.get(&a) {
                        Some(old) if *old != want => rec.cross_conflicts += 1,
                        Some(_) => {}
                        None => {
                            cross_size.insert(a, want);
                        }
                    }
                }
            }
        }
    }
    if let Some(rec) = tag_record.as_mut() {
        for (&a, &(spacing, count)) in &cross_size {
            let arc = &mut planar.arcs[a];
            if arc.spacing != spacing || arc.count != count {
                rec.cross_resized += 1;
            }
            arc.spacing = spacing;
            arc.count = count;
            arc.bias = None;
        }
    }
    let tags_json = match (&tag_record, &plan) {
        (Some(rec), Some(p)) => {
            let mut v = rec.json(&p.corridors);
            v["mapping"] = json!(TAG_MAPPING);
            v
        }
        _ => Value::Null,
    };
    let provenance = json!({
        "schema": DERIVATION_SCHEMA,
        "mapping": MAPPING,
        "note": MAPPING_NOTE,
        "source": {
            "area": area.name,
            "program_version": s.program_version,
            "spacing_dx": setting_json(&s.spacing_dx),
            "spacing_dy": setting_json(&s.spacing_dy),
        },
        "region_type": opts.region_type.as_str(),
        "ras2025_defaults": {
            "region_type": "TrianglePaver",
            "stretch_rate": RAS2025_TRIANGLE_STRETCH,
            "recipe": RAS2025_DEFAULT_RECIPE,
            "arc_rules": "ras2025",
        },
        "cell_size": h,
        "features": features,
        "merge_tolerance": snap,
        "perimeter_merge_tolerance": PERIMETER_SNAP_FRACTION * h,
        "merged_lines": merges,
        "fix": serde_json::to_value(&fix_report).unwrap_or(Value::Null),
        "regions": region_info,
        "approximations": approximations,
        "not_mesh_features": [
            "boundary-condition lines: kept in the geometry text; HEC-RAS 7.0.1 assigns them to perimeter faces when it preprocesses",
            "lateral and inline structures: not enforced, as RAS Mapper 7.0.1 enforces only SA/2D connection centerlines",
        ],
    });
    let mut provenance = provenance;
    if !findings.lost.is_empty() {
        provenance["lost_lines"] = json!(findings.lost);
    }
    if !findings.moved.is_empty() {
        provenance["moved_lines"] = json!(findings.moved);
    }
    if !tags_json.is_null() {
        provenance["tags"] = tags_json;
    }
    planar.regions = regions;
    planar.derivation = Some(provenance.clone());
    planar
        .validate()
        .map_err(|e| DeriveError::Topology(e.to_string()))?;
    let derived = Derived {
        input: planar,
        provenance,
    };
    Ok(Traced { derived, lines })
}

/// Most rounds of face-length refinement in [`derive_meshable`].
pub const MAX_REFINE_ROUNDS: usize = 12;

/// [`derive`], then make the derived conceptual mesh meshable when its
/// discretized arcs cross (production models: breaklines digitized a few
/// feet apart, or two arcs between the same two nodes, are closer than the
/// face length, so their chords cross although the arcs do not).
///
/// A derived input whose discretization is already planar is returned
/// unchanged. Otherwise, in order, each step recorded under
/// `derivation.discretization_repair`:
/// 1. **Join near-coincident lines.** The conceptual mesh is derived again
///    with the "Fix Conceptual Mesh" tolerance raised to the line merge
///    tolerance ([`SNAP_FRACTION`] of the cell size): vertices within it of
///    another arc become shared nodes, and pieces that then duplicate each
///    other within it are dropped.
/// 2. **Refine face lengths.** While chords still cross, the face length of
///    every arc piece in a crossing pair is halved (at most
///    [`MAX_REFINE_ROUNDS`] rounds). Each refined piece is listed with its
///    face length before and after.
///
/// What still crosses after that is a typed error. A stretch that one line
/// draws twice is kept as one path ([`fix::fix_conceptual`]). If the steps fail
/// with it, they run without it, as up to 0.2.0: `folds_left_out` gives the
/// reason and `lost_lines` the line.
pub fn derive_meshable(area: &Area701, opts: &DeriveOptions) -> Result<Derived, DeriveError> {
    derive_meshable_traced(area, opts).map(|t| t.derived)
}

pub(crate) fn derive_meshable_traced(
    area: &Area701,
    opts: &DeriveOptions,
) -> Result<Traced, DeriveError> {
    without_failing_folds(|folds, folded| derive_meshable_with(area, opts, folds, folded))
}

fn derive_meshable_with(
    area: &Area701,
    opts: &DeriveOptions,
    folds: fix::Folds,
    folded: &mut bool,
) -> Result<Traced, DeriveError> {
    let topo = |e: super::FcError| DeriveError::Topology(e.to_string());
    let probe = |input: &FaceCentricInput, label: &str| {
        crate::pipeline::prof::time(label, || super::discretization_crossings(input)).map_err(topo)
    };
    let mut derive = |o: &DeriveOptions, label: &str| {
        crate::pipeline::prof::time(label, || derive_with(area, o, folds, folded))
    };
    let mut t = derive(opts, "derive conceptual mesh")?;
    let mut pairs = probe(&t.derived.input, "probe discretization")?;
    if pairs.is_empty() {
        return Ok(t);
    }
    let h = area
        .settings
        .spacing_dx
        .value
        .min(area.settings.spacing_dy.value);
    let initial = pairs.len();
    let join = SNAP_FRACTION * h;
    let mut joined: Option<Value> = None;
    if join > opts.fix_tolerance {
        let o = DeriveOptions {
            fix_tolerance: join,
            ..opts.clone()
        };
        t = derive(&o, "derive conceptual mesh (join)")?;
        pairs = probe(&t.derived.input, "probe discretization (join)")?;
        joined = Some(json!({"fix_tolerance": join, "crossing_pairs_after": pairs.len()}));
    }
    let d = &mut t.derived;
    let mut refined: std::collections::BTreeMap<u32, (f64, f64, usize)> = Default::default();
    let mut rounds = 0usize;
    while !pairs.is_empty() && rounds < MAX_REFINE_ROUNDS {
        rounds += 1;
        let ids: std::collections::HashSet<u32> = pairs.iter().flat_map(|&(a, b)| [a, b]).collect();
        for a in d.input.arcs.iter_mut().filter(|a| ids.contains(&a.id)) {
            let s = a.spacing.unwrap_or(h);
            let e = refined.entry(a.id).or_insert((s, s, 0));
            e.1 = s / 2.0;
            e.2 += 1;
            a.spacing = Some(s / 2.0);
        }
        pairs = probe(&d.input, "probe discretization (refined)")?;
    }
    if !pairs.is_empty() {
        return Err(DeriveError::Topology(format!(
            "discretized arcs still cross after joining at {join} and {rounds} face-length \
             refinement rounds; {} pair(s), first {:?}",
            pairs.len(),
            &pairs[..pairs.len().min(5)]
        )));
    }
    let record = json!({
        "initial_crossing_pairs": initial,
        "join": joined,
        "refinement_rounds": rounds,
        "refined_arcs": refined
            .iter()
            .map(|(id, (from, to, n))| json!({"arc": id, "face_length_from": from, "face_length_to": to, "halvings": n}))
            .collect::<Vec<_>>(),
        "note": "the 7.x-derived arcs were closer than their face length, so their discretized \
                 chords crossed; near-coincident lines were joined at the line merge tolerance and \
                 the face length of each arc piece still in a crossing pair was halved until the \
                 discretization was planar",
    });
    d.provenance["discretization_repair"] = record;
    d.input.derivation = Some(d.provenance.clone());
    Ok(t)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::face_centric;

    fn settings(dx: f64) -> LegacyMeshSettings {
        LegacyMeshSettings {
            area: "A".into(),
            spacing_dx: Setting {
                value: dx,
                source: Source::Text,
            },
            spacing_dy: Setting {
                value: dx,
                source: Source::Text,
            },
            shift_dx: None,
            shift_dy: None,
            min_face_length_ratio: Setting {
                value: 0.05,
                source: Source::Default,
            },
            breaklines: Vec::new(),
            connection_lines: Vec::new(),
            refinement_regions: Vec::new(),
            program_version: None,
        }
    }

    fn square(x0: f64, y0: f64, w: f64) -> Vec<Point> {
        vec![[x0, y0], [x0 + w, y0], [x0 + w, y0 + w], [x0, y0 + w]]
    }

    fn breakline(
        name: &str,
        pts: Vec<Point>,
        near: f64,
        far: f64,
        repeats: u32,
    ) -> BreaklineSettings {
        let n = pts.len();
        BreaklineSettings {
            name: name.into(),
            points: pts,
            parts: vec![(0, n)],
            near_spacing: Setting {
                value: near,
                source: Source::Text,
            },
            far_spacing: Setting {
                value: far,
                source: Source::Text,
            },
            near_repeats: Setting {
                value: repeats,
                source: Source::Text,
            },
            protection_radius: Setting {
                value: false,
                source: Source::Default,
            },
        }
    }

    #[test]
    fn square_area_is_one_paver_region_with_ras2025_defaults() {
        let s = settings(50.0);
        let area = Area701 {
            name: "A",
            perimeter: vec![square(0.0, 0.0, 1000.0)],
            settings: &s,
        };
        let d = derive(&area, &DeriveOptions::default()).unwrap();
        assert_eq!(d.input.regions.len(), 1);
        let r = &d.input.regions[0];
        assert_eq!(
            (r.kind, r.max_size, r.growth),
            (RegionType::Triangular, Some(50.0), Some(0.3))
        );
        assert_eq!(d.input.options.recipe, "Default()");
        assert_eq!(d.input.options.arc_rules, ArcRules::Ras2025);
        assert_eq!(d.input.arcs.len(), 1);
        assert_eq!(d.input.arcs[0].spacing, Some(50.0));
        assert_eq!(d.provenance["mapping"], MAPPING);
        // The derived input round-trips through JSON and meshes.
        let text = serde_json::to_string(&d.input).unwrap();
        let back = FaceCentricInput::from_json(&text).unwrap();
        let m = face_centric::generate(&back).unwrap();
        assert!(
            m.topology.n_real_cells() > 300,
            "{}",
            m.topology.n_real_cells()
        );
        let m0 = face_centric::generate(&d.input).unwrap();
        assert_eq!(m.topology.facepoints, m0.topology.facepoints);
    }

    #[test]
    fn breakline_crossing_the_perimeter_is_clipped_and_recorded() {
        let mut s = settings(50.0);
        s.breaklines.push(breakline(
            "B",
            vec![[500.0, -200.0], [500.0, 1200.0]],
            20.0,
            100.0,
            2,
        ));
        let area = Area701 {
            name: "A",
            perimeter: vec![square(0.0, 0.0, 1000.0)],
            settings: &s,
        };
        let d = derive(&area, &DeriveOptions::default()).unwrap();
        // The breakline splits the square: two area regions, pieces outside removed.
        assert_eq!(d.input.regions.len(), 2, "{:?}", d.provenance["regions"]);
        assert!(
            d.input
                .regions
                .iter()
                .all(|r| r.kind == RegionType::Triangular)
        );
        assert_eq!(d.provenance["fix"]["hanging_arcs_removed"], 2);
        let appr = d.provenance["approximations"].as_array().unwrap();
        let settings: Vec<&str> = appr
            .iter()
            .map(|a| a["setting"].as_str().unwrap())
            .collect();
        assert!(
            settings.contains(&"far spacing") && settings.contains(&"near repeats"),
            "{settings:?}"
        );
        let m = face_centric::generate(&d.input).unwrap();
        assert!(m.topology.n_real_cells() > 300);
    }

    #[test]
    fn interior_breakline_and_refinement_region() {
        let mut s = settings(50.0);
        s.breaklines.push(breakline(
            "B",
            vec![[100.0, 100.0], [400.0, 300.0]],
            50.0,
            50.0,
            0,
        ));
        s.refinement_regions.push(RefinementRegion {
            name: "R".into(),
            polygon: square(600.0, 600.0, 200.0),
            parts: vec![(0, 4)],
            spacing_dx: 10.0,
            spacing_dy: 10.0,
            perimeter_spacing: 10.0,
            near_repeats: 0,
            far_spacing: 50.0,
            protection_radius: false,
        });
        let area = Area701 {
            name: "A",
            perimeter: vec![square(0.0, 0.0, 1000.0)],
            settings: &s,
        };
        let d = derive(&area, &DeriveOptions::default()).unwrap();
        let sizes: Vec<Option<f64>> = d.input.regions.iter().map(|r| r.max_size).collect();
        assert_eq!(sizes.len(), 2);
        assert!(
            sizes.contains(&Some(10.0)) && sizes.contains(&Some(50.0)),
            "{sizes:?}"
        );
        assert!(
            d.provenance["approximations"]
                .as_array()
                .unwrap()
                .is_empty()
        );
        let m = face_centric::generate(&d.input).unwrap();
        assert!(m.topology.n_real_cells() > 500);
    }

    #[test]
    fn keyhole_perimeter_becomes_a_hole() {
        // Outer square with a slit to an inner square, walked as one ring.
        let ring = vec![
            [0.0, 0.0],
            [1000.0, 0.0],
            [1000.0, 1000.0],
            [0.0, 1000.0],
            [0.0, 500.0],
            [400.0, 500.0],
            [400.0, 600.0],
            [600.0, 600.0],
            [600.0, 400.0],
            [400.0, 400.0],
            [400.0, 500.0],
            [0.0, 500.0],
        ];
        let s = settings(50.0);
        let area = Area701 {
            name: "A",
            perimeter: vec![ring],
            settings: &s,
        };
        let d = derive(&area, &DeriveOptions::default()).unwrap();
        let kinds: Vec<RegionType> = d.input.regions.iter().map(|r| r.kind).collect();
        assert!(
            kinds.contains(&RegionType::Hole),
            "{:?}",
            d.provenance["regions"]
        );
        let m = face_centric::generate(&d.input).unwrap();
        assert!(m.topology.n_real_cells() > 300);
    }

    /// Two breaklines between the same two points, 5 ft apart at most, in a
    /// 200 ft area: the arcs only share their ends, but each becomes one
    /// 200 ft chord and the two chords coincide. `derive` alone gives an
    /// input that `generate` rejects; `derive_meshable` refines the two arcs,
    /// records it, and the result meshes.
    #[test]
    fn close_breaklines_are_refined_until_the_discretization_is_planar() {
        let mut s = settings(200.0);
        s.breaklines.push(breakline(
            "B1",
            vec![[300.0, 410.0], [500.0, 410.0]],
            200.0,
            200.0,
            0,
        ));
        s.breaklines.push(breakline(
            "B2",
            vec![[300.0, 410.0], [400.0, 415.0], [500.0, 410.0]],
            200.0,
            200.0,
            0,
        ));
        let area = Area701 {
            name: "A",
            perimeter: vec![square(0.0, 0.0, 1000.0)],
            settings: &s,
        };
        let raw = derive(&area, &DeriveOptions::default()).unwrap();
        assert!(raw.provenance.get("discretization_repair").is_none());
        assert!(
            !face_centric::discretization_crossings(&raw.input)
                .unwrap()
                .is_empty()
        );
        let d = derive_meshable(&area, &DeriveOptions::default()).unwrap();
        let rep = &d.provenance["discretization_repair"];
        assert!(
            rep["initial_crossing_pairs"].as_u64().unwrap() >= 1,
            "{rep}"
        );
        assert!(rep["refinement_rounds"].as_u64().unwrap() >= 1, "{rep}");
        assert!(!rep["refined_arcs"].as_array().unwrap().is_empty());
        assert_eq!(
            d.input.derivation.as_ref().unwrap()["discretization_repair"],
            *rep
        );
        assert!(
            face_centric::discretization_crossings(&d.input)
                .unwrap()
                .is_empty()
        );
        let m = face_centric::generate(&d.input).unwrap();
        assert!(m.topology.n_real_cells() > 20);
        // A derived input that already meshes is returned unchanged.
        s.breaklines.pop();
        let area = Area701 {
            name: "A",
            perimeter: vec![square(0.0, 0.0, 1000.0)],
            settings: &s,
        };
        let plain = derive(&area, &DeriveOptions::default()).unwrap();
        let same = derive_meshable(&area, &DeriveOptions::default()).unwrap();
        assert_eq!(
            serde_json::to_string(&plain.input).unwrap(),
            serde_json::to_string(&same.input).unwrap()
        );
    }

    /// The farthest any point of `line` (sampled every unit) is from the derived arcs.
    fn stray(d: &Derived, line: &[Point]) -> f64 {
        let (o, _, arcs) = planar_geoms(&d.input);
        line.windows(2)
            .flat_map(|w| {
                let n = geom::distance(w[0], w[1]).ceil().max(1.0);
                (0..=n as usize).map(move |i| {
                    let t = i as f64 / n;
                    [0, 1].map(|k| w[0][k] + t * (w[1][k] - w[0][k]))
                })
            })
            .map(|p| [p[0] - o[0], p[1] - o[1]])
            .map(|p| {
                let to_arc = arcs.iter().map(|a| tagmap::dist_to_polyline(p, &a.points));
                to_arc.fold(f64::INFINITY, f64::min)
            })
            .fold(0.0, f64::max)
    }

    /// Two lines whose 200 ft chords cross, far from everything else in [`big`].
    fn crossing_pair() -> [BreaklineSettings; 2] {
        [
            vec![[300.0, 1500.0], [400.0, 1560.0], [500.0, 1500.0]],
            vec![[400.0, 1530.0], [400.0, 1400.0]],
        ]
        .map(|p| breakline("pair", p, 200.0, 200.0, 0))
    }

    fn big(s: &LegacyMeshSettings) -> Area701<'_> {
        Area701 {
            name: "A",
            perimeter: vec![square(0.0, 0.0, 2000.0)],
            settings: s,
        }
    }

    /// A 500 ft wall outline 1.5 ft wide in 200 ft cells. Two unrelated lines
    /// whose chords cross make `derive_meshable` join the whole area at 1% of
    /// the cell size (2 ft), which folds the outline flat. The wall must still
    /// be in the conceptual mesh, however its sides are digitized.
    #[test]
    fn a_thin_wall_survives_the_join_that_an_unrelated_crossing_triggers() {
        for n in [1, 5] {
            let side =
                |y: f64| (0..=n).map(move |i| [300.0 + 500.0 * f64::from(i) / f64::from(n), y]);
            let mut wall: Vec<Point> = side(300.0).chain(side(301.5).rev()).collect();
            wall.push(wall[0]);
            let mut s = settings(200.0);
            s.breaklines
                .push(breakline("wall", wall.clone(), 200.0, 200.0, 0));
            let d = derive_meshable(&big(&s), &DeriveOptions::default()).unwrap();
            assert!(d.provenance.get("discretization_repair").is_none());
            assert_eq!(stray(&d, &wall), 0.0);
            s.breaklines.extend(crossing_pair());
            let d = derive_meshable(&big(&s), &DeriveOptions::default()).unwrap();
            assert_eq!(
                d.provenance["discretization_repair"]["join"]["fix_tolerance"],
                2.0
            );
            assert_eq!(d.provenance.get("lost_lines"), None);
            assert!(
                stray(&d, &wall) <= 2.0,
                "{n} segment(s) a side: {} from the derived arcs; fix {}",
                stray(&d, &wall),
                d.provenance["fix"]
            );
            face_centric::generate(&d.input).unwrap();
        }
    }

    /// A merge needs the target near the whole line, not only near its vertices
    /// and segment midpoints: here another breakline, then the perimeter, turns
    /// away in between.
    #[test]
    fn a_line_is_kept_where_the_line_beside_it_turns_away() {
        let mut s = settings(200.0);
        let straight = vec![[300.0, 1000.0], [1100.0, 1000.0]];
        let mut detour = straight.clone();
        detour.splice(1..1, [[450.0, 1000.0], [500.0, 1200.0], [550.0, 1000.0]]);
        for (name, line) in [("straight", &straight), ("detour", &detour)] {
            s.breaklines
                .push(breakline(name, line.clone(), 200.0, 200.0, 0));
        }
        let d = derive(&big(&s), &DeriveOptions::default()).unwrap();
        assert!(stray(&d, &straight) < 1e-6 && stray(&d, &detour) < 1e-6);

        let along = vec![[100.0, 0.0], [1700.0, 0.0]];
        s.breaklines = vec![breakline("along", along.clone(), 200.0, 200.0, 0)];
        let mut area = big(&s);
        area.perimeter[0].splice(
            1..1,
            [
                [900.0, 0.0],
                [900.0, -400.0],
                [1200.0, -400.0],
                [1200.0, 0.0],
            ],
        );
        let d = derive(&area, &DeriveOptions::default()).unwrap();
        assert!(stray(&d, &along) < 1e-6);
    }

    fn area(s: &LegacyMeshSettings) -> Area701<'_> {
        Area701 {
            name: "A",
            perimeter: vec![square(0.0, 0.0, 1000.0)],
            settings: s,
        }
    }

    /// A line with a detour from x = 384 to 444, `dy` beside y = 460.
    fn detour(dy: f64) -> Vec<Point> {
        let (y, top) = (460.0 + dy, 752.0);
        vec![
            [100.0, y],
            [384.0, y],
            [384.0, top],
            [444.0, top],
            [444.0, y],
            [900.0, y],
        ]
    }

    /// Name, target, largest offset, and the ends if it is a piece, of each merge.
    fn merges(d: &Derived) -> Vec<(&str, &str, f64, Option<[Point; 2]>)> {
        let point = |v: &Value| Some([v[0].as_f64()?, v[1].as_f64()?]);
        (d.provenance["merged_lines"].as_array().unwrap().iter())
            .map(|m| {
                let ends = point(&m["from"]).zip(point(&m["to"]));
                let text = |key: &str| m[key].as_str().unwrap();
                let offset = m["max_offset"].as_f64().unwrap();
                (
                    text("name"),
                    text("onto"),
                    offset,
                    ends.map(|(a, b)| [a, b]),
                )
            })
            .collect()
    }

    /// The shortest face of the mesh.
    fn shortest(d: &Derived) -> f64 {
        let m = face_centric::generate(&d.input).unwrap();
        m.quality.face_length.min
    }

    /// Of a line beside another one that makes a detour, the parts beside it are
    /// merged and the part across the detour is kept, whatever the order and the
    /// direction of the two. 0.2.0 lost the part across. Both lines all the way
    /// would make faces as short as the distance between them.
    #[test]
    fn a_line_beside_a_detour_is_merged_in_part() {
        let mut s = settings(60.0);
        let with = detour(0.0);
        for (dy, later, back) in [
            (1.00e-4, true, false),
            (1.01e-4, true, false),
            (5.00e-4, true, true),
            (0.599, false, false),
            (-1.01e-4, false, true),
            (-0.599, true, false),
        ] {
            let y = 460.0 + dy;
            let mut beside = vec![[100.0, y], [900.0, y]];
            let mut ends = [[[100.0, y], [384.0, y]], [[444.0, y], [900.0, y]]];
            if back {
                beside.reverse();
                ends = [ends[1], ends[0]].map(|[a, b]| [b, a]);
            }
            s.breaklines = vec![
                breakline("detour", with.clone(), 60.0, 60.0, 0),
                breakline("beside", beside.clone(), 60.0, 60.0, 0),
            ];
            if !later {
                s.breaklines.reverse();
            }
            let d = derive_meshable(&area(&s), &DeriveOptions::default()).unwrap();
            let found = merges(&d);
            assert_eq!(found.len(), 2, "{dy}: {found:?}");
            for ((name, onto, offset, piece), ends) in found.into_iter().zip(ends) {
                assert_eq!((name, onto), ("beside", "breakline \"detour\""));
                assert!((offset - dy.abs()).abs() < 1e-9, "{dy}: {offset}");
                let piece = piece.unwrap();
                let off = (0..2).map(|i| geom::distance(piece[i], ends[i]));
                assert!(off.sum::<f64>() < 1e-9, "{dy}: {piece:?}");
            }
            assert!(stray(&d, &with) < 1e-9, "{dy}");
            assert!(stray(&d, &beside) <= dy.abs() + 1e-9, "{dy}");
            for key in ["lost_lines", "moved_lines"] {
                assert!(records(&d, key).is_empty(), "{dy}");
            }
            assert!(shortest(&d) > 42.0, "{dy}: {}", shortest(&d));
        }
        // Farther away the line is another one, and all of it is kept. So it is,
        // as in 0.2.0, with vertices where the detour begins and ends: the
        // middle between them is not beside the other line.
        let at = |xs: &[f64], y: f64| xs.iter().map(|&x| [x, y]).collect::<Vec<Point>>();
        for beside in [
            at(&[100.0, 900.0], 460.601),
            at(&[100.0, 384.0, 444.0, 900.0], 460.2),
        ] {
            s.breaklines[1] = breakline("beside", beside.clone(), 60.0, 60.0, 0);
            let d = derive(&area(&s), &DeriveOptions::default()).unwrap();
            assert!(merges(&d).is_empty(), "{beside:?}");
            assert!(stray(&d, &beside) < 1e-9, "{beside:?}");
        }
    }

    /// The perimeter can make the detour, too: a bay. A line across it is merged
    /// in part if it passes the corners of the bay within 1% of a cell. Farther
    /// away it stays whole, and its faces are as short as that distance at worst.
    /// A vertex of it at the mouth of the bay makes no difference.
    #[test]
    fn a_line_beside_a_bay_of_the_perimeter_is_merged_in_part() {
        let mut s = settings(60.0);
        for (dy, right, pieces) in [
            (0.3, 900.0, 2),
            (0.59, 700.0, 2),
            (0.61, 900.0, 0),
            (14.0, 900.0, 0),
            (16.0, 900.0, 0),
        ] {
            let along = vec![[100.0, dy], [387.0, dy], [right, dy]];
            s.breaklines = vec![breakline("along", along.clone(), 60.0, 60.0, 0)];
            let mut a = area(&s);
            let bay = [[384.0, 0.0], [384.0, -292.0], [444.0, -292.0], [444.0, 0.0]];
            a.perimeter[0].splice(1..1, bay);
            let d = derive_meshable(&a, &DeriveOptions::default()).unwrap();
            let found = merges(&d);
            assert_eq!(found.len(), pieces, "{found:?}");
            for (name, onto, offset, piece) in found {
                assert_eq!((name, onto), ("along", "perimeter"));
                assert!(
                    (offset - dy).abs() < 1e-9 && piece.is_some(),
                    "{dy}: {offset} {piece:?}"
                );
            }
            let most = if pieces > 0 { dy + 1e-9 } else { 1e-9 };
            assert!(stray(&d, &along) <= most, "{dy}: {}", stray(&d, &along));
            assert!(shortest(&d) > if pieces > 0 { 30.0 } else { dy - 1e-9 });
        }
    }

    /// Of a line along the perimeter, the part outside the area does not count:
    /// it is merged across a notch, as in 0.2.0. Nodes where it leaves the area
    /// would let one face cut the notch off, with cells on both sides of it.
    /// Neither does the middle of a piece count that is in the notch.
    #[test]
    fn a_line_across_a_notch_of_the_area_is_merged() {
        let mut s = settings(100.0);
        let notch = [[315.0, 0.0], [344.0, 91.0], [397.0, 58.0], [432.0, 0.0]];
        let bay = [[700.0, 0.0], [700.0, -200.0], [800.0, -200.0], [800.0, 0.0]];
        let both = [notch, bay].concat();
        for (dy, wall, pieces) in [(0.0, &notch[..], 0), (4.0, &notch, 0), (0.5, &both, 2)] {
            let along = vec![[922.0, dy], [47.0, dy]];
            s.breaklines = vec![breakline("along", along, 100.0, 100.0, 0)];
            let mut a = area(&s);
            a.perimeter[0].splice(1..1, wall.iter().copied());
            let d = derive_meshable(&a, &DeriveOptions::default()).unwrap();
            // It is cut at the bay only.
            let found = merges(&d);
            assert_eq!(found.len(), pieces.max(1), "{found:?}");
            for (_, onto, offset, piece) in found {
                assert_eq!((onto, piece.is_some()), ("perimeter", pieces > 0));
                assert!((offset - dy).abs() < 1e-9, "{offset}");
            }
            let m = face_centric::generate(&d.input).unwrap();
            let report = crate::validate::validate(&m.topology, &Default::default());
            assert_eq!(report.count("face_crossing"), 0, "{dy}");
        }
    }

    /// A line keeps its face length when it is merged in part. The piece across
    /// the detour is compared with the supplied line, whose ends are up to 1% of
    /// a cell away: a large part of a short face, but nothing is lost.
    #[test]
    fn a_piece_of_a_line_keeps_its_face_length() {
        let short = |d: &Derived| {
            let arcs = d.input.arcs.iter();
            arcs.filter(|a| a.spacing == Some(4.0)).count()
        };
        let mut s = settings(60.0);
        let beside = vec![[100.0, 460.5], [900.0, 460.5]];
        s.breaklines = vec![
            breakline("detour", detour(0.0), 60.0, 60.0, 0),
            breakline("beside", beside, 4.0, 60.0, 0),
        ];
        let d = derive(&area(&s), &DeriveOptions::default()).unwrap();
        assert!(records(&d, "lost_lines").is_empty());
        // The three pieces have one record.
        let moved = |d: &Derived| {
            let found = records(d, "moved_lines");
            assert_eq!(found.len(), 1, "{found:?}");
            assert_eq!((found[0].0, found[0].2), ("line_moved", "beside"));
            let r = &d.provenance["moved_lines"][0];
            assert_eq!(r["face_length"], 4.0);
            (found[0].3, r["merged_into"].as_str().map(String::from))
        };
        let (by, into) = moved(&d);
        assert!((by - 0.5).abs() < 1e-3, "{by}");
        assert_eq!(into.as_deref(), Some("breakline \"detour\""));
        // The detour takes the shorter face length, as in a whole merge.
        assert_eq!(short(&d), 4);
        // The piece across the detour is not merged. Here it is the farthest: the
        // other line comes near at first, and its corners are farther away.
        let near = s.clone();
        let sag = |x: f64| [x, 459.95];
        s.breaklines[0]
            .points
            .splice(4..5, [sag(444.0), [445.0, 460.2]]);
        s.breaklines[0]
            .points
            .splice(1..2, [[383.0, 460.2], sag(384.0)]);
        s.breaklines[0].parts = vec![(0, 8)];
        let sagging = derive(&area(&s), &DeriveOptions::default()).unwrap();
        assert_eq!(merges(&sagging).len(), 2);
        let (by, into) = moved(&sagging);
        assert!((by - 0.55).abs() < 1e-3, "{by}");
        assert_eq!(into, None);
        s = near;
        // Cutting one line changes no other one.
        s.breaklines[1].near_spacing.value = 60.0;
        let other = vec![[100.0, 200.0], [900.0, 200.0]];
        let same = [("other", 4.0), ("same", 60.0)];
        (s.breaklines).extend(same.map(|(n, h)| breakline(n, other.clone(), h, 60.0, 0)));
        let d = derive(&area(&s), &DeriveOptions::default()).unwrap();
        assert_eq!((merges(&d).len(), short(&d)), (3, 1));
        // Nor does one that is no longer merged into the line that is cut. It has
        // three arcs, for the detour crosses it twice.
        s.breaklines.truncate(2);
        let beyond = vec![[100.0, 460.75], [900.0, 460.75]];
        (s.breaklines).push(breakline("beyond", beyond, 4.0, 60.0, 0));
        let d = derive(&area(&s), &DeriveOptions::default()).unwrap();
        assert_eq!((merges(&d).len(), short(&d)), (3, 3));
    }

    /// What is merged into a line that is cut is cut as well, or stays whole if
    /// it is too far from the detour. The line that makes the detour stays whole.
    #[test]
    fn a_line_is_cut_with_what_is_merged_into_it() {
        let beside = |dy: f64| vec![[100.0, 460.0 + dy], [900.0, 460.0 + dy]];
        // The derived mesh, and which line is merged into which one; whole?
        type Found = (Derived, Vec<(String, String, bool)>);
        let derived = |lines: &[(&str, Vec<Point>)]| -> Found {
            let mut s = settings(60.0);
            s.breaklines = (lines.iter())
                .map(|(name, l)| breakline(name, l.clone(), 60.0, 60.0, 0))
                .collect();
            let d = derive(&area(&s), &DeriveOptions::default()).unwrap();
            let mut found: Vec<_> = (merges(&d).into_iter())
                .map(|(name, onto, _, piece)| (name.into(), onto.into(), piece.is_none()))
                .collect();
            found.sort();
            (d, found)
        };
        let expected = |list: &[(&str, &str, bool)]| -> Vec<(String, String, bool)> {
            let own = |&(name, onto, whole): &(&str, &str, bool)| {
                (name.to_string(), format!("breakline {onto:?}"), whole)
            };
            list.iter().map(own).collect()
        };
        // Twice the same line, before or after the other one: one piece is left.
        for first in [0, 1, 2] {
            let mut lines = vec![("b", beside(0.2)), ("c", beside(0.2))];
            lines.insert(first, ("detour", detour(0.0)));
            let (d, found) = derived(&lines);
            assert_eq!(
                found,
                expected(&[
                    ("b", "detour", false),
                    ("b", "detour", false),
                    ("c", "b", false),
                    ("c", "detour", false),
                    ("c", "detour", false),
                ])
            );
            assert!(shortest(&d) > 42.0);
        }
        // "c" is beside "b" but not beside the detour.
        let (d, found) = derived(&[
            ("detour", detour(0.0)),
            ("b", beside(0.2)),
            ("c", beside(0.75)),
        ]);
        assert_eq!(
            found,
            expected(&[
                ("b", "c", false),
                ("b", "detour", false),
                ("b", "detour", false),
            ])
        );
        assert!(stray(&d, &beside(0.75)) < 1e-9);
        assert!(shortest(&d) > 0.74, "{}", shortest(&d));
        // The first line with the detour is merged into the second one, so that
        // is the one to end at, before or after them. The corners of the first
        // one are beside it.
        let mut short = detour(0.3);
        let dx = [10.0, 0.3, 0.3, -0.3, -0.3, -10.0];
        short.iter_mut().zip(dx).for_each(|(p, dx)| p[0] += dx);
        let within = vec![[120.0, 460.1], [880.0, 460.1]];
        for at in [0, 2] {
            let mut lines = vec![("short", short.clone()), ("long", detour(0.0))];
            lines.insert(at, ("b", within.clone()));
            let (d, found) = derived(&lines);
            assert_eq!(
                found,
                expected(&[
                    ("b", "long", false),
                    ("b", "long", false),
                    ("short", "long", true),
                ])
            );
            assert!(shortest(&d) > 40.0, "{at}: {}", shortest(&d));
        }
    }

    /// A line stays whole if another one takes all of it, or if the line with
    /// the detour is cut itself: its pieces could not stand for all of this one.
    #[test]
    fn a_line_that_cannot_be_cut_stays_whole() {
        let straight = |x0: f64, x1: f64, y: f64| vec![[x0, y], [x1, y]];
        let mut two = detour(0.0);
        let down = [
            [600.0, 460.0],
            [600.0, 200.0],
            [660.0, 200.0],
            [660.0, 460.0],
        ];
        two.splice(5..5, down);
        let mut s = settings(60.0);
        for (lines, expected, whole) in [
            // "c" goes past both ends of "b" and is too far from the detour.
            (
                [
                    ("detour", detour(0.0)),
                    ("b", straight(100.0, 900.0, 460.2)),
                    ("c", straight(50.0, 950.0, 460.75)),
                ],
                vec![("b", "breakline \"c\"", false)],
                "c",
            ),
            // "one" is cut at the second detour of "two".
            (
                [
                    ("b", straight(100.0, 900.0, 460.2)),
                    ("one", detour(0.1)),
                    ("two", two),
                ],
                vec![
                    ("one", "breakline \"two\"", true),
                    ("one", "breakline \"b\"", true),
                    ("one", "breakline \"two\"", true),
                ],
                "b",
            ),
        ] {
            s.breaklines = (lines.iter())
                .map(|(name, l)| breakline(name, l.clone(), 60.0, 60.0, 0))
                .collect();
            let d = derive(&area(&s), &DeriveOptions::default()).unwrap();
            let found = merges(&d).into_iter().map(|m| (m.0, m.1, m.3.is_some()));
            assert_eq!(found.collect::<Vec<_>>(), expected);
            for (name, line) in &lines {
                let most = if *name == whole { 1e-9 } else { 0.6 };
                assert!(stray(&d, line) < most, "{name}: {}", stray(&d, line));
            }
        }
    }

    /// An arc is named after a line that is merged into it only where the line
    /// is: not in the detour that the other line makes.
    #[test]
    fn a_merged_line_is_named_only_where_it_is() {
        let mut s = settings(60.0);
        let across = |x0: f64, x1: f64, y: f64| vec![[x0, y], [x1, y]];
        s.breaklines = vec![
            breakline("detour", detour(0.0), 60.0, 60.0, 0),
            breakline("beside", across(120.0, 850.0, 460.2), 60.0, 60.0, 0),
            breakline("within", across(150.0, 350.0, 460.1), 60.0, 60.0, 0),
        ];
        let t = derive_meshable_traced(&area(&s), &DeriveOptions::default()).unwrap();
        // The names at a point of the arcs that go through it.
        let (o, _, arcs) = planar_geoms(&t.derived.input);
        let at = |p: Point| -> Vec<&str> {
            let q = [p[0] - o[0], p[1] - o[1]];
            let on = |a: &&ArcGeom| tagmap::dist_to_polyline(q, &a.points) < 1e-9;
            let names = arcs.iter().filter(on).flat_map(|a| t.lines.at(a.id, p));
            let mut names: Vec<&str> = names.collect();
            names.sort();
            names.dedup();
            names
        };
        let [detour, beside, within] =
            ["detour", "beside", "within"].map(|n| format!("breakline {n:?}"));
        assert_eq!(at([384.0, 700.0]), [&*detour]);
        assert_eq!(at([880.0, 460.0]), [&*detour]);
        assert_eq!(at([414.0, 460.0]), [&*beside]);
        assert_eq!(at([600.0, 460.0]), [&*beside, &*detour]);
        assert_eq!(at([200.0, 460.0]), [&*beside, &*detour, &*within]);
        assert!(at([0.0, 500.0])[0].starts_with("perimeter arc "));
    }

    /// The join cannot keep a line shorter than its own distance, so the record
    /// names the line. Without the join nothing is lost and nothing recorded.
    #[test]
    fn a_line_the_join_cannot_keep_is_recorded_by_name() {
        let mut s = settings(200.0);
        let stub = vec![[300.0, 1000.0], [301.5, 1000.0]];
        s.breaklines.push(breakline("stub", stub, 200.0, 200.0, 0));
        let d = derive_meshable(&big(&s), &DeriveOptions::default()).unwrap();
        assert_eq!(d.provenance.get("lost_lines"), None);
        s.breaklines.extend(crossing_pair());
        let d = derive_meshable(&big(&s), &DeriveOptions::default()).unwrap();
        let lost = d.provenance["lost_lines"].as_array().unwrap();
        assert_eq!(lost.len(), 1, "{lost:?}");
        assert_eq!(
            [&lost[0]["code"], &lost[0]["feature"], &lost[0]["name"]],
            [LINE_DROPPED, "breakline", "stub"]
        );
        assert_eq!(lost[0]["lost_length"], 1.5);
        assert_eq!(lost[0]["near"], json!([300.75, 1000.0]));
        assert_eq!(d.input.derivation, Some(d.provenance));
    }

    /// A closed line round a wall 500 ft long and 1.5 ft wide.
    fn wall(y: f64) -> Vec<Point> {
        let mut w: Vec<Point> = vec![[300.0, y], [800.0, y], [800.0, y + 1.5], [300.0, y + 1.5]];
        w.push(w[0]);
        w
    }

    /// `key` of the provenance: code, feature and name of each record, and how
    /// much of the line it is about or how far that is off.
    fn records<'d>(d: &'d Derived, key: &str) -> Vec<(&'d str, &'d str, &'d str, f64)> {
        let text = |r: &'d Value, k: &str| r[k].as_str().unwrap();
        let list = d.provenance.get(key).and_then(Value::as_array);
        (list.into_iter().flatten())
            .map(|r| {
                let length = ["lost_length", "moved_by", "length"];
                let length = length.iter().find_map(|k| r[k].as_f64()).unwrap();
                (text(r, "code"), text(r, "feature"), text(r, "name"), length)
            })
            .collect()
    }

    /// Derived with this fix tolerance, as [`fix::fix_conceptual`] does it now
    /// or as it did up to 0.2.0, when it lost every line that it folded flat.
    fn derived(area: &Area701, fix_tolerance: f64, folds: fix::Folds) -> Derived {
        let o = DeriveOptions {
            fix_tolerance,
            ..DeriveOptions::default()
        };
        derive_with(area, &o, folds, &mut false).unwrap().derived
    }

    /// Losing a line is an error that names it, whatever kind of line it is and
    /// however close another line runs. Nothing may count as near enough only
    /// because it is within some distance of any arc.
    #[test]
    fn every_kind_of_line_that_is_lost_is_an_error() {
        let mut s = settings(200.0);
        let beside = vec![[250.0, 316.5], [850.0, 316.5]];
        s.breaklines = vec![
            breakline("levee", wall(300.0), 200.0, 200.0, 0),
            breakline("beside", beside, 200.0, 200.0, 0),
        ];
        s.connection_lines = vec![breakline("weir", wall(700.0), 200.0, 200.0, 0)];
        s.refinement_regions.push(RefinementRegion {
            name: "ditch".into(),
            polygon: wall(1100.0),
            parts: vec![(0, 5)],
            spacing_dx: 200.0,
            spacing_dy: 200.0,
            perimeter_spacing: 200.0,
            near_repeats: 0,
            far_spacing: 200.0,
            protection_radius: false,
        });
        let d = derived(&big(&s), 2.0, fix::Folds::Drop);
        assert_eq!(
            records(&d, "lost_lines"),
            [
                ("line_lost", "breakline", "levee", 1003.0),
                ("line_lost", "connection", "weir", 1003.0),
                ("line_lost", "refinement_region", "ditch", 1003.0),
            ]
        );
        assert_eq!(d.provenance["lost_lines"][0]["length"], 1003.0);
        let reason = d.provenance["lost_lines"][0]["reason"].as_str().unwrap();
        assert_eq!(reason, "no arc that stands for it within 20");
        // Kept: the lines are there, but the region has no inside.
        let d = derived(&big(&s), 2.0, fix::Folds::Keep);
        let no_cell = (LINE_DROPPED, "refinement_region", "ditch", 1003.0);
        assert_eq!(records(&d, "lost_lines"), [no_cell]);
        for y in [300.0, 700.0, 1100.0] {
            assert!(stray(&d, &wall(y)) <= 1.5);
        }
        // Without the join there is nothing to lose.
        let d = derived(&big(&s), 1e-4, fix::Folds::Drop);
        assert!(records(&d, "lost_lines").is_empty());
        assert!(records(&d, "moved_lines").is_empty());
    }

    /// The same model in cells of any size and unit gives the same records.
    #[test]
    fn losses_are_measured_in_cells_not_in_feet() {
        for h in [0.05, 1.0, 50.0, 200.0, 5000.0] {
            let scaled = |line: Vec<Point>| -> Vec<Point> {
                line.iter().map(|p| p.map(|x| x * h / 200.0)).collect()
            };
            let mut s = settings(h);
            // Its end is 7 ft, 3.5% of a cell, past the line it merges into.
            let short = vec![[300.0, 999.0], [600.0, 999.0]];
            let long = vec![[300.0, 1000.0], [500.0, 1000.0], [900.0, 1000.0]];
            s.breaklines = [("wall", wall(300.0)), ("short", short), ("long", long)]
                .map(|(name, l)| breakline(name, scaled(l), h, h, 0))
                .into();
            let area = Area701 {
                name: "A",
                perimeter: vec![scaled(square(0.0, 0.0, 2000.0))],
                settings: &s,
            };
            let d = derived(&area, 0.01 * h, fix::Folds::Drop);
            let lost = records(&d, "lost_lines");
            assert_eq!(lost.len(), 1, "{h}: {lost:?}");
            assert_eq!(
                (lost[0].0, lost[0].2),
                ("line_lost", "wall"),
                "{h}: {lost:?}"
            );
            assert!(
                (lost[0].3 - 1003.0 * h / 200.0).abs() < 1e-6 * h,
                "{h}: {lost:?}"
            );
            assert!(records(&d, "moved_lines").is_empty(), "{h}");
            let d = derived(&area, 0.01 * h, fix::Folds::Keep);
            assert!(records(&d, "lost_lines").is_empty(), "{h}");
        }
    }

    /// Each of 14 lines 1.8 ft apart merges into the next, longer one. What
    /// counts is how far the last one is from a line, however many merges it
    /// took: 3% of a face, here 6 ft, and more is reported.
    #[test]
    fn a_chain_of_merges_is_reported_with_its_whole_distance() {
        let mut s = settings(200.0);
        for i in 0..14 {
            let (x, y) = (2.0 * f64::from(i), 1000.0 + 1.8 * f64::from(i));
            let line = vec![[300.0 - x, y], [800.0 + x, y]];
            s.breaklines
                .push(breakline(&format!("line {i}"), line, 200.0, 200.0, 0));
        }
        let d = derive(&big(&s), &DeriveOptions::default()).unwrap();
        let merged = d.provenance["merged_lines"].as_array().unwrap();
        assert_eq!(merged.len(), 13);
        let offset = merged[0]["max_offset"].as_f64().unwrap();
        assert!((offset - 23.4).abs() < 1e-6, "{offset}");
        assert!(records(&d, "lost_lines").is_empty());
        let moved = records(&d, "moved_lines");
        assert_eq!(moved.len(), 10, "{moved:?}");
        for (i, (code, _, name, by)) in moved.into_iter().enumerate() {
            assert_eq!((code, name), ("line_moved", &*format!("line {i}")));
            let distance = 1.8 * (13 - i) as f64;
            assert!((by - distance).abs() < 1e-3, "{name}: {by}");
        }
        assert_eq!(
            d.provenance["moved_lines"][0]["reason"],
            "merged into breakline \"line 13\", up to 23.4 away"
        );
    }

    /// The parts of a line outside the area are not in the mesh, and not
    /// reported.
    #[test]
    fn parts_outside_the_area_are_not_lost() {
        let mut s = settings(200.0);
        let line = vec![[-400.0, 500.0], [700.0, 500.0], [700.0, 2400.0]];
        s.breaklines
            .push(breakline("across", line, 200.0, 200.0, 0));
        let d = derive(&big(&s), &DeriveOptions::default()).unwrap();
        assert!(records(&d, "lost_lines").is_empty());
        assert!(records(&d, "moved_lines").is_empty());
    }

    /// A folded line within the merge distance of another line is that line, as
    /// up to 0.2.0: two arcs so close would only make tiny faces.
    #[test]
    fn a_fold_beside_another_line_stays_merged() {
        let mut s = settings(200.0);
        let beside = |dy: f64| vec![[250.0, 300.0 + dy], [850.0, 300.0 + dy]];
        for (dy, same) in [(3.4, true), (9.0, false)] {
            s.breaklines = vec![
                breakline("levee", wall(300.0), 200.0, 200.0, 0),
                breakline("beside", beside(dy), 200.0, 200.0, 0),
            ];
            let [keep, drop] =
                [fix::Folds::Keep, fix::Folds::Drop].map(|f| derived(&big(&s), 2.0, f));
            let arcs = |d: &Derived| serde_json::to_string(&d.input.arcs).unwrap();
            assert_eq!(arcs(&keep) == arcs(&drop), same, "{dy}");
            assert!(records(&keep, "lost_lines").is_empty(), "{dy}");
            assert_eq!(records(&drop, "lost_lines").is_empty(), same, "{dy}");
        }
    }

    // ---- rascmdr-7x mesh tags ----

    fn tagged() -> DeriveOptions {
        DeriveOptions {
            tags: Some(TagOptions::default()),
            ..DeriveOptions::default()
        }
    }

    fn wide(s: &LegacyMeshSettings) -> Area701<'_> {
        Area701 {
            name: "A",
            perimeter: vec![vec![
                [0.0, 0.0],
                [2000.0, 0.0],
                [2000.0, 1000.0],
                [0.0, 1000.0],
            ]],
            settings: s,
        }
    }

    fn line(name: &str, pts: Vec<Point>) -> BreaklineSettings {
        breakline(name, pts, 50.0, 50.0, 0)
    }

    fn structured(m: &face_centric::FaceCentricMesh) -> usize {
        m.cell_kind
            .iter()
            .filter(|k| **k == face_centric::cells::CellKind::Structured)
            .count()
    }

    fn kinds(d: &Derived) -> Vec<RegionType> {
        d.input.regions.iter().map(|r| r.kind).collect()
    }

    #[test]
    fn untagged_geometry_derives_identically_with_tags_enabled() {
        let mut s = settings(50.0);
        s.breaklines
            .push(line("Road [old]", vec![[100.0, 100.0], [900.0, 400.0]]));
        ARC_POLYLINE_BUILDS.set(0);
        let a = derive(&wide(&s), &DeriveOptions::default()).unwrap();
        assert_eq!(ARC_POLYLINE_BUILDS.replace(0), 1);
        let b = derive(&wide(&s), &tagged()).unwrap();
        assert_eq!(ARC_POLYLINE_BUILDS.get(), 1);
        let strip = |d: &Derived| {
            let mut i = d.input.clone();
            i.derivation = None;
            serde_json::to_string(&i).unwrap()
        };
        assert_eq!(strip(&a), strip(&b));
        assert!(
            b.provenance["tags"]["parsed"]
                .as_array()
                .unwrap()
                .is_empty()
        );
        assert_eq!(b.provenance["tags"]["ignored_brackets"][0]["text"], "[old]");
        assert!(a.provenance.get("tags").is_none());
        let (ma, mb) = (
            face_centric::generate(&a.input).unwrap(),
            face_centric::generate(&b.input).unwrap(),
        );
        assert_eq!(ma.topology, mb.topology);
    }

    #[test]
    fn straight_channel_becomes_one_quad_region() {
        let mut s = settings(50.0);
        s.breaklines.push(line(
            "North [ch:A dl=25 nt=4]",
            vec![[200.0, 550.0], [1800.0, 550.0]],
        ));
        // Drawn the other way: the mapping reverses it.
        s.breaklines
            .push(line("South [ch:A]", vec![[1800.0, 450.0], [200.0, 450.0]]));
        let d = derive(&wide(&s), &tagged()).unwrap();
        // 64 dl long: one segment cut (every 40 dl) gives two quad regions.
        assert_eq!(
            kinds(&d).iter().filter(|k| **k == RegionType::Quad).count(),
            2,
            "{:?}",
            d.provenance["regions"]
        );
        let t = &d.provenance["tags"];
        assert_eq!(t["channels"][0]["quad_regions"], 2);
        assert_eq!(
            t["inferred_arcs"]
                .as_array()
                .unwrap()
                .iter()
                .filter(|a| a["kind"] == "segment_cut")
                .count(),
            1
        );
        assert_eq!(t["channels"][0]["reversed_bank"], 2);
        assert_eq!(
            t["inferred_arcs"]
                .as_array()
                .unwrap()
                .iter()
                .filter(|a| a["kind"] == "end_arc")
                .count(),
            2
        );
        let q = d
            .input
            .regions
            .iter()
            .find(|r| r.kind == RegionType::Quad)
            .unwrap();
        assert_eq!((q.max_size, q.dy), (Some(25.0), Some(25.0)));
        let m = face_centric::generate(&d.input).unwrap();
        // 64 along x 4 across.
        assert_eq!(structured(&m), 256, "stats {:?}", m.stats);
    }

    #[test]
    fn meandering_channel_meshes_quads() {
        let mut s = settings(50.0);
        let bank = |y0: f64| -> Vec<Point> {
            (0..=40)
                .map(|i| {
                    let x = 200.0 + 40.0 * i as f64;
                    [x, y0 + 120.0 * (std::f64::consts::PI * x / 800.0).sin()]
                })
                .collect()
        };
        s.breaklines.push(line("L [ch:M dl=30 dt=20]", bank(560.0)));
        s.breaklines.push(line("R [ch:M]", bank(440.0)));
        let d = derive(&wide(&s), &tagged()).unwrap();
        assert!(kinds(&d).contains(&RegionType::Quad));
        let m = face_centric::generate(&d.input).unwrap();
        assert!(structured(&m) > 200, "{}", structured(&m));
    }

    #[test]
    fn confluence_gets_a_junction_patch() {
        let mut s = settings(50.0);
        s.breaklines.push(line(
            "Main N [ch:M dl=25 nt=4]",
            vec![[100.0, 550.0], [1900.0, 550.0]],
        ));
        s.breaklines
            .push(line("Main S [ch:M]", vec![[100.0, 450.0], [1900.0, 450.0]]));
        // Tributary from the north, ending 5 ft short of the main north bank.
        s.breaklines.push(line(
            "Trib W [ch:T dl=25 nt=3]",
            vec![[900.0, 950.0], [900.0, 555.0]],
        ));
        s.breaklines
            .push(line("Trib E [ch:T]", vec![[980.0, 950.0], [980.0, 555.0]]));
        let d = derive(&wide(&s), &tagged()).unwrap();
        let t = &d.provenance["tags"];
        let patches = t["junction_patches"].as_array().unwrap();
        assert_eq!(patches.len(), 1, "{t}");
        assert_eq!(patches[0]["rule"], 2);
        assert_eq!(
            kinds(&d).iter().filter(|k| **k == RegionType::Quad).count(),
            3,
            "{}",
            d.provenance["regions"]
        );
        assert_eq!(
            t["inferred_arcs"]
                .as_array()
                .unwrap()
                .iter()
                .filter(|a| a["kind"] == "junction_cross")
                .count(),
            2
        );
        let m = face_centric::generate(&d.input).unwrap();
        assert!(structured(&m) > 250, "{}", structured(&m));
    }

    #[test]
    fn levee_with_strips_and_region_tags() {
        let mut s = settings(50.0);
        s.breaklines.push(line(
            "Levee [hg ds=40 rep=2 w=10]",
            vec![[300.0, 250.0], [1000.0, 300.0], [1700.0, 250.0]],
        ));
        s.breaklines.push(line(
            "Divide [div ds=30]",
            vec![[300.0, 800.0], [1700.0, 850.0]],
        ));
        s.breaklines.push(line(
            "Ignore me [skip]",
            vec![[100.0, 600.0], [300.0, 650.0]],
        ));
        s.refinement_regions.push(RefinementRegion {
            name: "Town [cart dx=30 rot=20]".into(),
            polygon: square(1300.0, 450.0, 250.0),
            parts: vec![(0, 4)],
            spacing_dx: 50.0,
            spacing_dy: 50.0,
            perimeter_spacing: 30.0,
            near_repeats: 0,
            far_spacing: 50.0,
            protection_radius: false,
        });
        let d = derive(&wide(&s), &tagged()).unwrap();
        let k = kinds(&d);
        assert_eq!(
            k.iter().filter(|k| **k == RegionType::Quad).count(),
            4,
            "{}",
            d.provenance["regions"]
        );
        assert!(k.contains(&RegionType::Cartesian));
        let t = &d.provenance["tags"];
        let effects: Vec<&str> = t["parsed"]
            .as_array()
            .unwrap()
            .iter()
            .map(|p| p["effect"].as_str().unwrap())
            .collect();
        assert!(effects.contains(&"skipped"), "{effects:?}");
        assert_eq!(
            t["inferred_arcs"]
                .as_array()
                .unwrap()
                .iter()
                .filter(|a| a["kind"] == "strip_offset")
                .count(),
            4
        );
        let m = face_centric::generate(&d.input).unwrap();
        // 4 rows of about 35 quads.
        assert!(structured(&m) > 120, "{}", structured(&m));
    }

    #[test]
    fn strip_rows_cannot_enclose_an_area_hole() {
        let mut s = settings(50.0);
        s.breaklines.push(line(
            "Levee [hg ds=40 rep=1 w=50]",
            vec![[200.0, 300.0], [1600.0, 300.0]],
        ));
        let mut a = wide(&s);
        a.perimeter.push(square(700.0, 310.0, 20.0));
        assert!(matches!(
            derive_meshable(&a, &tagged()),
            Err(DeriveError::Tag(e)) if e.code == "strip-offset-invalid"
        ));
    }

    #[test]
    fn strip_offsets_cannot_cross_a_thin_area_hole() {
        // The hole crosses every offset, but none of its vertices lies inside a row,
        // so only the offset-level containment check can reject it.
        let mut s = settings(50.0);
        s.breaklines.push(line(
            "Levee [hg ds=40 rep=1 w=50]",
            vec![[200.0, 300.0], [1600.0, 300.0]],
        ));
        let mut a = wide(&s);
        a.perimeter.push(vec![
            [700.0, 200.0],
            [710.0, 200.0],
            [710.0, 400.0],
            [700.0, 400.0],
        ]);
        assert!(matches!(
            derive_meshable(&a, &tagged()),
            Err(DeriveError::Tag(e)) if e.code == "strip-offset-invalid"
        ));
    }

    #[test]
    fn tag_errors_are_typed() {
        let code = |s: &LegacyMeshSettings| match derive(&wide(s), &tagged()) {
            Err(DeriveError::Tag(e)) => e.code,
            other => panic!("{other:?}"),
        };
        let mut s = settings(50.0);
        s.breaklines
            .push(line("N [ch:A]", vec![[200.0, 550.0], [1800.0, 550.0]]));
        assert_eq!(code(&s), "channel-unpaired");
        s.breaklines.push(line(
            "S [ch:A dl=20]",
            vec![[200.0, 450.0], [1800.0, 650.0]],
        ));
        assert_eq!(code(&s), "channel-banks-cross");
        s.breaklines[1] = line("S [ch:A nt=3]", vec![[200.0, 450.0], [1800.0, 450.0]]);
        s.breaklines[0] = line("N [ch:A dt=10]", vec![[200.0, 550.0], [1800.0, 550.0]]);
        assert_eq!(code(&s), "tag-conflict");
        let mut s = settings(50.0);
        s.breaklines
            .push(line("bad [hg ds=x]", vec![[200.0, 550.0], [1800.0, 550.0]]));
        assert_eq!(code(&s), "tag-syntax");
        let mut s = settings(50.0);
        s.breaklines.push(line(
            "Levee [hg ds=40 rep=3 w=200]",
            vec![[300.0, 250.0], [1700.0, 250.0]],
        ));
        assert_eq!(code(&s), "strip-offset-invalid");
        // Without tags enabled, the same names are ignored.
        assert!(derive(&wide(&s), &DeriveOptions::default()).is_ok());
    }

    #[test]
    fn other_region_types_are_typed_errors() {
        assert!(matches!(
            AreaRegionType::parse("cartesian"),
            Err(DeriveError::Unsupported { .. })
        ));
        assert!(matches!(
            AreaRegionType::parse("bogus"),
            Err(DeriveError::Input(_))
        ));
        assert_eq!(
            AreaRegionType::parse("triangle_paver").unwrap(),
            AreaRegionType::TrianglePaver
        );
    }
}
