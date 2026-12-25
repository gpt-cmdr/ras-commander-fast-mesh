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
//! area perimeter are removed and counted. A supplied line with no arc left
//! near it is listed under `lost_lines`. Each planar face then gets one
//! region, found by winding number at an interior point: outside every 7.x
//! perimeter ring it is a hole (keyholes), inside a refinement ring it is
//! that region (the smallest containing ring), otherwise the area region.

use super::arrangement::{self, ArcGeom};
use super::fix;
use super::input::{
    ArcRules, ArcSpec, FaceCentricInput, NodeSpec, Options, RegionSpec, RegionType, SCHEMA_V0,
};
use super::predicates::winding_inside;
use super::tagmap::{self, FaceClass, Role, TagOptions};
use super::tags::TagError;
use crate::geom::{self, Point};
use crate::legacy::ringindex::RingIndex;
use crate::settings::{BreaklineSettings, LegacyMeshSettings, RefinementRegion, Setting, Source};
use serde_json::{Value, json};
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
/// fraction of the area cell size.
pub const SNAP_FRACTION: f64 = 0.01;
/// Distance under which a line part is merged into the area perimeter (a
/// connection drawn along the boundary between two areas), as a fraction of
/// the area cell size.
pub const PERIMETER_SNAP_FRACTION: f64 = 0.25;

fn dist_to_polylines(p: Point, lines: &[Vec<Point>], closed: bool) -> f64 {
    let mut d = f64::INFINITY;
    for l in lines {
        let n = l.len();
        let segs = if closed { n } else { n.saturating_sub(1) };
        for i in 0..segs {
            d = d.min(super::predicates::point_segment_distance(
                p,
                l[i],
                l[(i + 1) % n],
            ));
        }
    }
    d
}

/// The largest distance from `line` (its vertices and segment midpoints) to
/// `onto`, when it stays within `snap` there and within `limit` in between;
/// `None` otherwise.
fn max_offset(
    line: &[Point],
    onto: &[Vec<Point>],
    snap: f64,
    limit: f64,
    closed: bool,
) -> Option<f64> {
    let mut worst = 0.0f64;
    let mids = line
        .windows(2)
        .map(|w| [0.5 * (w[0][0] + w[1][0]), 0.5 * (w[0][1] + w[1][1])]);
    for p in line.iter().copied().chain(mids) {
        let d = dist_to_polylines(p, onto, closed);
        if d.is_nan() || d > snap {
            return None;
        }
        worst = worst.max(d);
    }
    let edges = |_: &[Point]| {
        let closing = |l: &Vec<Point>| (closed && l.len() > 1).then(|| [l[l.len() - 1], l[0]]);
        onto.iter()
            .flat_map(|l| l.windows(2).map(|e| [e[0], e[1]]).chain(closing(l)))
            .collect()
    };
    uncovered(line, edges, limit).is_empty().then_some(worst)
}

/// Stretches of `line` farther than `snap` from every edge: (length, middle).
/// `edges` gives the edges that can reach a segment of `line`. Each segment is
/// covered with the union of their tolerance capsules: a rectangle along an
/// edge and a disk at each end.
fn uncovered(
    line: &[Point],
    edges: impl Fn(&[Point]) -> Vec<[Point; 2]>,
    snap: f64,
) -> Vec<(f64, Point)> {
    let sub = |a: Point, b: Point| [a[0] - b[0], a[1] - b[1]];
    let dot = |a: Point, b: Point| a[0] * b[0] + a[1] * b[1];
    let mut gaps = Vec::new();
    for source in line.windows(2) {
        let start = source[0];
        let delta = sub(source[1], start);
        let length = geom::distance(start, source[1]);
        let axis = [delta[0] / length, delta[1] / length];
        let mut intervals = Vec::new();
        let edges = edges(source);
        for edge in &edges {
            let v = sub(edge[1], edge[0]);
            let len = geom::distance(edge[0], edge[1]);
            if len > 0.0 {
                let unit = [v[0] / len, v[1] / len];
                let normal = [-unit[1], unit[0]];
                let rel = sub(start, edge[0]);
                let mut span = (0.0f64, length);
                for (dir, lo, hi) in [(unit, 0.0, len), (normal, -snap, snap)] {
                    let offset = dot(rel, dir);
                    let speed = dot(axis, dir);
                    if speed == 0.0 {
                        if offset < lo || offset > hi {
                            span.1 = f64::NEG_INFINITY;
                        }
                    } else {
                        let a = (lo - offset) / speed;
                        let b = (hi - offset) / speed;
                        span = (span.0.max(a.min(b)), span.1.min(a.max(b)));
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
            if perpendicular <= snap {
                let center = dot(rel, axis);
                let radius = ((snap - perpendicular) * (snap + perpendicular)).sqrt();
                intervals.push((center - radius, center + radius));
            }
        }
        intervals.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
        let mut covered = 0.0f64;
        for (from, to) in intervals.into_iter().chain([(length, length)]) {
            let from = from.min(length);
            if from > covered {
                let mid = 0.5 * (covered + from);
                gaps.push((
                    from - covered,
                    [start[0] + mid * axis[0], start[1] + mid * axis[1]],
                ));
            }
            covered = covered.max(to);
        }
    }
    gaps
}

fn refinement_size(r: &RefinementRegion) -> f64 {
    r.spacing_dx.min(r.spacing_dy)
}

/// Why corridor pruning removed a line piece.
const PRUNED: &str = "ends inside a channel corridor; removed";
/// `lost_lines` code: a supplied line, or part of it, is missing from the mesh.
pub(crate) const LINE_LOST: &str = "line_lost";
/// `lost_lines` code: a documented rule left the line, or part of it, out.
pub(crate) const LINE_DROPPED: &str = "line_dropped";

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
pub fn derive(area: &Area701, opts: &DeriveOptions) -> Result<Derived, DeriveError> {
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
    for (k, r) in rings.iter().enumerate() {
        let arcs = topo.ring_split(r, perimeter_spacing);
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
    // Breakline and connection parts. A part that lies on another line part,
    // or on the perimeter, within `snap` everywhere is merged into it
    // (7.x models often carry a breakline along a dam or levee connection):
    // two near-coincident arcs would only make slivers.
    let snap = SNAP_FRACTION * h;
    struct Part {
        feature: usize,
        line: Vec<Point>,
        spacing: f64,
        merged_into: Option<usize>,
        on_perimeter: bool,
        offset: f64,
        /// A tag-plan line (`rascmdr-7x`): never merged away, keeps its size.
        planned: Option<usize>,
    }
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
                parts.push(Part {
                    feature: fi,
                    line,
                    spacing: b.near_spacing.value,
                    merged_into: None,
                    on_perimeter: false,
                    offset: 0.0,
                    planned: None,
                });
            }
            part_features.push((kind, b, degenerate));
        }
    }
    let first_planned = parts.len();
    if let Some(p) = &plan {
        for (li, l) in p.lines.iter().enumerate() {
            parts.push(Part {
                feature: usize::MAX,
                line: l.points.clone(),
                spacing: l.spacing.unwrap_or(f64::INFINITY),
                merged_into: None,
                on_perimeter: false,
                offset: 0.0,
                planned: Some(li),
            });
        }
    }
    for k in 0..parts.len() {
        if parts[k].planned.is_some() {
            continue;
        }
        // A line that turns away from the other one between its vertices and
        // midpoints, by another 1% of a cell, is not merged.
        let near = PERIMETER_SNAP_FRACTION * h;
        if let Some(d) = max_offset(&parts[k].line, &rings, near, near + snap, true) {
            parts[k].on_perimeter = true;
            parts[k].offset = d;
            continue;
        }
        let tagged_target = parts[first_planned..]
            .iter()
            .enumerate()
            .find_map(|(i, target)| {
                max_offset(
                    &parts[k].line,
                    std::slice::from_ref(&target.line),
                    snap,
                    snap,
                    false,
                )
                .map(|offset| (first_planned + i, offset))
            });
        if let Some((m, offset)) = tagged_target {
            parts[k].offset = offset;
            parts[k].merged_into = Some(m);
            continue;
        }
        for m in 0..parts.len() {
            if m == k
                || parts[m].planned.is_some()
                || parts[m].merged_into.is_some()
                || parts[m].on_perimeter
            {
                continue;
            }
            // Mutually covering parts: the later one merges into the earlier.
            if let Some(d) = max_offset(
                &parts[k].line,
                std::slice::from_ref(&parts[m].line),
                snap,
                2.0 * snap,
                false,
            ) && (m < k
                || max_offset(
                    &parts[m].line,
                    std::slice::from_ref(&parts[k].line),
                    snap,
                    2.0 * snap,
                    false,
                )
                .is_none())
            {
                parts[k].merged_into = Some(m);
                parts[k].offset = d;
                let sp = parts[k].spacing;
                if parts[m].planned.is_none() && sp < parts[m].spacing {
                    parts[m].spacing = sp;
                }
                break;
            }
        }
    }
    // Follow merge chains to the part that is kept.
    let kept_of = |mut k: usize| {
        while let Some(m) = parts[k].merged_into {
            k = m;
        }
        k
    };
    let mut part_arcs: Vec<Option<u32>> = vec![None; parts.len()];
    for (k, p) in parts.iter().enumerate() {
        if p.merged_into.is_none() && !p.on_perimeter {
            let id = topo.line(&p.line, p.spacing);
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
        if p.on_perimeter {
            merges.push(json!({"feature": kind, "name": b.name, "onto": "perimeter", "max_offset": p.offset}));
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
            let q = &parts[kept_of(k)];
            merges.push(json!({
                "feature": kind, "name": b.name, "onto": label_of(q),
                "max_offset": p.offset, "face_length": q.spacing,
            }));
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
            arcs.push(topo.ring(&ring, r.perimeter_spacing));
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
    let (mut planar, fix_report) =
        fix::fix_with_roles(&raw, opts.fix_tolerance, arc_roles.as_mut()).map_err(|e| match e {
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

    // Check the outcome of the steps above: wherever a supplied line runs
    // inside the area, a kept arc must be near it. A merge moves a line by up
    // to its merge distance, and each pass of the fix by up to its tolerance.
    // The fix drops a line that fits within its tolerance.
    let tol = opts.fix_tolerance;
    let arc_points: Vec<Point> = geoms.iter().flat_map(|g| g.points.clone()).collect();
    let mut next: Vec<u32> = (1..=arc_points.len() as u32).collect();
    let mut last = 0;
    for g in &geoms {
        last += g.points.len();
        next[last - 1] -= 1; // no edge starts at an arc's last vertex
    }
    let index = RingIndex::with_next(&arc_points, next.clone());
    let mut lost: Vec<Value> = Vec::new();
    let mut check = |feature: &str, name: &str, line: &[Point], merge_distance: f64| {
        let line: Vec<Point> = line.iter().map(|&p| tr(p)).collect();
        let (reach, code, reason) = if line.iter().all(|&p| geom::distance(p, line[0]) < tol) {
            let reason = format!("shorter than the fix tolerance, {tol}");
            (merge_distance + tol, LINE_DROPPED, reason)
        } else {
            let reach = merge_distance.max(snap) + fix::MAX_PASSES as f64 * tol;
            let reason = format!("no conceptual-mesh arc within {reach:.3}");
            (reach, LINE_LOST, reason)
        };
        let edges = |s: &[Point]| {
            let lo = [0, 1].map(|i| s[0][i].min(s[1][i]) - reach);
            let hi = [0, 1].map(|i| s[0][i].max(s[1][i]) + reach);
            let near = index.segments_in([lo[0], lo[1], hi[0], hi[1]]).into_iter();
            near.map(|i| [arc_points[i], arc_points[next[i] as usize]])
                .collect()
        };
        // No arc is near a gap, so the perimeter does not cut it: all of it is
        // inside the area or all of it is outside.
        let (pruned, dropped): (Vec<_>, Vec<_>) = uncovered(&line, edges, reach)
            .into_iter()
            .map(|(length, p)| (length, [p[0] + origin[0], p[1] + origin[1]]))
            .filter(|&(_, p)| rings.iter().any(|r| inside(p, r)))
            .partition(|&(_, p)| {
                plan.as_ref()
                    .is_some_and(|t| t.corridors.iter().any(|c| inside(p, &c.ring)))
            });
        for (gaps, code, reason) in [
            (dropped, code, reason.as_str()),
            (pruned, LINE_DROPPED, PRUNED),
        ] {
            if let Some(longest) = gaps.iter().max_by(|a, b| a.0.total_cmp(&b.0)) {
                lost.push(json!({
                    "code": code, "feature": feature, "name": name,
                    "length": tagmap::polyline_length(&line),
                    "lost_length": gaps.iter().map(|g| g.0).sum::<f64>(),
                    "near": longest.1, "reason": reason,
                }));
            }
        }
    };
    for p in &parts {
        let (mut kept, mut merge_distance) = (p, 0.0);
        while let Some(m) = kept.merged_into {
            kept = &parts[m];
            merge_distance += 2.0 * snap;
        }
        if kept.on_perimeter {
            merge_distance += PERIMETER_SNAP_FRACTION * h + snap;
        }
        let (feature, name) = match (p.planned, &plan) {
            (Some(li), Some(pl)) => ("tagged line", &pl.lines[li].label),
            _ => (part_features[p.feature].0, &part_features[p.feature].1.name),
        };
        check(feature, name, &p.line, merge_distance);
    }
    for (ri, ring, _) in &refinement {
        let closed: Vec<Point> = ring.iter().chain(&ring[..1]).copied().collect();
        let name = &s.refinement_regions[*ri].name;
        check("refinement_region", name, &closed, 0.0);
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
    for (f, face) in ar.faces.iter().enumerate() {
        let q = interior_point(&face.outer, &face.holes).ok_or_else(|| {
            DeriveError::Topology(format!("planar face {f} is degenerate (no interior point)"))
        })?;
        let qg = [q[0] + origin[0], q[1] + origin[1]];
        let in_area = rings.iter().any(|r| inside(qg, r));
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
    if !lost.is_empty() {
        provenance["lost_lines"] = json!(lost);
    }
    if !tags_json.is_null() {
        provenance["tags"] = tags_json;
    }
    planar.regions = regions;
    planar.derivation = Some(provenance.clone());
    planar
        .validate()
        .map_err(|e| DeriveError::Topology(e.to_string()))?;
    Ok(Derived {
        input: planar,
        provenance,
    })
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
/// What still crosses after that is a typed error.
pub fn derive_meshable(area: &Area701, opts: &DeriveOptions) -> Result<Derived, DeriveError> {
    let topo = |e: super::FcError| DeriveError::Topology(e.to_string());
    let probe = |input: &FaceCentricInput, label: &str| {
        crate::pipeline::prof::time(label, || super::discretization_crossings(input)).map_err(topo)
    };
    let derive =
        |o: &DeriveOptions, label: &str| crate::pipeline::prof::time(label, || derive(area, o));
    let mut d = derive(opts, "derive conceptual mesh")?;
    let mut pairs = probe(&d.input, "probe discretization")?;
    if pairs.is_empty() {
        return Ok(d);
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
        d = derive(&o, "derive conceptual mesh (join)")?;
        pairs = probe(&d.input, "probe discretization (join)")?;
        joined = Some(json!({"fix_tolerance": join, "crossing_pairs_after": pairs.len()}));
    }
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
    Ok(d)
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
        let arcs: Vec<Vec<Point>> = arcs.into_iter().map(|a| a.points).collect();
        line.windows(2)
            .flat_map(|w| {
                let n = geom::distance(w[0], w[1]).ceil().max(1.0);
                (0..=n as usize).map(move |i| {
                    let t = i as f64 / n;
                    [0, 1].map(|k| w[0][k] + t * (w[1][k] - w[0][k]))
                })
            })
            .map(|p| dist_to_polylines([p[0] - o[0], p[1] - o[1]], &arcs, false))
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
