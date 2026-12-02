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
//! area perimeter are removed and counted. Each planar face then gets one
//! region, found by winding number at an interior point: outside every 7.x
//! perimeter ring it is a hole (keyholes), inside a refinement ring it is
//! that region (the smallest containing ring), otherwise the area region.

use super::arrangement::{self, ArcGeom};
use super::fix;
use super::input::{
    ArcRules, ArcSpec, FaceCentricInput, NodeSpec, Options, RegionSpec, RegionType, SCHEMA_V0,
};
use super::predicates::winding_inside;
use crate::geom::{self, Point};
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
}

impl Default for DeriveOptions {
    fn default() -> Self {
        Self {
            region_type: AreaRegionType::TrianglePaver,
            fix_tolerance: fix::RAS2025_TOLERANCE,
            units: None,
        }
    }
}

/// Why an area could not be derived.
#[derive(Debug, Clone, PartialEq)]
pub enum DeriveError {
    /// A 7.x feature this mapping cannot represent.
    Unsupported { feature: String, detail: String },
    /// Inconsistent or degenerate input.
    Input(String),
    /// The conceptual mesh could not be made planar.
    Topology(String),
}

impl fmt::Display for DeriveError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Unsupported { feature, detail } => write!(f, "unsupported {feature}: {detail}"),
            Self::Input(s) => write!(f, "{s}"),
            Self::Topology(s) => write!(f, "derived conceptual mesh: {s}"),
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
/// `onto`, when it stays within `snap` everywhere; `None` otherwise.
fn max_offset(line: &[Point], onto: &[Vec<Point>], snap: f64, closed: bool) -> Option<f64> {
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
    Some(worst)
}

fn refinement_size(r: &RefinementRegion) -> f64 {
    r.spacing_dx.min(r.spacing_dy)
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
    if dx != dy {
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
    let mut topo = Topo {
        nodes: Vec::new(),
        arcs: Vec::new(),
    };
    let mut features: Vec<Value> = Vec::new();
    for (k, r) in rings.iter().enumerate() {
        let arcs = topo.ring_split(r, h);
        features.push(json!({
            "feature": "perimeter", "name": area.name, "ring": k, "points": r.len(),
            "arcs": arcs, "face_length": h,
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
    }
    let mut parts: Vec<Part> = Vec::new();
    let mut part_features: Vec<(&'static str, &BreaklineSettings, usize)> = Vec::new();
    for (kind, list) in [
        ("breakline", &s.breaklines),
        ("connection", &s.connection_lines),
    ] {
        for b in list {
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
                });
            }
            part_features.push((kind, b, degenerate));
        }
    }
    for k in 0..parts.len() {
        if let Some(d) = max_offset(&parts[k].line, &rings, PERIMETER_SNAP_FRACTION * h, true) {
            parts[k].on_perimeter = true;
            parts[k].offset = d;
            continue;
        }
        for m in 0..parts.len() {
            if m == k || parts[m].merged_into.is_some() || parts[m].on_perimeter {
                continue;
            }
            // Mutually covering parts: the later one merges into the earlier.
            if let Some(d) = max_offset(
                &parts[k].line,
                std::slice::from_ref(&parts[m].line),
                snap,
                false,
            ) && (m < k
                || max_offset(
                    &parts[m].line,
                    std::slice::from_ref(&parts[k].line),
                    snap,
                    false,
                )
                .is_none())
            {
                parts[k].merged_into = Some(m);
                parts[k].offset = d;
                let sp = parts[k].spacing;
                if sp < parts[m].spacing {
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
            part_arcs[k] = Some(topo.line(&p.line, p.spacing));
        }
    }
    let mut merges: Vec<Value> = Vec::new();
    for (k, p) in parts.iter().enumerate() {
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
            let (qk, qb, _) = part_features[q.feature];
            merges.push(json!({
                "feature": kind, "name": b.name, "onto": format!("{qk} {:?}", qb.name),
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
    let (mut planar, fix_report) = fix::fix_conceptual(&raw, opts.fix_tolerance)
        .map_err(|e| DeriveError::Topology(e.to_string()))?;

    // One region per planar face, classified at an interior point. The
    // arrangement is built in the coordinates `generate` uses (translated
    // to the lowest node), so the seeds locate the same faces there.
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
    let geoms: Vec<ArcGeom> = planar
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
    arrangement::check_planar(&geoms, false).map_err(|e| DeriveError::Topology(e.to_string()))?;
    let ar =
        arrangement::build(&nodes, &geoms).map_err(|e| DeriveError::Topology(e.to_string()))?;
    let inside = |q: Point, ring: &[Point]| winding_inside(q, ring) == Some(true);
    let mut regions: Vec<RegionSpec> = Vec::with_capacity(ar.faces.len());
    let mut region_info: Vec<Value> = Vec::new();
    let mut holes = 0usize;
    for (f, face) in ar.faces.iter().enumerate() {
        let q = interior_point(&face.outer, &face.holes).ok_or_else(|| {
            DeriveError::Topology(format!("planar face {f} is degenerate (no interior point)"))
        })?;
        let qg = [q[0] + origin[0], q[1] + origin[1]];
        let in_area = rings.iter().any(|r| inside(qg, r));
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
        region_info.push(json!({
            "name": name, "type": if kind == RegionType::Hole { "hole" } else { opts.region_type.as_str() },
            "cell_size": size, "seed": qg, "from": from, "face_area": face.outer_area,
        }));
        regions.push(RegionSpec {
            name: Some(name),
            seed: qg,
            kind,
            max_size: size,
            growth: (kind != RegionType::Hole).then_some(RAS2025_TRIANGLE_STRETCH),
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
