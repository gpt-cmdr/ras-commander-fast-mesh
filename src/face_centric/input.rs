//! JSON input model for the face-centric mesher (schema `face-centric-input/v0`).
//!
//! The model mirrors the RAS2025 conceptual layer: nodes, arcs between nodes
//! with per-arc discretization controls, and region assignments made by a seed
//! point inside each planar region. See `docs/face-centric.md` for the schema
//! reference and which controls are documented by HEC versus inferred.

use super::FcError;
use serde::{Deserialize, Serialize};
use std::collections::BTreeSet;

pub const SCHEMA_V0: &str = "face-centric-input/v0";

/// Hard upper bounds that keep allocation sizes checked before any work starts.
pub const MAX_NODES: usize = 1_000_000;
pub const MAX_ARCS: usize = 1_000_000;
pub const MAX_ARC_VERTICES: usize = 10_000_000;

#[derive(Debug, Clone, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct FaceCentricInput {
    pub schema: String,
    #[serde(default)]
    #[serde(skip_serializing_if = "Option::is_none")]
    pub name: Option<String>,
    /// Informational; coordinates are never rescaled.
    #[serde(default)]
    #[serde(skip_serializing_if = "Option::is_none")]
    pub units: Option<String>,
    #[serde(default)]
    pub options: Options,
    pub nodes: Vec<NodeSpec>,
    pub arcs: Vec<ArcSpec>,
    #[serde(default)]
    pub regions: Vec<RegionSpec>,
    /// Provenance of a conceptual mesh derived from another source (for
    /// example `mesh --mode face_centric` deriving it from HEC-RAS 7.x
    /// geometry, see [`super::from701`]). The mesher ignores it. The pipeline
    /// reports the lines that it records as lost or moved, measures tiny faces by
    /// its cell size, and uses it in a hint for faces that cross.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub derivation: Option<serde_json::Value>,
}

#[derive(Debug, Clone, Deserialize, Serialize)]
#[serde(deny_unknown_fields, default)]
pub struct Options {
    /// Target face spacing for arcs without `spacing` or `count`. When absent,
    /// such arcs inherit their sizes (RAS2025 "Unset" arcs): from the face
    /// sizes of sized arcs at their nodes, growing at the region growth rate
    /// with distance, capped by the adjacent region size.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub default_spacing: Option<f64>,
    /// Type of planar regions that have no explicit assignment.
    pub default_region_type: RegionType,
    /// Size-function growth per unit distance from the region boundary
    /// (h(x) = min_v h_v + growth * |x - v|). Region `growth` overrides it.
    pub growth: f64,
    /// Laplacian smoothing passes over free interior vertices of triangular regions.
    pub smoothing_iterations: u32,
    /// Refinement passes for triangular regions.
    pub max_refine_passes: u32,
    /// Budget on the total number of mesh vertices.
    pub max_points: usize,
    /// A computational center keeps at least this fraction of the centroid's
    /// distance to every cell edge (0 <= margin < 1).
    pub center_margin: f64,
    /// Merge triangle pairs into convex quadrilaterals in triangular regions
    /// (analogue of HEC's `Merge` post-processing step; off by default).
    pub merge_triangles: bool,
    /// Merge a pair when its circumcenter separation (signed circumcenter
    /// distance across the shared face over the face length) is below this,
    /// smallest first. HEC's documented default for triangles is 0.
    pub merge_threshold: f64,
    /// Guard (not in HEC's description): largest interior angle, degrees,
    /// accepted for a merged quadrilateral.
    pub merge_max_angle_deg: f64,
    /// Computational center rule.
    pub center_rule: CenterRule,
    /// Post-processing recipe applied to the final cells, for example
    /// `"SwapEdges(), Smooth(4), MergeFaces(0.6), Orthogonalize(4)"` (see
    /// `cleanup.rs`); empty or `Default()` applies nothing.
    pub recipe: String,
    /// Defaults for arc options an arc does not set (see [`ArcRules`]).
    pub arc_rules: ArcRules,
    /// Opt-in RAS2025 "Fix Conceptual Mesh": split crossing and overlapping
    /// arcs, insert nodes at T-junctions and remove hanging arcs and isolated
    /// nodes before meshing, instead of reporting them as typed errors.
    pub fix_conceptual: bool,
    /// Distance under which "Fix Conceptual Mesh" snaps nodes, vertices and
    /// split points together, and the shortest arc kept (input units).
    /// Default: RAS2025's import tolerance, 1e-4.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub fix_tolerance: Option<f64>,
}

/// How computational centers are placed.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize, Serialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum CenterRule {
    /// RAS2025-observed rule: area centroid of the true cell polygon (faces
    /// as polylines, including intermediate points), kept inside the
    /// facepoint ring by `center_margin`. Exactly the RAS2025 center for every
    /// cell without multipoint faces in the reference exports; within about
    /// 1% of sqrt(area) for cells with multipoint faces.
    #[default]
    Ras2025,
    /// Least-squares point on the faces' perpendicular bisectors (circumcenter
    /// of triangles), kept inside the cell by `center_margin`.
    Orthogonal,
    /// Area centroid of the facepoint ring (chords).
    Centroid,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            default_spacing: None,
            default_region_type: RegionType::Triangular,
            growth: 0.2,
            smoothing_iterations: 4,
            max_refine_passes: 60,
            max_points: 2_000_000,
            center_margin: 0.1,
            merge_triangles: false,
            merge_threshold: 0.0,
            merge_max_angle_deg: 160.0,
            center_rule: CenterRule::Ras2025,
            recipe: String::new(),
            arc_rules: ArcRules::V4,
            fix_conceptual: false,
            fix_tolerance: None,
        }
    }
}

#[derive(Debug, Clone, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct NodeSpec {
    pub id: u32,
    pub x: f64,
    pub y: f64,
}

#[derive(Debug, Clone, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct ArcSpec {
    pub id: u32,
    pub from: u32,
    pub to: u32,
    /// Intermediate polyline vertices from `from` to `to`.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub vertices: Vec<[f64; 2]>,
    /// Target face length along the arc.
    #[serde(default)]
    #[serde(skip_serializing_if = "Option::is_none")]
    pub spacing: Option<f64>,
    /// Exact number of faces along the arc (overrides `spacing`).
    #[serde(default)]
    #[serde(skip_serializing_if = "Option::is_none")]
    pub count: Option<u32>,
    /// Ratio of the last face length to the first (geometric progression); 1 = uniform.
    #[serde(default)]
    #[serde(skip_serializing_if = "Option::is_none")]
    pub bias: Option<f64>,
    /// Polyline vertices turning by more than this angle (degrees) are kept as
    /// facepoints, so faces follow the arc's corners. Default 15; 180 disables.
    #[serde(default)]
    #[serde(skip_serializing_if = "Option::is_none")]
    pub corner_angle_deg: Option<f64>,
    /// RAS2025 "Follow arc exactly" (default true): arc vertices between two
    /// facepoints become intermediate points of that face (a multipoint face).
    /// False gives straight chords.
    #[serde(default)]
    #[serde(skip_serializing_if = "Option::is_none")]
    pub follow_exactly: Option<bool>,
    /// RAS2025 "Constrain Stretching": `default` (constrained when the arc has
    /// a size, floating otherwise), `constrained` (discretized from its own
    /// size before the global size function) or `floating` (discretized from
    /// the global size function, which its size feeds).
    #[serde(default)]
    #[serde(skip_serializing_if = "Option::is_none")]
    pub constrain_stretching: Option<ConstrainStretching>,
    /// RAS2025 "Distance Straight Line": facepoints are a straight-line
    /// distance apart (true) or an arc length apart (false). Default false
    /// with `arc_rules: "v4"`, true (RAS2025's default) with `"ras2025"`.
    #[serde(default)]
    #[serde(skip_serializing_if = "Option::is_none")]
    pub distance_straight_line: Option<bool>,
    /// RAS2025 "Discretize Magnetism" (>= 0): a facepoint snaps to a nearby
    /// arc vertex when that costs little in face-length ratio. Default 0 with
    /// `arc_rules: "v4"`, 0.1 (RAS2025's default) with `"ras2025"`.
    #[serde(default)]
    #[serde(skip_serializing_if = "Option::is_none")]
    pub magnetism: Option<f64>,
    /// RAS2025 "Area Weight" (>= 0, default 0): after discretization,
    /// facepoints slide along a curved arc to balance the area between face
    /// chords and the arc against the face-length ratio.
    #[serde(default)]
    #[serde(skip_serializing_if = "Option::is_none")]
    pub area_weight: Option<f64>,
}

/// RAS2025 arc "Constrain Stretching" option.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize, Serialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum ConstrainStretching {
    #[default]
    Default,
    Constrained,
    Floating,
}

/// Which arc-discretization rules apply to options an arc does not set.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize, Serialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum ArcRules {
    /// v4 behavior: polyline corners sharper than `corner_angle_deg` are kept
    /// as facepoints; straight-line distance and magnetism are off.
    #[default]
    V4,
    /// RAS2025's arc rules: no corner retention (`corner_angle_deg` is
    /// ignored), straight-line distance on and magnetism 0.1 unless the arc
    /// sets them.
    Ras2025,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize, Serialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum RegionType {
    #[default]
    Triangular,
    Cartesian,
    Quad,
    Hole,
}

#[derive(Debug, Clone, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct RegionSpec {
    #[serde(default)]
    #[serde(skip_serializing_if = "Option::is_none")]
    pub name: Option<String>,
    /// A point strictly inside the planar region being assigned.
    pub seed: [f64; 2],
    #[serde(rename = "type")]
    pub kind: RegionType,
    /// Triangular: cap on the size function. Quad (v5): RAS2025's region
    /// cell size (primary; `dy` gives the secondary one), used by size
    /// inference for blank arcs; without it a quad region's size is inferred.
    #[serde(default)]
    #[serde(skip_serializing_if = "Option::is_none")]
    pub max_size: Option<f64>,
    /// Triangular/Cartesian transition: size growth per unit distance.
    #[serde(default)]
    #[serde(skip_serializing_if = "Option::is_none")]
    pub growth: Option<f64>,
    /// Cartesian: cell size along the rotated x axis.
    #[serde(default)]
    #[serde(skip_serializing_if = "Option::is_none")]
    pub dx: Option<f64>,
    /// Cartesian: cell size along the rotated y axis (default `dx`; dy/dx is the stretch).
    #[serde(default)]
    #[serde(skip_serializing_if = "Option::is_none")]
    pub dy: Option<f64>,
    /// Cartesian: counter-clockwise grid rotation in degrees.
    #[serde(default)]
    #[serde(skip_serializing_if = "Option::is_none")]
    pub rotation_deg: Option<f64>,
    /// Cartesian: a grid line intersection (default: the first node).
    #[serde(default)]
    #[serde(skip_serializing_if = "Option::is_none")]
    pub origin: Option<[f64; 2]>,
    /// Cartesian: minimum gap between the grid block and the region boundary,
    /// as a fraction of min(dx, dy). Default 0.5.
    #[serde(default)]
    #[serde(skip_serializing_if = "Option::is_none")]
    pub buffer: Option<f64>,
    /// Quad: four node ids on the region boundary, counter-clockwise.
    #[serde(default)]
    #[serde(skip_serializing_if = "Option::is_none")]
    pub corners: Option<Vec<u32>>,
    /// Quad: RAS2025 "Interior multipoint faces" in [0, 1]. 0 gives straight
    /// interior faces, 1 (default) curvilinear faces following the elliptic
    /// grid solution.
    #[serde(default)]
    #[serde(skip_serializing_if = "Option::is_none")]
    pub multipoint: Option<f64>,
    /// Quad: RAS2025 `SizeTolerance` (default 0.3, the value our RAS2025
    /// references use). Below 1 the counts along and across follow the side
    /// spacings through the patch (relaxed with this tolerance); 1 or more
    /// steps the counts linearly between opposite sides.
    #[serde(default)]
    #[serde(skip_serializing_if = "Option::is_none")]
    pub size_tolerance: Option<f64>,
}

fn bad(what: impl Into<String>) -> FcError {
    FcError::InvalidInput(what.into())
}

fn positive(v: Option<f64>, what: &str) -> Result<(), FcError> {
    match v {
        Some(x) if !(x.is_finite() && x > 0.0) => {
            Err(bad(format!("{what} must be finite and > 0")))
        }
        _ => Ok(()),
    }
}

impl FaceCentricInput {
    pub fn from_json(text: &str) -> Result<Self, FcError> {
        let input: Self = serde_json::from_str(text).map_err(|e| FcError::Json(e.to_string()))?;
        input.validate()?;
        Ok(input)
    }

    /// Check value ranges, identifiers and references. Geometry (intersections,
    /// region formation) is checked later by the arrangement.
    pub fn validate(&self) -> Result<(), FcError> {
        if self.schema != SCHEMA_V0 {
            return Err(bad(format!(
                "schema {:?} is not supported (expected {SCHEMA_V0:?})",
                self.schema
            )));
        }
        if self.nodes.len() > MAX_NODES || self.arcs.len() > MAX_ARCS {
            return Err(FcError::Budget {
                what: "nodes/arcs",
                limit: MAX_NODES.min(MAX_ARCS),
            });
        }
        let total_vertices: usize = self.arcs.iter().map(|a| a.vertices.len()).sum();
        if total_vertices > MAX_ARC_VERTICES {
            return Err(FcError::Budget {
                what: "arc vertices",
                limit: MAX_ARC_VERTICES,
            });
        }
        let o = &self.options;
        positive(o.default_spacing, "options.default_spacing")?;
        if !(o.growth.is_finite() && o.growth >= 0.0) {
            return Err(bad("options.growth must be finite and >= 0"));
        }
        if !(o.center_margin.is_finite() && (0.0..1.0).contains(&o.center_margin)) {
            return Err(bad("options.center_margin must be in [0, 1)"));
        }
        if !(o.merge_max_angle_deg.is_finite() && (90.0..180.0).contains(&o.merge_max_angle_deg)) {
            return Err(bad("options.merge_max_angle_deg must be in [90, 180)"));
        }
        if !(o.merge_threshold.is_finite() && (-2.0..=2.0).contains(&o.merge_threshold)) {
            return Err(bad("options.merge_threshold must be in [-2, 2]"));
        }
        if o.max_points < 3 {
            return Err(bad("options.max_points must be >= 3"));
        }
        if o.recipe.len() > 4096 {
            return Err(bad("options.recipe is longer than 4096 characters"));
        }
        super::cleanup::parse_recipe(&o.recipe).map_err(|e| bad(format!("options.{e}")))?;
        if o.default_region_type == RegionType::Quad
            || o.default_region_type == RegionType::Cartesian
        {
            return Err(bad(
                "options.default_region_type must be triangular or hole (cartesian/quad need parameters)",
            ));
        }

        let mut ids = BTreeSet::new();
        for n in &self.nodes {
            if !(n.x.is_finite() && n.y.is_finite()) {
                return Err(FcError::NonFinite {
                    what: "node",
                    id: n.id,
                });
            }
            if !ids.insert(n.id) {
                return Err(FcError::DuplicateId {
                    what: "node",
                    id: n.id,
                });
            }
        }
        let mut arc_ids = BTreeSet::new();
        for a in &self.arcs {
            if !arc_ids.insert(a.id) {
                return Err(FcError::DuplicateId {
                    what: "arc",
                    id: a.id,
                });
            }
            for end in [a.from, a.to] {
                if !ids.contains(&end) {
                    return Err(FcError::UnknownNode {
                        arc: a.id,
                        node: end,
                    });
                }
            }
            if a.vertices
                .iter()
                .any(|v| !(v[0].is_finite() && v[1].is_finite()))
            {
                return Err(FcError::NonFinite {
                    what: "arc vertex",
                    id: a.id,
                });
            }
            let ctl = |d: &str| FcError::InvalidArcControl {
                arc: a.id,
                detail: d.to_string(),
            };
            if let Some(s) = a.spacing
                && !(s.is_finite() && s > 0.0)
            {
                return Err(ctl("spacing must be finite and > 0"));
            }
            if a.count == Some(0) {
                return Err(ctl("count must be >= 1"));
            }
            if let Some(b) = a.bias
                && !(b.is_finite() && b > 0.0 && (1e-3..=1e3).contains(&b))
            {
                return Err(ctl("bias must be in [0.001, 1000]"));
            }
            if let Some(c) = a.corner_angle_deg
                && !(c.is_finite() && (0.0..=180.0).contains(&c))
            {
                return Err(ctl("corner_angle_deg must be in [0, 180]"));
            }
            if let Some(m) = a.magnetism
                && !(m.is_finite() && (0.0..=100.0).contains(&m))
            {
                return Err(ctl("magnetism must be in [0, 100]"));
            }
            if let Some(w) = a.area_weight
                && !(w.is_finite() && (0.0..=1e6).contains(&w))
            {
                return Err(ctl("area_weight must be in [0, 1e6]"));
            }
        }
        if let Some(t) = o.fix_tolerance
            && !(t.is_finite() && t > 0.0)
        {
            return Err(bad("options.fix_tolerance must be finite and > 0"));
        }

        for (ri, r) in self.regions.iter().enumerate() {
            let rerr = |d: &str| FcError::InvalidRegion {
                region: ri,
                detail: d.to_string(),
            };
            if !(r.seed[0].is_finite() && r.seed[1].is_finite()) {
                return Err(rerr("seed must be finite"));
            }
            positive(r.max_size, "region max_size")?;
            positive(r.dx, "region dx")?;
            positive(r.dy, "region dy")?;
            if let Some(g) = r.growth
                && !(g.is_finite() && g >= 0.0)
            {
                return Err(rerr("growth must be finite and >= 0"));
            }
            if let Some(t) = r.rotation_deg
                && !t.is_finite()
            {
                return Err(rerr("rotation_deg must be finite"));
            }
            if let Some(o) = r.origin
                && !(o[0].is_finite() && o[1].is_finite())
            {
                return Err(rerr("origin must be finite"));
            }
            if let Some(b) = r.buffer
                && !(b.is_finite() && (0.05..=5.0).contains(&b))
            {
                return Err(rerr("buffer must be in [0.05, 5]"));
            }
            let cart = r.dx.is_some()
                || r.dy.is_some()
                || r.rotation_deg.is_some()
                || r.origin.is_some()
                || r.buffer.is_some();
            let tri = r.max_size.is_some();
            if let Some(m) = r.multipoint
                && !(m.is_finite() && (0.0..=1.0).contains(&m))
            {
                return Err(rerr("multipoint must be in [0, 1]"));
            }
            if r.multipoint.is_some() && r.kind != RegionType::Quad {
                return Err(rerr("multipoint applies to quad regions only"));
            }
            if let Some(t) = r.size_tolerance
                && !(t.is_finite() && (0.0..=10.0).contains(&t))
            {
                return Err(rerr("size_tolerance must be in [0, 10]"));
            }
            if r.size_tolerance.is_some() && r.kind != RegionType::Quad {
                return Err(rerr("size_tolerance applies to quad regions only"));
            }
            match r.kind {
                RegionType::Triangular => {
                    if cart || r.corners.is_some() {
                        return Err(rerr("triangular regions take only max_size and growth"));
                    }
                }
                RegionType::Cartesian => {
                    if r.dx.is_none() {
                        return Err(rerr("cartesian regions need dx"));
                    }
                    if tri || r.corners.is_some() {
                        return Err(rerr(
                            "cartesian regions take dx, dy, rotation_deg, origin, buffer, growth",
                        ));
                    }
                }
                RegionType::Quad => {
                    let _ = tri;
                    let grid = r.dx.is_some()
                        || r.rotation_deg.is_some()
                        || r.origin.is_some()
                        || r.buffer.is_some();
                    if grid || r.growth.is_some() {
                        return Err(rerr(
                            "quad regions take only corners, multipoint, size_tolerance,                              max_size and dy",
                        ));
                    }
                    if r.dy.is_some() && r.max_size.is_none() {
                        return Err(rerr("quad dy (secondary cell size) needs max_size"));
                    }
                    if let Some(c) = &r.corners {
                        if c.len() != 4 {
                            return Err(rerr("corners must list exactly 4 node ids"));
                        }
                        if c.iter().any(|n| !ids.contains(n)) {
                            return Err(rerr("corners reference an unknown node"));
                        }
                        if c.iter().collect::<BTreeSet<_>>().len() != 4 {
                            return Err(rerr("corners must be distinct"));
                        }
                    }
                }
                RegionType::Hole => {
                    if cart || tri || r.growth.is_some() || r.corners.is_some() {
                        return Err(rerr("hole regions take no parameters"));
                    }
                }
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn square(extra: &str) -> String {
        format!(
            r#"{{"schema":"face-centric-input/v0","options":{{"default_spacing":1.0}},
            "nodes":[{{"id":1,"x":0,"y":0}},{{"id":2,"x":4,"y":0}}],
            "arcs":[{{"id":1,"from":1,"to":2,"vertices":[[4,4],[0,4]]}}{extra}]}}"#
        )
    }

    #[test]
    fn parses_minimal() {
        let i = FaceCentricInput::from_json(&square("")).unwrap();
        assert_eq!(i.arcs.len(), 1);
        assert_eq!(i.options.default_region_type, RegionType::Triangular);
    }

    #[test]
    fn rejects_unknown_fields_and_bad_refs() {
        let e = FaceCentricInput::from_json(&square(r#",{"id":2,"from":1,"to":9}"#)).unwrap_err();
        assert!(matches!(e, FcError::UnknownNode { arc: 2, node: 9 }));
        let e = FaceCentricInput::from_json(&square(r#",{"id":1,"from":1,"to":2}"#)).unwrap_err();
        assert!(matches!(e, FcError::DuplicateId { what: "arc", .. }));
        let e = FaceCentricInput::from_json(
            r#"{"schema":"face-centric-input/v0","nodes":[],"arcs":[],"bogus":1}"#,
        )
        .unwrap_err();
        assert!(matches!(e, FcError::Json(_)));
        let e = FaceCentricInput::from_json(&square(r#",{"id":2,"from":1,"to":2,"bias":-1}"#))
            .unwrap_err();
        assert!(matches!(e, FcError::InvalidArcControl { arc: 2, .. }));
    }

    #[test]
    fn region_parameters_must_match_type() {
        let text = square("").replace(
            r#""arcs""#,
            r#""regions":[{"seed":[1,1],"type":"hole","dx":2}],"arcs""#,
        );
        let e = FaceCentricInput::from_json(&text).unwrap_err();
        assert!(matches!(e, FcError::InvalidRegion { region: 0, .. }));
    }
}
