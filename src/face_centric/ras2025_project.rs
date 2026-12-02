//! Read a native RAS2025 project's conceptual mesh (`/Geometry/Mesh
//! Topology` of a RAS2025 geometry `*.h5`) as a `face-centric-input/v0`
//! input, so `mesh --mode face_centric --conceptual <area>=<project.ras>`
//! writes the HEC-RAS 7.0.1 geometry directly, replacing HEC's
//! RAS2025-to-7.x conversion (`migrate exportmesh`).
//!
//! Layout (RAS2025 0.1.0.5048, read from files RAS2025 wrote; the inverse of
//! `examples/face_centric/ras2025/build_reference.py`):
//!
//! - `Nodes` (n, 2) float64; `Arc Connectivity` (a, 2) int32 node indexes;
//!   `Arc Internal Points` (k, 2) float64 with per-arc `Start`/`Count`
//!   attributes (interior vertices, start to end).
//! - `Arc Attributes` (a,): `ConstantSize`, `Count`, `Bias`,
//!   `ConstrainStretching` (0 default, 1 constrained, 2 floating),
//!   `DistanceStraightLine`, `AreaWeight`, `DiscretizeMagnetism`,
//!   `FollowExactly`, `SizeFunction` (0 constant size, 1 count and bias,
//!   3 unset), `LaplaceBC`, `ArcAngleLeft`, `ArcAngleRight`.
//! - `Control Points` (r, 2) float64, one inside each region, and `Control
//!   Point Attributes` (r,): `ConstantSize`, `SecondaryConstantSize`,
//!   `RotationDegrees`, `Recipe`, `StretchRate` (NaN: RAS2025's default),
//!   `SizeFunction`, `PatchType` (0 quad, 1 and 2 triangles, 3 Cartesian,
//!   4 empty, 5 OneD), `Multipoint`, `TINResolution`, `SizeTolerance`.
//! - Root attributes `Project Units` (`USC` or `SI`) and `Project
//!   Projection`.
//!
//! Every field maps to the input schema or is a typed error
//! ([`ReadError::Unsupported`]); nothing is dropped silently.

use super::input::{
    ArcRules, ArcSpec, ConstrainStretching, FaceCentricInput, NodeSpec, Options, RegionSpec,
    RegionType, SCHEMA_V0,
};
use crate::export::ExportError;
use crate::export::reader::{Hdf, Table};
use ras_commander_fast_hdf::hdf::metadata::MetadataValue;
use serde_json::{Value, json};
use std::fmt;
use std::path::{Path, PathBuf};

/// Schema of the `derivation` record of an input read from RAS2025.
pub const READ_SCHEMA: &str = "fast-mesh-ras2025-project/v1";

#[derive(Debug, Clone, PartialEq)]
pub enum ReadError {
    /// A file could not be read.
    Io { path: PathBuf, message: String },
    /// The file is not a RAS2025 geometry with a conceptual mesh, or a field
    /// is inconsistent.
    Input(String),
    /// A RAS2025 setting fast-mesh does not implement.
    Unsupported { field: String, detail: String },
}

impl fmt::Display for ReadError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Io { path, message } => write!(f, "{}: {message}", path.display()),
            Self::Input(s) => write!(f, "{s}"),
            Self::Unsupported { field, detail } => {
                write!(f, "unsupported RAS2025 setting {field}: {detail}")
            }
        }
    }
}

impl std::error::Error for ReadError {}

/// A conceptual mesh read from a RAS2025 project.
#[derive(Debug, Clone)]
pub struct Read {
    pub input: FaceCentricInput,
    /// The geometry file read.
    pub geometry: PathBuf,
    /// `US Customary` or `SI`, from `Project Units`.
    pub units: Option<String>,
    pub projection: Option<String>,
    pub provenance: Value,
}

const TOPO: &str = "Geometry/Mesh Topology";

/// The RAS2025 geometry a path names: a geometry `*.h5` itself, or a
/// project `*.ras` whose `Geometries` folder holds exactly one geometry.
pub fn resolve_geometry(path: &Path) -> Result<PathBuf, ReadError> {
    let io = |m: String| ReadError::Io {
        path: path.to_path_buf(),
        message: m,
    };
    let ext = path
        .extension()
        .map(|e| e.to_string_lossy().to_ascii_lowercase());
    match ext.as_deref() {
        Some("h5") => Ok(path.to_path_buf()),
        Some("ras") => {
            let dir = path
                .parent()
                .map_or_else(|| PathBuf::from("Geometries"), |d| d.join("Geometries"));
            let mut found: Vec<PathBuf> = std::fs::read_dir(&dir)
                .map_err(|e| io(format!("{}: {e}", dir.display())))?
                .filter_map(|e| e.ok().map(|e| e.path()))
                .filter(|p| p.extension().is_some_and(|x| x.eq_ignore_ascii_case("h5")))
                .collect();
            found.sort();
            match found.len() {
                1 => Ok(found.remove(0)),
                0 => Err(ReadError::Input(format!(
                    "{}: the project has no geometry (*.h5) in {}",
                    path.display(),
                    dir.display()
                ))),
                _ => Err(ReadError::Input(format!(
                    "{}: the project has {} geometries ({}); name the geometry file (*.h5) instead",
                    path.display(),
                    found.len(),
                    found
                        .iter()
                        .filter_map(|p| p.file_name().map(|n| n.to_string_lossy().into_owned()))
                        .collect::<Vec<_>>()
                        .join(", ")
                ))),
            }
        }
        _ => Err(ReadError::Input(format!(
            "{}: a RAS2025 source is a project (*.ras) or a geometry (*.h5)",
            path.display()
        ))),
    }
}

/// True when `path` names a RAS2025 project or geometry (by extension).
pub fn is_ras2025_path(path: &Path) -> bool {
    path.extension()
        .is_some_and(|e| e.eq_ignore_ascii_case("ras") || e.eq_ignore_ascii_case("h5"))
}

fn unsupported(field: &str, detail: String) -> ReadError {
    ReadError::Unsupported {
        field: field.into(),
        detail,
    }
}

/// Read the conceptual mesh of a RAS2025 project or geometry.
pub fn read(path: &Path) -> Result<Read, ReadError> {
    let geometry = resolve_geometry(path)?;
    let h5err = |e: ExportError| ReadError::Io {
        path: geometry.clone(),
        message: e.to_string(),
    };
    let f = Hdf::open(&geometry).map_err(h5err)?;
    if !f.exists(TOPO).map_err(h5err)? {
        return Err(ReadError::Input(format!(
            "{}: no {TOPO} (not a RAS2025 geometry with a conceptual mesh)",
            geometry.display()
        )));
    }
    let root_str = |name: &str| -> Option<String> {
        f.attr_str("/", name)
            .ok()
            .flatten()
            .map(|s| s.trim().to_string())
            .filter(|s| !s.is_empty())
    };
    let units = match root_str("Project Units").as_deref() {
        Some("USC") => Some("US Customary".to_string()),
        Some("SI") => Some("SI".to_string()),
        None => None,
        Some(other) => {
            return Err(unsupported(
                "Project Units",
                format!("{other:?} (expected USC or SI)"),
            ));
        }
    };
    let projection = root_str("Project Projection");
    let dataset = |name: &str| format!("{TOPO}/{name}");
    let tuples = |name: &str| -> Result<Vec<f64>, ReadError> {
        let data = f.numeric::<f64>(&dataset(name)).map_err(h5err)?;
        if data.shape.len() != 2 || data.shape[1] != 2 {
            if data.shape == [0] {
                return Ok(Vec::new());
            }
            return Err(ReadError::Input(format!(
                "{TOPO}/{name}: shape {:?}, expected [n, 2]",
                data.shape
            )));
        }
        Ok(data.values)
    };
    let nodes_xy = tuples("Nodes")?;
    let conn = f.read::<i32>(&dataset("Arc Connectivity")).map_err(h5err)?;
    // RAS2025 omits `Arc Internal Points` when no arc has interior vertices.
    let internal_path = dataset("Arc Internal Points");
    let (internal, starts, counts) = if f.exists(&internal_path).map_err(h5err)? {
        let attrs = f.dataset_attributes(&internal_path).map_err(h5err)?;
        let indices = |name: &str| -> Result<Vec<f64>, ReadError> {
            let value = attrs.iter().find(|a| a.name == name).map(|a| &a.value);
            match value {
                Some(MetadataValue::Float(v)) => Ok(v.clone()),
                Some(MetadataValue::Signed(v)) => Ok(v.iter().map(|&n| n as f64).collect()),
                Some(MetadataValue::Unsigned(v)) => Ok(v.iter().map(|&n| n as f64).collect()),
                _ => Err(ReadError::Input(format!(
                    "{internal_path}: expected numeric {name} attribute"
                ))),
            }
        };
        (
            tuples("Arc Internal Points")?,
            indices("Start")?,
            indices("Count")?,
        )
    } else {
        let n = conn.len() / 2;
        (Vec::new(), vec![0.0; n], vec![0.0; n])
    };
    let arc_attr = f.compound(&dataset("Arc Attributes")).map_err(h5err)?;
    let cps = tuples("Control Points")?;
    let cp_attr = f
        .compound(&dataset("Control Point Attributes"))
        .map_err(h5err)?;
    let mut globals = serde_json::Map::new();
    for k in [
        "TopoGlobal_ConstantSize",
        "TopoGlobal_Multipoint",
        "TopoGlobal_RotationDegrees",
        "TopoGlobal_SecondaryConstantSize",
        "TopoGlobal_SizeTolerance",
        "TopoGlobal_StretchRate",
        "TopoGlobal_TINResolution",
    ] {
        if let Some(v) = f.attr_f64s(TOPO, k).map_err(h5err)?
            && let Some(&x) = v.first()
        {
            // Globals are defaults for blank region/arc fields; every
            // RAS2025 file read so far stores 0. A non-zero global could
            // change blank fields, so it is refused rather than ignored.
            if x != 0.0 && !x.is_nan() {
                return Err(unsupported(k, format!("{x} (only 0 is implemented)")));
            }
            globals.insert(k.into(), json!(x));
        }
    }

    let n_nodes = nodes_xy.len() / 2;
    let n_arcs = conn.len() / 2;
    if !conn.len().is_multiple_of(2) || starts.len() != n_arcs || counts.len() != n_arcs {
        return Err(ReadError::Input(format!(
            "{TOPO}: {n_arcs} arcs but {} Start and {} Count values",
            starts.len(),
            counts.len()
        )));
    }
    let nodes: Vec<NodeSpec> = (0..n_nodes)
        .map(|i| NodeSpec {
            id: i as u32 + 1,
            x: nodes_xy[2 * i],
            y: nodes_xy[2 * i + 1],
        })
        .collect();
    let num = |t: &Table, row: usize, k: &str| -> Result<f64, ReadError> {
        t.num(row, k)
            .ok_or_else(|| ReadError::Input(format!("{TOPO}: field {k:?} missing")))
    };
    let mut arcs = Vec::with_capacity(n_arcs);
    let n_pts = internal.len() / 2;
    for a in 0..n_arcs {
        let (from, to) = (conn[2 * a], conn[2 * a + 1]);
        if from < 0 || to < 0 || from as usize >= n_nodes || to as usize >= n_nodes {
            return Err(ReadError::Input(format!(
                "{TOPO}: arc {a} references node {from} or {to} (of {n_nodes})"
            )));
        }
        let (s, c) = (starts[a] as usize, counts[a] as usize);
        if s + c > n_pts {
            return Err(ReadError::Input(format!(
                "{TOPO}: arc {a} internal points {s}..{} beyond {n_pts}",
                s + c
            )));
        }
        let vertices: Vec<[f64; 2]> = (s..s + c)
            .map(|k| [internal[2 * k], internal[2 * k + 1]])
            .collect();
        let size_fn = num(&arc_attr, a, "SizeFunction")? as i64;
        let (spacing, count) = match size_fn {
            0 => (Some(num(&arc_attr, a, "ConstantSize")?), None),
            1 => (None, Some(num(&arc_attr, a, "Count")? as u32)),
            3 => (None, None),
            other => {
                return Err(unsupported(
                    "Arc Attributes.SizeFunction",
                    format!("arc {a}: {other} (implemented: 0 constant size, 1 count, 3 unset)"),
                ));
            }
        };
        for k in ["LaplaceBC", "ArcAngleLeft", "ArcAngleRight"] {
            let v = num(&arc_attr, a, k)?;
            if v != 0.0 {
                return Err(unsupported(
                    &format!("Arc Attributes.{k}"),
                    format!("arc {a}: {v} (only 0 is implemented)"),
                ));
            }
        }
        let bias = num(&arc_attr, a, "Bias")?;
        let constrain = match num(&arc_attr, a, "ConstrainStretching")? as i64 {
            0 => ConstrainStretching::Default,
            1 => ConstrainStretching::Constrained,
            2 => ConstrainStretching::Floating,
            other => {
                return Err(unsupported(
                    "Arc Attributes.ConstrainStretching",
                    format!("arc {a}: {other}"),
                ));
            }
        };
        arcs.push(ArcSpec {
            id: a as u32 + 1,
            from: from as u32 + 1,
            to: to as u32 + 1,
            vertices,
            spacing,
            count,
            bias: (bias != 1.0).then_some(bias),
            corner_angle_deg: None,
            follow_exactly: Some(num(&arc_attr, a, "FollowExactly")? != 0.0),
            constrain_stretching: Some(constrain),
            distance_straight_line: Some(num(&arc_attr, a, "DistanceStraightLine")? != 0.0),
            magnetism: Some(num(&arc_attr, a, "DiscretizeMagnetism")?),
            area_weight: Some(num(&arc_attr, a, "AreaWeight")?),
        });
    }

    let n_regions = cps.len() / 2;
    let mut regions = Vec::with_capacity(n_regions);
    let mut recipes: Vec<String> = Vec::new();
    // Quad regions take their stretch rate from `options.growth`.
    let mut quad_growth: Option<f64> = None;
    for r in 0..n_regions {
        let patch = num(&cp_attr, r, "PatchType")? as i64;
        let kind = match patch {
            0 => RegionType::Quad,
            1 | 2 => RegionType::Triangular,
            3 => RegionType::Cartesian,
            4 => RegionType::Hole,
            other => {
                return Err(unsupported(
                    "Control Point Attributes.PatchType",
                    format!(
                        "region {r}: {other} (5 is OneD; implemented: quad, triangles, Cartesian, empty)"
                    ),
                ));
            }
        };
        if num(&cp_attr, r, "SizeFunction")? != 0.0 {
            return Err(unsupported(
                "Control Point Attributes.SizeFunction",
                format!("region {r}: only 0 (constant) is implemented"),
            ));
        }
        let tin = num(&cp_attr, r, "TINResolution")?;
        if kind == RegionType::Quad && tin != 1.0 {
            return Err(unsupported(
                "Control Point Attributes.TINResolution",
                format!("region {r}: {tin} (only 1 is implemented)"),
            ));
        }
        let size = num(&cp_attr, r, "ConstantSize")?;
        let size = (size.is_finite() && size > 0.0).then_some(size);
        let secondary = num(&cp_attr, r, "SecondaryConstantSize")?;
        let secondary = (secondary.is_finite() && secondary > 0.0).then_some(secondary);
        let stretch = num(&cp_attr, r, "StretchRate")?;
        // NaN is RAS2025's "unset": 0.3 for triangles, 0 otherwise.
        let growth = if stretch.is_nan() || stretch < 0.0 {
            if kind == RegionType::Triangular {
                0.3
            } else {
                0.0
            }
        } else {
            stretch
        };
        let recipe = cp_attr
            .str(r, "Recipe")
            .unwrap_or_default()
            .trim()
            .to_string();
        if kind != RegionType::Hole {
            recipes.push(recipe);
        }
        let rotation = num(&cp_attr, r, "RotationDegrees")?;
        let spec = RegionSpec {
            name: Some(format!("region {}", r + 1)),
            seed: [cps[2 * r], cps[2 * r + 1]],
            kind,
            max_size: match kind {
                RegionType::Triangular | RegionType::Quad => size,
                _ => None,
            },
            growth: matches!(kind, RegionType::Triangular | RegionType::Cartesian)
                .then_some(growth),
            dx: (kind == RegionType::Cartesian).then_some(size).flatten(),
            dy: match kind {
                RegionType::Cartesian => secondary.or(size),
                // A quad's secondary size only when it differs (and a primary exists).
                RegionType::Quad => secondary.filter(|&s| size.is_some() && Some(s) != size),
                _ => None,
            },
            rotation_deg: (kind == RegionType::Cartesian && rotation != 0.0).then_some(rotation),
            origin: None,
            buffer: None,
            corners: None,
            multipoint: (kind == RegionType::Quad)
                .then(|| num(&cp_attr, r, "Multipoint"))
                .transpose()?,
            size_tolerance: (kind == RegionType::Quad)
                .then(|| num(&cp_attr, r, "SizeTolerance"))
                .transpose()?,
        };
        if kind == RegionType::Quad {
            match quad_growth {
                None => quad_growth = Some(growth),
                Some(g) if g.to_bits() != growth.to_bits() => {
                    return Err(unsupported(
                        "Control Point Attributes.StretchRate",
                        format!(
                            "quad regions with different stretch rates ({g} and {growth}); one quad stretch rate per input is implemented"
                        ),
                    ));
                }
                _ => {}
            }
        }
        if kind == RegionType::Cartesian && spec.dx.is_none() {
            return Err(ReadError::Input(format!(
                "region {r}: a Cartesian region without a cell size"
            )));
        }
        regions.push(spec);
    }
    // One recipe for the whole input: RAS2025 stores one per region.
    let recipe = recipes.first().cloned().unwrap_or_default();
    if let Some(other) = recipes.iter().find(|r| **r != recipe) {
        return Err(unsupported(
            "Control Point Attributes.Recipe",
            format!(
                "regions have different recipes ({recipe:?} and {other:?}); one recipe per input is implemented"
            ),
        ));
    }
    let name = geometry
        .file_stem()
        .map(|s| s.to_string_lossy().into_owned());
    let provenance = json!({
        "schema": READ_SCHEMA,
        "source": "native RAS2025 project",
        "geometry": geometry.display().to_string(),
        "project": path.display().to_string(),
        "units": units,
        "projection_present": projection.is_some(),
        "nodes": n_nodes, "arcs": n_arcs, "regions": n_regions,
        "recipe": recipe,
        "globals": globals,
    });
    let options = Options {
        recipe: recipe.clone(),
        arc_rules: ArcRules::Ras2025,
        growth: quad_growth.unwrap_or(Options::default().growth),
        ..Options::default()
    };
    let input = FaceCentricInput {
        schema: SCHEMA_V0.into(),
        name,
        units: units.clone(),
        options,
        nodes,
        arcs,
        regions,
        derivation: Some(provenance.clone()),
    };
    input
        .validate()
        .map_err(|e| ReadError::Input(format!("{}: {e}", geometry.display())))?;
    Ok(Read {
        input,
        geometry,
        units,
        projection,
        provenance,
    })
}
