//! End-to-end `mesh` pipeline: HEC-RAS project geometry in, a meshed project
//! copy out.
//!
//! 1. Read the plain-text geometry (`.g##`): perimeter, seeds, settings and
//!    breaklines come from it. Refinement regions and structure centerlines,
//!    which HEC-RAS 7.x stores only in the geometry HDF, come from the source
//!    `.g##.hdf` ([`lines`]); without one (or without the `hdf5` feature) only
//!    the text breaklines are enforced, with a warning.
//! 2. Mesh each selected 2D area: `legacy_701` from generated or stored seeds
//!    with the enforced lines (breakline parts, refinement-region boundaries,
//!    structure centerlines, as `legacy-compare` builds them), or
//!    `face_centric` from a conceptual-mesh JSON.
//! 3. Validate; refuse to write when the validator reports errors, unless forced.
//! 4. Write a HEC-RAS 7.x geometry HDF (replace mode on a copy of the source
//!    `.g##.hdf`, or standalone) and the matching `.g##` text: seed points are
//!    the mesh's cell centers. Both carry the same lock ([`MeshRequest::lock`]):
//!    HEC-RAS keeps the mesh of a locked area and rebuilds an unlocked one from
//!    its seeds. Mesh-generation settings are left as they are.
//! 5. Write a JSON run manifest (input/output hashes, settings, versions, mesh
//!    statistics, validation summary).
//!
//! Inputs are only read. Everything is written to a staging location first and
//! moved into place only after it has been read back and verified.

pub mod cli;
pub mod fsx;
pub mod lines;
pub mod prof;
pub mod projection;
pub mod publish;
pub mod repair;
pub mod text;

use crate::export::{AreaExport, AreaSettings, dss_now};
use crate::face_centric::coverage::{
    Farthest, LINE_DROPPED, LINE_LOST, LINE_MOVED, LINE_STRAIGHTENED, MOVED_FRACTION, TINY_FACES,
};
use crate::face_centric::fix::rounded;
use crate::face_centric::from701::ArcLines;
use crate::face_centric::quality::{Narrow, narrow_cells};
use crate::face_centric::{self, FaceCentricInput};
use crate::geom::{self, Point};
use crate::gtext::{self, GeometryText, TextArea};
use crate::legacy::{self, LegacyOptions, seeds};
use crate::settings::{LegacyMeshSettings, Setting};
use crate::topology::MeshTopology;
use crate::validate::{self, Severity, ValidationOptions};
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fmt;
use std::path::{Path, PathBuf};
use std::sync::Arc;

/// Typed pipeline failures. The CLI maps these to exit status 2.
#[derive(Debug, Clone, PartialEq)]
pub enum PipelineError {
    Usage(String),
    Io {
        path: PathBuf,
        message: String,
    },
    /// Geometry text could not be read or edited.
    Text(String),
    Settings {
        area: String,
        message: String,
    },
    Seeds {
        area: String,
        message: String,
    },
    Mesh {
        area: String,
        message: String,
    },
    /// The validator found errors and `force` was not given.
    Validation {
        summary: String,
    },
    Unsupported(String),
    Input(String),
    Export(String),
    /// A written output did not read back as intended.
    Verify(String),
    Internal(String),
}

impl fmt::Display for PipelineError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Usage(s) => write!(f, "usage: {s}"),
            Self::Io { path, message } => write!(f, "{}: {message}", path.display()),
            Self::Text(s) => write!(f, "geometry text: {s}"),
            Self::Settings { area, message } => write!(f, "area {area:?} settings: {message}"),
            Self::Seeds { area, message } => write!(f, "area {area:?} seed generation: {message}"),
            Self::Mesh { area, message } => write!(f, "area {area:?} meshing: {message}"),
            Self::Validation { summary } => write!(
                f,
                "validation failed, nothing written (pass --force to write anyway): {summary}"
            ),
            Self::Unsupported(s) => write!(f, "unsupported: {s}"),
            Self::Input(s) => write!(f, "input: {s}"),
            Self::Export(s) => write!(f, "HDF export: {s}"),
            Self::Verify(s) => write!(f, "verification failed: {s}"),
            Self::Internal(s) => write!(f, "internal error: {s}"),
        }
    }
}

impl std::error::Error for PipelineError {}

impl From<crate::export::ExportError> for PipelineError {
    fn from(e: crate::export::ExportError) -> Self {
        match e {
            crate::export::ExportError::Verify(s) => Self::Verify(s),
            other => Self::Export(other.to_string()),
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Mode {
    Legacy701,
    FaceCentric,
}

impl Mode {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Legacy701 => "legacy_701",
            Self::FaceCentric => "face_centric",
        }
    }
}

/// Selects a mesher and its output equivalence contract.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Profile {
    Hec701Exact,
    Hec702Exact,
    Ras2025Exact,
    Hec701Fast,
    Ras2025Fast,
    Rascmdr7x,
}

impl Profile {
    pub const ALL: [Self; 6] = [
        Self::Hec701Exact,
        Self::Hec702Exact,
        Self::Ras2025Exact,
        Self::Hec701Fast,
        Self::Ras2025Fast,
        Self::Rascmdr7x,
    ];

    pub fn as_str(self) -> &'static str {
        match self {
            Self::Hec701Exact => "hec701-exact",
            Self::Hec702Exact => "hec702-exact",
            Self::Ras2025Exact => "ras2025-exact",
            Self::Hec701Fast => "hec701-fast",
            Self::Ras2025Fast => "ras2025-fast",
            Self::Rascmdr7x => "rascmdr-7x",
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            Self::Hec701Exact => "Official equivalent: HEC-RAS 7.0.1",
            Self::Hec702Exact => "Official equivalent: HEC-RAS 7.0.2",
            Self::Ras2025Exact => "Official equivalent: RAS2025 (build 0.1.0.5048)",
            Self::Hec701Fast => "Fast, 7.0.1 type (not official-equivalent)",
            Self::Ras2025Fast => "Fast, RAS2025 type (not official-equivalent)",
            Self::Rascmdr7x => "RAS2025-type mesh for HEC-RAS 7.x, not an official equivalent",
        }
    }

    pub fn mode(self) -> Mode {
        match self {
            Self::Hec701Exact | Self::Hec702Exact | Self::Hec701Fast => Mode::Legacy701,
            Self::Ras2025Exact | Self::Ras2025Fast | Self::Rascmdr7x => Mode::FaceCentric,
        }
    }

    pub fn is_hec_legacy_exact(self) -> bool {
        matches!(self, Self::Hec701Exact | Self::Hec702Exact)
    }

    pub fn target_file_version(self) -> &'static str {
        match self {
            Self::Hec702Exact => crate::export::TARGET_FILE_VERSION_702,
            _ => crate::export::TARGET_FILE_VERSION,
        }
    }

    /// Only the exact profiles can claim equivalence; `rascmdr-7x` never does.
    pub fn official_equivalent(self) -> bool {
        matches!(
            self,
            Self::Hec701Exact | Self::Hec702Exact | Self::Ras2025Exact
        )
    }

    pub fn available(self) -> bool {
        self.official_equivalent() || self == Self::Rascmdr7x
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SeedSource {
    /// RAS Mapper-style seed generation from the perimeter and settings.
    Generated,
    /// The `Storage Area 2D Points=` stored in the geometry text.
    Stored,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum HdfMode {
    /// Replace when a source geometry HDF exists, otherwise standalone.
    Auto,
    Replace,
    Standalone,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Units {
    UsCustomary,
    Si,
}

#[derive(Debug, Clone, PartialEq)]
pub enum Output {
    /// Copy the whole project folder to this new directory and mesh the copy.
    ProjectCopy(PathBuf),
    /// Write the geometry text and HDF to these new paths.
    Paths { geom: PathBuf, hdf: PathBuf },
    /// Write only the standalone mesh HDF (no `.g##` text copy) for downstream
    /// cold-chain geometry compilation.
    HdfOnly { hdf: PathBuf },
    /// Mesh and validate only; write nothing.
    DryRun,
}

/// One conceptual-mesh input for `face_centric`: for a named area, or for the
/// only selected area.
#[derive(Debug, Clone, PartialEq)]
pub struct Conceptual {
    pub area: Option<String>,
    pub path: PathBuf,
}

#[derive(Debug, Clone)]
pub struct MeshRequest {
    pub geometry: PathBuf,
    /// Source geometry HDF; default `<geometry>.hdf` when it exists.
    pub source_hdf: Option<PathBuf>,
    /// Areas to mesh; empty = every 2D area in the text.
    pub areas: Vec<String>,
    pub mode: Mode,
    /// Explicit profile; when omitted, the exact profile for `mode` is used.
    pub profile: Option<Profile>,
    pub seeds: SeedSource,
    pub conceptual: Vec<Conceptual>,
    /// `--region-type` for areas whose conceptual mesh is derived from the 7.x
    /// geometry (`face_centric` without `--conceptual` for the area). `None`
    /// is the default, `triangle_paver` ([`face_centric::from701`]).
    pub region_type: Option<String>,
    /// `--tags <file>` (`rascmdr-7x` only): the mesh-tag sidecar. Default:
    /// `<geometry>.fastmesh.json` next to the geometry when it exists.
    pub tags: Option<PathBuf>,
    /// `--create-area`: a named `--conceptual <area>=…` input whose area is not
    /// in the geometry text creates that 2D area (a block with HEC-RAS 7.0.1's
    /// default keys) instead of failing. Without it a missing area is an error.
    pub create_areas: bool,
    /// Magnetize facepoints onto the enforced lines (HEC-RAS 7.0.1 rule). On by
    /// default for stored and generated seeds.
    pub enforce_breaklines: bool,
    /// Seed-generation rules for generated seeds.
    pub seed_rules: seeds::SeedRules,
    /// Opt-in repair stage (`--repair`, `legacy_701` only): RAS Commander's
    /// seed and perimeter repairs ([`repair`]). `None` keeps the default:
    /// mesh once and refuse on errors.
    pub repair: Option<repair::RepairOptions>,
    /// Whose mesh to build (`--numbering`): `Ras.exe` compiling the area from
    /// the written text (default, what HEC-RAS 7.0.1 rebuilds), or RAS
    /// Mapper's in-memory mesh as `GeomMesh.generate` saves it. They differ in
    /// numbering (x87 against double arithmetic up to 5500 cells) and, with
    /// `--repair`, in the seeds meshed (text-rounded against in-memory).
    pub numbering: legacy::TargetHost,
    /// Write even when validation reports errors.
    pub force: bool,
    /// `--lock` or `--no-lock`: lock or unlock every meshed area (text
    /// `2D Locked=` and HDF `Attributes.Locked`). `None`, the default: a
    /// `legacy_701` area keeps the lock its geometry text has, as HEC-RAS and
    /// `ras-preprocess` do; a `face_centric` area is locked, because HEC-RAS
    /// cannot rebuild its mesh from the seeds.
    pub lock: Option<bool>,
    pub hdf_mode: HdfMode,
    /// `--si`/`--us`. The pipeline resolves the units once with
    /// [`resolve_units`] (this override, else the owning project; in replace
    /// mode the source HDF's) and meshes with the result; [`mesh_geometry`]
    /// itself treats `None` as US Customary.
    pub units: Option<Units>,
    pub output: Output,
    /// Replace existing output files (`Output::Paths` and `Output::HdfOnly`).
    pub overwrite: bool,
    pub manifest: Option<PathBuf>,
    /// Optional explicit DSS timestamp (`ddMmmyyyy HH:MM:SS`) written to each
    /// area's HDF `Data Date` (and `.g##` `PointsPerimeterTime` when writing
    /// geometry text). When `None`, stored seeds default to the area's
    /// `Storage Area 2D PointsPerimeterTime` (preserving `ExistsAndIsCurrent`),
    /// and generated/repaired meshes stamp a fresh UTC DSS timestamp into both
    /// the `.g##` text and HDF.
    pub data_date: Option<String>,
    /// The command line, recorded in the manifest.
    pub command: Vec<String>,
}

impl MeshRequest {
    pub fn new(geometry: impl Into<PathBuf>, output: Output) -> Self {
        Self {
            geometry: geometry.into(),
            source_hdf: None,
            areas: Vec::new(),
            mode: Mode::Legacy701,
            profile: None,
            seeds: SeedSource::Generated,
            conceptual: Vec::new(),
            region_type: None,
            tags: None,
            create_areas: false,
            enforce_breaklines: true,
            seed_rules: seeds::SeedRules::default(),
            repair: None,
            numbering: legacy::TargetHost::RasExe,
            force: false,
            lock: None,
            hdf_mode: HdfMode::Auto,
            units: None,
            output,
            overwrite: false,
            manifest: None,
            data_date: None,
            command: Vec::new(),
        }
    }
    pub fn resolved_profile(&self) -> Profile {
        self.profile.unwrap_or(match self.mode {
            Mode::Legacy701 => Profile::Hec701Exact,
            Mode::FaceCentric => Profile::Ras2025Exact,
        })
    }

    fn incompatible_controls(&self) -> Vec<(&'static str, &'static str)> {
        let mut controls = Vec::new();
        match self.resolved_profile() {
            Profile::Hec701Exact | Profile::Hec702Exact => {
                if self.seed_rules == seeds::SeedRules::V6Fit {
                    controls.push(("--seed-rules v6fit", "non-hec-seed-rules"));
                }
                if !self.enforce_breaklines {
                    controls.push(("--no-enforce-breaklines", "breakline-enforcement-disabled"));
                }
                if self.region_type.is_some() {
                    controls.push(("--region-type", "face-centric-controls-in-legacy"));
                }
            }
            Profile::Ras2025Exact | Profile::Rascmdr7x
                if self.repair.is_some() || !self.enforce_breaklines =>
            {
                controls.push((
                    "--repair (including its budget options) or --no-enforce-breaklines",
                    "legacy-controls-in-face-centric",
                ));
            }
            _ => {}
        }
        if self.resolved_profile().official_equivalent() && self.force {
            controls.push(("--force", "validation-override"));
        }
        controls
    }

    fn equivalence_reasons(&self) -> Vec<&'static str> {
        self.incompatible_controls()
            .into_iter()
            .map(|(_, reason)| reason)
            .collect()
    }

    pub(crate) fn check_profile(&self) -> Result<(), PipelineError> {
        if let Some(date) = &self.data_date
            && !crate::export::valid_data_date(Some(date))
        {
            return Err(PipelineError::Usage(format!(
                "--data-date {date:?} is not a DSS timestamp (ddMmmyyyy HH:MM:SS)"
            )));
        }
        let profile = self.resolved_profile();
        if !profile.available() {
            return Err(PipelineError::Unsupported(format!(
                "profile {} is not implemented",
                profile.as_str()
            )));
        }
        if self.tags.is_some() && profile != Profile::Rascmdr7x {
            return Err(PipelineError::Usage(
                "--tags applies to --profile rascmdr-7x (mesh tags are read only by that profile)"
                    .into(),
            ));
        }
        if profile == Profile::Rascmdr7x && !self.conceptual.is_empty() {
            return Err(PipelineError::Usage(
                "--profile rascmdr-7x derives from 7.x geometry and does not accept --conceptual"
                    .into(),
            ));
        }
        if profile.mode() != self.mode {
            return Err(PipelineError::Unsupported(format!(
                "profile {} requires mode {}",
                profile.as_str(),
                profile.mode().as_str()
            )));
        }
        if self.profile.is_some() {
            let controls: Vec<_> = self
                .incompatible_controls()
                .into_iter()
                .map(|(flag, _)| flag)
                .collect();
            if !controls.is_empty() {
                return Err(PipelineError::Usage(format!(
                    "--profile {} does not support {}",
                    profile.as_str(),
                    controls.join(", ")
                )));
            }
        }
        Ok(())
    }
}

/// One meshed area, ready to write.
#[derive(Debug, Clone)]
pub struct MeshedArea {
    pub export: AreaExport,
    pub text_edit: text::AreaTextEdit,
    pub validation: validate::Report,
    /// Precomputed HEC-RAS HDF layout tables shared between `validate` and the
    /// HDF writer when `table_layout::derive_with` succeeded with closed interior
    /// fans (`validate::validate_with_layout`). `None` falls back to deriving
    /// in the writer.
    pub tables: Option<Arc<crate::table_layout::LayoutTables>>,
    /// Manifest section for this area.
    pub info: Value,
    pub equivalence_reasons: Vec<&'static str>,
    /// Replace the shared `Polygon Points` row too (the perimeter changed).
    pub perimeter_changed: bool,
    /// Copied into the manifest's `warnings` and printed.
    pub warnings: Vec<String>,
    /// The conceptual-mesh JSON this area was meshed from and the SHA-256 of
    /// the bytes that were read (`face_centric`), re-checked before publishing.
    pub conceptual_input: Option<(PathBuf, String)>,
    /// The conceptual mesh derived from the 7.x geometry (`face_centric`
    /// without a JSON input), written next to the manifest for audit.
    pub derived_conceptual: Option<DerivedConceptual>,
    /// A new 2D area (a further part of a split face_centric mesh), added to
    /// the geometry text and HDF rather than replacing an existing area.
    pub added: bool,
}

/// A derived conceptual-mesh JSON (a `face-centric-input/v0` file with its
/// `derivation` record) and where it goes.
#[derive(Debug, Clone)]
pub struct DerivedConceptual {
    /// File name, written next to the manifest.
    pub file_name: String,
    pub bytes: Vec<u8>,
    pub sha256: String,
}

/// Where an area's conceptual mesh comes from.
enum ConceptualSource<'a> {
    Json(&'a Path),
    Derived(Box<face_centric::from701::Traced>),
    /// A native RAS2025 project (`*.ras`) or geometry (`*.h5`).
    Ras2025(&'a Path),
}

/// True when a `--conceptual` path names a RAS2025 project or geometry.
fn is_ras2025(path: &Path) -> bool {
    path.extension()
        .is_some_and(|e| e.eq_ignore_ascii_case("ras") || e.eq_ignore_ascii_case("h5"))
}

/// `Storage Area Mannings=` of a 2D area created with `--create-area`
/// (HEC-RAS 7.0.1's default for a new 2D flow area).
pub const NEW_AREA_MANNINGS: f64 = 0.06;

/// File-name-safe form of an area name.
fn slug(name: &str) -> String {
    let s: String = name
        .trim()
        .chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() || c == '-' || c == '_' {
                c
            } else {
                '_'
            }
        })
        .collect();
    if s.is_empty() { "area".into() } else { s }
}

/// Read a RAS2025 project's conceptual mesh for area `name`: the input, its
/// manifest record and the (file, SHA-256) re-checked before publishing.
#[cfg(feature = "hdf5")]
fn read_ras2025(
    name: &str,
    path: &Path,
    req: &MeshRequest,
) -> Result<(FaceCentricInput, Value, (PathBuf, String)), PipelineError> {
    use face_centric::ras2025_project::{self, ReadError};
    let r = ras2025_project::read(path).map_err(|e| match e {
        ReadError::Io { path, message } => PipelineError::Io { path, message },
        ReadError::Input(m) => PipelineError::Input(format!("area {name:?}: {m}")),
        ReadError::Unsupported { .. } => PipelineError::Unsupported(format!("area {name:?}: {e}")),
    })?;
    // The RAS2025 project's units must be the 7.x geometry's.
    if let (Some(u), Some(target)) = (r.units.as_deref(), req.units) {
        let want = match target {
            Units::Si => "SI",
            Units::UsCustomary => "US Customary",
        };
        if u != want {
            return Err(PipelineError::Input(format!(
                "area {name:?}: the RAS2025 project is in {u} but the 7.x geometry is in {want}"
            )));
        }
    }
    let sha = fsx::sha256_file(&r.geometry)?;
    let record = json!({
        "source": "native RAS2025 project",
        "project": path.display().to_string(),
        "geometry": r.geometry.display().to_string(),
        "geometry_sha256": &sha,
        "units": r.units,
        "schema": r.input.schema, "name": r.input.name,
        "reader": ras2025_project::READ_SCHEMA,
    });
    Ok((r.input, record, (r.geometry, sha)))
}

/// Without the `hdf5` feature a RAS2025 project cannot be read.
#[cfg(not(feature = "hdf5"))]
fn read_ras2025(
    name: &str,
    path: &Path,
    _req: &MeshRequest,
) -> Result<(FaceCentricInput, Value, (PathBuf, String)), PipelineError> {
    Err(PipelineError::Unsupported(format!(
        "area {name:?}: reading the RAS2025 project {} needs the hdf5 feature",
        path.display()
    )))
}

/// The first ten `items` and how many more there are.
fn listed(items: Vec<String>) -> String {
    let more = items.len().saturating_sub(10);
    let mut s = items[..items.len() - more].join("; ");
    if more > 0 {
        s += &format!("; and {more} more");
    }
    s
}

/// The lines that one cause concerns, as text: the source of a warning with
/// their number and of one validation finding for each.
struct LineReport {
    severity: Severity,
    code: &'static str,
    /// What is said of the lines, after their number.
    what: &'static str,
    lines: Vec<String>,
    /// Where the manifest area lists every line with all its values.
    list: &'static str,
}

impl LineReport {
    /// `None` when there is no line to report.
    fn warning(&self, area: &str) -> Option<String> {
        let (n, what, list) = (self.lines.len(), self.what, self.list);
        let lines = || listed(self.lines.clone());
        (n > 0).then(|| {
            format!(
                "area {area:?}: {n} {what}: {} (manifest areas[].{list})",
                lines()
            )
        })
    }
}

/// The line that a record names.
fn line_name(l: &Value) -> String {
    if let Some(line) = l["line"].as_str() {
        return line.into();
    }
    match l["arc"].as_u64() {
        Some(arc) => format!("arc {arc}"),
        None => {
            let feature = l["feature"].as_str().unwrap_or("line").replace('_', " ");
            format!("{feature} {}", l["name"])
        }
    }
}

fn near(l: &Value) -> String {
    match [0, 1].map(|i| l["near"][i].as_f64()) {
        [Some(x), Some(y)] => format!(" near ({x:.3}, {y:.3})"),
        _ => String::new(),
    }
}

/// A record of a line that is missing, whole or in part.
fn missing_line(l: &Value) -> String {
    let length = match (l["lost_length"].as_f64(), l["length"].as_f64()) {
        (Some(lost), Some(length)) => format!(", {} of {}", rounded(lost), rounded(length)),
        _ => String::new(),
    };
    let reason = l["reason"].as_str().unwrap_or("");
    format!("{}{length}{}: {reason}", line_name(l), near(l))
}

/// Records of lines that the mesh follows from some distance, the largest part
/// of a face length first.
fn moved_lines(mut records: Vec<&Value>) -> Vec<String> {
    let number = |l: &Value, key: &str| l[key].as_f64().unwrap_or(f64::NAN);
    let part = |l: &Value| number(l, "moved_by") / number(l, "face_length");
    records.sort_by(|a, b| part(b).total_cmp(&part(a)));
    let text = |l: &Value| {
        let into = l["merged_into"].as_str();
        let places = l["places"].as_u64().filter(|n| *n > 1);
        format!(
            "{}{}: {} away{}, {:.0}% of a face length of {}{}",
            line_name(l),
            into.map_or(String::new(), |m| format!(" (merged into {m})")),
            rounded(number(l, "moved_by")),
            near(l),
            100.0 * part(l),
            rounded(number(l, "face_length")),
            places.map_or(String::new(), |n| format!(", the farthest of {n} places"))
        )
    };
    records.into_iter().map(text).collect()
}

/// A record of [`tiny_faces`].
fn tiny_text(l: &Value) -> String {
    let names = l["lines"].as_array().into_iter().flatten();
    let names: Vec<&str> = names.filter_map(Value::as_str).collect();
    let number = |key: &str| rounded(l[key].as_f64().unwrap_or(f64::NAN));
    format!(
        "{}: {} cell(s), the narrowest {} wide{}, the shortest face {}",
        match names[..] {
            [] => "no line".into(),
            _ => names.join(" and "),
        },
        l["cells"],
        number("width"),
        near(l),
        number("shortest_face")
    )
}

/// What the mesh of one area does with its lines, one report per cause: errors,
/// then what is left out, where lines force `tiny` faces ([`tiny_faces`]), and
/// what is moved. `derivation` belongs to a derived conceptual mesh and
/// `removed` ([`removed_arcs`]) to a supplied one.
fn line_reports(
    derivation: Option<&Value>,
    removed: &[Value],
    tiny: &[Value],
    straightened: &[Value],
) -> Vec<LineReport> {
    let records = |key: &str| -> Vec<&Value> {
        let list = derivation.and_then(|d| d[key].as_array());
        list.into_iter().flatten().collect()
    };
    let is_merged = |l: &&Value| l["merged_into"].is_string();
    let (lost, dropped): (Vec<&Value>, Vec<&Value>) =
        (records("lost_lines").into_iter()).partition(|l| l["code"] != LINE_DROPPED);
    let (merged, moved): (Vec<&Value>, Vec<&Value>) =
        records("moved_lines").into_iter().partition(is_merged);
    let missing = |records: Vec<&Value>| records.into_iter().map(missing_line).collect();
    let report = |severity, code, what, lines, list| LineReport {
        severity,
        code,
        what,
        lines,
        list,
    };
    vec![
        report(
            Severity::Error,
            LINE_LOST,
            "line(s) are missing from the mesh, whole or in part, or cannot be checked",
            missing(lost),
            "derivation.lost_lines",
        ),
        report(
            Severity::Warning,
            LINE_DROPPED,
            "line(s) are left out by a rule, whole or in part",
            missing(dropped),
            "derivation.lost_lines",
        ),
        report(
            Severity::Warning,
            LINE_DROPPED,
            "line(s) of the conceptual mesh are left out by Fix Conceptual Mesh, whole or in part",
            missing(removed.iter().collect()),
            "removed_arcs",
        ),
        report(
            Severity::Warning,
            TINY_FACES,
            "group(s) of lines force faces shorter, or cells narrower, than 1% of the cell size; \
             narrowest first",
            tiny.iter().map(tiny_text).collect(),
            "tiny_faces",
        ),
        report(
            Severity::Warning,
            LINE_MOVED,
            "line(s) follow the line or perimeter that they are merged into; farthest first",
            moved_lines(merged),
            "derivation.moved_lines",
        ),
        report(
            Severity::Warning,
            LINE_MOVED,
            "line(s) are moved by Fix Conceptual Mesh or to the corner of another line; farthest \
             first",
            moved_lines(moved),
            "derivation.moved_lines",
        ),
        report(
            Severity::Warning,
            LINE_STRAIGHTENED,
            "line(s) are away from a face that is straight, because its bends would cross another \
             face; farthest first",
            moved_lines(straightened.iter().collect()),
            "straightened_lines",
        ),
    ]
}

/// Derive the conceptual mesh of a 7.x area ([`face_centric::from701`]) from
/// the settings `legacy_701` reads: the area's text, its breaklines and SA/2D
/// connection centerlines (HDF rows when they pair with the text) and its
/// refinement regions (source HDF).
fn derive_area(
    g: &GeometryText,
    a: &TextArea,
    req: &MeshRequest,
    (enforced, differences): (lines::AreaLines, Vec<Value>),
    src: &lines::SourceFeatures,
    tags: Option<&face_centric::tagmap::TagOptions>,
) -> Result<(face_centric::from701::Traced, Vec<String>), PipelineError> {
    use face_centric::from701::{self, AreaRegionType, DeriveError, DeriveOptions};
    let name = a.name.clone();
    let region_type = match req.region_type.as_deref() {
        None => AreaRegionType::default(),
        Some(s) => AreaRegionType::parse(s).map_err(|e| match e {
            DeriveError::Unsupported { .. } => {
                PipelineError::Unsupported(format!("--region-type {e}"))
            }
            other => PipelineError::Usage(format!("--region-type: {other}")),
        })?,
    };
    let perimeter = ccw_closed(&a.perimeter);
    let bls: Vec<&gtext::TextBreakline> = enforced.text_breaklines.iter().collect();
    let settings_err = |e: crate::settings::SettingsError| PipelineError::Settings {
        area: name.clone(),
        message: e.to_string(),
    };
    // Imported seeds leave no spacing (`Spacing dx` 0): size the regions from
    // the stored seeds instead, and say so in the derivation.
    let mut inferred = None;
    let mut settings = match LegacyMeshSettings::from_text(a, &bls, g.program_version.clone()) {
        Ok(s) => s,
        Err(crate::settings::SettingsError::MissingSpacing { .. }) => {
            let Some(h) = stored_seed_cell_size(a) else {
                return Err(settings_err(no_seed_spacing(a)));
            };
            let mut with_h = a.clone();
            let pg = with_h.point_generation.get_or_insert_with(Default::default);
            pg.spacing_dx = Some(h);
            pg.spacing_dy = Some(h);
            let mut s = LegacyMeshSettings::from_text(&with_h, &bls, g.program_version.clone())
                .map_err(settings_err)?;
            s.spacing_dx.source = crate::settings::Source::Inferred;
            s.spacing_dy.source = crate::settings::Source::Inferred;
            inferred = Some(h);
            s
        }
        Err(e) => return Err(settings_err(e)),
    };
    enforced.complete_settings(&mut settings);
    let mut ring = perimeter;
    ring.pop();
    let area = from701::Area701 {
        name: &name,
        perimeter: vec![ring],
        settings: &settings,
    };
    let opts = DeriveOptions {
        region_type,
        units: req.units.map(|u| u.hdf_name().to_string()),
        tags: tags.cloned(),
        ..DeriveOptions::default()
    };
    let mut traced = from701::derive_meshable_traced(&area, &opts).map_err(|e| match e {
        DeriveError::Tag(_) => PipelineError::Input(format!("area {name:?}: {e}")),
        DeriveError::Unsupported { .. } => {
            PipelineError::Unsupported(format!("area {name:?}: {e}"))
        }
        DeriveError::Input(m) => PipelineError::Input(format!("area {name:?}: {m}")),
        DeriveError::Topology(_) => PipelineError::Mesh {
            area: name.clone(),
            message: e.to_string(),
        },
    })?;
    let derived = &mut traced.derived;
    if let Some(h) = inferred
        && let Some(list) = derived.provenance["approximations"].as_array_mut()
    {
        list.insert(
            0,
            json!({
                "feature": "2D area",
                "name": name,
                "setting": "cell size",
                "detail": format!(
                    "no positive Spacing dx (imported seeds); region size {h} = sqrt(perimeter \
                     area / {} stored seeds), the mean stored cell as a square",
                    a.seeds.len()
                ),
            }),
        );
    }
    if !differences.is_empty() {
        derived.provenance["connection_differences"] = json!(differences);
    }
    // Connections of this area that never reached the derivation as drawn.
    let unreadable = lines::unreadable_connections(g, &name, src, &enforced.inputs.structures);
    if !unreadable.is_empty() {
        let mut lost = derived.provenance["lost_lines"]
            .as_array()
            .cloned()
            .unwrap_or_default();
        lost.extend(unreadable.into_iter().map(|(name, reason)| {
            json!({"code": LINE_LOST, "feature": "connection", "name": name, "reason": reason})
        }));
        derived.provenance["lost_lines"] = json!(lost);
    }
    // The manifest reads the input's copy of the provenance.
    derived.input.derivation = Some(derived.provenance.clone());
    let mut warnings: Vec<String> = enforced
        .warnings
        .iter()
        .map(|w| format!("area {name:?}: {w}"))
        .collect();
    if let Some(r) = &src.unavailable {
        warnings.push(format!(
            "area {name:?}: the source geometry HDF was not read ({r}); refinement regions are \
             not in the derived conceptual mesh"
        ));
    }
    let n_appr = derived.provenance["approximations"]
        .as_array()
        .map_or(0, Vec::len);
    if n_appr > 0 {
        warnings.push(format!(
            "area {name:?}: {n_appr} 7.x setting(s) have no RAS2025 equivalent and are approximated \
             (manifest areas[].derivation.approximations)"
        ));
    }
    Ok((traced, warnings))
}

/// The lines that `arc` stands for at its point `p`, or its own number.
fn names_at(lines: &ArcLines, arc: u32, p: Point) -> Vec<String> {
    let names: Vec<String> = lines.at(arc, p).map(String::from).collect();
    if names.is_empty() {
        return vec![format!("arc {arc}")];
    }
    names
}

/// Where faces are shorter than 1% of the cell size, or cells narrower: a record
/// for each group of lines that meet there, the narrowest first. Lines this close
/// to each other are merged, or joined by the fix, but not everywhere: some lines
/// beside another one that makes a detour are kept. `on_arcs` lists the
/// facepoints on the arcs of the mesh, and `lines` names the lines of the arcs.
fn tiny_faces(
    mesh: &MeshTopology,
    on_arcs: &[(Vec<u32>, Vec<u32>)],
    lines: &ArcLines,
    cell_size: f64,
) -> Vec<Value> {
    // Lines that are exactly 1% apart count, although their distance is rounded.
    let limit = face_centric::from701::SNAP_FRACTION * cell_size * (1.0 + 1e-6);
    let narrow = narrow_cells(mesh, limit);
    let mut names: HashMap<u32, Vec<String>> = (narrow.values())
        .flat_map(|n| n.ends.iter().chain([&n.facepoint]))
        .map(|&p| (p, Vec::new()))
        .collect();
    for (arcs, points) in on_arcs {
        for p in points {
            if let Some(names) = names.get_mut(p) {
                let at = mesh.facepoints[*p as usize];
                names.extend(arcs.iter().flat_map(|&arc| names_at(lines, arc, at)));
            }
        }
    }
    // By the lines there: the cells, the narrowest place, and the shortest face.
    let mut groups: BTreeMap<BTreeSet<&str>, (usize, &Narrow, f64)> = BTreeMap::new();
    for (&c, n) in &narrow {
        let at = n.ends.iter().chain([&n.facepoint]);
        let key = at.flat_map(|p| &names[p]).map(|name| {
            // The number of an arc of the perimeter says nothing here.
            let numbered = name.starts_with("perimeter arc ");
            if numbered { "the perimeter" } else { name }
        });
        let ring = mesh.ring_points(c);
        let next = ring.iter().cycle().skip(1);
        let faces = ring.iter().zip(next).map(|(a, b)| geom::distance(*a, *b));
        let g = (groups.entry(key.collect())).or_insert((0, n, f64::INFINITY));
        g.0 += 1;
        if n.width < g.1.width {
            g.1 = n;
        }
        g.2 = faces.fold(g.2, f64::min);
    }
    let mut groups: Vec<_> = groups.into_iter().collect();
    groups.sort_by(|(_, a), (_, b)| a.1.width.total_cmp(&b.1.width));
    (groups.into_iter())
        .map(|(names, (cells, n, face))| {
            json!({
                "code": TINY_FACES, "lines": names, "cells": cells, "width": n.width,
                "near": mesh.facepoints[n.facepoint as usize], "shortest_face": face,
            })
        })
        .collect()
}

/// Lines that the mesh leaves where a face is straight, because its bends would
/// cross another face: the farthest place of each. These are the supplied `lines`
/// that are too far from the faces that stand for them, wherever they run, and
/// whatever arc a face leaves by more than [`MOVED_FRACTION`] of its length.
fn straightened_lines(
    mesh: &MeshTopology,
    notes: &face_centric::Notes,
    lines: &ArcLines,
) -> Vec<Value> {
    let by_name = |places: Vec<(String, Farthest)>| {
        let mut farthest: BTreeMap<String, Farthest> = BTreeMap::new();
        for (name, place) in places {
            let f = (farthest.entry(name)).or_insert(Farthest { places: 0, ..place });
            let places = f.places + place.places;
            if place.distance > f.distance {
                *f = place;
            }
            f.places = places;
        }
        farthest
    };
    let ends = |a: u32, b: u32| (a.min(b), a.max(b));
    let mut on_arcs: HashMap<(u32, u32), Vec<u32>> = HashMap::new();
    for (arcs, points) in &notes.on_arcs {
        for w in points.windows(2) {
            on_arcs.entry(ends(w[0], w[1])).or_default().extend(arcs);
        }
    }
    let faces: Vec<(Vec<u32>, Vec<Point>)> = (mesh.faces.iter().enumerate())
        .filter_map(|(i, f)| Some((on_arcs.get(&ends(f.a, f.b))?.clone(), mesh.face_polyline(i))))
        .collect();
    let mut farthest = by_name(lines.off_faces(&faces));
    let mut of_arcs = Vec::new();
    for s in &notes.straightened {
        if s.distance > MOVED_FRACTION * s.face_length {
            let place = Farthest {
                distance: s.distance,
                at: s.at,
                face_length: s.face_length,
                places: 1,
            };
            let names = s.arcs.iter().flat_map(|&arc| names_at(lines, arc, s.at));
            of_arcs.extend(names.map(|name| (name, place)));
        }
    }
    for (name, f) in by_name(of_arcs) {
        farthest.entry(name).or_insert(f);
    }
    (farthest.into_iter())
        .map(|(name, f)| {
            json!({
                "code": LINE_STRAIGHTENED, "line": name, "moved_by": f.distance, "near": f.at,
                "face_length": f.face_length, "places": f.places,
            })
        })
        .collect()
}

/// What "Fix Conceptual Mesh" took out of a supplied conceptual mesh: the pieces
/// of each of `input`'s arcs, by reason.
fn removed_arcs(input: &FaceCentricInput, notes: &face_centric::Notes) -> Vec<Value> {
    use face_centric::tagmap::polyline_length;
    let nodes: HashMap<u32, Point> = input.nodes.iter().map(|n| (n.id, [n.x, n.y])).collect();
    let length = |arc: u32| {
        let a = input.arcs.iter().find(|a| a.id == arc)?;
        let ends = [a.from, a.to].map(|n| nodes.get(&n).copied());
        let mut line = vec![ends[0]?];
        line.extend(&a.vertices);
        line.push(ends[1]?);
        Some(polyline_length(&line))
    };
    let mut pieces: BTreeMap<(u32, &str), Vec<&[Point]>> = BTreeMap::new();
    for l in notes.left_out.iter().chain(&notes.hanging) {
        let reason = match l.reason.as_str() {
            "" => "it could not be kept",
            reason => reason,
        };
        pieces.entry((l.arc, reason)).or_default().push(&l.line);
    }
    (pieces.into_iter())
        .map(|((arc, reason), pieces)| {
            let of = |p: &&[Point]| polyline_length(p);
            let longest = pieces.iter().max_by(|a, b| of(a).total_cmp(&of(b)));
            json!({
                "code": LINE_DROPPED, "arc": arc, "length": length(arc),
                "lost_length": pieces.iter().map(of).sum::<f64>(),
                "near": longest.map(|p| p[p.len() / 2]), "reason": reason,
            })
        })
        .collect()
}

/// Why `hec701-exact` keeps `face_crossing` as a warning. HEC-RAS 7.0.1 has
/// no face-crossing check: its own mesh of regional-watershed Lower Red's stored seeds holds
/// faces that cross (1876703 crosses 1876425 and 1876734), and fast-mesh
/// reproduces them. The profile's claim is HEC's construction, whose own
/// checks are replayed, so it writes what HEC-RAS writes and reports the
/// crossings. Other profiles keep them as errors.
pub const HEC701_ACCEPTS_FACE_CROSSINGS: &str = concat!(
    "hec701-exact: HEC-RAS 7.0.1 performs no face-crossing check and writes meshes ",
    "whose faces cross (regional-watershed Lower Red); reported, not refused"
);

/// The layout hints a `legacy` mesh is written with. `hec702-exact` evaluates
/// ghost-cell centers with x87 extended-precision intermediates when HEC's
/// TIN arithmetic for the area is x87 (32-bit `Ras.exe` meshing in process);
/// every other case keeps the mesher's hints unchanged (binary64 ghost
/// centers).
pub(crate) fn profile_layout(
    profile: Profile,
    arithmetic: legacy::mesh_tin::TinArithmetic,
    layout: Option<crate::table_layout::LayoutHints>,
) -> Option<crate::table_layout::LayoutHints> {
    if profile != Profile::Hec702Exact || arithmetic != legacy::mesh_tin::TinArithmetic::X87Extended
    {
        return layout;
    }
    let mut hints = layout.unwrap_or_default();
    hints.ghost_center = crate::table_layout::GhostCenterRule::X87Ext64;
    Some(hints)
}

/// Validator findings a profile's reference accepts (kept as warnings, listed
/// under the manifest's `validation.accepted`).
pub(crate) fn apply_profile_rules(v: &mut validate::Report, profile: Profile) {
    if profile.is_hec_legacy_exact() {
        v.accept("face_crossing", HEC701_ACCEPTS_FACE_CROSSINGS);
    }
}

/// The typed error for generating seeds in an area without spacing.
fn no_seed_spacing(a: &TextArea) -> crate::settings::SettingsError {
    crate::settings::SettingsError::NoSeedSpacing {
        area: a.name.clone(),
        point_generation: a.point_generation.as_ref().map(|p| p.raw.clone()),
        stored_seeds: a.seeds.len(),
    }
}

/// Side of a square with the stored seeds' mean cell area (perimeter area
/// over stored seed count): what `Spacing dx` is for a square-lattice 7.x
/// mesh. `None` without stored seeds or a positive perimeter area.
fn stored_seed_cell_size(a: &TextArea) -> Option<f64> {
    let area = geom::signed_area(&a.perimeter).abs();
    let h = (area / a.seeds.len() as f64).sqrt();
    (!a.seeds.is_empty() && h.is_finite() && h > 0.0).then_some(h)
}

/// The mesh-tag sidecar for `rascmdr-7x` (`docs/mesh-tags.md`): `--tags`, else
/// `<geometry>.fastmesh.json` when it exists.
fn tag_sidecar_path(req: &MeshRequest) -> Option<PathBuf> {
    if req.resolved_profile() != Profile::Rascmdr7x {
        return None;
    }
    match &req.tags {
        Some(p) => Some(p.clone()),
        None => {
            let mut s = req.geometry.as_os_str().to_owned();
            s.push(".fastmesh.json");
            let p = PathBuf::from(s);
            p.is_file().then_some(p)
        }
    }
}

fn load_tags(path: Option<&Path>) -> Result<face_centric::tagmap::TagOptions, PipelineError> {
    use face_centric::tags;
    let Some(path) = path else {
        return Ok(face_centric::tagmap::TagOptions::default());
    };
    let raw = std::fs::read(path)
        .map_err(|e| PipelineError::Input(format!("sidecar-io: {}: {e}", path.display())))?;
    let sha = fsx::sha256_bytes(&raw);
    let text = String::from_utf8(raw)
        .map_err(|e| PipelineError::Input(format!("sidecar-io: {}: {e}", path.display())))?;
    let record = json!({"path": path.display().to_string(), "sha256": sha});
    let sc = tags::parse_sidecar(&text, record)
        .map_err(|e| PipelineError::Input(format!("mesh tag {e} ({})", path.display())))?;
    Ok(face_centric::tagmap::TagOptions { sidecar: Some(sc) })
}

/// Perimeter as a counter-clockwise ring with a closing duplicate, the way
/// HEC-RAS stores the area `Perimeter` dataset.
pub fn ccw_closed(per: &[Point]) -> Vec<Point> {
    let mut v = per.to_vec();
    if v.len() >= 2 && v.first() == v.last() {
        v.pop();
    }
    // HEC-RAS reverses the closed point list, so a reversed ring keeps its
    // first vertex (the `Perimeter` dataset HEC-RAS 7.0.1 writes).
    if geom::signed_area(&v) < 0.0 && v.len() > 1 {
        v[1..].reverse();
    }
    if let Some(&p) = v.first() {
        v.push(p);
    }
    v
}

fn text_f32(a: &TextArea, key: &str, dflt: f32) -> f32 {
    a.keys
        .get(key)
        .and_then(|v| gtext::parse_optional_f64(v).ok().flatten())
        .filter(|x| x.is_finite())
        .map_or(dflt, |x| x as f32)
}

fn text_flag(a: &TextArea, key: &str) -> bool {
    a.keys
        .get(key)
        .is_some_and(|v| v.trim().parse::<i64>().is_ok_and(|x| x != 0))
}

/// Whether an area is written locked, and what decided it (see
/// [`MeshRequest::lock`]).
fn resolve_lock(a: &TextArea, req: &MeshRequest) -> Result<(bool, &'static str), PipelineError> {
    if let Some(lock) = req.lock {
        return Ok((lock, "command line"));
    }
    let locked = authored_lock(a).map_err(|value| PipelineError::Settings {
        area: a.name.clone(),
        message: format!(
            "2D Locked={value} is not one of -1, 1, true (locked), 0, false (not locked), or \
             the area has lines that contradict each other; correct the geometry text, or pass \
             --lock or --no-lock"
        ),
    })?;
    Ok(if req.mode == Mode::FaceCentric {
        (true, "face_centric default")
    } else {
        (locked, "geometry text")
    })
}

/// The lock of the area's text (no key: not locked), or the value that is none.
fn authored_lock(a: &TextArea) -> Result<bool, &str> {
    a.keys.get("2D Locked").map_or(Ok(false), |value| {
        crate::export::parse_locked(value).ok_or(value)
    })
}

/// A `legacy_701` area that HEC-RAS would rebuild into another mesh.
fn rebuild_warning(a: &TextArea, req: &MeshRequest, locked: bool) -> Option<String> {
    // Before the lock followed the text, such a mesh was kept without asking.
    let rebuilt_differs = [
        (!req.enforce_breaklines, "--no-enforce-breaklines"),
        (
            req.numbering == legacy::TargetHost::RasMapper,
            "--numbering rasmapper",
        ),
    ];
    if req.lock.is_some() || locked {
        return None;
    }
    let (_, flag) = rebuilt_differs.iter().find(|(on, _)| *on)?;
    Some(format!(
        "area {:?}: the geometry text does not lock this area, so HEC-RAS rebuilds the mesh from \
         the seeds, without the effect of {flag}; pass --lock to keep this mesh",
        a.name
    ))
}

/// An HDF-only run, in either mode, whose lock is not that of the text.
fn hdf_only_lock_warning(a: &TextArea, req: &MeshRequest, locked: bool) -> Option<String> {
    let authored = authored_lock(a);
    let state = |l: bool| if l { "locked" } else { "not locked" };
    (matches!(req.output, Output::HdfOnly { .. }) && authored != Ok(locked)).then(|| {
        format!(
            "area {:?}: {} in the HDF but {} in the geometry text, which --out-hdf alone does not \
             change; HEC-RAS and ras-preprocess need both to agree",
            a.name,
            state(locked),
            authored.map_or("without a valid lock", state)
        )
    })
}

/// `Attributes` row values from the area's text keys (HEC-RAS rewrites this row
/// from the text on every geometry preprocess). Missing keys get the 7.0.1
/// defaults; spacing and shift come from `Storage Area Point Generation Data=`.
pub fn area_settings_from_text(a: &TextArea) -> AreaSettings {
    let d = AreaSettings::default();
    let pg = a.point_generation.clone().unwrap_or_default();
    let opt = |v: Option<f64>| {
        v.filter(|x| x.is_finite())
            .map_or(crate::export::HEC_F32_NAN, |x| x as f32)
    };
    let dx = opt(pg.spacing_dx.filter(|x| *x > 0.0));
    let dy = pg
        .spacing_dy
        .filter(|x| x.is_finite() && *x > 0.0)
        .map_or(dx, |x| x as f32);
    AreaSettings {
        mann: text_f32(a, "Storage Area Mannings", d.mann),
        multiple_face_mann_n: text_flag(a, "2D Multiple Face Mann n"),
        composite_lc: text_flag(a, "2D Composite LC"),
        cell_vol_tol: text_f32(a, "2D Cell Volume Filter Tolerance", d.cell_vol_tol),
        cell_min_area_fraction: text_f32(
            a,
            "2D Cell Minimum Area Fraction",
            d.cell_min_area_fraction,
        ),
        face_profile_tol: text_f32(a, "2D Face Profile Filter Tolerance", d.face_profile_tol),
        face_area_tol: text_f32(
            a,
            "2D Face Area Elevation Profile Filter Tolerance",
            d.face_area_tol,
        ),
        face_conv_ratio: text_f32(
            a,
            "2D Face Area Elevation Conveyance Ratio",
            d.face_conv_ratio,
        ),
        laminar_depth: text_f32(a, "2D Face Area Laminar Depth", d.laminar_depth),
        min_face_length_ratio: text_f32(a, "2D Face Min Length Ratio", d.min_face_length_ratio),
        spacing_dx: dx,
        spacing_dy: dy,
        shift_dx: opt(pg.shift_dx),
        shift_dy: opt(pg.shift_dy),
    }
}

fn setting_json<T: serde::Serialize>(s: &Setting<T>) -> Value {
    json!({"value": s.value, "source": format!("{:?}", s.source)})
}

fn settings_json(s: &LegacyMeshSettings) -> Value {
    json!({
        "spacing_dx": setting_json(&s.spacing_dx),
        "spacing_dy": setting_json(&s.spacing_dy),
        "shift_dx": s.shift_dx,
        "shift_dy": s.shift_dy,
        "min_face_length_ratio": setting_json(&s.min_face_length_ratio),
        "breaklines": s.breaklines.iter().map(|b| json!({
            "name": b.name,
            "points": b.points.len(),
            "near_spacing": setting_json(&b.near_spacing),
            "far_spacing": setting_json(&b.far_spacing),
            "near_repeats": setting_json(&b.near_repeats),
            "protection_radius": setting_json(&b.protection_radius),
        })).collect::<Vec<_>>(),
        "refinement_regions": s.refinement_regions.len(),
        "program_version": s.program_version,
    })
}

fn attribute_settings_json(s: &AreaSettings) -> Value {
    // Through the f32's shortest decimal form, so 0.01f32 reads 0.01, not 0.0099999997.
    let f = |v: f32| {
        if v.is_finite() {
            json!(v.to_string().parse::<f64>().unwrap_or(f64::from(v)))
        } else {
            Value::Null
        }
    };
    json!({
        "mann": f(s.mann),
        "multiple_face_mann_n": s.multiple_face_mann_n,
        "composite_lc": s.composite_lc,
        "cell_vol_tol": f(s.cell_vol_tol),
        "cell_min_area_fraction": f(s.cell_min_area_fraction),
        "face_profile_tol": f(s.face_profile_tol),
        "face_area_tol": f(s.face_area_tol),
        "face_conv_ratio": f(s.face_conv_ratio),
        "laminar_depth": f(s.laminar_depth),
        "min_face_length_ratio": f(s.min_face_length_ratio),
        "spacing_dx": f(s.spacing_dx),
        "spacing_dy": f(s.spacing_dy),
        "shift_dx": f(s.shift_dx),
        "shift_dy": f(s.shift_dy),
    })
}

fn validation_json(r: &validate::Report) -> Value {
    let mut codes: Vec<_> = r.counts.iter().collect();
    codes.sort_by(|a, b| b.1.0.cmp(&a.1.0).then(a.0.cmp(b.0)));
    let count = |s: Severity| {
        r.counts
            .values()
            .filter(|(sev, _)| *sev == s)
            .map(|(_, n)| n)
            .sum::<usize>()
    };
    json!({
        "errors": count(Severity::Error),
        "warnings": count(Severity::Warning),
        "codes": codes.iter().map(|(c, (s, n))| json!({"code": c, "severity": format!("{s:?}"), "count": n})).collect::<Vec<_>>(),
        "examples": r.findings.iter().filter(|f| f.severity != Severity::Info).map(|f| json!({
            "code": f.code, "severity": format!("{:?}", f.severity), "message": f.message,
        })).collect::<Vec<_>>(),
        "accepted": r.accepted.iter().map(|(c, rule)| json!({"code": c, "count": r.count(c), "rule": rule})).collect::<Vec<_>>(),
        "metrics": r.metrics.iter().map(|(k, v)| (k.to_string(), if v.is_finite() { json!(v) } else { Value::Null })).collect::<serde_json::Map<_, _>>(),
    })
}

fn mesh_stats_json(m: &crate::topology::MeshTopology) -> Value {
    let mut sides = BTreeMap::new();
    for c in &m.cells {
        *sides.entry(c.len()).or_insert(0usize) += 1;
    }
    let perimeter_faces = m.faces.iter().filter(|f| m.is_ghost(f.cell1)).count();
    json!({
        "real_cells": m.n_real_cells(),
        "ghost_cells": m.n_ghost_cells(),
        "faces": m.faces.len(),
        "perimeter_faces": perimeter_faces,
        "facepoints": m.facepoints.len(),
        "cell_sides": sides.iter().map(|(k, v)| (k.to_string(), json!(v))).collect::<serde_json::Map<_, _>>(),
    })
}

fn legacy_area(
    g: &GeometryText,
    a: &TextArea,
    req: &MeshRequest,
    src: &lines::SourceFeatures,
) -> Result<MeshedArea, PipelineError> {
    if !req.resolved_profile().is_hec_legacy_exact() {
        return legacy_area_inner(g, a, req, src);
    }
    let (result, arithmetic) = legacy::netpow::capture_run(|| legacy_area_inner(g, a, req, src));
    let mut area = result?;
    area.equivalence_reasons
        .extend(arithmetic.equivalence_reasons());
    arithmetic.trace(&a.name);
    Ok(area)
}

/// Whether the final seed list is the geometry's stored seed list as it
/// would be written to geometry text. A difference that disappears after
/// text rounding counts as unchanged (the text cannot represent it).
fn seeds_unchanged_after_rounding(
    initial: &[Point],
    final_seeds: &[Point],
) -> Result<bool, PipelineError> {
    if initial.len() != final_seeds.len() {
        return Ok(false);
    }
    let a = text::round_points(initial)?;
    let b = text::round_points(final_seeds)?;
    Ok(a.iter()
        .zip(&b)
        .all(|(p, q)| p[0].to_bits() == q[0].to_bits() && p[1].to_bits() == q[1].to_bits()))
}

fn legacy_area_inner(
    g: &GeometryText,
    a: &TextArea,
    req: &MeshRequest,
    src: &lines::SourceFeatures,
) -> Result<MeshedArea, PipelineError> {
    let name = a.name.clone();
    let (locked, lock_source) = resolve_lock(a, req)?;
    let perimeter = ccw_closed(&a.perimeter);
    let (mut enforced, differences) =
        lines::chosen_lines(g, &perimeter, src, req.numbering, Some(req.seeds));
    let unreadable: Vec<String> =
        lines::unreadable_connections(g, &name, src, &enforced.inputs.structures)
            .into_iter()
            .map(|(c, why)| format!("connection {c:?}: {why}"))
            .collect();
    if src.structures.is_none() {
        // This lists the unreadable connections too.
        enforced.unrepresented = lines::unrepresented_in_text(g, &name, &perimeter);
        for what in &enforced.unrepresented {
            enforced.warnings.push(format!(
                "{what}; without a source geometry HDF it is not enforced, so the mesh can differ \
                 from HEC-RAS's"
            ));
        }
    } else {
        // Errors come first.
        (enforced.warnings).splice(0..0, unreadable.iter().cloned());
    }
    let bls: Vec<&gtext::TextBreakline> = enforced.text_breaklines.iter().collect();
    let settings_err = |e: crate::settings::SettingsError| PipelineError::Settings {
        area: name.clone(),
        message: e.to_string(),
    };
    // Seed spacing is needed only to generate seeds: with stored seeds an area
    // without `Storage Area Point Generation Data=` spacing still meshes, using
    // the text's `2D Face Min Length Ratio=` (or its default).
    let settings = match LegacyMeshSettings::from_text(a, &bls, g.program_version.clone()) {
        Ok(mut s) => {
            enforced.complete_settings(&mut s);
            Some(s)
        }
        Err(crate::settings::SettingsError::MissingSpacing { .. })
            if req.seeds == SeedSource::Stored =>
        {
            None
        }
        Err(crate::settings::SettingsError::MissingSpacing { .. }) => {
            return Err(settings_err(no_seed_spacing(a)));
        }
        Err(e) => return Err(settings_err(e)),
    };
    let mut opts = match &settings {
        Some(s) => LegacyOptions::from_settings(s),
        None => LegacyOptions {
            short_face_rel: a
                .keys
                .get("2D Face Min Length Ratio")
                .and_then(|v| gtext::parse_optional_f64(v).ok().flatten())
                .filter(|r| r.is_finite() && *r >= 0.0)
                .unwrap_or(crate::settings::DEFAULT_MIN_FACE_LENGTH_RATIO),
            ..LegacyOptions::default()
        },
    };
    // Single source for the collapse threshold and the written attribute:
    // compute the effective ratio once from the authored value. An authored
    // `0.0` is HEC's clamp-to-floor case (exact `0.05_f64`), not an opt-out.
    let effective_ratio = crate::settings::effective_min_face_length_ratio(opts.short_face_rel);
    opts.effective_short_face_rel = Some(effective_ratio);
    opts.enforce_breaklines = req.enforce_breaklines;
    opts.hec_host = req.numbering;
    // Resolved once by the caller (`resolve_units`), so unit errors are not
    // swallowed here.
    opts.si_units = req.units == Some(Units::Si);
    let (seed_points, seed_info) = match req.seeds {
        SeedSource::Generated => {
            let settings = settings.as_ref().ok_or_else(|| {
                PipelineError::Internal("generated seeds without settings".into())
            })?;
            let seed_opts = seeds::SeedOptions {
                rules: req.seed_rules,
                ..seeds::SeedOptions::default()
            };
            let _t = prof::Timer::new("seed generation");
            let set = seeds::generate_seeds(&perimeter, settings, &seed_opts).map_err(|e| {
                PipelineError::Seeds {
                    area: name.clone(),
                    message: e.to_string(),
                }
            })?;
            let rounded = text::round_points(&set.points)?;
            let moved = set
                .points
                .iter()
                .zip(&rounded)
                .map(|(p, q)| geom::distance(*p, *q))
                .fold(0.0, f64::max);
            let info = json!({
                "source": "generated",
                "rules": format!("{:?}", req.seed_rules),
                "count": rounded.len(),
                "stored_count": a.seeds.len(),
                "stats": format!("{:?}", set.stats),
                "max_text_rounding": moved,
            });
            // `--repair` emulates `GeomMesh.generate`, which meshes RAS
            // Mapper's seeds unrounded and writes the text once at the end.
            if req.repair.is_some() {
                (set.points, info)
            } else {
                (rounded, info)
            }
        }
        SeedSource::Stored => {
            if a.seeds.is_empty() {
                return Err(PipelineError::Seeds {
                    area: name,
                    message: "no stored Storage Area 2D Points; use generated seeds".into(),
                });
            }
            let info = json!({"source": "stored", "count": a.seeds.len()});
            (a.seeds.clone(), info)
        }
    };
    let (mesh, seed_points, perimeter, repair_info, perimeter_changed, new_ratio) =
        match &req.repair {
            None => {
                let m = prof::time("legacy mesh", || {
                    legacy::generate_with_lines(&seed_points, &perimeter, &enforced.lines, &opts)
                });
                if prof::enabled()
                    && let Ok(ref ok) = m
                {
                    eprintln!("[prof]   legacy: {:?}", ok.stats.timings_ms);
                }
                (m, seed_points, perimeter, None, false, None)
            }
            Some(ropts) => {
                let _t = prof::Timer::new("repair (total)");
                let out = repair::repair_legacy(
                    &seed_points,
                    req.seeds == SeedSource::Generated,
                    &perimeter,
                    &enforced.lines,
                    &opts,
                    ropts,
                )?;
                let perimeter = if out.perimeter_changed {
                    ccw_closed(&text::round_points(&out.perimeter)?)
                } else {
                    out.perimeter
                };
                (
                    out.mesh,
                    out.seeds,
                    perimeter,
                    Some(out.evidence),
                    out.perimeter_changed,
                    out.ratio_changed.then_some(out.min_face_length_ratio),
                )
            }
        };
    let mesh = mesh.map_err(|e| PipelineError::Mesh {
        area: name.clone(),
        message: match &repair_info {
            Some(r) => format!(
                "{e} (after repair: {}; fixes {})",
                r["stopped"].as_str().unwrap_or("stopped"),
                serde_json::to_string(&r["fixes_applied"]).unwrap_or_default()
            ),
            None => e.to_string(),
        },
    })?;
    let topology = mesh.topology;
    let layout = profile_layout(
        req.resolved_profile(),
        opts.hec_host.tin_arithmetic(seed_points.len()),
        mesh.layout,
    );
    let (mut validation, tables) = prof::time("validate", || {
        validate::validate_with_layout(&topology, layout.as_ref(), &ValidationOptions::default())
    });
    apply_profile_rules(&mut validation, req.resolved_profile());
    for l in unreadable.into_iter().filter(|_| req.enforce_breaklines) {
        validation.add(&ValidationOptions::default(), Severity::Error, LINE_LOST, l);
    }
    let mut attr = area_settings_from_text(a);
    // Ratio escalation changed the area's setting: HEC-RAS must compile with it.
    if let Some(r) = new_ratio {
        attr.min_face_length_ratio = r as f32;
    }
    let mut info = json!({
        "name": name,
        "mode": Mode::Legacy701.as_str(),
        "settings": settings.as_ref().map_or(Value::Null, settings_json),
        "attributes": attribute_settings_json(&attr),
        "mesher_options": format!("{opts:?}"),
        "seeds": seed_info,
        "breaklines": bls.iter().map(|b| b.name.clone()).collect::<Vec<_>>(),
        "enforced_lines": enforced.info(),
        "enforce_breaklines": req.enforce_breaklines,
        "perimeter": {"source": if perimeter_changed { "repair" } else { "geometry text" }, "points": perimeter.len(), "area": geom::signed_area(&perimeter).abs(), "changed": perimeter_changed},
        "repair": repair_info.clone().unwrap_or_else(|| json!({"schema": repair::REPAIR_SCHEMA, "enabled": false})),
        "mesh": mesh_stats_json(&topology),
        "build_stats": format!("{:?}", mesh.stats),
        "validation": validation_json(&validation),
        "locked": locked,
        "lock_source": lock_source,
    });
    if !differences.is_empty() {
        info["enforced_lines"]["connection_differences"] = json!(differences);
    }
    // `Cell Points` and the text keep the seeds HEC-RAS compiles from; the
    // cell centres are those seeds through HEC's TIN translation and back,
    // which can differ in the last bits.
    let export_perimeter = perimeter.clone();

    // Repair escalation is the only post-computation ratio change; its final
    // authored value goes through the same single effective-ratio function.
    let final_effective_ratio = new_ratio.map_or(effective_ratio, |r| {
        crate::settings::effective_min_face_length_ratio(r)
    });

    // The stored timestamp describes the stored seed list and perimeter as
    // read; keep it only when neither changed (repair can add or drop seeds
    // without touching the perimeter).
    let seeds_unchanged =
        req.seeds == SeedSource::Stored && seeds_unchanged_after_rounding(&a.seeds, &seed_points)?;
    let stored_ppt = a
        .keys
        .get("Storage Area 2D PointsPerimeterTime")
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(str::to_string);
    let (data_date, points_perimeter_time) = match &req.data_date {
        Some(explicit) => (explicit.clone(), Some(explicit.clone())),
        None if req.seeds == SeedSource::Stored && !perimeter_changed && seeds_unchanged => {
            match stored_ppt.clone() {
                Some(ppt) => (ppt, None),
                None => {
                    let now = dss_now();
                    (now.clone(), Some(now))
                }
            }
        }
        None => {
            let now = dss_now();
            (now.clone(), Some(now))
        }
    };

    let export = AreaExport {
        name: name.clone(),
        mesh: topology,
        perimeter,
        seeds: Some(seed_points.clone()),
        settings: attr,
        effective_min_face_length_ratio: Some(final_effective_ratio),
        locked,
        data_date,
        layout,
    };
    export.validate()?;
    let hdf_data_date = export.data_date.clone();
    Ok(MeshedArea {
        export,
        text_edit: text::AreaTextEdit {
            clone_of: None,
            insert_after: None,
            create: None,
            area: name,
            seeds: seed_points,
            // HEC-RAS stores the surface line clockwise.
            perimeter: perimeter_changed.then(|| {
                let mut p = export_perimeter.clone();
                p.reverse();
                p
            }),
            locked,
            min_face_length_ratio: new_ratio,
            points_perimeter_time,
        },
        validation,
        tables: tables.map(Arc::new),
        info: {
            // Record the source timestamp next to the HDF Data Date. With
            // geometry text output the text edit aligns the pair; HDF-only
            // output cannot, so flag that mismatch instead of touching the
            // source .g##.
            let mut info = info;
            let hdf_only = matches!(req.output, Output::HdfOnly { .. });
            info["data_date"] = json!({
                "source_points_perimeter_time": stored_ppt.clone(),
                "hdf_data_date": hdf_data_date,
                "mismatch": hdf_only && stored_ppt.as_deref() != Some(hdf_data_date.as_str()),
            });
            info
        },
        equivalence_reasons: {
            let mut r = Vec::new();
            if req.resolved_profile().is_hec_legacy_exact() {
                if !mesh.stats.hec.hec_numbering {
                    r.push("hec-numbering-fallback");
                }
                if !enforced.unrepresented.is_empty() {
                    r.push("text-only-structures-unrepresented");
                }
            }
            r
        },
        perimeter_changed,
        warnings: enforced
            .warnings
            .iter()
            .map(|w| format!("area {:?}: {w}", a.name))
            .chain(rebuild_warning(a, req, locked))
            .chain(hdf_only_lock_warning(a, req, locked))
            .collect(),
        conceptual_input: None,
        derived_conceptual: None,
        added: false,
    })
}

fn face_centric_area(
    g: &GeometryText,
    a: &TextArea,
    source: ConceptualSource,
    mut warnings_in: Vec<String>,
    req: &MeshRequest,
) -> Result<Vec<MeshedArea>, PipelineError> {
    let name = a.name.clone();
    let (locked, lock_source) = resolve_lock(a, req)?;
    let mesh_err = |m: String| PipelineError::Mesh {
        area: name.clone(),
        message: m,
    };
    // The input, its manifest record and, for a derived one, the JSON written
    // next to the manifest.
    let derived_701 = matches!(&source, ConceptualSource::Derived(_));
    // The supplied lines that the arcs of a derived input stand for.
    let mut lines = face_centric::from701::ArcLines::default();
    let (input, input_record, json_input, derived_file) = match source {
        ConceptualSource::Json(json_path) => {
            let raw = std::fs::read(json_path).map_err(|e| fsx::io_err(json_path, e))?;
            let input_sha = fsx::sha256_bytes(&raw);
            let src = String::from_utf8(raw).map_err(|e| fsx::io_err(json_path, e))?;
            let input = FaceCentricInput::from_json(&src)
                .map_err(|e| PipelineError::Input(format!("{}: {e}", json_path.display())))?;
            let record = json!({"source": "json", "path": json_path.display().to_string(), "sha256": &input_sha, "schema": input.schema, "name": input.name});
            (
                input,
                record,
                Some((json_path.to_path_buf(), input_sha)),
                None,
            )
        }
        ConceptualSource::Ras2025(path) => {
            let (input, record, digest) = read_ras2025(&name, path, req)?;
            let bytes = serde_json::to_vec_pretty(&input)
                .map_err(|e| PipelineError::Internal(e.to_string()))?;
            let sha = fsx::sha256_bytes(&bytes);
            let file_name = format!(
                "{}.{}.conceptual.json",
                req.geometry
                    .file_name()
                    .map(|n| n.to_string_lossy().into_owned())
                    .unwrap_or_default(),
                slug(&name)
            );
            let mut record = record;
            record["file"] = json!(&file_name);
            record["path"] = Value::Null;
            record["sha256"] = json!(&sha);
            let file = DerivedConceptual {
                file_name,
                bytes,
                sha256: sha,
            };
            (input, record, Some(digest), Some(file))
        }
        ConceptualSource::Derived(t) => {
            lines = t.lines;
            let d = t.derived;
            let bytes = serde_json::to_vec_pretty(&d.input)
                .map_err(|e| PipelineError::Internal(e.to_string()))?;
            let sha = fsx::sha256_bytes(&bytes);
            let file_name = format!(
                "{}.{}.conceptual.json",
                req.geometry
                    .file_name()
                    .map(|n| n.to_string_lossy().into_owned())
                    .unwrap_or_default(),
                slug(&name)
            );
            let record = json!({
                "source": "derived from HEC-RAS 7.x geometry",
                "mapping": face_centric::from701::MAPPING,
                "note": face_centric::from701::MAPPING_NOTE,
                "schema": d.input.schema, "name": d.input.name,
                "file": &file_name, "path": Value::Null, "sha256": &sha,
            });
            let file = DerivedConceptual {
                file_name,
                bytes,
                sha256: sha,
            };
            (d.input, record, None, Some(file))
        }
    };
    let (mut mesh, notes) =
        face_centric::generate_noted(&input).map_err(|e| mesh_err(e.to_string()))?;
    // A derived input arrives fixed and lists its own losses.
    let removed = removed_arcs(&input, &notes);
    let straightened = straightened_lines(&mesh.topology, &notes, &lines);
    let cell_size = (input.derivation.as_ref()).and_then(|d| d["cell_size"].as_f64());
    let tiny = cell_size.map_or(Vec::new(), |h| {
        tiny_faces(&mesh.topology, &notes.on_arcs, &lines, h)
    });
    let reports = line_reports(input.derivation.as_ref(), &removed, &tiny, &straightened);
    // What is missing comes before every other warning, the rest after them.
    let (missing, rest): (Vec<&LineReport>, Vec<&LineReport>) =
        (reports.iter()).partition(|r| [LINE_LOST, LINE_DROPPED].contains(&r.code));
    let warned = |reports: Vec<&LineReport>| -> Vec<String> {
        reports.iter().filter_map(|r| r.warning(&name)).collect()
    };
    warnings_in.splice(0..0, warned(missing));
    warnings_in.extend(warned(rest));
    let unrounded = mesh.topology.centers.clone();
    mesh.topology.centers = text::round_points(&mesh.topology.centers)?;
    let moved = unrounded
        .iter()
        .zip(&mesh.topology.centers)
        .map(|(p, q)| geom::distance(*p, *q))
        .fold(0.0, f64::max);
    // Holes and disjoint parts: one 2D area per simply connected part (the
    // largest keeps the area's name).
    let protected = std::fs::read(&req.geometry)
        .map(|b| text::connection_lines(&text::decode(&b)))
        .unwrap_or_default();
    let (parts, split) = face_centric::boundary::split_parts_avoiding(&mesh.topology, &protected)
        .map_err(|e| mesh_err(e.to_string()))?;
    let mut equivalence_reasons = mesh.equivalence_reasons.clone();
    if derived_701 && !equivalence_reasons.contains(&"derived-7x-conceptual-input") {
        equivalence_reasons.push("derived-7x-conceptual-input");
    }
    if parts.len() > 1 || split.holes_cut > 0 || split.strip_cells > 0 {
        equivalence_reasons.push("ras2025-7x-mesh-repartitioned");
    }
    let names: Vec<String> = (0..parts.len())
        .map(|k| face_centric::boundary::part_name(&name, k))
        .collect();
    for n in &names[1..] {
        if g.areas.iter().any(|x| &x.name == n) {
            return Err(PipelineError::Unsupported(format!(
                "area {name:?}: the face_centric mesh has {} parts and the part name {n:?} \
                 is already a storage area in the geometry text",
                parts.len()
            )));
        }
    }
    // A 2D area created by `--create-area` (not in the geometry text).
    let is_new = a.line == 0 && a.perimeter.is_empty();
    let old_area = geom::signed_area(&ccw_closed(&a.perimeter)).abs();
    let attr = area_settings_from_text(a);
    if !is_new {
        warnings_in.extend(hdf_only_lock_warning(a, req, locked));
    }
    let n_parts = parts.len();
    // A connection line within a typical face length of a part's perimeter.
    let face_len = mesh.quality.face_length.mean;
    let touches = |per: &[Point]| -> bool {
        protected.iter().any(|line| {
            line.iter().any(|&q| {
                per.windows(2).any(|w| {
                    face_centric::predicates::point_segment_distance(q, w[0], w[1]) <= face_len
                })
            })
        })
    };
    let mut out = Vec::with_capacity(n_parts);
    for (k, part) in parts.into_iter().enumerate() {
        let pname = names[k].clone();
        let perimeter = ccw_closed(&text::round_points(&part.perimeter)?);
        let new_area = geom::signed_area(&perimeter).abs();
        let mut text_perimeter = perimeter.clone();
        text_perimeter.reverse(); // HEC-RAS stores the surface line clockwise.
        let (mut validation, tables) = validate::validate_face_centric_with_layout(
            &part.topology,
            &ValidationOptions::default(),
        );
        if k == 0 {
            let opts = ValidationOptions::default();
            for r in &reports {
                for line in &r.lines {
                    validation.add(&opts, r.severity, r.code, line.clone());
                }
            }
        }
        let centers = part.topology.centers.clone();
        let mut info = json!({
            "name": pname,
            "mode": Mode::FaceCentric.as_str(),
            "conceptual_input": &input_record,
            "attributes": attribute_settings_json(&attr),
            "regions": serde_json::to_value(&mesh.regions).map_err(|e| PipelineError::Internal(e.to_string()))?,
            "build_stats": serde_json::to_value(&mesh.stats).map_err(|e| PipelineError::Internal(e.to_string()))?,
            "quality": serde_json::to_value(&mesh.quality).map_err(|e| PipelineError::Internal(e.to_string()))?,
            "seeds": {"source": "face_centric cell centers", "count": centers.len(), "max_text_rounding": moved},
            "perimeter": {
                "source": "face_centric mesh boundary",
                "points": perimeter.len(),
                "area": new_area,
                "previous_area": if k == 0 && !is_new { json!(old_area) } else { Value::Null },
                "relative_area_change": if k == 0 && old_area > 0.0 { json!((new_area - old_area) / old_area) } else { Value::Null },
                "changed": true,
            },
            "mesh": mesh_stats_json(&part.topology),
            "validation": validation_json(&validation),
            "locked": locked,
            "lock_source": lock_source,
            "created": is_new && k == 0,
            "repair": if req.repair.is_some() {
                repair::not_applicable("face_centric builds cells from a conceptual mesh: no seeds to repair; its cleanup stage already removes the defects the legacy repair targets")
            } else {
                json!({"schema": repair::REPAIR_SCHEMA, "enabled": false})
            },
        });
        if k == 0
            && let Some(dv) = &input.derivation
        {
            info["derivation"] = dv.clone();
        }
        for (key, records) in [
            ("removed_arcs", &removed),
            ("tiny_faces", &tiny),
            ("straightened_lines", &straightened),
        ] {
            if k == 0 && !records.is_empty() {
                info[key] = json!(records);
            }
        }
        if n_parts > 1 {
            info["split"] = json!({
                "of_area": name,
                "part": k + 1,
                "parts": n_parts,
                "components": split.components,
                "holes_cut": split.holes_cut,
                "strip_cells": split.strip_cells,
                "protected_lines": protected.len(),
                "protected_conflicts": split.protected_conflicts,
                "added_area": k > 0,
                "note": "faces along a cut are perimeter faces of both areas; HEC-RAS passes no flow across them unless the areas are connected",
            });
        }
        let export_perimeter = perimeter.clone();
        let fc_date = req.data_date.clone().unwrap_or_else(dss_now);
        let fc_source_ppt = a
            .keys
            .get("Storage Area 2D PointsPerimeterTime")
            .map(|s| s.trim())
            .filter(|s| !s.is_empty())
            .map(str::to_string);
        let fc_hdf_only = matches!(req.output, Output::HdfOnly { .. });
        info["data_date"] = json!({
            "source_points_perimeter_time": fc_source_ppt.clone(),
            "hdf_data_date": fc_date,
            "mismatch": fc_hdf_only && fc_source_ppt.as_deref() != Some(fc_date.as_str()),
        });
        let export = AreaExport {
            name: pname.clone(),
            mesh: part.topology,
            perimeter,
            seeds: None,
            settings: attr,
            effective_min_face_length_ratio: None,
            locked,
            data_date: fc_date.clone(),
            layout: None,
        };
        export.validate()?;
        out.push(MeshedArea {
            export,
            text_edit: text::AreaTextEdit {
                clone_of: (k > 0).then(|| name.clone()),
                insert_after: (k > 0).then(|| names[k - 1].clone()),
                create: (is_new && k == 0).then(|| text::NewArea {
                    // Nominal cell size: the mean face length (the area is
                    // locked; HEC-RAS does not regenerate points from it).
                    spacing: text::round_to_field(mesh.quality.face_length.mean).unwrap_or(f64::NAN),
                    mannings: NEW_AREA_MANNINGS,
                }),
                area: pname.clone(),
                seeds: centers,
                perimeter: Some(text_perimeter),
                locked,
                min_face_length_ratio: None,
                points_perimeter_time: Some(fc_date),
            },
            validation,
            tables: tables.map(Arc::new),
            info,
            equivalence_reasons: equivalence_reasons.clone(),
            perimeter_changed: true,
            warnings: if k == 0 {
                std::mem::take(&mut warnings_in)
            } else {
                Vec::new()
            }
            .into_iter()
            .chain(if k > 0 && touches(&export_perimeter) {
                vec![format!(
                    "area {pname:?} (part {} of {name:?}): a lateral structure, connection or boundary-condition line lies on its boundary but still references {name:?}",
                    k + 1
                )]
            } else if n_parts > 1 && k == 0 {
                vec![format!(
                    "area {name:?}: the face_centric mesh was split into {n_parts} 2D areas \
                     ({names:?}); boundary conditions and connections stay on {name:?}, and no \
                     flow crosses between the parts unless they are connected"
                )]
            } else {
                Vec::new()
            })
            .collect(),
            conceptual_input: if k == 0 { json_input.clone() } else { None },
            derived_conceptual: if k == 0 { derived_file.clone() } else { None },
            added: k > 0,
        });
    }
    Ok(out)
}

/// Select the areas and mesh them (no files are written).
pub fn mesh_geometry(
    g: &GeometryText,
    req: &MeshRequest,
    src: &lines::SourceFeatures,
) -> Result<Vec<MeshedArea>, PipelineError> {
    let sidecar = tag_sidecar_path(req);
    mesh_geometry_with_sidecar(g, req, src, sidecar.as_deref())
}

fn mesh_geometry_with_sidecar(
    g: &GeometryText,
    req: &MeshRequest,
    src: &lines::SourceFeatures,
    sidecar: Option<&Path>,
) -> Result<Vec<MeshedArea>, PipelineError> {
    req.check_profile()?;
    let all_2d: Vec<&TextArea> = g.areas.iter().filter(|a| a.is_2d == Some(true)).collect();
    // `--create-area`: named conceptual areas the text does not have yet.
    let created: Vec<TextArea> = if req.mode == Mode::FaceCentric && req.create_areas {
        req.conceptual
            .iter()
            .filter_map(|c| c.area.clone())
            .filter(|n| !g.areas.iter().any(|a| &a.name == n))
            .map(|name| TextArea {
                name,
                is_2d: Some(true),
                ..TextArea::default()
            })
            .collect()
    } else {
        Vec::new()
    };
    if req.create_areas && req.mode != Mode::FaceCentric {
        return Err(PipelineError::Usage(
            "--create-area is for --mode face_centric".into(),
        ));
    }
    if req.create_areas && created.is_empty() {
        return Err(PipelineError::Usage(
            "--create-area: no --conceptual <area>=<input> names an area that is not in the geometry text"
                .into(),
        ));
    }
    let selected: Vec<&TextArea> = if req.areas.is_empty() {
        all_2d.iter().copied().chain(created.iter()).collect()
    } else {
        let mut v: Vec<&TextArea> = created
            .iter()
            .filter(|c| req.areas.contains(&c.name))
            .collect();
        for n in &req.areas {
            if created.iter().any(|c| &c.name == n) {
                continue;
            }
            let a = all_2d.iter().find(|a| &a.name == n).ok_or_else(|| {
                PipelineError::Input(format!(
                    "no 2D flow area {n:?} in the geometry text (2D areas: {})",
                    all_2d
                        .iter()
                        .map(|a| format!("{:?}", a.name))
                        .collect::<Vec<_>>()
                        .join(", ")
                ))
            })?;
            if !v.iter().any(|x: &&TextArea| x.name == a.name) {
                v.push(*a);
            }
        }
        v
    };
    if selected.is_empty() {
        return Err(PipelineError::Input(
            "the geometry text has no 2D flow areas".into(),
        ));
    }
    for a in &selected {
        if a.perimeter.len() < 3 && !created.iter().any(|c| c.name == a.name) {
            return Err(PipelineError::Input(format!(
                "area {:?} has no perimeter (Storage Area Surface Line)",
                a.name
            )));
        }
    }
    let mut areas: Vec<MeshedArea> = match req.mode {
        Mode::Legacy701 => {
            if !req.conceptual.is_empty() {
                return Err(PipelineError::Usage(
                    "--conceptual is for --mode face_centric".into(),
                ));
            }
            selected
                .iter()
                .map(|a| legacy_area(g, a, req, src))
                .collect::<Result<_, _>>()?
        }
        Mode::FaceCentric => {
            let unnamed: Vec<&Conceptual> =
                req.conceptual.iter().filter(|c| c.area.is_none()).collect();
            if !unnamed.is_empty() && (unnamed.len() > 1 || selected.len() > 1) {
                return Err(PipelineError::Usage(
                    "with more than one area, give --conceptual <area>=<input.json> per area"
                        .into(),
                ));
            }
            for (i, c) in req.conceptual.iter().enumerate() {
                if let Some(n) = &c.area {
                    if !selected.iter().any(|a| &a.name == n) {
                        return Err(PipelineError::Usage(format!(
                            "--conceptual names area {n:?}, which is not selected"
                        )));
                    }
                    if req.conceptual[..i]
                        .iter()
                        .any(|o| o.area.as_ref() == Some(n))
                    {
                        return Err(PipelineError::Usage(format!(
                            "more than one --conceptual input for area {n:?}"
                        )));
                    }
                }
            }
            if !unnamed.is_empty() && req.conceptual.iter().any(|c| c.area.is_some()) {
                return Err(PipelineError::Usage(
                    "give either one unnamed --conceptual input or named <area>=<input.json>                      inputs, not both"
                        .into(),
                ));
            }
            let area_lines = |a: &TextArea| {
                lines::chosen_lines(
                    g,
                    &ccw_closed(&a.perimeter),
                    src,
                    legacy::TargetHost::RasExe,
                    None,
                )
            };
            let tags = (req.resolved_profile() == Profile::Rascmdr7x)
                .then(|| load_tags(sidecar))
                .transpose()?;
            // A sidecar name can match in any selected area's effective features.
            // Reuse the same feature sets for derivation.
            let mut tagged_lines = if let Some(sc) = tags.as_ref().and_then(|t| t.sidecar.as_ref())
            {
                let features: Vec<_> = selected.iter().map(|a| area_lines(a)).collect();
                for (feature, name) in sc.names() {
                    use face_centric::tags::Feature;
                    let known = match feature {
                        Feature::Area => selected.iter().any(|a| a.name.trim() == name),
                        Feature::Breakline => features
                            .iter()
                            .any(|(f, _)| f.text_breaklines.iter().any(|b| b.name.trim() == name)),
                        Feature::RefinementRegion => features.iter().any(|(f, _)| {
                            f.inputs.refinement_regions.iter().any(|r| {
                                r.attributes
                                    .get("Name")
                                    .and_then(Value::as_str)
                                    .unwrap_or("")
                                    .trim()
                                    == name
                            })
                        }),
                    };
                    if !known {
                        return Err(PipelineError::Input(format!(
                            "mesh tag sidecar-unknown-name: {} {name:?} in {} matches no feature in the selected areas",
                            feature.as_str(),
                            sc.record["path"]
                        )));
                    }
                }
                features.into_iter()
            } else {
                Vec::new().into_iter()
            };
            selected
                .iter()
                .map(|a| {
                    let c = req
                        .conceptual
                        .iter()
                        .find(|c| c.area.as_deref() == Some(a.name.as_str()))
                        .or(unnamed.first().copied());
                    match c {
                        Some(c) if is_ras2025(&c.path) => face_centric_area(
                            g,
                            a,
                            ConceptualSource::Ras2025(&c.path),
                            Vec::new(),
                            req,
                        ),
                        Some(c) => face_centric_area(
                            g,
                            a,
                            ConceptualSource::Json(&c.path),
                            Vec::new(),
                            req,
                        ),
                        // No JSON for this area: derive its conceptual mesh
                        // from the 7.x geometry (fast-mesh's own mapping).
                        None => {
                            let lines = tagged_lines.next().unwrap_or_else(|| area_lines(a));
                            let (d, w) = derive_area(g, a, req, lines, src, tags.as_ref())?;
                            face_centric_area(g, a, ConceptualSource::Derived(Box::new(d)), w, req)
                        }
                    }
                })
                .collect::<Result<Vec<Vec<MeshedArea>>, PipelineError>>()
                .map(|v| v.into_iter().flatten().collect())?
        }
    };
    if let Some(first) = areas.first_mut() {
        // An area with a supplied conceptual mesh takes no lines from the text.
        let supplied = |a: &TextArea| {
            let mut names = req.conceptual.iter().map(|c| &c.area);
            names.any(|n| n.as_ref().is_none_or(|n| *n == a.name))
        };
        let from_text: Vec<&str> = (selected.iter())
            .filter(|a| !supplied(a))
            .map(|a| a.name.trim())
            .collect();
        let (warnings, lines) = lines::text_warnings(g, src, &from_text);
        first.warnings.extend(warnings);
        if !lines.is_empty() {
            first.info["lines_in_no_mesh"] = Value::Object(lines);
        }
    }
    Ok(areas)
}

/// True when some selected area has no `--conceptual` JSON (its conceptual
/// mesh is derived). With no area list, any area may be unmatched unless one
/// unnamed input is given.
fn needs_derivation(req: &MeshRequest) -> bool {
    if req.conceptual.is_empty() {
        return true;
    }
    if req.conceptual.iter().any(|c| c.area.is_none()) {
        return false;
    }
    req.areas.is_empty()
        || req
            .areas
            .iter()
            .any(|n| !req.conceptual.iter().any(|c| c.area.as_ref() == Some(n)))
}

/// Validation gate: an error summary when any area has validator errors.
pub fn validation_summary(areas: &[MeshedArea]) -> Option<String> {
    /// A cause in a derived mesh that the user can avoid.
    const CROSSING_HINT: &str = "a line beside a bay of the perimeter can cause this: split it at \
        the bay, see docs/face-centric.md#lines-merged-in-part";
    let bad: Vec<String> = areas
        .iter()
        .filter(|m| m.validation.error_count() > 0)
        .map(|m| {
            let hint = |code: &str| match code {
                "face_crossing" if m.info["derivation"].is_object() => {
                    format!(" ({CROSSING_HINT})")
                }
                _ => String::new(),
            };
            let mut codes: Vec<String> = m
                .validation
                .counts
                .iter()
                .filter(|(_, (s, _))| *s == Severity::Error)
                .map(|(c, (_, n))| format!("{c} x{n}{}", hint(c)))
                .collect();
            codes.sort();
            // A refused run writes no manifest, so name the lines here.
            let lost = m.validation.findings.iter().filter(|f| f.code == LINE_LOST);
            let shown = codes.len();
            codes.extend(lost.map(|f| f.message.clone()));
            let more = m.validation.count(LINE_LOST) - (codes.len() - shown);
            if more > 0 {
                codes.push(format!(
                    "and {more} more lost line(s) (--dry-run lists them all)"
                ));
            }
            format!("{:?}: {}", m.export.name, codes.join(", "))
        })
        .collect();
    (!bad.is_empty()).then(|| bad.join("; "))
}

/// Units of the HEC-RAS project that owns `geometry`: a `.prj` in its folder
/// with the geometry's stem (HEC-RAS names a project's files `<stem>.gNN`), a
/// `Proj Title=` line (not an ESRI projection file) and a `Geom File=gNN` entry.
/// `Ok(None)` when no owning project declares units; an error when owning
/// projects disagree (possible only where file names are case-sensitive).
pub fn project_units(geometry: &Path) -> Result<Option<Units>, PipelineError> {
    let dir = match geometry.parent() {
        Some(d) if !d.as_os_str().is_empty() => d.to_path_buf(),
        _ => PathBuf::from("."),
    };
    let (Some(ext), Some(stem)) = (
        geometry
            .extension()
            .map(|e| e.to_string_lossy().to_ascii_lowercase()),
        geometry
            .file_stem()
            .map(|s| s.to_string_lossy().into_owned()),
    ) else {
        return Ok(None);
    };
    let Ok(entries) = std::fs::read_dir(&dir) else {
        return Ok(None);
    };
    let mut found: Vec<(PathBuf, Units)> = Vec::new();
    for e in entries.flatten() {
        let p = e.path();
        if !p.extension().is_some_and(|x| x.eq_ignore_ascii_case("prj")) {
            continue;
        }
        let same_stem = p
            .file_stem()
            .is_some_and(|s| s.to_string_lossy().eq_ignore_ascii_case(&stem));
        if !same_stem {
            continue; // another project: its `gNN` is not this geometry
        }
        let Ok(bytes) = std::fs::read(&p) else {
            continue;
        };
        let t = text::decode(&bytes);
        if !t.lines().any(|l| l.starts_with("Proj Title=")) {
            continue; // an ESRI .prj projection file, not a HEC-RAS project
        }
        let owns = t.lines().any(|l| {
            l.strip_prefix("Geom File=")
                .is_some_and(|g| g.trim().eq_ignore_ascii_case(&ext))
        });
        if !owns {
            continue;
        }
        if t.lines().any(|l| l.trim() == "SI Units") {
            found.push((p, Units::Si));
        } else if t.lines().any(|l| l.trim() == "English Units") {
            found.push((p, Units::UsCustomary));
        }
    }
    found.sort_by(|a, b| a.0.cmp(&b.0));
    match found.first() {
        None => Ok(None),
        Some((_, u)) if found.iter().all(|(_, v)| v == u) => Ok(Some(*u)),
        Some(_) => Err(PipelineError::Input(format!(
            "projects owning {} declare different units ({}); pass --si or --us",
            geometry.display(),
            found
                .iter()
                .map(|(p, u)| format!("{}: {u:?}", p.display()))
                .collect::<Vec<_>>()
                .join(", ")
        ))),
    }
}

impl Units {
    /// The geometry HDF's root `Units System` value.
    pub fn hdf_name(self) -> &'static str {
        match self {
            Self::Si => "SI Units",
            Self::UsCustomary => "US Customary",
        }
    }

    /// Parse a root `Units System` value; `None` when it is empty or unknown.
    pub fn from_hdf_name(s: &str) -> Option<Self> {
        [Self::Si, Self::UsCustomary]
            .into_iter()
            .find(|units| s == units.hdf_name())
    }
}

/// The unit system a run meshes and writes with, and where it came from.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ResolvedUnits {
    /// The units the mesher uses and the output HDF declares. `None` when
    /// nothing declares them (replace mode on a source HDF without a `Units
    /// System`); the mesher then uses US Customary tolerances.
    pub effective: Option<Units>,
    /// `"command line"`, `"project file"`, `"source geometry HDF"` or `"none"`.
    pub source: &'static str,
    /// The `--si`/`--us` or owning-project declaration, kept apart from the
    /// effective units.
    pub declared: Option<(Units, &'static str)>,
    /// An explicit unit declaration disagrees with the owning project.
    pub project_unit_conflict: bool,
    /// A feature source participates in meshing but declares different units.
    pub feature_source_unit_conflict: bool,
}

/// Resolve the units once, before meshing. `--si`/`--us` is used without
/// project discovery; otherwise the owning project's declaration (owners that
/// disagree are an error). In replace mode the output keeps the source HDF's
/// `Units System` (`source_hdf_units`), so a declaration that disagrees with it
/// is refused rather than meshing with one unit system and writing another.
pub fn resolve_units(
    req: &MeshRequest,
    source_hdf_units: Option<Units>,
) -> Result<ResolvedUnits, PipelineError> {
    let declared = match req.units {
        Some(u) => Some((u, "command line")),
        None => project_units(&req.geometry)?.map(|u| (u, "project file")),
    };
    let project_unit_conflict = req.resolved_profile().official_equivalent()
        && req
            .units
            .is_some_and(|units| match project_units(&req.geometry) {
                Ok(project) => project.is_some_and(|u| u != units),
                Err(_) => true,
            });
    if project_unit_conflict && req.profile.is_some() {
        return Err(PipelineError::Usage(format!(
            "--profile {} needs --si or --us to agree with the owning project's units",
            req.resolved_profile().as_str()
        )));
    }
    if let Some(s) = source_hdf_units {
        if let Some((d, from)) = declared
            && d != s
        {
            return Err(PipelineError::Input(format!(
                "the {from} declares {} but the source geometry HDF (replace mode) declares {}; \
                 the output would mix unit systems (fix the declaration, or write a standalone HDF)",
                d.hdf_name(),
                s.hdf_name()
            )));
        }
        return Ok(ResolvedUnits {
            effective: Some(s),
            source: "source geometry HDF",
            declared,
            project_unit_conflict,
            feature_source_unit_conflict: false,
        });
    }
    Ok(ResolvedUnits {
        effective: declared.map(|(u, _)| u),
        source: declared.map_or("none", |(_, s)| s),
        declared,
        project_unit_conflict,
        feature_source_unit_conflict: false,
    })
}

/// The request with the resolved units filled in, for meshing.
pub fn with_units(req: &MeshRequest, units: &ResolvedUnits) -> MeshRequest {
    let mut r = req.clone();
    r.units = units.effective;
    r
}

/// Manifest section for the resolved units.
pub fn units_json(units: &ResolvedUnits) -> Value {
    json!({
        "effective": units.effective.map(Units::hdf_name),
        "source": units.source,
        "declared": units.declared.map(|(u, s)| json!({"units": u.hdf_name(), "source": s})),
        "mesher": units.effective.unwrap_or(Units::UsCustomary).hdf_name(),
    })
}

#[cfg(feature = "hdf5")]
mod write;
#[cfg(feature = "hdf5")]
pub use write::run;

/// Without the `hdf5` feature only dry runs are possible.
#[cfg(not(feature = "hdf5"))]
pub fn run(req: &MeshRequest) -> Result<Value, PipelineError> {
    if req.output != Output::DryRun {
        return Err(PipelineError::Unsupported(
            "writing meshes needs the `hdf5` cargo feature (use --dry-run to mesh and validate)"
                .into(),
        ));
    }
    dry_run(req)
}

/// The source geometry HDF: `--source-hdf`, else `<geometry>.hdf` when it exists.
pub fn resolve_source_hdf(req: &MeshRequest) -> Result<Option<PathBuf>, PipelineError> {
    match &req.source_hdf {
        Some(p) if !p.is_file() => Err(fsx::io_err(p, "source geometry HDF not found")),
        Some(p) => Ok(Some(p.clone())),
        None => {
            let mut s = req.geometry.as_os_str().to_owned();
            s.push(".hdf");
            let p = PathBuf::from(s);
            Ok(p.is_file().then_some(p))
        }
    }
}

/// The enforced-line tables of the source HDF, read only for `legacy_701`.
pub fn source_features(
    req: &MeshRequest,
    geometry: &gtext::GeometryText,
    source_hdf: Option<&Path>,
) -> Result<lines::SourceFeatures, PipelineError> {
    // face_centric reads them for the areas whose conceptual mesh is derived
    // from the 7.x geometry (every area without a --conceptual JSON).
    if req.mode == Mode::FaceCentric && !needs_derivation(req) {
        return Ok(lines::SourceFeatures::not_needed(
            "not used by face_centric with a conceptual-mesh JSON for every area",
        ));
    }
    let areas: Vec<_> = geometry
        .areas
        .iter()
        .filter(|area| area.is_2d == Some(true))
        .filter(|area| req.areas.is_empty() || req.areas.contains(&area.name))
        .map(|area| area.name.as_str())
        .collect();
    let src = lines::read_source_features(source_hdf, &areas)?;
    if source_hdf.is_some()
        && src.source.is_none()
        && src.skipped.is_empty()
        && req.profile.is_some_and(Profile::official_equivalent)
    {
        return Err(PipelineError::Usage(format!(
            "--profile {} requires reading the supplied source geometry HDF: {}",
            req.resolved_profile().as_str(),
            src.unavailable
                .as_deref()
                .unwrap_or("source feature tables were not read")
        )));
    }
    let tolerated = |s: &crate::export::SkippedFeature| {
        req.resolved_profile() == Profile::Ras2025Exact && degenerate_breakline_skip(s)
    };
    if src.skipped.iter().any(|s| !tolerated(s))
        && req.profile.is_some_and(Profile::official_equivalent)
    {
        let details = src
            .skipped
            .iter()
            .map(ToString::to_string)
            .collect::<Vec<_>>();
        return Err(PipelineError::Usage(format!(
            "--profile {} requires complete source geometry HDF features; skipped {}",
            req.resolved_profile().as_str(),
            details.join("; ")
        )));
    }
    Ok(src)
}

/// A source breakline row the reader skipped because it has fewer than two
/// distinct vertices (HEC-RAS 7.0.1 writes a breakline drawn as `BreakLine
/// Polyline= 0` as a zero-vertex row). The 7.x-to-RAS2025 mapping has nothing
/// to derive an arc from such a line and drops it, so `ras2025-exact` accepts
/// the skip (the label still records `source-hdf-features-skipped`).
/// `hec701-exact` refuses it: the 7.0.1 mesh it must reproduce is not matched
/// for such geometries here.
fn degenerate_breakline_skip(s: &crate::export::SkippedFeature) -> bool {
    s.group == "Geometry/2D Flow Area Break Lines"
        && s.reason == "fewer than 2 distinct feature vertices"
}

/// The source HDF's root `Units System`; `None` without the `hdf5` feature
/// or when the file declares none.
pub fn source_hdf_units(source_hdf: Option<&Path>) -> Result<Option<Units>, PipelineError> {
    #[cfg(feature = "hdf5")]
    if let Some(p) = source_hdf {
        let s = crate::export::reader::read_units_system(&fsx::hdf_path(p)?)?;
        return Ok(Units::from_hdf_name(&s));
    }
    let _ = source_hdf;
    Ok(None)
}

/// Resolve units for the output and check any participating HDF feature source.
pub(crate) fn resolve_mesh_units(
    req: &MeshRequest,
    source_hdf: Option<&Path>,
    src: &lines::SourceFeatures,
    replace: bool,
) -> Result<ResolvedUnits, PipelineError> {
    let hdf_units = if replace {
        source_hdf_units(source_hdf)?
    } else {
        None
    };
    let mut units = resolve_units(req, hdf_units)?;
    if !replace
        && req.resolved_profile().official_equivalent()
        && source_hdf_units(src.source.as_deref())?
            .is_some_and(|u| u != units.effective.unwrap_or(Units::UsCustomary))
    {
        if req.profile.is_some() {
            return Err(PipelineError::Usage(format!(
                "--profile {} requires matching mesh and source HDF feature units",
                req.resolved_profile().as_str()
            )));
        }
        units.feature_source_unit_conflict = true;
    }
    Ok(units)
}

/// Every area's warnings.
pub fn area_warnings(areas: &[MeshedArea]) -> Vec<String> {
    areas.iter().flat_map(|a| a.warnings.clone()).collect()
}

#[cfg(feature = "hdf5")]
#[derive(Debug, serde::Serialize)]
struct InputWarning {
    field: &'static str,
    message: String,
}

#[cfg(feature = "hdf5")]
#[derive(Default)]
struct ProjectionInput {
    output: projection::Resolved,
    warnings: Vec<InputWarning>,
}

#[cfg(feature = "hdf5")]
impl ProjectionInput {
    fn record(&self, manifest: &mut Value, exact: bool) {
        if !self.warnings.is_empty() {
            manifest["input_warnings"] = json!(self.warnings);
        }
        if self.output.invalid_wkt && exact {
            let mut reasons: Vec<String> = manifest["equivalence_reasons"]
                .as_array()
                .into_iter()
                .flatten()
                .filter_map(|reason| reason.as_str().map(str::to_owned))
                .collect();
            reasons.push("invalid-project-projection".into());
            apply_equivalence_reasons(
                manifest,
                &reasons.iter().map(String::as_str).collect::<Vec<_>>(),
            );
        }
    }
}

/// Resolve projection metadata once for writing or dry-run qualification.
#[cfg(feature = "hdf5")]
fn projection_input(
    req: &MeshRequest,
    source_hdf: Option<&Path>,
    src: &lines::SourceFeatures,
    replace: bool,
) -> Result<ProjectionInput, PipelineError> {
    let mut result = ProjectionInput::default();
    if let Some(path) = src.source.as_deref()
        && let Some(message) =
            crate::export::reader::source_projection_warning(&fsx::hdf_path(path)?)?
    {
        result.warnings.push(InputWarning {
            field: "Projection",
            message,
        });
    }
    if replace {
        return Ok(result);
    }

    let from_hdf = source_hdf
        .filter(|_| src.source.is_some() || src.skipped.is_empty())
        .map(|p| {
            Ok::<_, PipelineError>((
                crate::export::reader::read_projection(&fsx::hdf_path(p)?)?,
                p.to_path_buf(),
            ))
        })
        .transpose()?;
    result.output = projection::resolve(&req.geometry, from_hdf)?;
    if result.output.invalid_wkt
        && let Some(message) = &result.output.warning
    {
        if req.profile.is_some_and(Profile::official_equivalent) {
            return Err(PipelineError::Usage(message.clone()));
        }
        result.warnings.push(InputWarning {
            field: "Projection",
            message: message.clone(),
        });
    }
    Ok(result)
}

/// Mesh and validate, returning the manifest without writing anything.
pub fn dry_run(req: &MeshRequest) -> Result<Value, PipelineError> {
    let bytes = std::fs::read(&req.geometry).map_err(|e| fsx::io_err(&req.geometry, e))?;
    let g = gtext::parse(&text::decode(&bytes)).map_err(|e| PipelineError::Text(e.to_string()))?;
    let source_hdf = resolve_source_hdf(req)?;
    let replace = match req.hdf_mode {
        HdfMode::Standalone => false,
        HdfMode::Auto | HdfMode::Replace => source_hdf.is_some(),
    };
    let src = source_features(req, &g, source_hdf.as_deref())?;
    #[cfg(feature = "hdf5")]
    let projection = projection_input(req, source_hdf.as_deref(), &src, replace)?;
    let units = resolve_mesh_units(req, source_hdf.as_deref(), &src, replace)?;
    let areas = mesh_geometry(&g, &with_units(req, &units), &src)?;
    let mut m = manifest_for_areas(req, &areas, &units, source_hdf.as_deref(), &src);
    #[cfg(feature = "hdf5")]
    projection.record(&mut m, req.resolved_profile().official_equivalent());
    m["dry_run"] = json!(true);
    m["units"] = units_json(&units);
    m["inputs"] = json!({
        "geometry_text": {"path": req.geometry.display().to_string(), "sha256": fsx::sha256_bytes(&bytes), "bytes": bytes.len()},
        "geometry_hdf": source_hdf.as_ref().map(|p| json!({"path": p.display().to_string(), "read_for_enforced_lines": src.source.is_some() && src.skipped.is_empty()})),
    });
    m["areas"] = Value::Array(areas.iter().map(|a| a.info.clone()).collect());
    m["validation_passed"] = json!(validation_summary(&areas).is_none());
    let mut warnings = area_warnings(&areas);
    warnings.extend(src.skip_warnings());
    m["warnings"] = json!(warnings);
    Ok(m)
}

pub(crate) fn manifest_for_areas(
    req: &MeshRequest,
    areas: &[MeshedArea],
    units: &ResolvedUnits,
    source_hdf: Option<&Path>,
    src: &lines::SourceFeatures,
) -> Value {
    let mut manifest = manifest_base(req);
    if !src.skipped.is_empty() {
        manifest["skipped_source_features"] = json!(src.skipped);
    }
    if req.resolved_profile().official_equivalent() {
        let mut reasons = req.equivalence_reasons();
        if !src.skipped.is_empty() {
            reasons.push("source-hdf-features-skipped");
        }
        if units.project_unit_conflict {
            reasons.push("project-unit-conflict");
        }
        if units.feature_source_unit_conflict {
            reasons.push("feature-source-unit-conflict");
        }
        let derived = areas.iter().any(|area| {
            area.equivalence_reasons
                .contains(&"derived-7x-conceptual-input")
        });
        if req.resolved_profile().is_hec_legacy_exact() || derived {
            if src.source_skipped(source_hdf) {
                reasons.push("source-hdf-skipped");
            } else if source_hdf.is_none() && req.resolved_profile().is_hec_legacy_exact() {
                manifest["equivalence_input_scope"] = json!("geometry-text-only");
            }
        }
        if req.resolved_profile().is_hec_legacy_exact()
            && areas
                .iter()
                .any(|area| area.info["repair"]["complete"] == false)
        {
            reasons.push("repair-incomplete");
        }
        if validation_summary(areas).is_some() {
            reasons.push("mesh-validation-failed");
        }
        for &reason in areas.iter().flat_map(|area| &area.equivalence_reasons) {
            if !reasons.contains(&reason) {
                reasons.push(reason);
            }
        }
        apply_equivalence_reasons(&mut manifest, &reasons);
    }
    manifest
}

/// Qualify a profile report when the inputs or run depart from its contract.
pub fn apply_equivalence_reasons(metadata: &mut Value, reasons: &[&str]) {
    if !reasons.is_empty() {
        metadata["official_equivalent"] = json!(false);
        let details = reasons.iter().map(|&reason| match reason {
            "hec-math-pow-x86-unresolved" => "x86 .NET Framework Math.Pow helper was unavailable or failed to answer (fallback arithmetic can still produce matching output)",
            "hec-math-pow-x64-unresolved" => "x64 .NET Framework Math.Pow runtime was unavailable or failed to answer (fallback arithmetic can still produce matching output)",
            "hec-math-pow-x86-unverified-helper" => "x86 .NET Framework Math.Pow helper supplied answers without verified identity and host compatibility",
            "text-only-structures-unrepresented" => "text-only-structures-unrepresented (geometry text only: a structure centerline HEC-RAS 7.0.1 enforces from the geometry HDF is not enforced)",
            "hec-math-pow-x64-unverified-runtime" => "x64 .NET Framework Math.Pow runtime supplied answers without verified host compatibility",
            _ => reason,
        }).collect::<Vec<_>>();
        metadata["label"] = json!(format!("Not official-equivalent: {}", details.join(", ")));
        metadata["equivalence_reasons"] = json!(reasons);
    }
}

/// Fields every manifest carries.
pub fn manifest_base(req: &MeshRequest) -> Value {
    let now = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map_or(0, |d| d.as_secs());
    let mut manifest = json!({
        "schema": "fast-mesh-run-manifest/v1",
        "tool": {
            "name": env!("CARGO_PKG_NAME"),
            "version": env!("CARGO_PKG_VERSION"),
            "git_commit": option_env!("FAST_MESH_GIT_SHA"),
            "hdf5_feature": cfg!(feature = "hdf5"),
        },
        "command": req.command,
        "started_unix": now,
        "started_dss_utc": dss_now(),
        "mode": req.mode.as_str(),
        "profile": req.resolved_profile().as_str(),
        "label": req.resolved_profile().label(),
        "official_equivalent": req.resolved_profile().official_equivalent(),
        "seed_source": match req.seeds { SeedSource::Generated => "generated", SeedSource::Stored => "stored" },
        "enforce_breaklines": req.enforce_breaklines,
        "seed_rules": format!("{:?}", req.seed_rules),
        // Null: no flag was given (see `areas[].locked` and `lock_source`).
        "lock": req.lock,
        "force": req.force,
        "repair": match &req.repair {
            Some(r) => json!({"enabled": true, "schema": repair::REPAIR_SCHEMA, "options": r.json()}),
            None => json!({"enabled": false}),
        },
        "target": "HEC-RAS 7.x geometry (7.0.1 layout)",
    });
    if req.resolved_profile().is_hec_legacy_exact() && req.repair.is_some() {
        manifest["input_modified_by"] = json!("ras-commander-repair");
        let ver = if req.resolved_profile() == Profile::Hec702Exact {
            "7.0.2"
        } else {
            "7.0.1"
        };
        manifest["label"] = json!(format!(
            "HEC-RAS {ver} equivalent from RAS Commander-repaired inputs"
        ));
    }
    apply_equivalence_reasons(&mut manifest, &req.equivalence_reasons());
    manifest
}

#[cfg(test)]
mod tests {
    use super::*;

    static NO_HDF: std::sync::LazyLock<lines::SourceFeatures> =
        std::sync::LazyLock::new(|| lines::SourceFeatures::unavailable("no source geometry HDF"));

    /// A 2D area (100 x 60 ft, 10 ft spacing) with a few stored seeds.
    pub(crate) const G: &str = "Geom Title=t\nProgram Version=6.30\nStorage Area=Box,50,30\nStorage Area Surface Line= 5 \n              0.              0.\n              0.             60.\n            100.             60.\n            100.              0.\n              0.              0.\nStorage Area Type= 0 \nStorage Area Is2D=-1\nStorage Area Point Generation Data=,,10,10\nStorage Area 2D Points= 4 \n             25.             15.             75.             15.\n             25.             45.             75.             45.\nStorage Area 2D PointsPerimeterTime=26Dec2019 14:42:44\nStorage Area Mannings=0.05\n2D Cell Volume Filter Tolerance=0.01\n2D Face Min Length Ratio=0.05\n\nStorage Area=Pond\nStorage Area Is2D=0\n";

    /// TXB4 (Brazos BLE) stores three breaklines with no vertices; the reader
    /// skips them as degenerate. Only those breakline skips are accepted, and
    /// only by `ras2025-exact` (see `source_features`).
    /// Only `hec702-exact` with an in-process `Ras.exe` mesh (x87 TIN
    /// arithmetic) evaluates ghost centers with x87; every other case keeps
    /// the mesher's hints byte for byte.
    #[test]
    fn x87_ghost_centers_only_for_hec702_exact_in_process() {
        use crate::legacy::mesh_tin::TinArithmetic;
        use crate::table_layout::{GhostCenterRule, LayoutHints};
        let fans = LayoutHints {
            fan_start: vec![3, u32::MAX],
            ..Default::default()
        };
        for p in Profile::ALL {
            for arith in [TinArithmetic::Double, TinArithmetic::X87Extended] {
                for hints in [None, Some(fans.clone())] {
                    let got = profile_layout(p, arith, hints.clone());
                    if p == Profile::Hec702Exact && arith == TinArithmetic::X87Extended {
                        let got = got.expect("hec702-exact hints");
                        assert_eq!(got.ghost_center, GhostCenterRule::X87Ext64);
                        assert_eq!(
                            got.fan_start,
                            hints.map(|h| h.fan_start).unwrap_or_default()
                        );
                    } else {
                        assert_eq!(got, hints, "{p:?} {arith:?} keeps the mesher's hints");
                    }
                }
            }
        }
        // The host threshold the TIN uses decides the arithmetic.
        let host = crate::legacy::TargetHost::RasExe;
        assert_eq!(host.tin_arithmetic(5500), TinArithmetic::X87Extended);
        assert_eq!(host.tin_arithmetic(5501), TinArithmetic::Double);
        assert_eq!(
            crate::legacy::TargetHost::RasMapper.tin_arithmetic(10),
            TinArithmetic::Double
        );
    }

    #[test]
    fn only_degenerate_breakline_skips_are_tolerated() {
        let skip = |group: &str, reason: &str| crate::export::SkippedFeature {
            group: group.into(),
            dataset: "Polyline Points".into(),
            row: Some(1204),
            name: Some("Road 162".into()),
            reason: reason.into(),
        };
        let bl = "Geometry/2D Flow Area Break Lines";
        assert!(degenerate_breakline_skip(&skip(
            bl,
            "fewer than 2 distinct feature vertices"
        )));
        assert!(!degenerate_breakline_skip(&skip(
            bl,
            "non-finite coordinate"
        )));
        assert!(!degenerate_breakline_skip(&skip(
            "Geometry/2D Flow Areas",
            "fewer than 2 distinct feature vertices"
        )));
    }

    #[test]
    fn only_hec701_exact_accepts_face_crossings() {
        let mut m = crate::topology::tests::grid2x2();
        let fi = m.faces.iter().position(|f| m.is_ghost(f.cell1)).unwrap();
        m.faces[fi].interior = vec![[1.5, 1.5]];
        let base = validate::validate(&m, &ValidationOptions::default());
        let n = base.count("face_crossing");
        assert!(n > 0 && base.error_count() >= n);
        let mut exact = base.clone();
        apply_profile_rules(&mut exact, Profile::Hec701Exact);
        assert_eq!(exact.error_count(), base.error_count() - n);
        let v = validation_json(&exact);
        assert_eq!(v["accepted"][0]["code"], "face_crossing");
        assert_eq!(v["accepted"][0]["count"], n);
        assert_eq!(v["accepted"][0]["rule"], HEC701_ACCEPTS_FACE_CROSSINGS);
        let mut other = base.clone();
        apply_profile_rules(&mut other, Profile::Ras2025Exact);
        assert_eq!(other.error_count(), base.error_count());
        assert_eq!(validation_json(&other)["accepted"], json!([]));
    }

    #[test]
    fn hec_text_input_scope_and_numbering_evidence() {
        let g = gtext::parse(G).unwrap();
        let req = MeshRequest::new("a.g01", Output::DryRun);
        let units = resolve_units(&req, None).unwrap();
        let mut areas = mesh_geometry(&g, &req, &NO_HDF).unwrap();
        let manifest = manifest_for_areas(&req, &areas, &units, None, &NO_HDF);
        assert_eq!(manifest["equivalence_input_scope"], "geometry-text-only");
        areas[0].equivalence_reasons.push("hec-numbering-fallback");
        let manifest = manifest_for_areas(&req, &areas, &units, None, &NO_HDF);
        assert_eq!(manifest["official_equivalent"], false);
        assert!(
            manifest["equivalence_reasons"]
                .as_array()
                .unwrap()
                .iter()
                .any(|reason| reason == "hec-numbering-fallback")
        );
    }

    /// Text-only: a lateral structure ending in the area is enforced by
    /// HEC-RAS 7.0.1 from the geometry HDF, so the run is not
    /// official-equivalent; an SA/2D connection in the text is enforced and
    /// keeps the claim.
    #[test]
    fn text_only_runs_name_structures_they_cannot_enforce() {
        let req = MeshRequest::new("a.g01", Output::DryRun);
        let units = resolve_units(&req, None).unwrap();
        let conn = format!(
            "{G}\nConnection=c,0,0\nConnection Line=2\n              10              10              90              50\n\
             Connection Up SA=Box\nConnection Dn SA=Box\n"
        );
        let g = gtext::parse(&conn).unwrap();
        let areas = mesh_geometry(&g, &req, &NO_HDF).unwrap();
        assert_eq!(
            areas[0].info["enforced_lines"]["structure_source"],
            "geometry text"
        );
        assert_eq!(
            areas[0].info["enforced_lines"]["structures"][0],
            "#0 Connection c"
        );
        let manifest = manifest_for_areas(&req, &areas, &units, None, &NO_HDF);
        let reasons = |m: &Value| -> Vec<String> {
            m["equivalence_reasons"]
                .as_array()
                .into_iter()
                .flatten()
                .filter_map(|r| r.as_str().map(str::to_owned))
                .collect()
        };
        // Other reasons (the host's Math.Pow helper) may apply on a test host.
        assert!(
            !reasons(&manifest).contains(&"text-only-structures-unrepresented".to_string()),
            "{manifest}"
        );
        assert_eq!(manifest["equivalence_input_scope"], "geometry-text-only");

        let lateral = format!(
            "{G}\nRiver Reach=R,1\nType RM Length L Ch R = 6 ,100     ,,,\n\
             Lateral Weir End=                ,                ,        ,Box             \n\
             Lateral Weir Centerline= 0 \n"
        );
        let g = gtext::parse(&lateral).unwrap();
        let areas = mesh_geometry(&g, &req, &NO_HDF).unwrap();
        let manifest = manifest_for_areas(&req, &areas, &units, None, &NO_HDF);
        assert_eq!(manifest["official_equivalent"], false);
        assert!(
            reasons(&manifest).contains(&"text-only-structures-unrepresented".to_string()),
            "{manifest}"
        );
        assert!(
            areas[0]
                .warnings
                .iter()
                .any(|w| w.contains("lateral structure (line")),
            "{:?}",
            areas[0].warnings
        );
    }

    #[cfg(not(feature = "hdf5"))]
    #[test]
    fn unread_source_hdf_is_rejected_or_qualified() {
        let g = gtext::parse(G).unwrap();
        let path = Path::new("supplied.g01.hdf");
        let mut req = MeshRequest::new("a.g01", Output::DryRun);
        req.profile = Some(Profile::Hec701Exact);
        assert!(
            matches!(source_features(&req, &g, Some(path)), Err(PipelineError::Usage(e))
            if e.contains("requires reading the supplied source geometry HDF"))
        );
        req.profile = None;
        let src = source_features(&req, &g, Some(path)).unwrap();
        let units = resolve_mesh_units(&req, Some(path), &src, false).unwrap();
        let areas = mesh_geometry(&g, &req, &src).unwrap();
        let manifest = manifest_for_areas(&req, &areas, &units, Some(path), &src);
        assert_eq!(manifest["official_equivalent"], false);
        assert!(
            manifest["equivalence_reasons"]
                .as_array()
                .unwrap()
                .iter()
                .any(|reason| reason == "source-hdf-skipped")
        );
        assert!(manifest.get("equivalence_input_scope").is_none());
    }

    /// A clockwise text perimeter is reversed the way HEC-RAS reverses it:
    /// the first vertex stays first (and closes the ring).
    #[test]
    fn ccw_closed_keeps_the_first_vertex() {
        let cw = [
            [0.0, 0.0],
            [0.0, 60.0],
            [100.0, 60.0],
            [100.0, 0.0],
            [0.0, 0.0],
        ];
        let ccw = ccw_closed(&cw);
        assert_eq!(
            ccw,
            vec![
                [0.0, 0.0],
                [100.0, 0.0],
                [100.0, 60.0],
                [0.0, 60.0],
                [0.0, 0.0]
            ]
        );
        assert_eq!(ccw_closed(&ccw), ccw);
    }

    #[test]
    fn legacy_generated_and_stored() {
        let g = gtext::parse(G).unwrap();
        let mut req = MeshRequest::new("x.g01", Output::DryRun);
        let areas = mesh_geometry(&g, &req, &NO_HDF).unwrap();
        assert_eq!(areas.len(), 1);
        let a = &areas[0];
        assert_eq!(a.export.mesh.n_real_cells(), 60); // 10 x 6 lattice
        assert_eq!(a.validation.error_count(), 0);
        assert_eq!(a.text_edit.seeds, a.export.mesh.centers);
        assert!(!a.export.locked, "the text has no 2D Locked key");
        assert_eq!(a.export.settings.mann, 0.05);
        assert_eq!(a.export.settings.spacing_dx, 10.0);
        assert!(geom::signed_area(&a.export.perimeter) > 0.0);
        assert_eq!(a.export.perimeter.first(), a.export.perimeter.last());
        req.seeds = SeedSource::Stored;
        let s = mesh_geometry(&g, &req, &NO_HDF).unwrap();
        assert_eq!(s[0].export.mesh.n_real_cells(), 4);
        // The edited text round-trips through the verifier.
        let out = text::apply(G, std::slice::from_ref(&s[0].text_edit)).unwrap();
        text::verify(G, &out, std::slice::from_ref(&s[0].text_edit)).unwrap();
    }

    /// Without a flag a `legacy_701` area keeps the lock of its text, and the
    /// flags decide over any text. `face_centric` locks unless told not to.
    /// Without a flag both refuse a text whose lock is invalid or contradictory.
    #[test]
    fn the_lock_is_the_texts_unless_a_flag_sets_it() {
        let key = |line: &str| {
            G.replacen(
                "2D Cell Volume Filter Tolerance=0.01\n",
                &format!("2D Cell Volume Filter Tolerance=0.01\n{line}"),
                1,
            )
        };
        let refused = |line: &str, error: &PipelineError| {
            assert!(matches!(error, PipelineError::Settings { .. }), "{error}");
            let values: Vec<_> = line.lines().map(|l| &l["2D Locked=".len()..]).collect();
            let error = error.to_string();
            assert!(error.contains(&format!("2D Locked={} is", values.join(" and "))));
            let accepted = "-1, 1, true (locked), 0, false (not locked)";
            assert!(error.contains(accepted), "{error}");
        };
        for (line, authored) in [
            ("", Some(false)),
            ("2D Locked=0\n", Some(false)),
            ("2D Locked=-1\n", Some(true)),
            ("2D Locked=1\n", Some(true)),
            ("2D Locked=true\n", Some(true)),
            ("2D Locked=-1\n2D Locked=1\n", Some(true)),
            ("2D Locked=0\n2D Locked=0\n", Some(false)),
            ("2D Locked=maybe\n", None),
            ("2D Locked=\n", None),
            ("2D Locked=0\n2D Locked=-1\n", None),
            ("2D Locked=-1\n2D Locked=0\n", None),
        ] {
            let text = key(line);
            let g = gtext::parse(&text).unwrap();
            for lock in [None, Some(true), Some(false)] {
                let mut req = MeshRequest::new("x.g01", Output::DryRun);
                req.seeds = SeedSource::Stored;
                req.lock = lock;
                let areas = mesh_geometry(&g, &req, &NO_HDF);
                let Some(want) = lock.or(authored) else {
                    let error = areas.unwrap_err();
                    refused(line, &error);
                    continue;
                };
                let a = &areas.unwrap()[0];
                let source = lock.map_or("geometry text", |_| "command line");
                assert_eq!(a.export.locked, want, "{line:?} {lock:?}");
                assert_eq!(a.info["locked"], want);
                assert_eq!(a.info["lock_source"], source);
                let edit = std::slice::from_ref(&a.text_edit);
                let new = text::apply(&text, edit).unwrap();
                text::verify(&text, &new, edit).unwrap();
                let written = gtext::parse(&new).unwrap().areas[0]
                    .keys
                    .get("2D Locked")
                    .cloned();
                let unlocked = line.contains("2D Locked=0\n").then_some("0");
                let expected = if want { Some("-1") } else { unlocked };
                assert_eq!(written.as_deref(), expected, "{line:?} {lock:?}");
            }
        }
        for (line, valid) in [
            ("2D Locked=0\n", true),
            ("2D Locked=maybe\n", false),
            ("2D Locked=0\n2D Locked=-1\n", false),
        ] {
            let g = gtext::parse(&key(line)).unwrap();
            for (lock, want) in [(None, true), (Some(true), true), (Some(false), false)] {
                let mut req = MeshRequest::new("x.g01", Output::DryRun);
                req.mode = Mode::FaceCentric;
                req.lock = lock;
                let areas = mesh_geometry(&g, &req, &NO_HDF);
                if lock.is_none() && !valid {
                    refused(line, &areas.unwrap_err());
                    continue;
                }
                let locked = areas.unwrap()[0].export.locked;
                assert_eq!(locked, want, "face_centric {line:?} {lock:?}");
            }
        }
    }

    /// HEC-RAS rebuilds an unlocked area from its seeds. A run whose mesh that
    /// does not give back says so, unless the user chose the lock; so does an
    /// HDF-only run whose lock is not the text's.
    #[test]
    fn a_lock_that_does_not_fit_the_run_warns() {
        let g = gtext::parse(G).unwrap();
        let warned = |set: &dyn Fn(&mut MeshRequest)| {
            let mut req = MeshRequest::new("x.g01", Output::DryRun);
            req.seeds = SeedSource::Stored;
            set(&mut req);
            let areas = mesh_geometry(&g, &req, &NO_HDF).unwrap();
            let locks = areas[0].warnings.iter().filter(|w| w.contains("lock"));
            locks.cloned().collect::<Vec<_>>()
        };
        assert!(warned(&|_| ()).is_empty());
        let w = warned(&|r| r.enforce_breaklines = false);
        assert!(
            w.len() == 1 && w[0].contains("--no-enforce-breaklines"),
            "{w:?}"
        );
        let mapper = |r: &mut MeshRequest| r.numbering = legacy::TargetHost::RasMapper;
        let w = warned(&mapper);
        assert!(
            w.len() == 1 && w[0].contains("--numbering rasmapper"),
            "{w:?}"
        );
        for lock in [true, false] {
            let w = warned(&|r| {
                mapper(r);
                r.lock = Some(lock);
            });
            assert!(w.is_empty(), "{w:?}");
        }
        let hdf_only = |lock: Option<bool>| {
            warned(&|r| {
                r.output = Output::HdfOnly {
                    hdf: "x.hdf".into(),
                };
                r.lock = lock;
            })
        };
        assert!(hdf_only(None).is_empty() && hdf_only(Some(false)).is_empty());
        let w = hdf_only(Some(true));
        assert!(w.len() == 1 && w[0].contains("need both to agree"), "{w:?}");
        // A flag does not make a text without a valid lock agree with the HDF.
        for value in ["maybe", "0 and -1"] {
            let mut a = g.areas[0].clone();
            a.keys.insert("2D Locked".into(), value.into());
            let hdf = "x.hdf".into();
            let req = MeshRequest::new("x.g01", Output::HdfOnly { hdf });
            for locked in [true, false] {
                let w = hdf_only_lock_warning(&a, &req, locked).unwrap();
                assert!(
                    w.contains("without a valid lock in the geometry text"),
                    "{w}"
                );
            }
        }

        // face_centric: the same HDF-only check, without the rebuild warning.
        let face_centric = |locked_text: bool, hdf_only: bool, lock: Option<bool>| {
            let mut g = g.clone();
            if locked_text {
                let keys = &mut g.areas[0].keys;
                keys.insert("2D Locked".into(), "-1".into());
            }
            let mut req = MeshRequest::new("x.g01", Output::DryRun);
            req.mode = Mode::FaceCentric;
            req.lock = lock;
            if hdf_only {
                req.output = Output::HdfOnly {
                    hdf: "x.hdf".into(),
                };
            }
            let areas = mesh_geometry(&g, &req, &NO_HDF).unwrap();
            let warnings = areas.iter().flat_map(|a| &a.warnings);
            let found = warnings.filter(|w| w.contains("need both to agree"));
            found.cloned().collect::<Vec<_>>()
        };
        let only_hdf = Some(": locked in the HDF but not locked in the geometry text");
        let only_text = Some(": not locked in the HDF but locked in the geometry text");
        for (locked_text, lock, says) in [
            (false, None, only_hdf),
            (false, Some(true), only_hdf),
            (false, Some(false), None),
            (true, None, None),
            (true, Some(false), only_text),
        ] {
            let w = face_centric(locked_text, true, lock);
            assert_eq!(w.len(), usize::from(says.is_some()), "{w:?}");
            assert!(says.is_none_or(|s| w[0].contains(s)), "{w:?}");
            assert!(face_centric(locked_text, false, lock).is_empty());
        }
    }

    /// What a cold build says of refinement regions is what they do: they shape
    /// generated seeds, and the mesh of stored seeds is the same with and
    /// without them.
    #[test]
    fn cold_build_warning_matches_what_refinement_regions_do() {
        let g = gtext::parse(G).unwrap();
        let region = lines::Feature {
            attributes: [
                ("Name", json!("fine")),
                ("Spacing dx", json!(4.0)),
                ("Spacing dy", json!(4.0)),
            ]
            .into_iter()
            .map(|(k, v)| (k.to_string(), v))
            .collect(),
            points: vec![[30., 15.], [70., 15.], [70., 45.], [30., 45.], [30., 15.]],
            ..Default::default()
        };
        let with_region = lines::SourceFeatures {
            source: Some("x.g01.hdf".into()),
            breaklines: Some(Vec::new()),
            regions: Some(vec![region]),
            structures: Some(Vec::new()),
            ..Default::default()
        };
        for (seeds, same, says) in [
            (
                SeedSource::Stored,
                true,
                "does not depend on refinement regions",
            ),
            (SeedSource::Generated, false, "--seeds stored"),
        ] {
            let mut req = MeshRequest::new("x.g01", Output::DryRun);
            req.seeds = seeds;
            let cold = &mesh_geometry(&g, &req, &NO_HDF).unwrap()[0];
            let full = &mesh_geometry(&g, &req, &with_region).unwrap()[0];
            let regions = &full.info["enforced_lines"]["refinement_regions"];
            assert_ne!(*regions, Value::Null, "{}", full.info["enforced_lines"]);
            let (a, b) = (&cold.export.mesh, &full.export.mesh);
            assert_eq!(
                (&a.cells, &a.facepoints) == (&b.cells, &b.facepoints),
                same,
                "{seeds:?}"
            );
            assert!(full.warnings.is_empty(), "{:?}", full.warnings);
            assert_eq!(cold.warnings.len(), 1, "{:?}", cold.warnings);
            assert!(cold.warnings[0].contains(says), "{:?}", cold.warnings);
        }
    }

    #[test]
    fn stored_seeds_need_no_spacing() {
        let text = G.replace("Storage Area Point Generation Data=,,10,10\n", "");
        let g = gtext::parse(&text).unwrap();
        let mut req = MeshRequest::new("x.g01", Output::DryRun);
        assert!(matches!(
            mesh_geometry(&g, &req, &NO_HDF),
            Err(PipelineError::Settings { .. })
        ));
        req.seeds = SeedSource::Stored;
        let a = mesh_geometry(&g, &req, &NO_HDF).unwrap();
        assert_eq!(a[0].export.mesh.n_real_cells(), 4);
        assert_eq!(a[0].info["settings"], Value::Null);
    }

    #[test]
    fn project_units_with_bare_file_name() {
        // A bare file name resolves against the current directory, not an empty path.
        assert!(project_units(Path::new("no-such-geometry.g01")).is_ok());
    }

    #[test]
    fn area_selection_errors_are_typed() {
        let g = gtext::parse(G).unwrap();
        let mut req = MeshRequest::new("x.g01", Output::DryRun);
        req.areas = vec!["Pond".into()];
        assert!(matches!(
            mesh_geometry(&g, &req, &NO_HDF),
            Err(PipelineError::Input(_))
        ));
        req.areas.clear();
        req.mode = Mode::FaceCentric;
        // Without --conceptual the area's conceptual mesh is derived.
        assert!(mesh_geometry(&g, &req, &NO_HDF).is_ok());
        req.region_type = Some("cartesian".into());
        assert!(matches!(
            mesh_geometry(&g, &req, &NO_HDF),
            Err(PipelineError::Unsupported(_))
        ));
        req.region_type = Some("bogus".into());
        assert!(matches!(
            mesh_geometry(&g, &req, &NO_HDF),
            Err(PipelineError::Usage(_))
        ));
        req.region_type = None;
        // Ambiguous conceptual inputs are refused before any file is read.
        let c = |area: Option<&str>, p: &str| Conceptual {
            area: area.map(String::from),
            path: PathBuf::from(p),
        };
        for inputs in [
            vec![c(Some("Box"), "a.json"), c(Some("Box"), "b.json")],
            vec![c(Some("Box"), "a.json"), c(None, "b.json")],
        ] {
            req.conceptual = inputs;
            let e = mesh_geometry(&g, &req, &NO_HDF).unwrap_err();
            assert!(matches!(e, PipelineError::Usage(_)), "{e}");
        }
    }

    /// `rascmdr-7x` on a geometry without tags meshes exactly as `ras2025-exact`,
    /// never claims equivalence, records an empty tag section, and refuses a
    /// sidecar that names no feature.
    #[test]
    fn rascmdr_7x_without_tags_matches_ras2025_exact() {
        let g = gtext::parse(G).unwrap();
        let mut exact = MeshRequest::new("x.g01", Output::DryRun);
        exact.mode = Mode::FaceCentric;
        exact.profile = Some(Profile::Ras2025Exact);
        let mut tagged = exact.clone();
        tagged.profile = Some(Profile::Rascmdr7x);
        tagged.check_profile().unwrap();
        let a = mesh_geometry(&g, &exact, &NO_HDF).unwrap();
        let b = mesh_geometry(&g, &tagged, &NO_HDF).unwrap();
        assert_eq!(a.len(), b.len());
        for (x, y) in a.iter().zip(&b) {
            assert_eq!(x.export.mesh.facepoints, y.export.mesh.facepoints);
            assert_eq!(x.text_edit.seeds, y.text_edit.seeds);
            assert!(x.info["derivation"].get("tags").is_none());
            assert_eq!(y.info["derivation"]["tags"]["schema"], "fast-mesh-tags/v0");
        }
        let m = manifest_base(&tagged);
        assert_eq!(m["official_equivalent"], false);
        assert_eq!(
            m["label"],
            "RAS2025-type mesh for HEC-RAS 7.x, not an official equivalent"
        );
        // A sidecar naming no feature is a typed input error.
        let dir = std::env::temp_dir().join(format!("fm-tags-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let side = dir.join("x.fastmesh.json");
        std::fs::write(
            &side,
            r#"{"schema":"fast-mesh-tags/v0","breaklines":{"No such line":"[hg]"}}"#,
        )
        .unwrap();
        tagged.tags = Some(side.clone());
        let e = mesh_geometry(&g, &tagged, &NO_HDF).unwrap_err();
        assert!(
            matches!(&e, PipelineError::Input(m) if m.contains("sidecar-unknown-name")),
            "{e}"
        );
        // --tags with another profile is a usage error.
        exact.tags = Some(side);
        assert!(matches!(
            exact.check_profile(),
            Err(PipelineError::Usage(_))
        ));
        let _ = std::fs::remove_dir_all(dir);
    }

    /// `face_centric` without `--conceptual`: the conceptual mesh is derived
    /// from the 7.x area (fast-mesh's own mapping), recorded in the manifest
    /// section and serialized for audit; re-meshing that JSON gives the same
    /// mesh.
    #[test]
    fn face_centric_derives_the_conceptual_mesh_from_701_geometry() {
        let g = gtext::parse(G).unwrap();
        let mut req = MeshRequest::new("x.g01", Output::DryRun);
        req.mode = Mode::FaceCentric;
        let areas = mesh_geometry(&g, &req, &NO_HDF).unwrap();
        let a = &areas[0];
        assert_eq!(a.validation.error_count(), 0, "{:?}", a.validation.counts);
        assert_eq!(
            a.info["conceptual_input"]["source"],
            "derived from HEC-RAS 7.x geometry"
        );
        assert_eq!(
            a.info["derivation"]["mapping"],
            face_centric::from701::MAPPING
        );
        assert_eq!(a.info["derivation"]["cell_size"], 10.0);
        assert!(a.conceptual_input.is_none());
        let d = a.derived_conceptual.as_ref().unwrap();
        assert_eq!(d.file_name, "x.g01.Box.conceptual.json");
        assert_eq!(d.sha256, fsx::sha256_bytes(&d.bytes));
        // The serialized conceptual mesh is a valid input that meshes the same.
        let input = FaceCentricInput::from_json(std::str::from_utf8(&d.bytes).unwrap()).unwrap();
        let again = face_centric::generate(&input).unwrap();
        let centers = text::round_points(&again.topology.centers).unwrap();
        assert_eq!(centers, a.text_edit.seeds);
        // The perimeter is the 7.x perimeter (100 x 60).
        assert!((geom::signed_area(&a.export.perimeter) - 6000.0).abs() < 1e-6);
    }

    fn rows(points: &[Point]) -> String {
        let rows = points.iter().map(|[x, y]| format!("{x:>16}{y:>16}\n"));
        rows.collect()
    }

    fn breakline(name: &str, points: &[Point]) -> String {
        format!(
            "\nBreakLine Name={name}\nBreakLine Polyline= {}\n{}",
            points.len(),
            rows(points)
        )
    }

    /// A supplied line that is not in the derived mesh is named in the warnings,
    /// the record and the validation: an error, unless a documented rule left it
    /// out. The refusal names it too.
    #[test]
    fn lines_missing_from_a_derived_mesh_are_named_and_fail_validation() {
        // The chords of the first two lines cross, which joins the area at 0.1.
        let text = G.to_string()
            + &breakline("bend", &[[65., 45.], [70., 48.], [75., 45.]])
            + &breakline("post", &[[70., 46.5], [70., 40.]])
            + &breakline("stub", &[[30., 30.], [30.05, 30.]])
            + "\nConnection=weir,0,0\nConnection Line=2\n   not a number\nConnection Up SA=Box\n";
        let g = gtext::parse(&text).unwrap();
        let mut req = MeshRequest::new("x.g01", Output::DryRun);
        req.mode = Mode::FaceCentric;
        let areas = mesh_geometry(&g, &req, &NO_HDF).unwrap();
        let a = &areas[0];
        assert_eq!(a.validation.error_count(), 1, "{:?}", a.validation.counts);
        let record = a.info["derivation"]["lost_lines"].as_array().unwrap();
        assert_eq!(record.len(), 2, "{record:?}");
        for (l, code, name) in [
            (&record[0], LINE_DROPPED, "breakline \"stub\""),
            (&record[1], LINE_LOST, "connection \"weir\""),
        ] {
            assert_eq!(l["code"], code);
            assert_eq!(a.validation.count(code), 1);
            let f = a.validation.findings.iter().find(|f| f.code == code);
            assert!(f.unwrap().message.contains(name), "{f:?}");
            let warnings = &a.warnings;
            assert!(warnings.iter().any(|w| w.contains(name)), "{warnings:?}");
        }
        let refusal = validation_summary(&areas).unwrap();
        assert!(refusal.contains("connection \"weir\""), "{refusal}");
    }

    /// Breaklines that add nothing to the derived mesh are named: one with a
    /// single point, and one the perimeter stands in for although it is more
    /// than a merge distance away. Nothing is wrong with the mesh.
    #[test]
    fn breaklines_a_derived_mesh_leaves_out_by_rule_are_named() {
        let text = G.to_string()
            + &breakline("dot", &[[30., 30.]])
            + &breakline("edge", &[[20., 1.], [60., 1.]])
            + &breakline("on", &[[20., 0.], [60., 0.]]);
        let g = gtext::parse(&text).unwrap();
        let mut req = MeshRequest::new("x.g01", Output::DryRun);
        req.mode = Mode::FaceCentric;
        let areas = mesh_geometry(&g, &req, &NO_HDF).unwrap();
        let a = &areas[0];
        assert_eq!(a.validation.error_count(), 0, "{:?}", a.validation.counts);
        let named = |name: &str| a.warnings.iter().filter(|w| w.contains(name)).count();
        assert_eq!(
            [named("\"dot\""), named("\"edge\""), named("\"on\"")],
            [1, 1, 0],
            "{:?}",
            a.warnings
        );
        assert_eq!(a.validation.count(LINE_MOVED), 1);
        let moved = &a.info["derivation"]["moved_lines"];
        assert_eq!(moved.as_array().unwrap().len(), 1, "{moved}");
        assert_eq!(moved[0]["name"], "edge");
        assert_eq!(moved[0]["moved_by"].as_f64().map(f64::round), Some(1.0));
    }

    /// A face can be straight although its line bends: the bends would cross
    /// the next face. The conceptual mesh follows such a line, the mesh does not.
    #[test]
    fn lines_that_faces_cut_short_are_named() {
        let kink = breakline("kink", &[[45., 30.], [46., 34.], [54., 34.], [55., 30.]]);
        let flat = breakline("flat", &[[20., 30.], [25., 30.1], [30., 30.]]);
        let text = G.to_string() + &kink + "BreakLine CellSize Min=20\n" + &flat;
        let g = gtext::parse(&text).unwrap();
        let mut req = MeshRequest::new("x.g01", Output::DryRun);
        req.mode = Mode::FaceCentric;
        let areas = mesh_geometry(&g, &req, &NO_HDF).unwrap();
        let a = &areas[0];
        assert_eq!(a.validation.error_count(), 0, "{:?}", a.validation.counts);
        assert!(a.info["derivation"].get("lost_lines").is_none());
        assert!(a.info["derivation"].get("moved_lines").is_none());
        let lines = a.info["straightened_lines"].as_array().unwrap();
        assert_eq!(lines.len(), 1, "{lines:?}");
        assert_eq!(lines[0]["line"], "breakline \"kink\"");
        assert!((lines[0]["moved_by"].as_f64().unwrap() - 4.0).abs() < 1e-6);
        assert_eq!(a.validation.count(LINE_STRAIGHTENED), 1);
        assert_eq!(a.validation.count(LINE_MOVED), 0);
        let said = "\"kink\": 4 away near (50.000, 34.000), 40% of a face length of 10 (manifest";
        assert!(
            a.warnings.iter().any(|w| w.contains(said)),
            "{:?}",
            a.warnings
        );
    }

    /// [`G`] with another perimeter.
    fn with_perimeter(ring: &[Point]) -> String {
        let (before, rest) = G.split_once(" 5 \n").unwrap();
        let (_, after) = rest.split_once("Storage Area Type").unwrap();
        let ring = [ring, &ring[..1]].concat();
        let (n, rows) = (ring.len(), rows(&ring));
        format!("{before} {n} \n{rows}Storage Area Type{after}")
    }

    /// A straight face is named for every line that it cuts off, not only for the
    /// line or the perimeter that the others are merged into, however far they
    /// are from the bend that is farthest away. Each has its own distance.
    #[test]
    fn a_straight_face_is_reported_for_every_line_it_cuts_off() {
        let cut_off = |text: &str| -> Vec<(String, f64, u64)> {
            let a = face_centric_area(text, Vec::new());
            let lines = a.info["straightened_lines"].as_array().unwrap();
            assert_eq!(a.validation.count(LINE_STRAIGHTENED), lines.len());
            for l in lines {
                let named = l["line"].as_str().unwrap();
                let of = |w: &&String| w.contains(named) && w.contains("a face that is straight");
                assert_eq!(a.warnings.iter().filter(of).count(), 1, "{:?}", a.warnings);
            }
            (lines.iter())
                .map(|l| {
                    let by = (100.0 * l["moved_by"].as_f64().unwrap()).round() / 100.0;
                    (
                        l["line"].as_str().unwrap().into(),
                        by,
                        l["places"].as_u64().unwrap(),
                    )
                })
                .collect()
        };
        let named = |lines: &[(&str, f64, u64)]| -> Vec<(String, f64, u64)> {
            lines.iter().map(|l| (l.0.into(), l.1, l.2)).collect()
        };
        // On the slope of a line whose face goes straight from end to end. That the
        // faces of another line come near does not count.
        let long = "BreakLine CellSize Min=20\n";
        let kink = breakline("kink", &[[45., 30.], [46., 34.], [54., 34.], [55., 30.]]);
        let slope = breakline("slope", &[[54.5, 32.], [54.75, 31.]]);
        let other = breakline("other", &[[54.7, 32.], [60., 32.]]);
        let text = [G, &kink, long, &slope, long, &other].concat();
        let expected = [
            ("breakline \"kink\"", 4.0, 1),
            ("breakline \"slope\"", 2.0, 1),
        ];
        assert_eq!(cut_off(&text), named(&expected));
        // Beside the perimeter at a corner that a face cuts off, and on it.
        let ring = [
            [0., 0.],
            [12., 0.],
            [12.5, 8.],
            [13., 0.],
            [16., 0.],
            [16., 20.],
            [29., 20.],
            [29., 0.],
            [100., 0.],
            [100., 60.],
            [0., 60.],
        ];
        let text = with_perimeter(&ring)
            + &along("along", 0.1, &[10., 60.])
            + &breakline("on", &[[16., 0.], [16., 2.]])
            + &breakline("wall", &[[15.9, 0.1], [15.9, 2.1]]);
        let expected = [
            ("breakline \"along\"", 3.55, 1),
            ("breakline \"on\"", 3.52, 1),
            ("breakline \"wall\"", 3.39, 1),
            ("perimeter arc 1", 3.52, 2),
        ];
        assert_eq!(cut_off(&text), named(&expected));
        // Lines with the same name have one record, with the farther place.
        let low = breakline("kink", &[[45., 15.], [46., 18.], [54., 18.], [55., 15.]]);
        let text = [G, &low, long, &kink, long].concat();
        assert_eq!(cut_off(&text), named(&[("breakline \"kink\"", 4.0, 2)]));
        // One line at two places: the farther one is given, and their number.
        let twice = [[25., 30.], [26., 34.], [34., 34.], [35., 30.]];
        let twice = [
            &twice[..],
            &[[45., 30.], [46., 33.], [54., 33.], [55., 30.]],
        ]
        .concat();
        let text = G.to_string() + &breakline("twice", &twice) + "BreakLine CellSize Min=16\n";
        assert_eq!(cut_off(&text), named(&[("breakline \"twice\"", 4.0, 2)]));
        let a = face_centric_area(&text, Vec::new());
        let said = "\"twice\": 4 away near (30.000, 34.000), 40% of a face length of 10, the \
                    farthest of 2 places (manifest";
        assert!(
            a.warnings.iter().any(|w| w.contains(said)),
            "{:?}",
            a.warnings
        );
    }

    /// Faces cross where a line 1% to 25% of a cell from the perimeter passes a
    /// bay of it, if there is a notch, too. The refusal says what helps, and it
    /// does: the line in three pieces, with the new ends on the corners.
    #[test]
    fn a_refusal_for_crossing_faces_says_how_to_avoid_it() {
        let ring = [
            [0., 0.],
            [130., 0.],
            [130., -110.],
            [245., -110.],
            [245., 0.],
            [620., 0.],
            [620., 100.],
            [626., 100.],
            [626., 0.],
            [1000., 0.],
            [1000., 700.],
            [0., 700.],
        ];
        let text = with_perimeter(&ring).replace(",,10,10", ",,100,100");
        let mut req = MeshRequest::new("x.g01", Output::DryRun);
        req.mode = Mode::FaceCentric;
        let mesh = |text: &str| mesh_geometry(&gtext::parse(text).unwrap(), &req, &NO_HDF);
        let whole = text.clone() + &along("along", 1.1, &[50., 900.]);
        let mut areas = mesh(&whole).unwrap();
        let refusal = validation_summary(&areas).unwrap();
        let hint = "face_crossing x4 (a line beside a bay of the perimeter can cause this: split \
                    it at the bay, see docs/face-centric.md#lines-merged-in-part)";
        assert!(refusal.contains(hint), "{refusal}");
        // Only for a mesh that is derived from such lines.
        areas[0].info["derivation"] = Value::Null;
        assert_eq!(
            validation_summary(&areas).unwrap(),
            "\"Box\": face_crossing x4"
        );
        let points = [[50., 1.1], [130., 0.], [245., 0.], [900., 1.1]];
        let split: String = points.windows(2).map(|p| breakline("along", p)).collect();
        assert!(validation_summary(&mesh(&(text + &split)).unwrap()).is_none());
    }

    /// A line at `y` that makes a detour.
    fn detour(name: &str, y: f64) -> String {
        let top = y + 10.;
        breakline(
            name,
            &[
                [12., y],
                [42., y],
                [42., top],
                [52., top],
                [52., y],
                [88., y],
            ],
        )
    }

    /// Lines at `y` from each of `x` to the next one.
    fn along(name: &str, y: f64, x: &[f64]) -> String {
        let piece = |x: &[f64]| breakline(name, &[[x[0], y], [x[1], y]]);
        x.windows(2).map(piece).collect()
    }

    fn face_centric_area(text: &str, conceptual: Vec<Conceptual>) -> MeshedArea {
        let mut req = MeshRequest::new("x.g01", Output::DryRun);
        req.mode = Mode::FaceCentric;
        req.conceptual = conceptual;
        let areas = mesh_geometry(&gtext::parse(text).unwrap(), &req, &NO_HDF);
        let a = areas.unwrap().remove(0);
        assert_eq!(a.validation.error_count(), 0, "{:?}", a.validation.counts);
        a
    }

    /// Two lines less than 1% of a cell apart are one line in the mesh, but not
    /// when one of them makes a detour. Both are kept then, and force tiny faces
    /// or flat cells between them. The run names the two.
    #[test]
    fn lines_that_force_tiny_faces_are_named() {
        let said = |a: &MeshedArea| -> Vec<String> {
            let said = a.warnings.iter().filter(|w| w.contains("force faces"));
            said.cloned().collect()
        };
        for (apart, n) in [
            (0.0, 0),
            (0.00005, 0),
            (0.000101, 1),
            (0.0005, 1),
            (0.1, 1),
            (0.11, 0),
        ] {
            let lines = detour("detour", 25.) + &along("straight", 25. + apart, &[12., 88.]);
            let a = face_centric_area(&(G.to_string() + &lines), Vec::new());
            let groups = a.info["tiny_faces"].as_array().cloned().unwrap_or_default();
            let counts = [groups.len(), said(&a).len(), a.validation.count(TINY_FACES)];
            assert_eq!(counts, [n; 3], "{apart}: {:?}", a.warnings);
            for g in &groups {
                let lines = json!(["breakline \"detour\"", "breakline \"straight\""]);
                assert_eq!(g["lines"], lines);
                assert!(g["cells"].as_u64() >= Some(10), "{g}");
                for key in ["width", "shortest_face"] {
                    let is = g[key].as_f64().unwrap() / apart;
                    assert!(is > 0.9 && is < 1.001, "{apart}: {g}");
                }
            }
        }
        // One warning for all, the narrowest first.
        let lines = detour("a", 12.) + &along("b", 12.05, &[12., 88.]);
        let lines = lines + &detour("c", 36.) + &along("d", 36.0005, &[12., 88.]);
        let a = face_centric_area(&(G.to_string() + &lines), Vec::new());
        let said = said(&a);
        assert_eq!(said.len(), 1, "{said:?}");
        let begins = "area \"Box\": 2 group(s) of lines force faces shorter, or cells narrower, \
                      than 1% of the cell size; narrowest first: breakline \"c\" and breakline \
                      \"d\": ";
        assert!(said[0].starts_with(begins), "{said:?}");
        assert!(said[0].contains("; breakline \"a\" and breakline \"b\": "));
        assert!(said[0].ends_with(" (manifest areas[].tiny_faces)"));
        // A group has its narrowest place and its shortest face, wherever they are.
        for [from, to] in [[0.05, 0.01], [0.01, 0.05]] {
            let slant = breakline("b", &[[12., 25. + from], [88., 25. + to]]);
            let text = G.to_string() + &detour("a", 25.) + &slant;
            let a = face_centric_area(&text, Vec::new());
            for key in ["width", "shortest_face"] {
                let is = a.info["tiny_faces"][0][key].as_f64().unwrap();
                assert!(is > 0.009 && is < 0.0101, "{}", a.info["tiny_faces"]);
            }
        }
        // The cells between a line and the perimeter, which has a bay, are flat,
        // although none of their faces is short.
        let last = "              0.              0.\nStorage Area Type";
        let bay = rows(&[[60., 0.], [60., -20.], [40., -20.], [40., 0.], [0., 0.]]);
        let bay = G.replacen("Line= 5", "Line= 9", 1).replacen(
            last,
            &format!("{bay}Storage Area Type"),
            1,
        );
        let a = face_centric_area(&(bay.clone() + &along("a", 0.0005, &[5., 95.])), Vec::new());
        let groups = a.info["tiny_faces"].as_array().unwrap();
        assert_eq!(groups.len(), 1, "{groups:?}");
        let lines = json!(["breakline \"a\"", "the perimeter"]);
        assert_eq!(groups[0]["lines"], lines);
        assert!(groups[0]["width"].as_f64() < Some(0.0006));
        assert!(groups[0]["shortest_face"].as_f64() > Some(1.0));
        // The advice of the docs: in three pieces, with the new ends on the corners
        // of the other line, the line is merged before and after the detour. It
        // can be on either side of the other line.
        let in_three = |x: [f64; 4], y: f64, apart: f64| -> String {
            let points = [[x[0], y + apart], [x[1], y], [x[2], y], [x[3], y + apart]];
            points.windows(2).map(|p| breakline("b", p)).collect()
        };
        let beside =
            |apart| G.to_string() + &detour("a", 25.) + &in_three([12., 42., 52., 88.], 25., apart);
        for text in [
            beside(0.0005),
            beside(-0.0005),
            beside(0.099),
            beside(-0.099),
            bay + &in_three([5., 40., 60., 95.], 0., 0.0005),
        ] {
            let a = face_centric_area(&text, Vec::new());
            assert_eq!(a.validation.count(TINY_FACES), 0, "{:?}", a.warnings);
            let merged = a.info["derivation"]["merged_lines"].as_array();
            assert_eq!(merged.unwrap().len(), 2);
        }
    }

    /// What counts as tiny depends on the cell size of the 7.x area. Without it,
    /// nothing is said: the user drew that conceptual mesh.
    #[test]
    fn tiny_faces_are_reported_where_the_cell_size_is_known() {
        let text = G.to_string() + &detour("a", 25.) + &along("b", 25.0005, &[12., 88.]);
        let derived = face_centric_area(&text, Vec::new());
        let bytes = derived.derived_conceptual.unwrap().bytes;
        let mut input: Value = serde_json::from_slice(&bytes).unwrap();
        let dir = std::env::temp_dir().join(format!("fm-pipe-tiny-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("box.json");
        let again = |input: &Value| {
            std::fs::write(&path, input.to_string()).unwrap();
            let path = path.clone();
            face_centric_area(&text, vec![Conceptual { area: None, path }])
        };
        let known = again(&input);
        input.as_object_mut().unwrap().remove("derivation").unwrap();
        let drawn = again(&input);
        std::fs::remove_dir_all(&dir).unwrap();
        assert_ne!(known.validation.count(TINY_FACES), 0);
        assert_eq!(drawn.validation.count(TINY_FACES), 0);
        assert!(drawn.info.get("tiny_faces").is_none());
        assert_eq!(known.export.mesh.cells, drawn.export.mesh.cells);
    }

    /// What a run says of the lines of an area comes in one warning per cause:
    /// what is missing first, then what is moved, farthest first for the length
    /// of its faces. Each warning has a number and says where all lines are.
    #[test]
    fn warnings_about_lines_come_by_cause_and_worst_first() {
        let kink = breakline("kink", &[[45., 30.], [46., 34.], [54., 34.], [55., 30.]]);
        // Twelve lines beside the perimeter, which stands in for them.
        let beside: String = (0..12)
            .map(|k| {
                let (x, y) = (5.0 + 7.5 * f64::from(k), 0.5 + 0.125 * f64::from(k));
                breakline(&format!("side{k:02}"), &[[x, y], [x + 5.0, y]])
            })
            .collect();
        let text = G.to_string()
            + &beside
            + &kink
            + "BreakLine CellSize Min=20\n"
            // These chords cross, which joins the area at 0.1.
            + &breakline("bend", &[[65., 45.], [70., 48.], [75., 45.]])
            + &breakline("post", &[[70., 46.5], [70., 40.]])
            + &breakline("stub", &[[20., 30.], [20.05, 30.]])
            + "\nConnection=weir,0,0\nConnection Line=2\n   not a number\nConnection Up SA=Box\n";
        let g = gtext::parse(&text).unwrap();
        let mut req = MeshRequest::new("x.g01", Output::DryRun);
        req.mode = Mode::FaceCentric;
        let areas = mesh_geometry(&g, &req, &NO_HDF).unwrap();
        let a = &areas[0];
        let begins = [
            "area \"Box\": 1 line(s) are missing from the mesh, whole or in part, or cannot be \
             checked: connection \"weir\": its Connection Line cannot be read",
            "area \"Box\": 1 line(s) are left out by a rule, whole or in part: breakline \"stub\", \
             0.05 of 0.05 near (",
            "area \"Box\": no source geometry HDF",
            "area \"Box\": the source geometry HDF was not read",
            "area \"Box\": 12 line(s) follow the line or perimeter that they are merged into; \
             farthest first: breakline \"side11\" (merged into the perimeter): 1.875 away near (",
            "area \"Box\": 1 line(s) are away from a face that is straight, because its bends \
             would cross another face; farthest first: breakline \"kink\": 4 away near (",
        ];
        for (w, begins) in a.warnings.iter().zip(begins) {
            assert!(w.starts_with(begins), "{:#?}", a.warnings);
        }
        assert_eq!(a.warnings.len(), begins.len(), "{:#?}", a.warnings);
        // Ten of the twelve are shown, and all are in the record.
        let merged = &a.warnings[4];
        assert!(merged.contains("\"side02\"") && !merged.contains("\"side01\""));
        assert!(
            merged.contains(", 19% of a face length of 10; "),
            "{merged}"
        );
        let end = "; and 2 more (manifest areas[].derivation.moved_lines)";
        assert!(merged.ends_with(end), "{merged}");
        let records = a.info["derivation"]["moved_lines"].as_array().unwrap();
        assert_eq!(records.len(), 12);
        for r in records {
            assert_eq!(r["merged_into"], "the perimeter");
            assert_eq!(r["face_length"], 10.0);
        }
        let counts = [LINE_LOST, LINE_DROPPED, LINE_MOVED, LINE_STRAIGHTENED];
        assert_eq!(counts.map(|c| a.validation.count(c)), [1, 1, 12, 1]);
    }

    /// Lines that the fix moves are one cause, those merged into another line
    /// another; a value that is missing does not hide a line.
    #[test]
    fn every_record_of_a_line_is_reported_once() {
        let moved = |name: &str, by: f64, size: f64, into: Option<&str>| {
            let mut r = json!({
                "code": LINE_MOVED, "feature": "breakline", "name": name, "moved_by": by,
                "face_length": size, "near": [1.0, 2.0],
            });
            if let Some(into) = into {
                r["merged_into"] = json!(into);
            }
            r
        };
        let derivation = json!({
            "lost_lines": [
                {"code": LINE_DROPPED, "feature": "breakline", "name": "short", "reason": "why"},
                {"code": LINE_LOST, "feature": "refinement_region", "name": "gone",
                 "length": 40.0, "lost_length": 10.0, "near": [3.0, 4.0], "reason": "what"},
            ],
            "moved_lines": [
                moved("a", 6.0, 100.0, None),
                moved("b", 19.8, 200.0, None),
                moved("c", 5.0, 10.0, Some("breakline \"d\"")),
            ],
        });
        let removed = [
            json!({"code": LINE_DROPPED, "arc": 7, "length": 2.0, "lost_length": 1.0,
            "near": [5.0, 6.0], "reason": "it has no region on either side"}),
        ];
        let straightened = [json!({"code": LINE_STRAIGHTENED, "line": "perimeter",
            "moved_by": 3.0, "near": null, "face_length": 20.0})];
        let tiny = [
            json!({"code": TINY_FACES, "lines": ["breakline \"d\"", "perimeter"],
            "cells": 24, "width": 0.00012, "near": [7.0, 8.0], "shortest_face": 0.00034}),
        ];
        let reports = line_reports(Some(&derivation), &removed, &tiny, &straightened);
        let said: Vec<(&str, Vec<&str>)> = (reports.iter())
            .map(|r| (r.code, r.lines.iter().map(String::as_str).collect()))
            .collect();
        let expected = [
            (
                LINE_LOST,
                vec!["refinement region \"gone\", 10 of 40 near (3.000, 4.000): what"],
            ),
            (LINE_DROPPED, vec!["breakline \"short\": why"]),
            (
                LINE_DROPPED,
                vec!["arc 7, 1 of 2 near (5.000, 6.000): it has no region on either side"],
            ),
            (
                TINY_FACES,
                vec![
                    "breakline \"d\" and perimeter: 24 cell(s), the narrowest 0.00012 wide near \
                     (7.000, 8.000), the shortest face 0.00034",
                ],
            ),
            (
                LINE_MOVED,
                vec![
                    "breakline \"c\" (merged into breakline \"d\"): 5 away near (1.000, 2.000), \
                     50% of a face length of 10",
                ],
            ),
            (
                LINE_MOVED,
                vec![
                    "breakline \"b\": 19.8 away near (1.000, 2.000), 10% of a face length of 200",
                    "breakline \"a\": 6 away near (1.000, 2.000), 6% of a face length of 100",
                ],
            ),
            (
                LINE_STRAIGHTENED,
                vec!["perimeter: 3 away, 15% of a face length of 20"],
            ),
        ];
        assert_eq!(said, expected);
        let errors = reports.iter().filter(|r| r.severity == Severity::Error);
        assert_eq!(errors.map(|r| r.code).collect::<Vec<_>>(), [LINE_LOST]);
        // Nothing to report, no warning.
        let none = line_reports(None, &[], &[], &[]);
        assert!(none.iter().all(|r| r.warning("Box").is_none()));
    }

    /// A refused run writes no manifest: it says how many lines it does not name.
    #[test]
    fn a_refusal_says_how_many_lost_lines_there_are() {
        for (n, more) in [(5, None), (7, Some("and 2 more lost line(s) (--dry-run"))] {
            let bad = |k| format!("\nConnection=w{k},0,0\nConnection Line=2\n   not a number\n");
            let text = G.to_string() + &(0..n).map(bad).collect::<String>();
            let g = gtext::parse(&text).unwrap();
            for mode in [Mode::Legacy701, Mode::FaceCentric] {
                let mut req = MeshRequest::new("x.g01", Output::DryRun);
                req.mode = mode;
                let areas = mesh_geometry(&g, &req, &NO_HDF).unwrap();
                let refusal = validation_summary(&areas).unwrap();
                assert_eq!(refusal.matches("connection \"w").count(), 5, "{refusal}");
                assert_eq!(refusal.contains(" more lost line(s)"), more.is_some());
                assert!(more.is_none_or(|m| refusal.contains(m)), "{refusal}");
            }
        }
    }

    /// A second 2D area beside the one of [`G`].
    fn far_area() -> String {
        let ring = [[200., 0.], [200., 60.], [300., 60.], [300., 0.], [200., 0.]];
        format!(
            "\nStorage Area=Far,250,30\nStorage Area Surface Line= 5 \n{}Storage Area Is2D=-1\n\
             Storage Area Point Generation Data=,,10,10\n",
            rows(&ring)
        )
    }

    /// What concerns the whole text is said once per run, in every mode: a
    /// breakline with a single point, one outside every 2D area, and connections
    /// without a line.
    #[test]
    fn lines_in_no_mesh_are_named_once_per_run() {
        let text = G.to_string()
            + &far_area()
            + &breakline("dot", &[[30., 30.]])
            + &breakline("outside", &[[400., 1.], [460., 1.]])
            + "\nConnection=bare,0,0\nConnection Up SA=Box\n"
            + "\nConnection=point,0,0\nConnection Line=1\n"
            + &rows(&[[30., 30.]]);
        let g = gtext::parse(&text).unwrap();
        for mode in [Mode::Legacy701, Mode::FaceCentric] {
            let mut req = MeshRequest::new("x.g01", Output::DryRun);
            req.mode = mode;
            let areas = mesh_geometry(&g, &req, &NO_HDF).unwrap();
            assert_eq!(areas.len(), 2, "{mode:?}");
            let warnings = area_warnings(&areas);
            for name in ["\"dot\"", "\"outside\"", "\"bare\"", "\"point\""] {
                let said = warnings.iter().filter(|w| w.contains(name)).count();
                assert_eq!(said, 1, "{mode:?} {name}: {warnings:?}");
            }
            let line = |record: &str| 1 + text.lines().position(|l| l == record).unwrap();
            let named = |name: &str, record: &str| json!([{"name": name, "line": line(record)}]);
            let bare = [
                json!({"name": "bare", "line": line("Connection=bare,0,0")}),
                json!({"name": "point", "line": line("Connection=point,0,0")}),
            ];
            assert_eq!(
                areas[0].info["lines_in_no_mesh"],
                json!({
                    "breaklines_without_two_points": named("dot", "BreakLine Name=dot"),
                    "breaklines_outside_the_areas": named("outside", "BreakLine Name=outside"),
                    "connections_without_two_points": bare,
                })
            );
            assert!(areas[1].info.get("lines_in_no_mesh").is_none());
        }
        // A warning shows ten names, the record has them all.
        let outside = |k| breakline(&format!("out{k:02}"), &[[400., 1.], [460., 1.]]);
        let text = G.to_string() + &(0..12).map(outside).collect::<String>();
        let req = MeshRequest::new("x.g01", Output::DryRun);
        let areas = mesh_geometry(&gtext::parse(&text).unwrap(), &req, &NO_HDF).unwrap();
        let said = areas[0].warnings.last().unwrap();
        assert!(
            said.contains(": 12 breakline(s) touch no 2D area") && said.contains("; and 2 more")
        );
        let record = &areas[0].info["lines_in_no_mesh"]["breaklines_outside_the_areas"];
        let names: Vec<&str> = (record.as_array().unwrap().iter())
            .map(|r| r["name"].as_str().unwrap())
            .collect();
        assert_eq!((names.len(), names[11]), (12, "out11"));
    }

    /// A connection of the text that the source HDF lacks or draws elsewhere is
    /// in the mesh of both modes, and a warning says what differs.
    #[test]
    fn connections_the_source_hdf_lacks_come_from_the_text() {
        let line = "              10              12              90              48\n";
        let g = gtext::parse(&format!(
            "{G}\nConnection=weir,0,0\nConnection Line=2\n{line}"
        ))
        .unwrap();
        let row = |points: [Point; 2]| lines::Feature {
            attributes: [("Type", "Connection"), ("Connection", "weir")]
                .map(|(k, v)| (k.to_string(), json!(v)))
                .into_iter()
                .collect(),
            points: points.to_vec(),
            parts: vec![[0, 2]],
            ..Default::default()
        };
        for mode in [Mode::Legacy701, Mode::FaceCentric] {
            let mut req = MeshRequest::new("x.g01", Output::DryRun);
            req.mode = mode;
            let run = |structures| {
                let src = lines::SourceFeatures {
                    source: Some("x.g01.hdf".into()),
                    breaklines: Some(Vec::new()),
                    structures,
                    ..Default::default()
                };
                mesh_geometry(&g, &req, &src).unwrap().remove(0)
            };
            let same = run(Some(vec![row([[10., 12.], [90., 48.]])]));
            let reversed = run(Some(vec![row([[90., 48.], [10., 12.]])]));
            for a in [&same, &reversed] {
                assert!(
                    !a.warnings.iter().any(|w| w.contains("weir")),
                    "{:?}",
                    a.warnings
                );
                assert!(!a.info.to_string().contains("connection_differences"));
            }
            for stale in [
                None,
                Some(Vec::new()),
                Some(vec![row([[10., 13.], [90., 48.]])]),
            ] {
                let a = run(stale);
                assert_eq!(a.validation.error_count(), 0, "{:?}", a.validation.counts);
                assert_eq!(a.export.mesh, same.export.mesh, "{mode:?}");
                let said = a.warnings.iter().filter(|w| w.contains("\"weir\"")).count();
                assert_eq!(said, 1, "{:?}", a.warnings);
                let differences = match mode {
                    Mode::Legacy701 => &a.info["enforced_lines"]["connection_differences"],
                    _ => &a.info["derivation"]["connection_differences"],
                };
                assert_eq!(differences.as_array().map(Vec::len), Some(1), "{mode:?}");
                assert_eq!(differences[0]["name"], "weir");
            }
        }
    }

    /// A connection record that cannot be read, that holds more or fewer values
    /// than it announces, or that a second one contradicts, is an error in both
    /// modes, whatever the source HDF holds and whether or not the connection
    /// names its ends.
    #[test]
    fn an_unreadable_connection_is_an_error_everywhere() {
        let weir = lines::Feature {
            attributes: [("Type", "Connection"), ("Connection", "weir")]
                .map(|(k, v)| (k.to_string(), json!(v)))
                .into_iter()
                .collect(),
            points: vec![[10., 12.], [90., 48.]],
            parts: vec![[0, 2]],
            ..Default::default()
        };
        let hdf = |structures| lines::SourceFeatures {
            source: Some("x.g01.hdf".into()),
            breaklines: Some(Vec::new()),
            structures,
            ..Default::default()
        };
        let sources = [
            NO_HDF.clone(),
            hdf(None),
            hdf(Some(Vec::new())),
            hdf(Some(vec![weir])),
        ];
        let line = "              10              12              90              48\n";
        let records = [
            "2\n   not a number\n".to_string(),
            format!("2\n{line}              95              50\n"),
            format!("2\n{line}                              95              50\n"),
            format!("3\n{line}"),
            format!("two\n{line}"),
            format!("2\n{line}Connection Line=2\n{}", line.replace("12", "13")),
        ];
        let ends = [
            "",
            "Connection Up SA=\nConnection Dn SA=\n",
            "Connection Up SA=Box\n",
        ];
        for record in &records {
            for ends in ends {
                let text = format!("{G}\nConnection=weir,0,0\nConnection Line={record}{ends}");
                let g = gtext::parse(&text).unwrap();
                for (mode, src) in [Mode::Legacy701, Mode::FaceCentric]
                    .into_iter()
                    .flat_map(|m| sources.iter().map(move |s| (m, s)))
                {
                    let mut req = MeshRequest::new("x.g01", Output::DryRun);
                    req.mode = mode;
                    let areas = mesh_geometry(&g, &req, src).unwrap();
                    let case = format!("{mode:?} {record:?} {ends:?} {:?}", src.structures);
                    assert_eq!(areas[0].validation.count(LINE_LOST), 1, "{case}");
                    let refusal = validation_summary(&areas).unwrap();
                    assert!(refusal.contains("connection \"weir\""), "{case}: {refusal}");
                    let said = areas[0]
                        .warnings
                        .iter()
                        .filter(|w| w.contains("weir"))
                        .count();
                    assert_eq!(said, 1, "{case}: {:?}", areas[0].warnings);
                }
            }
        }
        // Without enforced lines there is nothing to lose, but it is still said.
        let g = gtext::parse(&format!(
            "{G}\nConnection=weir,0,0\nConnection Line=2\n   not a number\n"
        ))
        .unwrap();
        let mut req = MeshRequest::new("x.g01", Output::DryRun);
        req.enforce_breaklines = false;
        for src in &sources {
            let areas = mesh_geometry(&g, &req, src).unwrap();
            assert_eq!(validation_summary(&areas), None);
            assert!(areas[0].warnings.iter().any(|w| w.contains("weir")));
        }
    }

    /// Imported seeds leave `Spacing dx` 0 (regional-watershed Mermentau). The derivation
    /// sizes its regions from the stored seeds' mean cell and records that.
    #[test]
    fn face_centric_sizes_regions_from_stored_seeds_without_spacing() {
        let g = gtext::parse(&G.replace(
            "Point Generation Data=,,10,10",
            "Point Generation Data=0,0,0,0",
        ))
        .unwrap();
        let mut req = MeshRequest::new("x.g01", Output::DryRun);
        req.mode = Mode::FaceCentric;
        let areas = mesh_geometry(&g, &req, &NO_HDF).unwrap();
        let d = &areas[0].info["derivation"];
        // 100 x 60 ft over 4 stored seeds: sqrt(1500).
        let h = 1500f64.sqrt();
        assert_eq!(d["cell_size"], h);
        assert_eq!(d["source"]["spacing_dx"]["source"], "inferred");
        let first = &d["approximations"][0];
        assert_eq!(first["feature"], "2D area");
        assert_eq!(first["setting"], "cell size");
        assert!(
            first["detail"].as_str().unwrap().contains("4 stored seeds"),
            "{first}"
        );
        assert!(
            areas[0].warnings.iter().any(|w| w.contains("approximated")),
            "{:?}",
            areas[0].warnings
        );
    }

    /// Without spacing there is nothing to generate seeds from: a typed
    /// `settings` error that says why and what to do; stored seeds still mesh.
    #[test]
    fn generated_seeds_without_spacing_are_explained() {
        let text = G.replace(
            "Point Generation Data=,,10,10",
            "Point Generation Data=0,0,0,0",
        );
        let g = gtext::parse(&text).unwrap();
        let req = MeshRequest::new("x.g01", Output::DryRun);
        assert_eq!(req.seeds, SeedSource::Generated);
        let e = mesh_geometry(&g, &req, &NO_HDF).unwrap_err();
        let PipelineError::Settings { area, message } = &e else {
            panic!("{e}");
        };
        assert_eq!(area, "Box");
        assert!(
            message.contains("`Storage Area Point Generation Data=0,0,0,0` has no positive")
                && message.contains("RAS Mapper cannot generate them either")
                && message.contains("4 seeds were imported: mesh them with --seeds stored"),
            "{message}"
        );
        let mut stored = req.clone();
        stored.seeds = SeedSource::Stored;
        assert_eq!(mesh_geometry(&g, &stored, &NO_HDF).unwrap().len(), 1);
        // Neither spacing nor stored seeds: the derivation cannot size its
        // regions either.
        let start = text.find("Storage Area 2D Points=").unwrap();
        let end = text.find("Storage Area 2D PointsPerimeterTime").unwrap();
        let bare = format!("{}{}", &text[..start], &text[end..]);
        let g = gtext::parse(&bare).unwrap();
        let e = mesh_geometry(&g, &req, &NO_HDF).unwrap_err();
        assert!(e.to_string().contains("Set a cell spacing"), "{e}");
        let mut fc = req.clone();
        fc.mode = Mode::FaceCentric;
        let e = mesh_geometry(&g, &fc, &NO_HDF).unwrap_err();
        assert!(e.to_string().contains("cannot generate seeds"), "{e}");
    }

    #[test]
    fn face_centric_area_replaces_perimeter() {
        let dir = std::env::temp_dir().join(format!("fm-pipe-fc-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let j = dir.join("box.json");
        std::fs::write(
            &j,
            r#"{"schema":"face-centric-input/v0","options":{"default_spacing":20},
                "nodes":[{"id":1,"x":0,"y":0}],
                "arcs":[{"id":1,"from":1,"to":1,"vertices":[[100,0],[100,60],[0,60]]}]}"#,
        )
        .unwrap();
        let g = gtext::parse(G).unwrap();
        let mut req = MeshRequest::new("x.g01", Output::DryRun);
        req.mode = Mode::FaceCentric;
        req.conceptual = vec![Conceptual {
            area: None,
            path: j.clone(),
        }];
        let areas = mesh_geometry(&g, &req, &NO_HDF).unwrap();
        let a = &areas[0];
        assert!(a.perimeter_changed);
        assert_eq!(a.validation.error_count(), 0, "{:?}", a.validation.counts);
        let per = a.text_edit.perimeter.as_ref().unwrap();
        assert!(geom::signed_area(per) < 0.0, "text perimeter is clockwise");
        assert!((geom::signed_area(&a.export.perimeter) - 6000.0).abs() < 1e-6);
        let out = text::apply(G, std::slice::from_ref(&a.text_edit)).unwrap();
        text::verify(G, &out, std::slice::from_ref(&a.text_edit)).unwrap();
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// `fix_conceptual` drops short arcs and arcs outside every region from a
    /// supplied conceptual mesh, as RAS2025 does. The run says so.
    #[test]
    fn arcs_the_fix_removes_from_a_supplied_conceptual_mesh_are_reported() {
        let dir = std::env::temp_dir().join(format!("fm-pipe-fix-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let j = dir.join("box.json");
        std::fs::write(
            &j,
            r#"{"schema":"face-centric-input/v0",
                "options":{"default_spacing":20,"fix_conceptual":true,"fix_tolerance":2},
                "nodes":[{"id":1,"x":0,"y":0},{"id":2,"x":40,"y":30},{"id":3,"x":41,"y":30},
                    {"id":4,"x":150,"y":0},{"id":5,"x":150,"y":60}],
                "arcs":[{"id":1,"from":1,"to":1,"vertices":[[100,0],[100,60],[0,60]]},
                    {"id":2,"from":2,"to":3},{"id":3,"from":4,"to":5}]}"#,
        )
        .unwrap();
        let mut req = MeshRequest::new("x.g01", Output::DryRun);
        req.mode = Mode::FaceCentric;
        req.conceptual = vec![Conceptual {
            area: None,
            path: j,
        }];
        let areas = mesh_geometry(&gtext::parse(G).unwrap(), &req, &NO_HDF);
        std::fs::remove_dir_all(&dir).unwrap();
        let a = &areas.unwrap()[0];
        assert_eq!(a.validation.error_count(), 0, "{:?}", a.validation.counts);
        assert_eq!(a.validation.count(LINE_DROPPED), 2);
        let said = "2 line(s) of the conceptual mesh are left out by Fix Conceptual Mesh, whole or \
                    in part: arc 2, 1 of 1 near (41.000, 30.000): fits within the fix tolerance, 2; \
                    arc 3, 60 of 60 near (150.000, 60.000): it has no region on either side \
                    (manifest areas[].removed_arcs)";
        assert!(a.warnings[0].ends_with(said), "{:?}", a.warnings);
        assert_eq!(
            a.info["removed_arcs"],
            json!([
                {"code": LINE_DROPPED, "arc": 2, "length": 1.0, "lost_length": 1.0,
                 "near": [41.0, 30.0], "reason": "fits within the fix tolerance, 2"},
                {"code": LINE_DROPPED, "arc": 3, "length": 60.0, "lost_length": 60.0,
                 "near": [150.0, 60.0], "reason": "it has no region on either side"},
            ])
        );
    }

    /// An area with a supplied conceptual mesh takes no lines from the text, so
    /// a connection of it that cannot be read is no error there. It is named all
    /// the same, once per run.
    #[test]
    fn an_unreadable_connection_beside_a_supplied_conceptual_mesh_is_named() {
        let dir = std::env::temp_dir().join(format!("fm-pipe-bad-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("box.json");
        std::fs::write(
            &path,
            r#"{"schema":"face-centric-input/v0","options":{"default_spacing":20},
                "nodes":[{"id":1,"x":0,"y":0}],
                "arcs":[{"id":1,"from":1,"to":1,"vertices":[[100,0],[100,60],[0,60]]}]}"#,
        )
        .unwrap();
        let far = far_area();
        let run = |areas: &str, ends: &str| {
            let text = format!(
                "{G}{areas}{}\nConnection=weir,0,0\nConnection Line=2\n   not a number\n{ends}",
                breakline("dot", &[[30., 30.]])
            );
            let mut req = MeshRequest::new("x.g01", Output::DryRun);
            req.mode = Mode::FaceCentric;
            req.conceptual = vec![Conceptual {
                area: Some("Box".into()),
                path: path.clone(),
            }];
            mesh_geometry(&gtext::parse(&text).unwrap(), &req, &NO_HDF).unwrap()
        };
        // (areas after the supplied one, ends of the connection, errors)
        for (areas, ends, errors) in [
            ("", "", 0),
            ("", "Connection Up SA=Box\n", 0),
            (&*far, "Connection Up SA=Box\n", 0),
            (&*far, "Connection Dn SA=Far\n", 1),
            (&*far, "", 1),
        ] {
            let meshed = run(areas, ends);
            let warnings = area_warnings(&meshed);
            let said = |name: &str| warnings.iter().filter(|w| w.contains(name)).count();
            assert_eq!(said("weir"), 1, "{ends:?}: {warnings:?}");
            let lost = meshed.iter().map(|a| a.validation.count(LINE_LOST));
            assert_eq!(lost.sum::<usize>(), errors, "{ends:?}");
            // The breaklines matter only to an area that is derived.
            assert_eq!(said("dot"), usize::from(!areas.is_empty()), "{warnings:?}");
        }
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn repair_midpoint_seeds_invalidate_stored_timestamp() {
        // A jittered 9-seed ring around one seed: the center cell has 9
        // sides, so the MaxFaces repair adds midpoint seeds. The final seed
        // list differs from the stored one, so the stored
        // PointsPerimeterTime must not be reused for it.
        let c = [50.0, 50.0];
        let mut seeds = vec![c];
        for k in 0..9 {
            let a = std::f64::consts::TAU * k as f64 / 9.0;
            seeds.push([c[0] + 10.0 * a.cos(), c[1] + 10.0 * a.sin()]);
        }
        for k in 0..15 {
            let a = std::f64::consts::TAU * (k as f64 + 0.37) / 15.0;
            let r = 21.0 + 0.11 * (k % 3) as f64;
            seeds.push([c[0] + r * a.cos(), c[1] + r * a.sin()]);
        }
        for i in 0..11 {
            for j in 0..11 {
                let q = [5.0 + 9.0 * i as f64 + 0.01 * j as f64, 5.0 + 9.0 * j as f64];
                if geom::distance(q, c) > 30.0 {
                    seeds.push(q);
                }
            }
        }
        let per = vec![
            [0.0, 0.0],
            [100.0, 0.0],
            [100.0, 100.0],
            [0.0, 100.0],
            [0.0, 0.0],
        ];
        let out = repair::repair_legacy(
            &seeds,
            false,
            &per,
            &[],
            &LegacyOptions::default(),
            &repair::RepairOptions::default(),
        )
        .unwrap();
        assert!(out.seeds.len() > seeds.len(), "MaxFaces midpoints added");
        assert!(
            !seeds_unchanged_after_rounding(&seeds, &out.seeds).unwrap(),
            "added midpoint seeds must invalidate the stored timestamp"
        );
        // A difference that disappears after text rounding is unchanged.
        let rounded = text::round_points(&seeds).unwrap();
        assert!(seeds_unchanged_after_rounding(&seeds, &rounded).unwrap());
        assert!(seeds_unchanged_after_rounding(&seeds, &seeds).unwrap());
    }
}
