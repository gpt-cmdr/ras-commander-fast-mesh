//! The command-line contract a caller (RAS Commander) depends on: the version line,
//! `capabilities` and typed errors (`--json-errors`). See `docs/integration.md`.

use crate::pipeline::PipelineError;
use serde_json::{Value, json};

/// Schema of the `capabilities` document.
pub const CAPABILITIES_SCHEMA: &str = "fast-mesh-capabilities/v1";
/// Schema of a `--json-errors` error record (one JSON line on stderr).
pub const ERROR_SCHEMA: &str = "fast-mesh-error/v1";
/// Schema of the `mesh` run manifest.
pub const MANIFEST_SCHEMA: &str = "fast-mesh-run-manifest/v1";
/// The global flag that switches error reporting to JSON.
pub const JSON_ERRORS_FLAG: &str = "--json-errors";
/// Exit status of a typed error (nothing written).
pub const EXIT_ERROR: u8 = 2;

/// Build provenance: `FAST_MESH_GIT_SHA` at compile time, when set.
pub const GIT_COMMIT: Option<&str> = option_env!("FAST_MESH_GIT_SHA");

/// Stable error codes. A caller branches on the code, never on the message.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ErrorCode {
    /// Bad command line: unknown option, missing value, conflicting flags.
    Usage,
    /// A file could not be read, copied or written.
    Io,
    /// The geometry text could not be read or edited.
    GeometryText,
    /// An area's mesh settings are missing or invalid.
    Settings,
    /// Seed generation failed for an area.
    Seeds,
    /// Meshing failed for an area.
    Mesh,
    /// The validator found errors and `--force` was not given (nothing written).
    Validation,
    /// The request is outside the supported scope (or needs the `hdf5` feature).
    Unsupported,
    /// An input file is inconsistent (units, schema, area names).
    Input,
    /// The HDF writer failed.
    Export,
    /// A written output did not read back as intended.
    Verify,
    /// A failed publish could not be fully rolled back; a recovery journal is kept.
    RollbackIncomplete,
    /// A bug.
    Internal,
    /// Any other failure of a research subcommand (not part of the `mesh` contract).
    Error,
}

impl ErrorCode {
    pub const ALL: [ErrorCode; 14] = [
        Self::Usage,
        Self::Io,
        Self::GeometryText,
        Self::Settings,
        Self::Seeds,
        Self::Mesh,
        Self::Validation,
        Self::Unsupported,
        Self::Input,
        Self::Export,
        Self::Verify,
        Self::RollbackIncomplete,
        Self::Internal,
        Self::Error,
    ];

    pub fn as_str(self) -> &'static str {
        match self {
            Self::Usage => "usage",
            Self::Io => "io",
            Self::GeometryText => "geometry_text",
            Self::Settings => "settings",
            Self::Seeds => "seeds",
            Self::Mesh => "mesh",
            Self::Validation => "validation",
            Self::Unsupported => "unsupported",
            Self::Input => "input",
            Self::Export => "export",
            Self::Verify => "verify",
            Self::RollbackIncomplete => "rollback_incomplete",
            Self::Internal => "internal",
            Self::Error => "error",
        }
    }
}

/// A failed command: a code, the human message and optional context.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CliError {
    pub code: ErrorCode,
    pub message: String,
    /// The 2D area the error concerns, when there is one.
    pub area: Option<String>,
    /// The file the error concerns, when there is one.
    pub path: Option<String>,
}

impl CliError {
    pub fn new(code: ErrorCode, message: impl Into<String>) -> Self {
        Self {
            code,
            message: message.into(),
            area: None,
            path: None,
        }
    }

    pub fn usage(message: impl Into<String>) -> Self {
        Self::new(ErrorCode::Usage, message)
    }

    /// The `fast-mesh-error/v1` record.
    pub fn to_json(&self) -> Value {
        json!({
            "schema": ERROR_SCHEMA,
            "code": self.code.as_str(),
            "message": self.message,
            "area": self.area,
            "path": self.path,
            "exit_code": EXIT_ERROR,
            "tool": {
                "name": env!("CARGO_PKG_NAME"),
                "version": env!("CARGO_PKG_VERSION"),
                "git_commit": GIT_COMMIT,
            },
        })
    }
}

impl std::fmt::Display for CliError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.message)
    }
}

impl std::error::Error for CliError {}

/// Research subcommands report plain strings; they get the generic code.
impl From<String> for CliError {
    fn from(message: String) -> Self {
        Self::new(ErrorCode::Error, message)
    }
}

impl From<&str> for CliError {
    fn from(message: &str) -> Self {
        Self::new(ErrorCode::Error, message)
    }
}

impl From<PipelineError> for CliError {
    fn from(e: PipelineError) -> Self {
        let message = e.to_string();
        let (code, area, path) = match &e {
            PipelineError::Usage(_) => (ErrorCode::Usage, None, None),
            PipelineError::Io { path, message } => (
                if message.contains(crate::pipeline::publish::ROLLBACK_INCOMPLETE) {
                    ErrorCode::RollbackIncomplete
                } else {
                    ErrorCode::Io
                },
                None,
                Some(path.display().to_string()),
            ),
            PipelineError::Text(_) => (ErrorCode::GeometryText, None, None),
            PipelineError::Settings { area, .. } => (ErrorCode::Settings, Some(area.clone()), None),
            PipelineError::Seeds { area, .. } => (ErrorCode::Seeds, Some(area.clone()), None),
            PipelineError::Mesh { area, .. } => (ErrorCode::Mesh, Some(area.clone()), None),
            PipelineError::Validation { .. } => (ErrorCode::Validation, None, None),
            PipelineError::Unsupported(_) => (ErrorCode::Unsupported, None, None),
            PipelineError::Input(_) => (ErrorCode::Input, None, None),
            PipelineError::Export(_) => (ErrorCode::Export, None, None),
            PipelineError::Verify(_) => (ErrorCode::Verify, None, None),
            PipelineError::Internal(_) => (ErrorCode::Internal, None, None),
        };
        Self {
            code,
            message,
            area,
            path,
        }
    }
}

/// `ras-commander-fast-mesh <version> (<commit>)`, printed by `--version`.
pub fn version_line() -> String {
    format!(
        "{} {} ({}{})",
        env!("CARGO_PKG_NAME"),
        env!("CARGO_PKG_VERSION"),
        GIT_COMMIT.unwrap_or("commit unknown"),
        if cfg!(feature = "hdf5") {
            ", hdf5"
        } else {
            ", no hdf5"
        }
    )
}

/// HDF5 library version linked into this binary, when built with `hdf5`.
fn hdf5_library() -> Value {
    #[cfg(feature = "hdf5")]
    {
        let (a, b, c) = crate::export::h5::library_version();
        json!(format!("{a}.{b}.{c}"))
    }
    #[cfg(not(feature = "hdf5"))]
    {
        Value::Null
    }
}

/// The RAS2025 project reader's schema (null without the `hdf5` feature).
fn ras2025_read_schema() -> Value {
    #[cfg(feature = "hdf5")]
    {
        json!(crate::face_centric::ras2025_project::READ_SCHEMA)
    }
    #[cfg(not(feature = "hdf5"))]
    {
        Value::Null
    }
}

/// The `capabilities` document: what this build can do, for engine discovery.
pub fn capabilities() -> Value {
    let hdf5 = cfg!(feature = "hdf5");
    let outputs: &[&str] = if hdf5 {
        &["project_copy", "paths", "dry_run"]
    } else {
        &["dry_run"]
    };
    let hdf_modes: &[&str] = if hdf5 {
        &["auto", "replace", "standalone"]
    } else {
        &[]
    };
    json!({
        "schema": CAPABILITIES_SCHEMA,
        "tool": {
            "name": env!("CARGO_PKG_NAME"),
            "version": env!("CARGO_PKG_VERSION"),
            "git_commit": GIT_COMMIT,
            "hdf5_feature": hdf5,
            "hdf5_library": hdf5_library(),
        },
        "target": "HEC-RAS 7.x geometry (7.0.1 layout)",
        "stage": "research",
        "commands": {
            "mesh": {
                "modes": [
                    {"name": "legacy_701", "status": "prototype", "default": true},
                    {"name": "face_centric", "status": "prototype", "default": false},
                ],
                "profiles": crate::pipeline::Profile::ALL.map(|profile| json!({
                    "name": profile.as_str(),
                    "label": profile.label(),
                    "mode": profile.mode().as_str(),
                    "available": profile.available(),
                    "official_equivalent": profile.official_equivalent(),
                    "default_for_mode": profile.official_equivalent(),
                })),
                "seed_sources": ["generated", "stored"],
                "seed_rules": ["ras701", "v6fit"],
                "numberings": ["rasexe", "rasmapper"],
                "repair": {
                    "schema": crate::pipeline::repair::REPAIR_SCHEMA,
                    "modes": ["legacy_701"],
                    "defaults": crate::pipeline::repair::RepairOptions::default().json(),
                },
                "outputs": outputs,
                "hdf_modes": hdf_modes,
                "units": ["us", "si"],
                "lock": true,
                // Without --lock or --no-lock: the text's `2D Locked=`, or locked.
                "lock_default": {"legacy_701": "geometry_text", "face_centric": "locked"},
                "conceptual_input_schemas": [crate::face_centric::input::SCHEMA_V0],
                // face_centric without --conceptual derives the conceptual mesh
                // from the 7.x geometry (fast-mesh's own mapping).
                "conceptual_sources": if hdf5 { json!(["json", "derived_from_701", "ras2025_project"]) } else { json!(["json", "derived_from_701"]) },
                "ras2025_project": {
                    "schema": ras2025_read_schema(),
                    "inputs": ["*.ras (one geometry)", "*.h5 (RAS2025 geometry)"],
                    "available": hdf5,
                    "ras2025_build": "0.1.0.5048",
                },
                "create_area": true,
                "derived_conceptual": {
                    "schema": crate::face_centric::from701::DERIVATION_SCHEMA,
                    "mapping": crate::face_centric::from701::MAPPING,
                    "note": crate::face_centric::from701::MAPPING_NOTE,
                    "region_types": ["triangle_paver"],
                    "default_region_type": "triangle_paver",
                    "features": ["perimeter", "keyhole_perimeter", "cell_size", "breaklines", "refinement_regions", "sa2d_connection_lines"],
                    "not_mesh_features": ["boundary_condition_lines", "lateral_structures", "inline_structures"],
                    "output": "<geometry>.<area>.conceptual.json next to the manifest",
                },
            },
        },
        "research_commands": {
            "lts-cost": {"schema": crate::lts_cost::cli::SCHEMA, "hdf_input": cfg!(feature = "hdf")},
            "corridor": {"schema": crate::corridor::cli::SCHEMA, "available": cfg!(feature = "hdf")},
        },
        "manifest_schemas": [MANIFEST_SCHEMA],
        "errors": {
            "schema": ERROR_SCHEMA,
            "flag": JSON_ERRORS_FLAG,
            "codes": ErrorCode::ALL.iter().map(|c| c.as_str()).collect::<Vec<_>>(),
        },
        "exit_codes": {
            "0": "success; for mesh: validation clean (written, or dry run)",
            "1": "mesh: validation errors (written only with --force)",
            "2": "typed error, nothing written",
        },
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::PathBuf;

    #[test]
    fn codes_are_unique_and_listed() {
        let mut seen = std::collections::BTreeSet::new();
        for c in ErrorCode::ALL {
            assert!(seen.insert(c.as_str()), "{c:?}");
        }
        let caps = capabilities();
        assert_eq!(caps["schema"], CAPABILITIES_SCHEMA);
        assert_eq!(
            caps["errors"]["codes"].as_array().unwrap().len(),
            ErrorCode::ALL.len()
        );
        assert_eq!(caps["tool"]["version"], env!("CARGO_PKG_VERSION"));
        assert_eq!(caps["tool"]["hdf5_feature"], cfg!(feature = "hdf5"));
        let repair = &caps["commands"]["mesh"]["repair"];
        assert_eq!(repair["modes"], json!(["legacy_701"]));
        assert_eq!(repair["defaults"]["polygon_removal_budget"], 32);
        let mesh = &caps["commands"]["mesh"];
        assert_eq!(mesh["conceptual_sources"][1], "derived_from_701");
        assert_eq!(
            mesh["conceptual_sources"].as_array().unwrap().len(),
            if cfg!(feature = "hdf5") { 3 } else { 2 }
        );
        assert_eq!(
            mesh["derived_conceptual"]["region_types"],
            json!(["triangle_paver"])
        );
    }

    #[test]
    fn pipeline_errors_map_to_codes() {
        let e: CliError = PipelineError::Mesh {
            area: "A".into(),
            message: "x".into(),
        }
        .into();
        assert_eq!((e.code, e.area.as_deref()), (ErrorCode::Mesh, Some("A")));
        let e: CliError = PipelineError::Validation {
            summary: "s".into(),
        }
        .into();
        assert_eq!(e.code, ErrorCode::Validation);
        let io = PipelineError::Io {
            path: PathBuf::from("x.g01"),
            message: "denied".into(),
        };
        let e: CliError = io.clone().into();
        assert_eq!((e.code, e.path.as_deref()), (ErrorCode::Io, Some("x.g01")));
        let e: CliError = crate::pipeline::publish::rollback_error(
            io,
            vec!["could not restore".into()],
            std::path::Path::new("j"),
        )
        .into();
        assert_eq!(e.code, ErrorCode::RollbackIncomplete);
    }

    #[test]
    fn error_record() {
        let mut e = CliError::usage("bad flag");
        e.area = Some("A".into());
        let j = e.to_json();
        assert_eq!(j["schema"], ERROR_SCHEMA);
        assert_eq!(j["code"], "usage");
        assert_eq!(j["message"], "bad flag");
        assert_eq!(j["area"], "A");
        assert!(j["path"].is_null());
        assert_eq!(j["exit_code"], 2);
        // One line, so a caller can take the last stderr line.
        assert!(!j.to_string().contains('\n'));
    }
}
