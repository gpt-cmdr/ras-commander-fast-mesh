//! The writing half of the `mesh` pipeline (feature `hdf5`).

use super::fsx::{self, io_err};
use super::projection::Projection;
use super::{
    HdfMode, MeshRequest, MeshedArea, Output, PipelineError, Units, area_warnings, dry_run,
    manifest_for_areas, mesh_geometry_with_sidecar, publish, resolve_mesh_units,
    resolve_source_hdf, source_features, tag_sidecar_path, text, units_json, validation_summary,
    with_units,
};
use crate::export::{h5, reader, writer};
use crate::gtext;
use serde_json::{Value, json};
use std::path::{Path, PathBuf};

/// A standalone output for which no source declared a projection.
pub const NO_PROJECTION_WARNING: &str = "standalone geometry HDF: no projection found (no source HDF Projection attribute and no project .rasmap RASProjectionFilename); the file has no Projection attribute";

/// What a standalone file leaves out. Observed with HEC-RAS 7.0.1 on Weise_2D
/// (docs/e2e-acceptance.md): it carries no geometry layer associations, and
/// preprocessing re-associated only the terrain. Nothing here can fill them in:
/// the text does not name the layers, the `.rasmap` does not say which geometry
/// uses which, and `ras-preprocess build-hdf` refuses a mesh file with any other
/// `Geometry` attribute. So the warning names the project's layers.
fn standalone_warning(geometry: &Path) -> String {
    let listed = super::projection::project_rasmap(geometry)
        .and_then(|p| Some((std::fs::read(&p).ok()?, file_name(&p).ok()?)))
        .map(|(xml, name)| {
            // XML is UTF-8, unlike the geometry text; anything else reads as Latin-1.
            let xml = String::from_utf8(xml).unwrap_or_else(|e| text::decode(e.as_bytes()));
            let layers = super::projection::rasmap_classification_layers(&xml);
            if layers.is_empty() {
                format!("; {name} lists no such layer")
            } else {
                format!("; {name} lists {}", layers.join(", "))
            }
        })
        .unwrap_or_default();
    format!(
        "standalone geometry HDF: no land cover, soils, infiltration or sediment bed material \
         associations are written, because the geometry text does not name these layers{listed}. \
         HEC-RAS 7.0.1 re-associated only the terrain when preprocessing. If the geometry uses \
         such layers, associate them before computing: name them when compiling this mesh \
         (ras-preprocess build-hdf --land-cover <layer> --infiltration <layer>) or in RAS Mapper; \
         or mesh with a source .g##.hdf (replace mode)"
    )
}

/// Geometry text produced by the text half of the staging join.
struct GeometryTextOutput {
    bytes: Vec<u8>,
    sha256: String,
}

/// Results produced by the text half of the staging join.
struct TextStage {
    geom_out: Option<GeometryTextOutput>,
    src_checks: Option<Value>,
}

struct Staging {
    /// Project-copy staging directory (renamed to the destination at the end).
    dir: Option<(PathBuf, PathBuf)>,
    geom: Option<PathBuf>,
    hdf: PathBuf,
    manifest: PathBuf,
    /// Final paths for `Output::Paths`: (staged, final).
    moves: Vec<(PathBuf, PathBuf)>,
    copied: Option<fsx::CopyStats>,
}

impl Staging {
    /// Stage an extra output written next to the manifest (a derived
    /// conceptual-mesh JSON); returns the staged path. With explicit paths it
    /// is published before the manifest, never replacing a file unless
    /// `--overwrite`.
    fn extra(
        &mut self,
        name: &str,
        overwrite: bool,
        inputs: &[&Path],
    ) -> Result<PathBuf, PipelineError> {
        if let Some((stage, _)) = &self.dir {
            return Ok(stage.join(name));
        }
        let (_, manifest_final) = self
            .moves
            .last()
            .cloned()
            .ok_or_else(|| PipelineError::Internal("no manifest move".into()))?;
        let dest = manifest_final
            .parent()
            .filter(|d| !d.as_os_str().is_empty())
            .map_or_else(|| PathBuf::from(name), |d| d.join(name));
        check_new_file(&dest, overwrite, inputs)?;
        if self
            .moves
            .iter()
            .any(|(_, f)| fsx::same_path(f, &dest).unwrap_or(false))
        {
            return Err(PipelineError::Usage(format!(
                "derived conceptual-mesh file {} would replace another output",
                dest.display()
            )));
        }
        let staged = fsx::sibling(&dest, "stage")?;
        let at = self.moves.len() - 1;
        self.moves.insert(at, (staged.clone(), dest));
        Ok(staged)
    }

    fn cleanup(&self) {
        if let Some((stage, _)) = &self.dir {
            let _ = std::fs::remove_dir_all(stage);
        }
        for (staged, _) in &self.moves {
            let _ = std::fs::remove_file(staged);
        }
    }
}

fn file_name(p: &Path) -> Result<String, PipelineError> {
    p.file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .ok_or_else(|| io_err(p, "no file name"))
}

fn check_new_file(p: &Path, overwrite: bool, inputs: &[&Path]) -> Result<(), PipelineError> {
    for i in inputs {
        if fsx::same_path(p, i)? {
            return Err(io_err(
                p,
                "output would overwrite an input; inputs are never modified",
            ));
        }
    }
    if p.is_dir() {
        return Err(io_err(p, "is a directory, not an output file"));
    }
    if p.exists() && !overwrite {
        return Err(io_err(p, "exists (pass --overwrite to replace it)"));
    }
    let parent = p.parent().filter(|x| !x.as_os_str().is_empty());
    if let Some(d) = parent
        && !d.is_dir()
    {
        return Err(io_err(d, "output directory does not exist"));
    }
    Ok(())
}

fn prepare_staging(req: &MeshRequest, inputs: &[&Path]) -> Result<Staging, PipelineError> {
    let gname = file_name(&req.geometry)?;
    match &req.output {
        Output::DryRun => Err(PipelineError::Internal("dry run has no staging".into())),
        Output::ProjectCopy(dest) => {
            let src_dir = fsx::absolute(&req.geometry)?
                .parent()
                .map(Path::to_path_buf)
                .ok_or_else(|| io_err(&req.geometry, "no parent directory"))?;
            if dest.exists() {
                return Err(io_err(
                    dest,
                    "exists; --out-dir must name a new directory (a project copy never overwrites)",
                ));
            }
            if fsx::is_within(dest, &src_dir)? || fsx::is_within(&src_dir, dest)? {
                return Err(io_err(
                    dest,
                    "the new project directory must be outside the source project folder",
                ));
            }
            let parent = fsx::absolute(dest)?
                .parent()
                .map(Path::to_path_buf)
                .ok_or_else(|| io_err(dest, "no parent directory"))?;
            if !parent.is_dir() {
                return Err(io_err(&parent, "parent directory does not exist"));
            }
            let stage = fsx::sibling(&fsx::absolute(dest)?, "stage")?;
            if stage.exists() {
                return Err(io_err(
                    &stage,
                    "a staging directory from another run exists",
                ));
            }
            let copied = fsx::copy_tree(&src_dir, &stage).inspect_err(|_| {
                let _ = std::fs::remove_dir_all(&stage);
            })?;
            let manifest_name = format!("{gname}.fast-mesh.json");
            Ok(Staging {
                geom: Some(stage.join(&gname)),
                hdf: stage.join(format!("{gname}.hdf")),
                manifest: stage.join(manifest_name),
                dir: Some((stage, dest.clone())),
                moves: Vec::new(),
                copied: Some(copied),
            })
        }
        Output::Paths { geom, hdf } => {
            let manifest = req.manifest.clone().unwrap_or_else(|| {
                let mut s = geom.as_os_str().to_owned();
                s.push(".fast-mesh.json");
                PathBuf::from(s)
            });
            for p in [geom, hdf, &manifest] {
                check_new_file(p, req.overwrite, inputs)?;
            }
            if fsx::same_path(geom, hdf)?
                || fsx::same_path(geom, &manifest)?
                || fsx::same_path(hdf, &manifest)?
            {
                return Err(PipelineError::Usage("output paths must differ".into()));
            }
            let sg = fsx::sibling(geom, "stage")?;
            let sh = fsx::sibling(hdf, "stage")?;
            let sm = fsx::sibling(&manifest, "stage")?;
            Ok(Staging {
                dir: None,
                moves: vec![
                    (sh.clone(), hdf.clone()),
                    (sg.clone(), geom.clone()),
                    (sm.clone(), manifest),
                ],
                geom: Some(sg),
                hdf: sh,
                manifest: sm,
                copied: None,
            })
        }
        Output::HdfOnly { hdf } => {
            let manifest = req.manifest.clone().unwrap_or_else(|| {
                let mut s = hdf.as_os_str().to_owned();
                s.push(".fast-mesh.json");
                PathBuf::from(s)
            });
            for p in [hdf, &manifest] {
                check_new_file(p, req.overwrite, inputs)?;
            }
            if fsx::same_path(hdf, &manifest)? {
                return Err(PipelineError::Usage("output paths must differ".into()));
            }
            let sh = fsx::sibling(hdf, "stage")?;
            let sm = fsx::sibling(&manifest, "stage")?;
            Ok(Staging {
                dir: None,
                moves: vec![(sh.clone(), hdf.clone()), (sm.clone(), manifest)],
                geom: None,
                hdf: sh,
                manifest: sm,
                copied: None,
            })
        }
    }
}

/// Write the geometry HDF to `dest` (staged path; may already exist).
fn write_hdf(
    areas: &[MeshedArea],
    source_hdf: Option<&Path>,
    replace: bool,
    units: Option<Units>,
    projection: Option<&Projection>,
    file_version: &str,
    dest: &Path,
) -> Result<Value, PipelineError> {
    let tmp_out = fsx::sibling(dest, "new")?;
    let cleanup = |paths: &[PathBuf]| {
        for p in paths {
            let _ = std::fs::remove_file(p);
        }
    };
    let mut temps: Vec<PathBuf> = Vec::new();
    let result = (|| -> Result<Value, PipelineError> {
        let mut summaries = Vec::new();
        if replace {
            let source = source_hdf.ok_or_else(|| {
                PipelineError::Internal("replace mode without a source HDF".into())
            })?;
            let mut cur = fsx::hdf_path(source)?;
            for (i, a) in areas.iter().enumerate() {
                let last = i + 1 == areas.len();
                let next = if i + 1 == areas.len() {
                    tmp_out.clone()
                } else {
                    let t = fsx::sibling(dest, &format!("step{i}"))?;
                    temps.push(t.clone());
                    t
                };
                let rep = writer::replace_or_add_area_in_copy_with_tables(
                    &cur,
                    &fsx::hdf_path(&next)?,
                    &a.export,
                    a.tables.as_deref(),
                    true,
                    !a.perimeter_changed,
                    a.added,
                )?;
                // Only the last step writes `tmp_out` itself: earlier areas are read
                // back from the final file below.
                summaries.extend(rep.areas.into_iter().map(|mut s| {
                    if !last {
                        s.read_back = None;
                    }
                    s
                }));
                cur = fsx::hdf_path(&next)?;
            }
        } else {
            let units = units.ok_or_else(|| {
                PipelineError::Internal("standalone write without resolved units".into())
            })?;
            let opts = writer::StandaloneOptions {
                si_units: units == Units::Si,
                projection: projection.map(|p| p.wkt.clone()),
                overwrite: true,
                file_version: Some(file_version.to_string()),
            };
            let exports: Vec<&crate::export::AreaExport> =
                areas.iter().map(|a| &a.export).collect();
            let tables: Vec<Option<&crate::table_layout::LayoutTables>> =
                areas.iter().map(|a| a.tables.as_deref()).collect();
            let rep = writer::write_standalone_with_tables(
                &fsx::hdf_path(&tmp_out)?,
                &exports,
                &tables,
                &opts,
            )?;
            summaries.extend(rep.areas);
        }
        // Read-back of every area from the final file. The writer already read
        // back (in full, and checked) every area it wrote into `tmp_out`; its
        // values are used for those, and the others are read here.
        let mut back = Vec::new();
        for a in areas {
            let verified = summaries
                .iter()
                .find(|s| s.name == a.export.name)
                .and_then(|s| s.read_back.clone());
            let r = match verified {
                Some(r) => r,
                None => {
                    let r = reader::read_area(&fsx::hdf_path(&tmp_out)?, &a.export.name)?;
                    writer::ReadBack {
                        name: r.name,
                        cell_count: r.cell_count,
                        locked: r.locked,
                        file_version: r.file_version,
                        units_system: r.units_system,
                    }
                }
            };
            if r.cell_count != a.export.mesh.n_real_cells() || r.locked != a.export.locked {
                return Err(PipelineError::Verify(format!(
                    "{}: read back {} cells, locked={}",
                    a.export.name, r.cell_count, r.locked
                )));
            }
            // The file must declare the units the mesh was built with.
            if let Some(u) = units
                && Units::from_hdf_name(&r.units_system) != Some(u)
            {
                return Err(PipelineError::Verify(format!(
                    "the written HDF declares Units System {:?}, not {:?}",
                    r.units_system,
                    u.hdf_name()
                )));
            }
            back.push(json!({"area": r.name, "cell_count": r.cell_count, "locked": r.locked, "file_version": r.file_version, "units_system": r.units_system}));
        }
        // The written projection must read back as given; replace mode keeps
        // the source's, whatever it is.
        let written_projection = reader::read_projection(&fsx::hdf_path(&tmp_out)?)?;
        if !replace {
            let want = projection.map_or("", |p| p.wkt.as_str());
            if written_projection != want {
                return Err(PipelineError::Verify(
                    "the written HDF's Projection attribute differs from the one resolved".into(),
                ));
            }
        }
        std::fs::rename(&tmp_out, dest).map_err(|e| io_err(dest, e))?;
        let (x, y, z) = h5::library_version();
        Ok(json!({
            "mode": if replace { "replace" } else { "standalone" },
            "hdf5_library": format!("{x}.{y}.{z}"),
            "areas": summaries.iter().map(|s| json!({
                "name": s.name, "real_cells": s.real_cells, "ghost_cells": s.ghost_cells,
                "faces": s.faces, "facepoints": s.facepoints, "locked": s.locked,
                "cell_minimum_size": s.stats.cell_minimum_size,
                "cell_maximum_size": s.stats.cell_maximum_size,
                "cell_average_size": s.stats.cell_average_size,
            })).collect::<Vec<_>>(),
            "read_back": back,
            "projection": if replace {
                json!({
                    "written": !written_projection.is_empty(),
                    "source": if written_projection.is_empty() { Value::Null } else { json!("source_hdf_copy") },
                    "path": (!written_projection.is_empty())
                        .then(|| source_hdf.map(|p| p.display().to_string()))
                        .flatten(),
                    "sha256": (!written_projection.is_empty()).then(|| fsx::sha256_bytes(written_projection.as_bytes())),
                    "name": super::projection::wkt_name(&written_projection),
                })
            } else {
                Projection::manifest(projection, projection.is_some())
            },
        }))
    })();
    cleanup(&temps);
    if result.is_err() {
        cleanup(std::slice::from_ref(&tmp_out));
    }
    result
}

/// Source-HDF facts recorded in the manifest (perimeter and settings agreement).
fn source_hdf_checks(source: &Path, areas: &[MeshedArea]) -> Value {
    let mut out = Vec::new();
    for a in areas {
        let v = match fsx::hdf_path(source).map(|p| reader::read_area_for_check(&p, &a.export.name))
        {
            Ok(Ok(r)) => {
                let text_per = &a.export.perimeter;
                let same = !a.perimeter_changed
                    && r.perimeter.len() == text_per.len()
                    && r.perimeter
                        .iter()
                        .zip(text_per)
                        .all(|(p, q)| (p[0] - q[0]).abs() <= 1e-6 && (p[1] - q[1]).abs() <= 1e-6);
                let s = &a.export.settings;
                let at = &r.attributes;
                let differs = |name: &str, hdf: Option<f64>, ours: f32| {
                    let ours = ours as f64;
                    match hdf {
                        Some(h)
                            if ours.is_finite() && (h - ours).abs() > 1e-6 * h.abs().max(1.0) =>
                        {
                            Some(json!({"field": name, "source_hdf": h, "written": ours}))
                        }
                        _ => None,
                    }
                };
                let diffs: Vec<Value> = [
                    differs("Mann", at.mann, s.mann),
                    differs("Spacing dx", at.spacing_dx, s.spacing_dx),
                    differs("Spacing dy", at.spacing_dy, s.spacing_dy),
                    differs("Cell Vol Tol", at.cell_vol_tol, s.cell_vol_tol),
                    differs("Laminar Depth", at.laminar_depth, s.laminar_depth),
                    differs(
                        "Min Face Length Ratio",
                        at.min_face_length_ratio,
                        s.min_face_length_ratio,
                    ),
                ]
                .into_iter()
                .flatten()
                .collect();
                json!({
                    "area": a.export.name,
                    "source_cells": r.cell_count,
                    "source_locked": r.locked,
                    "source_file_version": r.file_version,
                    "perimeter_matches_text": same,
                    "attribute_differences": diffs,
                })
            }
            Ok(Err(e)) => json!({"area": a.export.name, "error": e.to_string()}),
            Err(e) => json!({"area": a.export.name, "error": e.to_string()}),
        };
        out.push(v);
    }
    Value::Array(out)
}

/// Run the pipeline. Returns the manifest.
pub fn run(req: &MeshRequest) -> Result<Value, PipelineError> {
    if req.output == Output::DryRun {
        return dry_run(req);
    }
    if !req.geometry.is_file() {
        return Err(io_err(&req.geometry, "geometry text not found"));
    }
    let source_hdf: Option<PathBuf> = resolve_source_hdf(req)?;
    let hdf_only = matches!(req.output, Output::HdfOnly { .. });
    if hdf_only && req.hdf_mode == HdfMode::Replace {
        return Err(PipelineError::Input(
            "--hdf replace cannot be used with HDF-only output (--out-hdf without --out-geom): \
             a replace copy is not standalone and can carry the source File Version; \
             use --hdf standalone"
                .into(),
        ));
    }
    let replace = match req.hdf_mode {
        HdfMode::Replace if source_hdf.is_none() => {
            return Err(PipelineError::Input(
                "--hdf replace needs a source geometry HDF (none next to the .g##)".into(),
            ));
        }
        HdfMode::Replace => true,
        HdfMode::Standalone => false,
        HdfMode::Auto => !hdf_only && source_hdf.is_some(),
    };

    // 1-3: read, mesh, validate. Nothing is written before the gate.
    let geom_bytes = std::fs::read(&req.geometry).map_err(|e| io_err(&req.geometry, e))?;
    // Baseline hash of the source HDF before anything is read from it, so a
    // change at any point up to publishing is detected. Independent of hashing,
    // decoding and parsing the geometry text, so both overlap under a thread
    // budget; `source_sha` finishes before any HDF read and its error is
    // checked first to preserve exact error precedence.
    let nt = crate::par::threads();
    let (source_sha, (geom_sha, old_text, g_res)) = crate::par::join(
        || source_hdf.as_deref().map(fsx::sha256_file).transpose(),
        || {
            let geom_sha = fsx::sha256_bytes(&geom_bytes);
            let old_text = text::decode(&geom_bytes);
            let g_res = crate::par::with_threads(nt.saturating_sub(1).max(1), || {
                gtext::parse(&old_text).map_err(|e| PipelineError::Text(e.to_string()))
            });
            (geom_sha, old_text, g_res)
        },
    );
    let source_sha = source_sha?;
    let g = g_res?;
    let src = source_features(req, &g, source_hdf.as_deref())?;
    let units = resolve_mesh_units(req, source_hdf.as_deref(), &src, replace)?;
    let sidecar = tag_sidecar_path(req);
    let inputs: Vec<&Path> = std::iter::once(req.geometry.as_path())
        .chain(source_hdf.as_deref())
        .chain(sidecar.as_deref())
        .chain(req.conceptual.iter().map(|c| c.path.as_path()))
        .collect();
    let areas = super::prof::time("mesh_geometry", || {
        mesh_geometry_with_sidecar(&g, &with_units(req, &units), &src, sidecar.as_deref())
    })?;
    let failed = validation_summary(&areas);
    if let Some(s) = &failed
        && !req.force
    {
        return Err(PipelineError::Validation { summary: s.clone() });
    }
    let edits: Vec<text::AreaTextEdit> = areas.iter().map(|a| a.text_edit.clone()).collect();
    // Apply/verify/encode the geometry text (plus output text hashing and
    // read-only `source_hdf_checks`) in parallel with standalone checks,
    // projection resolution, staging setup and `write_hdf`. Both halves read
    // immutable inputs; only the HDF half writes to staging on disk. After the
    // join, `text_res` is checked first to preserve exact error precedence, and
    // any staged files created by the HDF half are cleaned up on error.
    // Bias the thread split toward `write_hdf` (parallel chunk precompression +
    // parallel read-back), which dominates this join; the text half needs only
    // 1 thread when there is no source HDF (or `nt / 4` when `source_hdf_checks`
    // also decompresses the source area in parallel).
    let text_threads = if source_hdf.is_some() {
        (nt / 4).max(1)
    } else {
        1
    };
    let hdf_threads = (nt - text_threads).max(1);
    let (text_res, hdf_stage_res) = crate::par::join(
        || -> Result<TextStage, PipelineError> {
            crate::par::with_threads(text_threads, || {
                let geom_out = if hdf_only {
                    None
                } else {
                    let _tt = super::prof::Timer::new("text apply+verify");
                    let new_text = text::apply(&old_text, &edits)?;
                    // `g` is the parse of `old_text`: verify against it instead of parsing again.
                    text::verify_parsed(&g, &new_text, &edits)?;
                    drop(_tt);
                    let new_bytes = text::encode(&new_text);
                    let out_geom_sha = fsx::sha256_bytes(&new_bytes);
                    Some(GeometryTextOutput {
                        bytes: new_bytes,
                        sha256: out_geom_sha,
                    })
                };
                let src_checks = source_hdf
                    .as_deref()
                    .map(|src| source_hdf_checks(src, &areas));
                Ok(TextStage {
                    geom_out,
                    src_checks,
                })
            })
        },
        || -> Result<(Staging, super::ProjectionInput, Value), PipelineError> {
            crate::par::with_threads(hdf_threads, || {
                if !replace {
                    // A standalone file is the whole geometry HDF: it must carry every 2D area
                    // the text keeps, and its unit system must be known, not guessed.
                    let meshed: std::collections::HashSet<&str> =
                        areas.iter().map(|a| a.export.name.as_str()).collect();
                    let missing: Vec<&str> = g
                        .areas
                        .iter()
                        .filter(|a| a.is_2d == Some(true) && !meshed.contains(a.name.as_str()))
                        .map(|a| a.name.as_str())
                        .collect();
                    if !missing.is_empty() {
                        return Err(PipelineError::Usage(format!(
                            "a standalone geometry HDF must include every 2D area; not meshed: {missing:?} \
                             (mesh all areas, or use replace mode with a source .g##.hdf)"
                        )));
                    }
                    if units.effective.is_none() {
                        return Err(PipelineError::Input(
                            "no HEC-RAS project listing this geometry declares its units; pass --si or --us"
                                .into(),
                        ));
                    }
                }

                let projection =
                    super::projection_input(req, source_hdf.as_deref(), &src, replace)?;

                // 4: stage outputs.
                let st = prepare_staging(req, &inputs)?;
                let _tw = super::prof::Timer::new("write_hdf (incl. read-back)");
                let hdf_info = match write_hdf(
                    &areas,
                    source_hdf.as_deref(),
                    replace,
                    units.effective,
                    projection.output.projection.as_ref(),
                    req.resolved_profile().target_file_version(),
                    &st.hdf,
                ) {
                    Ok(info) => info,
                    Err(e) => {
                        st.cleanup();
                        return Err(e);
                    }
                };
                drop(_tw);
                Ok((st, projection, hdf_info))
            })
        },
    );
    let TextStage {
        geom_out,
        src_checks,
    } = match text_res {
        Ok(v) => v,
        Err(e) => {
            if let Ok((st, _, _)) = hdf_stage_res {
                st.cleanup();
            }
            return Err(e);
        }
    };
    let (mut st, projection, hdf_info) = hdf_stage_res?;
    let result = (|| -> Result<Value, PipelineError> {
        if let (
            Some(geom_path),
            Some(GeometryTextOutput {
                bytes: new_bytes, ..
            }),
        ) = (&st.geom, &geom_out)
        {
            fsx::write_atomic(geom_path, new_bytes)?;
            if std::fs::read(geom_path).map_err(|e| io_err(geom_path, e))? != *new_bytes {
                return Err(PipelineError::Verify(
                    "geometry text read-back differs".into(),
                ));
            }
        }
        // Inputs must be unchanged: the text, the source HDF and every
        // conceptual-mesh JSON, against the bytes that were used. Overlap the
        // input re-hashes with hashing the finished staged HDF; check
        // `check_unchanged` first to preserve exact error precedence.
        let mut digests: Vec<(PathBuf, Option<String>)> =
            vec![(req.geometry.clone(), Some(geom_sha.clone()))];
        if let Some(p) = &source_hdf {
            digests.push((p.clone(), source_sha.clone()));
        }
        digests.extend(
            areas
                .iter()
                .filter_map(|a| a.conceptual_input.clone())
                .map(|(p, h)| (p, Some(h))),
        );
        let (unchanged_res, out_hdf_sha_res) = crate::par::join(
            || fsx::check_unchanged(&digests),
            || fsx::sha256_file(&st.hdf),
        );
        unchanged_res?;
        // Derived conceptual meshes (face_centric from 7.x geometry), for audit
        // and for re-running with --conceptual.
        let mut derived_paths: Vec<Option<PathBuf>> = vec![None; areas.len()];
        for (i, a) in areas.iter().enumerate() {
            if let Some(d) = &a.derived_conceptual {
                let staged = st.extra(&d.file_name, req.overwrite, &inputs)?;
                fsx::write_atomic(&staged, &d.bytes)?;
                if std::fs::read(&staged).map_err(|e| io_err(&staged, e))? != d.bytes {
                    return Err(PipelineError::Verify(
                        "derived conceptual-mesh read-back differs".into(),
                    ));
                }
                derived_paths[i] = Some(staged);
            }
        }
        let final_of = |staged: &Path| -> PathBuf {
            match &st.dir {
                Some((stage, dest)) => dest.join(staged.strip_prefix(stage).unwrap_or(staged)),
                None => st
                    .moves
                    .iter()
                    .find(|(s, _)| s == staged)
                    .map_or(staged.to_path_buf(), |(_, f)| f.clone()),
            }
        };
        let mut m = manifest_for_areas(req, &areas, &units, source_hdf.as_deref(), &src);
        projection.record(&mut m, req.resolved_profile().official_equivalent());
        m["inputs"] = json!({
            "geometry_text": {"path": fsx::absolute(&req.geometry)?.display().to_string(), "sha256": geom_sha, "bytes": geom_bytes.len()},
            "geometry_hdf": source_hdf.as_deref().map(|p| -> Result<Value, PipelineError> { Ok(json!({
                "path": fsx::absolute(p)?.display().to_string(),
                "sha256": source_sha,
                "bytes": std::fs::metadata(p).map_err(|e| io_err(p, e))?.len(),
            }))}).transpose()?,
            // The output's units: for replace mode the source HDF's, which the
            // read-back confirmed; null when nothing declares them.
            "units": hdf_info["read_back"][0]["units_system"].as_str()
                .and_then(Units::from_hdf_name)
                .or(units.effective)
                .map(Units::hdf_name),
            "units_source": units.source,
            "declared_units": units.declared.map(|(u, s)| json!({"units": u.hdf_name(), "source": s})),
        });
        m["units"] = units_json(&units);
        if let Some(checks) = src_checks {
            m["source_hdf_checks"] = checks;
        }
        m["areas"] = Value::Array(
            areas
                .iter()
                .zip(&derived_paths)
                .map(|(a, p)| {
                    let mut info = a.info.clone();
                    if let Some(p) = p {
                        info["conceptual_input"]["path"] = json!(final_of(p).display().to_string());
                    }
                    info
                })
                .collect(),
        );
        m["validation_passed"] = json!(failed.is_none());
        if let Some(s) = &failed {
            m["validation_forced"] = json!(s);
        }
        m["hdf"] = hdf_info;
        let mut warnings: Vec<String> = area_warnings(&areas);
        warnings.extend(src.skip_warnings());
        if !replace {
            warnings.push(standalone_warning(&req.geometry));
            if let Some(w) = projection
                .output
                .warning
                .as_ref()
                .filter(|_| !projection.output.invalid_wkt)
            {
                warnings.push(w.clone());
            } else if projection.output.projection.is_none() {
                warnings.push(NO_PROJECTION_WARNING.to_string());
            }
        }
        m["warnings"] = json!(warnings);
        let geom_output_json = match (&st.geom, &geom_out) {
            (
                Some(geom_path),
                Some(GeometryTextOutput {
                    bytes: new_bytes,
                    sha256: out_geom_sha,
                }),
            ) => json!({
                "path": final_of(geom_path).display().to_string(),
                "sha256": out_geom_sha,
                "bytes": new_bytes.len(),
            }),
            _ => Value::Null,
        };
        m["outputs"] = json!({
            "geometry_text": geom_output_json,
            "geometry_hdf": {"path": final_of(&st.hdf).display().to_string(), "sha256": out_hdf_sha_res?, "bytes": std::fs::metadata(&st.hdf).map_err(|e| io_err(&st.hdf, e))?.len()},
            "manifest": final_of(&st.manifest).display().to_string(),
            "project_copy": st.dir.as_ref().map(|(_, d)| json!({
                "directory": d.display().to_string(),
                "source_directory": req.geometry.parent().map(|p| p.display().to_string()),
                "copied": st.copied,
            })),
        });
        m["finished_dss_utc"] = json!(crate::export::dss_now());
        let pretty =
            serde_json::to_vec_pretty(&m).map_err(|e| PipelineError::Internal(e.to_string()))?;
        fsx::write_atomic(&st.manifest, &pretty)?;
        Ok(m)
    })();
    let m = match result {
        Ok(m) => m,
        Err(e) => {
            st.cleanup();
            return Err(e);
        }
    };
    // 5: move into place.
    if let Some((stage, dest)) = &st.dir {
        if let Err(e) = std::fs::rename(stage, dest) {
            st.cleanup();
            return Err(io_err(dest, e));
        }
    } else {
        let moves: Vec<publish::Move> = st
            .moves
            .iter()
            .map(|(staged, dest)| publish::Move {
                staged: staged.clone(),
                dest: dest.clone(),
            })
            .collect();
        publish::publish(&moves, req.overwrite).inspect_err(|_| st.cleanup())?;
    }
    Ok(m)
}
