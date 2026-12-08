//! Stage timing and peak memory for `legacy_701` on one reference fixture.
//!
//! ```text
//! cargo run --release --features hdf5 --example bench_legacy -- <fixture.json> \
//!     [--seeds stored|generated] [--out <file.hdf>] [--json <result.json>]
//! ```
//!
//! Stages, each timed with `Instant` in this process:
//! - `load`: read and parse the fixture JSON (not part of a production run);
//! - `seeds`: `legacy::seeds::generate_seeds` with RAS Mapper 7.0.1 rules
//!   (only with `--seeds generated`);
//! - `mesh`: `legacy::generate_with_lines` (TIN, clipping, enforcement, HEC numbering);
//! - `validate`: `validate::validate`;
//! - `write`: `export::writer::write_standalone` (table derivation, HDF5 write and
//!   the writer's exact read-back), only with `--out` and the `hdf5` feature.
//!
//! When meshing fails, the output has `ok: false`, the error, and the stages measured until
//! then (`mesh_failed` is the time until the failure).
//!
//! The process peak working set and peak commit are read after each stage with
//! `K32GetProcessMemoryInfo` (Windows). The tool does not change any mesher code.

use ras_commander_fast_mesh::fixture::ReferenceFixture;
use ras_commander_fast_mesh::legacy::{self, LegacyOptions, compare, seeds};
use ras_commander_fast_mesh::settings::LegacyMeshSettings;
use ras_commander_fast_mesh::validate::{self, ValidationOptions};
use std::time::Instant;

#[cfg(windows)]
mod mem {
    #[repr(C)]
    #[derive(Default)]
    struct Counters {
        cb: u32,
        page_fault_count: u32,
        peak_working_set_size: usize,
        working_set_size: usize,
        quota_peak_paged_pool_usage: usize,
        quota_paged_pool_usage: usize,
        quota_peak_non_paged_pool_usage: usize,
        quota_non_paged_pool_usage: usize,
        pagefile_usage: usize,
        peak_pagefile_usage: usize,
    }
    unsafe extern "system" {
        fn GetCurrentProcess() -> isize;
        fn K32GetProcessMemoryInfo(p: isize, c: *mut Counters, cb: u32) -> i32;
    }
    /// (peak working set, peak commit) in bytes.
    pub fn peak() -> (u64, u64) {
        let mut c = Counters {
            cb: std::mem::size_of::<Counters>() as u32,
            ..Default::default()
        };
        // SAFETY: a correctly sized PROCESS_MEMORY_COUNTERS for the current process.
        let ok = unsafe { K32GetProcessMemoryInfo(GetCurrentProcess(), &mut c, c.cb) };
        if ok == 0 {
            return (0, 0);
        }
        (c.peak_working_set_size as u64, c.peak_pagefile_usage as u64)
    }
}
#[cfg(not(windows))]
mod mem {
    pub fn peak() -> (u64, u64) {
        (0, 0)
    }
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    match run(&args) {
        Ok(v) => println!("{v}"),
        Err(e) => {
            let v = serde_json::json!({"ok": false, "error": e});
            println!("{v}");
            std::process::exit(2);
        }
    }
}

fn run(args: &[String]) -> Result<serde_json::Value, String> {
    let path = args
        .first()
        .ok_or("usage: bench_legacy <fixture.json> [...]")?;
    let mut generated = false;
    let mut out: Option<String> = None;
    let mut json_out: Option<String> = None;
    let mut it = args[1..].iter();
    while let Some(f) = it.next() {
        match f.as_str() {
            "--seeds" => {
                generated = match it.next().map(String::as_str) {
                    Some("generated") => true,
                    Some("stored") => false,
                    _ => return Err("--seeds needs stored or generated".into()),
                }
            }
            "--out" => out = Some(it.next().ok_or("--out needs a path")?.clone()),
            "--json" => json_out = Some(it.next().ok_or("--json needs a path")?.clone()),
            o => return Err(format!("unknown option {o}")),
        }
    }
    let mut stages: Vec<serde_json::Value> = Vec::new();
    let stage = |stages: &mut Vec<serde_json::Value>, name: &str, t: Instant| {
        let (ws, commit) = mem::peak();
        stages.push(serde_json::json!({
            "stage": name,
            "ms": t.elapsed().as_secs_f64() * 1e3,
            "peak_working_set_bytes": ws,
            "peak_commit_bytes": commit,
        }));
    };
    let t_all = Instant::now();

    let t = Instant::now();
    let text = std::fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?;
    let fx = ReferenceFixture::from_json(&text).map_err(|e| format!("{path}: {e}"))?;
    drop(text);
    stage(&mut stages, "load", t);

    let inputs = fx.inputs.as_ref().ok_or("fixture has no mesher inputs")?;
    if inputs.polygon_parts.len() > 1 {
        return Err(format!(
            "MultiPartPerimeter: {} parts",
            inputs.polygon_parts.len()
        ));
    }
    let settings =
        LegacyMeshSettings::from_fixture(inputs).map_err(|e| format!("settings: {e}"))?;
    let mut opts = LegacyOptions::from_settings(&settings);
    opts.si_units = fx
        .provenance
        .units_system
        .to_ascii_uppercase()
        .contains("SI");
    let lines = compare::enforced_lines(inputs);

    let seed_points = if generated {
        let t = Instant::now();
        let set =
            seeds::generate_seeds(&inputs.perimeter, &settings, &seeds::SeedOptions::default())
                .map_err(|e| format!("seed generation: {e}"))?;
        stage(&mut stages, "seeds", t);
        set.points
    } else {
        inputs.seed_points.clone()
    };

    let t = Instant::now();
    let mesh = match legacy::generate_with_lines(&seed_points, &inputs.perimeter, &lines, &opts) {
        Ok(m) => m,
        Err(e) => {
            // Keep the stage times measured so far (for example seed generation).
            stage(&mut stages, "mesh_failed", t);
            return Ok(serde_json::json!({
                "ok": false,
                "error": format!("legacy_701 generation: {e}"),
                "fixture": path,
                "seeds": if generated { "generated" } else { "stored" },
                "seed_count": seed_points.len(),
                "stages": stages,
                "total_ms": t_all.elapsed().as_secs_f64() * 1e3,
            }));
        }
    };
    stage(&mut stages, "mesh", t);
    let internal: serde_json::Map<String, serde_json::Value> = mesh
        .stats
        .timings_ms
        .iter()
        .map(|(k, v)| ((*k).to_string(), serde_json::json!(v)))
        .collect();

    let t = Instant::now();
    let report = validate::validate(&mesh.topology, &ValidationOptions::default());
    stage(&mut stages, "validate", t);

    let written: Option<String> = match &out {
        None => None,
        #[cfg(feature = "hdf5")]
        Some(dest) => {
            use ras_commander_fast_mesh::export::writer::{StandaloneOptions, write_standalone};
            use ras_commander_fast_mesh::export::{AreaExport, AreaSettings};
            let area = AreaExport {
                name: inputs.attributes.name.clone(),
                mesh: mesh.topology.clone(),
                perimeter: inputs.perimeter.clone(),
                seeds: Some(seed_points.clone()),
                settings: AreaSettings::from_fixture(&inputs.attributes),
                effective_min_face_length_ratio: None,
                locked: true,
                data_date: "21Nov2026 00:00:00".into(),
                layout: mesh.layout.clone(),
            };
            let t = Instant::now();
            write_standalone(
                std::path::Path::new(dest),
                &[area],
                &StandaloneOptions {
                    si_units: opts.si_units,
                    projection: None,
                    overwrite: true,
                    file_version: None,
                },
            )
            .map_err(|e| format!("write: {e}"))?;
            stage(&mut stages, "write", t);
            Some(dest.clone())
        }
        #[cfg(not(feature = "hdf5"))]
        Some(_) => return Err("--out needs the hdf5 feature".into()),
    };
    let (ws, commit) = mem::peak();
    let v = serde_json::json!({
        "ok": true,
        "fixture": path,
        "area": fx.provenance.area,
        "seeds": if generated { "generated" } else { "stored" },
        "seed_count": seed_points.len(),
        "real_cells": mesh.topology.n_real_cells(),
        "faces": mesh.topology.faces.len(),
        "facepoints": mesh.topology.facepoints.len(),
        "enforced_line_parts": lines.len(),
        "validation_errors": report.error_count(),
        "hec_numbering": mesh.stats.hec.hec_numbering,
        "numbering_error": mesh.stats.hec.numbering_error,
        "stages": stages,
        "mesh_internal_ms": internal,
        "total_ms": t_all.elapsed().as_secs_f64() * 1e3,
        "peak_working_set_bytes": ws,
        "peak_commit_bytes": commit,
        "written": written,
    });
    if let Some(j) = json_out {
        std::fs::write(&j, v.to_string()).map_err(|e| format!("{j}: {e}"))?;
    }
    Ok(v)
}
