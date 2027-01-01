//! Mesh one HEC-RAS area with one method and print what the mesh costs a local-time-stepping
//! (LTS) solver, by shape alone (`docs/lts-mesh-cost.md`).
//!
//! Usage: cargo run --release --features hdf --example lts_methods -- <geometry.hdf> <area> <method>
//! Methods:
//! - `stored`: the mesh in the file
//! - `legacy`, `legacy-lines`: `legacy_701` from generated seeds, without and with breaklines
//! - `seeds-lines`, `repaired-lines`: `legacy_701` from the stored seeds, as they are and without
//!   the seeds of sliver cells
//! - `tri`, `tri-lines`: `face_centric`, one triangular region
//! - `cart`, `cart-lines`: `face_centric`, one Cartesian region

use ras_commander_fast_hdf::hdf::metadata::MetadataValue;
use ras_commander_fast_hdf::hdf::{DEFAULT_READ_MAX_BYTES, NumericValues, ReadOnlyHdfSession};
use ras_commander_fast_mesh::export::reader;
use ras_commander_fast_mesh::face_centric::{self, from701, input::RegionType};
use ras_commander_fast_mesh::fixture::{Breakline, BreaklineAttributes, ReferenceFixture};
use ras_commander_fast_mesh::legacy::{self, LegacyOptions, compare, seeds};
use ras_commander_fast_mesh::lts_cost::{
    CostMesh, SLIVER_SHARE, drop_slivers, median, ranked, shape, work,
};
use ras_commander_fast_mesh::settings::LegacyMeshSettings;
use ras_commander_fast_mesh::topology::MeshTopology;
use ras_commander_fast_mesh::validate::{self, ValidationOptions};
use std::path::Path;
use std::time::Instant;

/// Every breakline of the file with its spacings.
fn breaklines(path: &Path) -> Result<Vec<Breakline>, String> {
    const GROUP: &str = "/Geometry/2D Flow Area Break Lines";
    let f = ReadOnlyHdfSession::open(path).map_err(|e| e.to_string())?;
    let table = f
        .simple_compound(&format!("{GROUP}/Attributes"), DEFAULT_READ_MAX_BYTES)
        .map_err(|e| e.to_string())?;
    let column = |name: &str| {
        table
            .columns
            .iter()
            .find(|c| c.name.starts_with(name))
            .map(|c| &c.value)
            .ok_or_else(|| format!("no breakline column {name:?}"))
    };
    let number = |v: &MetadataValue, r: usize| match v {
        MetadataValue::Float(v) => Some(v[r]).filter(|x| x.is_finite()),
        MetadataValue::Signed(v) => Some(v[r] as f64),
        MetadataValue::Unsigned(v) => Some(v[r] as f64),
        _ => None,
    };
    let ints = |name: &str| -> Result<Vec<usize>, String> {
        let a = f
            .read_numeric(&format!("{GROUP}/{name}"), None)
            .map_err(|e| e.to_string())?;
        match a.values {
            NumericValues::I32(v) => Ok(v.into_iter().map(|x| x.max(0) as usize).collect()),
            _ => Err(format!("{name} is not a table of 32-bit integers")),
        }
    };
    let info = ints("Polyline Info")?;
    // A line without parts is one part, and a file without any need not have the table.
    let parts = if info.as_chunks::<4>().0.iter().any(|i| i[3] > 0) {
        ints("Polyline Parts")?
    } else {
        Vec::new()
    };
    let points = match f
        .read_numeric(&format!("{GROUP}/Polyline Points"), None)
        .map_err(|e| e.to_string())?
        .values
    {
        NumericValues::F64(v) => v,
        _ => return Err("Polyline Points is not a table of doubles".into()),
    };
    let points = points.as_chunks::<2>().0;
    let parts = parts.as_chunks::<2>().0;
    let (near, far) = (column("Cell Spacing Near")?, column("Cell Spacing Far")?);
    let (repeats, radius) = (column("Near Repeats")?, column("Protection Radius")?);
    Ok(info
        .as_chunks::<4>()
        .0
        .iter()
        .enumerate()
        .map(|(r, i)| Breakline {
            index: r,
            attributes: BreaklineAttributes {
                name: format!("breakline {r}"),
                cell_spacing_near: number(near, r),
                cell_spacing_far: number(far, r),
                near_repeats: number(repeats, r).map(|x| x as i64),
                protection_radius: number(radius, r).map(|x| x as i64),
            },
            points: points[i[0]..i[0] + i[1]].to_vec(),
            parts: if i[3] == 0 {
                vec![[0, i[1] as i64]]
            } else {
                parts[i[2]..i[2] + i[3]]
                    .iter()
                    .map(|p| [p[0] as i64, p[1] as i64])
                    .collect()
            },
        })
        .collect())
}

fn load(path: &Path, area: &str, lines: bool) -> Result<ReferenceFixture, String> {
    let read = reader::read_area(path, area).map_err(|e| e.to_string())?;
    let mut fx = read.to_fixture(&path.display().to_string(), "");
    if lines {
        let rows = breaklines(path)?;
        let inputs = fx.inputs.as_mut().ok_or("no mesher inputs")?;
        inputs.breaklines_in_file = rows.len();
        inputs.breaklines = rows;
    }
    Ok(fx)
}

fn mesh(fx: &ReferenceFixture, method: &str) -> Result<MeshTopology, String> {
    if method.trim_end_matches("-lines") == "stored" {
        return fx.topology_with_hec_faces().map_err(|e| e.to_string());
    }
    let inputs = fx.inputs.as_ref().ok_or("no mesher inputs")?;
    let settings = LegacyMeshSettings::from_fixture(inputs).map_err(|e| e.to_string())?;
    match method.trim_end_matches("-lines") {
        kind @ ("seeds" | "repaired") => {
            let lines = compare::enforced_lines(inputs);
            let opts = LegacyOptions::from_settings(&settings);
            let rounds = if kind == "repaired" { 5 } else { 0 };
            let done = drop_slivers(&inputs.seed_points, SLIVER_SHARE, rounds, 200, |s| {
                legacy::generate_with_lines(s, &inputs.perimeter, &lines, &opts)
                    .map(|m| m.topology)
                    .map_err(|e| e.to_string())
            })?;
            for r in &done.rounds {
                eprintln!("slivers {} dropped {:?}", r.slivers, r.dropped);
            }
            Ok(done.mesh)
        }
        "legacy" => {
            let s = seeds::generate_seeds(&inputs.perimeter, &settings, &Default::default())
                .map_err(|e| e.to_string())?;
            let lines = compare::enforced_lines(inputs);
            let opts = LegacyOptions::from_settings(&settings);
            legacy::generate_with_lines(&s.points, &inputs.perimeter, &lines, &opts)
                .map(|m| m.topology)
                .map_err(|e| e.to_string())
        }
        kind @ ("tri" | "cart") => {
            let mut ring = inputs.perimeter.clone();
            if ring.first() == ring.last() {
                ring.pop();
            }
            let area = from701::Area701 {
                name: &settings.area,
                perimeter: vec![ring],
                settings: &settings,
            };
            let mut input = from701::derive_meshable(&area, &Default::default())
                .map_err(|e| e.to_string())?
                .input;
            if kind == "cart" {
                for r in &mut input.regions {
                    if r.kind == RegionType::Triangular {
                        r.kind = RegionType::Cartesian;
                        r.dx = Some(settings.spacing_dx.value);
                        r.dy = Some(settings.spacing_dy.value);
                        r.max_size = None;
                        r.growth = None;
                    }
                }
            }
            face_centric::generate(&input)
                .map(|m| m.topology)
                .map_err(|e| e.to_string())
        }
        _ => Err(format!("unknown method {method:?}")),
    }
}

fn main() -> Result<(), String> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let [path, area, method] = args.as_slice() else {
        return Err("usage: lts_methods <geometry.hdf> <area> <method>".into());
    };
    let fx = load(Path::new(path), area, method.ends_with("-lines"))?;
    let start = Instant::now();
    let m = mesh(&fx, method)?;
    let seconds = start.elapsed().as_secs_f64();
    let errors = validate::validate(&m, &ValidationOptions::default()).error_count();
    let cost_mesh = CostMesh::from(&m);
    let s = shape(&cost_mesh)?;
    let order = ranked(&s.h_e);
    let mid = median(&s.h_e).ok_or("no interior face")?;
    let count = |share: f64| order.iter().filter(|&&c| s.h_e[c] < share * mid).count();
    let w = work(&s.h_e, 1.0, 5).ok_or("no interior face")?;
    println!(
        "{}",
        serde_json::json!({
            "method": method, "cells": m.n_real_cells(), "validation_errors": errors,
            "mesh_seconds": seconds, "h_e_min": s.h_e[order[0]],
            "h_e_p01": s.h_e[order[order.len() / 1000]], "h_e_median": mid,
            "slivers_under_0.05": count(SLIVER_SHARE), "under_0.1": count(0.1), "under_0.25": count(0.25),
            "work_ideal": w.ideal, "lts_over_ideal": w.lts / w.ideal,
            "global_over_ideal": w.global / w.ideal,
        })
    );
    Ok(())
}
