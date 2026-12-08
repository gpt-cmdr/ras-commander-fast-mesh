//! `export`, `conform-hdf` and `set-locked` subcommands.

use super::{AreaExport, AreaSettings, dss_now, set_locked_in_geometry_text};
use crate::fixture::ReferenceFixture;
use crate::topology::MeshTopology;

pub const USAGE: &str = "  ras-commander-fast-mesh export <fixture.json | geometry.hdf> --out <file.hdf> [--mesh hec|rings|legacy]
      [--into <source.g##.hdf>] [--area <name>] [--locked] [--data-date <ddMmmyyyy HH:MM:SS>]
      [--si] [--overwrite]
      input: a fixture, or an area read directly from a geometry HDF (needs --area).
      --mesh hec (default) writes the input's HEC-RAS mesh; rings writes the same cells with
      fast-mesh face numbering; legacy writes a legacy_701 mesh from the stored seeds and perimeter.
      Output: a new standalone HEC-RAS 7.x geometry HDF, or with --into a copy of an existing
      geometry HDF with that area's mesh replaced (source untouched). --locked sets
      Attributes.Locked; HEC-RAS 7.0.1 also needs `2D Locked=-1` in the geometry text (set-locked).
      Output is staged, read back and verified before it is renamed into place.
  ras-commander-fast-mesh conform-hdf <file.hdf> <area>
      read an area mesh from a geometry HDF and run the conformance checks on it
  ras-commander-fast-mesh set-locked <geometry.g##> <area> --out <copy.g##> [--unlock]
      write a copy of HEC-RAS geometry text with `2D Locked=-1` set (or removed) for an area";

#[cfg(feature = "hdf5")]
fn load_fixture(path: &str) -> Result<ReferenceFixture, String> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?;
    ReferenceFixture::from_json(&text).map_err(|e| format!("{path}: {e}"))
}

/// Build the export description for a fixture area (`hec` or `legacy` mesh).
pub fn area_from_fixture(fx: &ReferenceFixture, mesh_kind: &str) -> Result<AreaExport, String> {
    let inputs = fx.inputs.as_ref();
    let (mesh, perimeter): (MeshTopology, Vec<_>) = match mesh_kind {
        "hec" => {
            let m = fx
                .topology_with_hec_faces()
                .map_err(|e| format!("HEC topology: {e}"))?;
            let per = inputs
                .map(|i| i.perimeter.clone())
                .ok_or("fixture has no inputs.perimeter (schema v2 required)")?;
            (m, per)
        }
        "rings" => {
            // Same cells, faces rebuilt from rings: fast-mesh's own face numbering.
            let mut m = fx
                .topology_from_rings()
                .map_err(|e| format!("rings topology: {e}"))?;
            let hec = fx
                .topology_with_hec_faces()
                .map_err(|e| format!("HEC topology: {e}"))?;
            let by_edge: std::collections::HashMap<(u32, u32), &crate::topology::Face> = hec
                .faces
                .iter()
                .map(|f| ((f.a.min(f.b), f.a.max(f.b)), f))
                .collect();
            for f in &mut m.faces {
                let h = by_edge[&(f.a.min(f.b), f.a.max(f.b))];
                f.interior = h.interior.clone();
                if h.a != f.a {
                    f.interior.reverse();
                }
            }
            let per = inputs
                .map(|i| i.perimeter.clone())
                .ok_or("fixture has no inputs.perimeter (schema v2 required)")?;
            (m, per)
        }
        "legacy" => {
            let inp = inputs.ok_or("legacy mesh needs a schema v2 fixture")?;
            let opts = crate::legacy::LegacyOptions::default();
            let m = crate::legacy::generate(&inp.seed_points, &inp.perimeter, &opts)
                .map_err(|e| format!("legacy_701 generation: {e}"))?;
            (m.topology, inp.perimeter.clone())
        }
        other => {
            return Err(format!(
                "--mesh must be hec, rings or legacy, not {other:?}"
            ));
        }
    };
    let settings = inputs.map_or_else(AreaSettings::default, |i| {
        AreaSettings::from_fixture(&i.attributes)
    });
    Ok(AreaExport {
        name: fx.provenance.area.clone(),
        mesh,
        perimeter,
        seeds: None,
        settings,
        effective_min_face_length_ratio: None,
        locked: false,
        data_date: dss_now(),
        layout: None,
    })
}

#[cfg(feature = "hdf5")]
fn print_conformance(fx: &ReferenceFixture) -> Result<bool, String> {
    use crate::conformance::{self, Outcome};
    let mut results = conformance::check_derivation(fx)?;
    results.push(conformance::check_rebuild(fx)?);
    let mut ok = true;
    for r in &results {
        println!("  {r}");
        if matches!(r.outcome, Outcome::Mismatch { .. }) {
            ok = false;
        }
    }
    Ok(ok)
}

#[cfg(feature = "hdf5")]
fn export(path: &str, rest: &[String]) -> Result<bool, String> {
    use super::writer::{self, StandaloneOptions};
    use std::path::Path;
    let (mut out, mut mesh, mut into, mut area_name, mut locked, mut date) =
        (None, "hec".to_string(), None, None, false, None);
    let mut opts = StandaloneOptions::default();
    let mut it = rest.iter();
    while let Some(flag) = it.next() {
        let mut val = || it.next().cloned().ok_or(format!("{flag} needs a value"));
        match flag.as_str() {
            "--out" => out = Some(val()?),
            "--mesh" => mesh = val()?,
            "--into" => into = Some(val()?),
            "--area" => area_name = Some(val()?),
            "--data-date" => date = Some(val()?),
            "--locked" => locked = true,
            "--si" => opts.si_units = true,
            "--overwrite" => opts.overwrite = true,
            other => return Err(format!("unknown option {other:?}\n{USAGE}")),
        }
    }
    let out = out.ok_or("--out is required")?;
    let is_hdf = Path::new(path)
        .extension()
        .is_some_and(|e| e.eq_ignore_ascii_case("hdf") || e.eq_ignore_ascii_case("h5"));
    let fx = if is_hdf {
        let name = area_name
            .clone()
            .ok_or("--area is required when reading a geometry HDF")?;
        let a = super::reader::read_area(Path::new(path), &name).map_err(|e| e.to_string())?;
        a.to_fixture(path, "")
    } else {
        load_fixture(path)?
    };
    let mut area = area_from_fixture(&fx, &mesh)?;
    if let Some(n) = area_name {
        area.name = n;
    }
    area.locked = locked;
    if let Some(d) = date {
        area.data_date = d;
    }
    let report = match &into {
        None => writer::write_standalone(Path::new(&out), std::slice::from_ref(&area), &opts),
        Some(src) => {
            writer::replace_area_in_copy(Path::new(src), Path::new(&out), &area, opts.overwrite)
        }
    }
    .map_err(|e| e.to_string())?;
    let (a, b, c) = report.hdf5_version;
    println!(
        "wrote {} (HDF5 {a}.{b}.{c}, verified by read-back)",
        report.path.display()
    );
    for s in &report.areas {
        println!(
            "  {}: {} real + {} ghost cells, {} faces, {} facepoints, locked={}",
            s.name, s.real_cells, s.ghost_cells, s.faces, s.facepoints, s.locked
        );
    }
    let back = super::reader::read_area(Path::new(&out), &area.name).map_err(|e| e.to_string())?;
    println!("conformance of the written file:");
    print_conformance(&back.to_fixture(&out, ""))
}

#[cfg(feature = "hdf5")]
fn conform_hdf(path: &str, area: &str) -> Result<bool, String> {
    let a =
        super::reader::read_area(std::path::Path::new(path), area).map_err(|e| e.to_string())?;
    println!("{path} / {area} ({}), locked={}", a.file_version, a.locked);
    print_conformance(&a.to_fixture(path, ""))
}

#[cfg(not(feature = "hdf5"))]
fn export(_path: &str, _rest: &[String]) -> Result<bool, String> {
    Err("built without the `hdf5` feature".into())
}

#[cfg(not(feature = "hdf5"))]
fn conform_hdf(_path: &str, _area: &str) -> Result<bool, String> {
    Err("built without the `hdf5` feature".into())
}

pub fn run(args: &[String]) -> Option<Result<bool, String>> {
    match args {
        [cmd, path, rest @ ..] if cmd == "export" => Some(export(path, rest)),
        [cmd, path, area] if cmd == "conform-hdf" => Some(conform_hdf(path, area)),
        [cmd, path, area, rest @ ..] if cmd == "set-locked" => Some((|| {
            let (mut out, mut lock) = (None, true);
            let mut it = rest.iter();
            while let Some(flag) = it.next() {
                match flag.as_str() {
                    "--out" => out = Some(it.next().ok_or("--out needs a path")?.clone()),
                    "--unlock" => lock = false,
                    other => return Err(format!("unknown option {other:?}\n{USAGE}")),
                }
            }
            let out = out.ok_or("--out is required (the source is never modified)")?;
            if std::path::Path::new(&out) == std::path::Path::new(path) {
                return Err("--out must differ from the source".into());
            }
            let text = std::fs::read(path).map_err(|e| format!("{path}: {e}"))?;
            // Geometry text is ASCII/Latin-1; keep bytes 1:1 through char mapping.
            let s: String = text.iter().map(|&b| b as char).collect();
            let new = set_locked_in_geometry_text(&s, area, lock).map_err(|e| e.to_string())?;
            let bytes: Vec<u8> = new.chars().map(|c| c as u8).collect();
            std::fs::write(&out, bytes).map_err(|e| format!("{out}: {e}"))?;
            println!(
                "wrote {out} ({area}: 2D Locked {})",
                if lock { "set" } else { "removed" }
            );
            Ok(true)
        })()),
        _ => None,
    }
}
