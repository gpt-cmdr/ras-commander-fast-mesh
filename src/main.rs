use ras_commander_fast_mesh::conformance::{self, Outcome};
use ras_commander_fast_mesh::contract::{self, CliError, ErrorCode};
use ras_commander_fast_mesh::corridor;
use ras_commander_fast_mesh::export;
use ras_commander_fast_mesh::face_centric::{self, FaceCentricInput};
use ras_commander_fast_mesh::fixture::ReferenceFixture;
use ras_commander_fast_mesh::gtext;
use ras_commander_fast_mesh::legacy::compare::{self, CompareOptions, SeedMode};
use ras_commander_fast_mesh::legacy::seeds::SeedRules;
use ras_commander_fast_mesh::legacy::{self, InteriorMerge, predicates};
use ras_commander_fast_mesh::lts_cost;
use ras_commander_fast_mesh::pipeline;
use ras_commander_fast_mesh::settings::LegacyMeshSettings;
use ras_commander_fast_mesh::validate::{self, ValidationOptions};
use std::process::ExitCode;

const USAGE: &str =
    "ras-commander-fast-mesh: research stage (legacy_701 v2, face_centric v0; HEC-RAS 7.x HDF export)
Modes: legacy_701 (prototype), face_centric (prototype); output target: HEC-RAS 7.x

Usage:
  ras-commander-fast-mesh --version                 print the version, build commit and features
  ras-commander-fast-mesh capabilities [--json]     print this build's capabilities as JSON
      (schema fast-mesh-capabilities/v1: modes, seed sources, HDF modes, manifest and
      error schemas, error codes, exit codes)
  --json-errors (any command)
      report a failure as one JSON line on stderr (schema fast-mesh-error/v1, a stable
      `code` such as usage, io, validation or rollback_incomplete) instead of `error: ...`
  ras-commander-fast-mesh validate <fixture.json>   validate a reference mesh topology
  ras-commander-fast-mesh conform  <fixture.json>   compare derived 7.x tables with HEC-RAS tables
  ras-commander-fast-mesh repair-compare <fixture.json> --kept-seeds <n> [--removed <i>,<x>,<y>]...
      [--enforce-region-boundaries] [--start-ratio <r>] [--tol <units>] [--max-iterations <n>]
      [--seed-budget <n>] [--out <report.json>]
      run the mesh --repair stage on RAS Mapper's seeds (the fixture's first <n> stored seeds,
      RAS Commander's removals put back) and compare its decisions with the seeds RAS
      Commander appended; exit 0 when they are equal
  ras-commander-fast-mesh legacy-compare <fixture.json> [--tol <units>] [--merge-rel <f>]
      [--short-face-rel <f>] [--perimeter-split <f>] [--no-enforce-breaklines]
      [--v1-pipeline] [--merge mean|equidistant] [--seeds stored|centers|generated]
      [--enforce-region-boundaries]
      [--seed-rules ras701|v6fit] [--dump <out.json>]
      generate a legacy_701 mesh from the fixture's inputs (schema v2/v3) with the
      area's mesh settings and compare it with the HEC-RAS mesh by seed
      correspondence (0 disables a rule; --short-face-rel overrides the setting)
  ras-commander-fast-mesh settings <geometry.g##>   print each 2D area's parsed mesh settings
  ras-commander-fast-mesh face-centric <input.json> [--profile ras2025-exact] [--dump <out.json>]
      ras2025-exact is the default. Planned profiles are unavailable.
      generate a face_centric mesh from conceptual nodes/arcs/regions
      (schema face-centric-input/v0, see docs/face-centric.md), report quality
      metrics and validate it
  ras-commander-fast-mesh face-centric-compare <input.json> <fixture.json> [--dump <ours.json>] [--json <cmp.json>] [--mesh <saved-dump.json>]
      generate a face-centric mesh and compare it with a reference mesh built
      from the same conceptual input (cell/face counts, quality, per-region
      statistics and cell count deltas, face-set and facepoint Hausdorff
      distances, center offsets, matched facepoint/face/center fractions)
  ras-commander-fast-mesh ras2025-conceptual <project.ras|geometry.h5> [--out <input.json>]
      the conceptual mesh of a native RAS2025 project as a face-centric input (hdf5 feature)
  ras-commander-fast-mesh face-centric-measure <fixture.json>
      the same quality metrics for a reference mesh fixture (for example a
      RAS2025 export), for comparison
  ras-commander-fast-mesh face-centric-export <input.json> --area <name> --out <file.hdf>
      [--into <source.g##.hdf>] [--locked] [--data-date <ddMmmyyyy HH:MM:SS>] [--si] [--overwrite]
      generate a face-centric mesh and write it as one HEC-RAS 7.x 2D flow area (needs the
      `hdf5` feature): standalone, or with --into replacing that area's mesh in a copy of a
      geometry HDF (the area's settings are kept; see `export`)
Export (HDF5 commands need the `hdf5` cargo feature):
";

fn print_quality(q: &face_centric::quality::Quality) {
    println!(
        "  cells {} faces {} (interior {}) triangles {} sides {:?}",
        q.cells, q.faces, q.interior_faces, q.triangles, q.sides
    );
    let line = |name: &str, s: &face_centric::quality::Summary| {
        println!(
            "  {name:<24} min {:>10.4} mean {:>10.4} p95 {:>10.4} max {:>10.4}",
            s.min, s.mean, s.p95, s.max
        )
    };
    line("orthogonality_deg", &q.orthogonality_deg);
    line("growth_ratio", &q.growth_ratio);
    line("face_length", &q.face_length);
    line("face_length_ratio", &q.face_length_ratio);
    line("triangle_min_angle_deg", &q.triangle_min_angle_deg);
    println!(
        "  orthogonality > 10 deg: {}  > 30 deg: {}  centers outside: {}  multipoint faces: {}",
        q.orthogonality_over_10deg, q.orthogonality_over_30deg, q.centers_outside, q.curved_faces
    );
}

fn run_face_centric(path: &str, rest: &[String]) -> Result<bool, CliError> {
    let mut dump: Option<&String> = None;
    let mut profile = None;
    let mut it = rest.iter();
    while let Some(flag) = it.next() {
        match flag.as_str() {
            "--dump" => {
                dump = Some(
                    it.next()
                        .ok_or_else(|| CliError::usage("--dump needs a path"))?,
                )
            }
            "--profile" => pipeline::cli::select_profile(
                &mut profile,
                it.next()
                    .ok_or_else(|| CliError::usage("--profile needs a value"))?,
            )
            .map_err(CliError::usage)?,
            other => {
                return Err(CliError::usage(format!(
                    "unknown option {other:?}\n{USAGE}"
                )));
            }
        }
    }
    let profile = profile.unwrap_or(pipeline::Profile::Ras2025Exact);
    if profile == pipeline::Profile::Rascmdr7x {
        return Err(CliError::usage(
            "--profile rascmdr-7x reads mesh tags from a HEC-RAS 7.x geometry; use mesh <geometry.g##> --profile rascmdr-7x",
        ));
    }
    if profile.mode() != pipeline::Mode::FaceCentric {
        return Err(CliError::usage(format!(
            "--profile {} is for mesh with --mode legacy_701",
            profile.as_str()
        )));
    }
    let text = std::fs::read_to_string(path)
        .map_err(|e| face_centric_cli_error(ErrorCode::Io, path, e))?;
    let input = FaceCentricInput::from_json(&text)
        .map_err(|e| face_centric_cli_error(ErrorCode::Input, path, e))?;
    let mesh = face_centric::generate(&input)
        .map_err(|e| face_centric_cli_error(ErrorCode::Mesh, path, e))?;
    let r = validate::validate(&mesh.topology, &ValidationOptions::default());
    let mut metadata = serde_json::json!({
        "profile": profile.as_str(),
        "label": profile.label(),
        "official_equivalent": profile.official_equivalent(),
    });
    let mut reasons = mesh.equivalence_reasons.clone();
    if r.error_count() != 0 {
        reasons.push("mesh-validation-failed");
    }
    pipeline::apply_equivalence_reasons(&mut metadata, &reasons);
    println!("{}", metadata["label"].as_str().expect("profile label"));
    println!("{path}: face_centric v0");
    for r in &mesh.regions {
        println!(
            "  region {:<12} {:<10} cells {:>7}  outer area {:.3}  inner boundaries {}",
            r.name.as_deref().unwrap_or("-"),
            r.kind,
            r.cells,
            r.outer_area,
            r.inner_boundaries
        );
    }
    let stats = serde_json::to_value(&mesh.stats)
        .map_err(|e| face_centric_cli_error(ErrorCode::Internal, path, e))?;
    println!("  stats   {stats}");
    print_quality(&mesh.quality);
    let mut codes: Vec<_> = r.counts.iter().collect();
    codes.sort_by(|a, b| b.1.0.cmp(&a.1.0).then(a.0.cmp(b.0)));
    for (code, (sev, n)) in codes {
        println!("  validate {sev:?} {code}: {n}");
    }
    for f in &r.findings {
        if f.severity != validate::Severity::Info {
            println!("    - [{:?}] {}: {}", f.severity, f.code, f.message);
        }
    }
    if let Some(out) = dump {
        let mut topology = mesh.to_json();
        for (key, value) in metadata.as_object().expect("profile metadata") {
            topology[key] = value.clone();
        }
        std::fs::write(out, topology.to_string())
            .map_err(|e| face_centric_cli_error(ErrorCode::Io, out, e))?;
        println!("  wrote {out}");
    }
    Ok(r.error_count() == 0)
}

fn face_centric_cli_error(code: ErrorCode, path: &str, error: impl std::fmt::Display) -> CliError {
    let mut error = CliError::new(code, format!("{path}: {error}"));
    error.path = Some(path.to_owned());
    error
}

fn run_face_centric_compare(input: &str, reference: &str, rest: &[String]) -> Result<bool, String> {
    let (mut dump, mut json, mut saved) = (None::<&String>, None::<&String>, None::<&String>);
    let mut it = rest.iter();
    while let Some(flag) = it.next() {
        match flag.as_str() {
            "--dump" => dump = Some(it.next().ok_or("--dump needs a path")?),
            "--json" => json = Some(it.next().ok_or("--json needs a path")?),
            "--mesh" => saved = Some(it.next().ok_or("--mesh needs a path")?),
            other => {
                return Err(format!(
                    "unknown option {other:?}
{USAGE}"
                ));
            }
        }
    }
    let text = std::fs::read_to_string(input).map_err(|e| format!("{input}: {e}"))?;
    let spec = FaceCentricInput::from_json(&text).map_err(|e| format!("{input}: {e}"))?;
    let mut mesh = face_centric::generate(&spec).map_err(|e| format!("{input}: {e}"))?;
    if let Some(path) = saved {
        // Compare a previously dumped mesh of the same input (for example
        // from an earlier build) instead of the one just generated.
        let text = std::fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?;
        let v: serde_json::Value =
            serde_json::from_str(&text).map_err(|e| format!("{path}: {e}"))?;
        let (t, r) = face_centric::compare::from_dump(&v).map_err(|e| format!("{path}: {e}"))?;
        mesh.topology = t;
        mesh.cell_region = r;
    }
    let fx = load(reference)?;
    let topo = fx
        .topology_with_hec_faces()
        .map_err(|e| format!("topology: {e}"))?;
    let c = face_centric::compare::compare(&mesh.topology, &mesh.cell_region, &topo);
    println!(
        "{input} vs {} / {}",
        fx.provenance.source_file, fx.provenance.area
    );
    let row = |name: &str, a: f64, b: f64| println!("  {name:<28} {a:>12.4} {b:>12.4}");
    println!("  {:<28} {:>12} {:>12}", "", "ours", "reference");
    let (o, r) = (&c.ours, &c.reference);
    row("cells", o.cells as f64, r.cells as f64);
    row("faces", o.faces as f64, r.faces as f64);
    row("triangles", o.triangles as f64, r.triangles as f64);
    row(
        "quads",
        *o.sides.get(&4).unwrap_or(&0) as f64,
        *r.sides.get(&4).unwrap_or(&0) as f64,
    );
    row(
        "multipoint faces",
        o.curved_faces as f64,
        r.curved_faces as f64,
    );
    row("face length mean", o.face_length.mean, r.face_length.mean);
    row(
        "orthogonality mean (deg)",
        o.orthogonality_deg.mean,
        r.orthogonality_deg.mean,
    );
    row(
        "orthogonality p95 (deg)",
        o.orthogonality_deg.p95,
        r.orthogonality_deg.p95,
    );
    row(
        "growth ratio mean",
        o.growth_ratio.mean,
        r.growth_ratio.mean,
    );
    row("growth ratio p95", o.growth_ratio.p95, r.growth_ratio.p95);
    row(
        "tri min angle mean (deg)",
        o.triangle_min_angle_deg.mean,
        r.triangle_min_angle_deg.mean,
    );
    row(
        "tri min angle min (deg)",
        o.triangle_min_angle_deg.min,
        r.triangle_min_angle_deg.min,
    );
    println!(
        "  cell ratio {:.3}  face ratio {:.3}  (ours / reference)",
        c.cell_ratio, c.face_ratio
    );
    println!(
        "  face sets: Hausdorff {:.3} (= {:.3} x median ref face {:.3}); ours->ref mean {:.3} p95 {:.3}; ref->ours mean {:.3} p95 {:.3}",
        c.hausdorff,
        c.hausdorff / c.reference_median_face,
        c.reference_median_face,
        c.faces_to_reference.mean,
        c.faces_to_reference.p95,
        c.reference_to_faces.mean,
        c.reference_to_faces.p95
    );
    println!(
        "  reference center -> nearest our center / sqrt(ref area): mean {:.3} p95 {:.3} max {:.3}",
        c.center_offset_rel.mean, c.center_offset_rel.p95, c.center_offset_rel.max
    );
    println!(
        "  facepoint Hausdorff {:.3} (= {:.3} x median ref face)",
        c.facepoint_hausdorff,
        c.facepoint_hausdorff / c.reference_median_face
    );
    for p in &c.parity {
        println!(
            "  matched within {:<6} x median face: facepoints {:>5.1}%  faces {:>5.1}% (with cells {:>5.1}%)  centers {:>5.1}%",
            p.tol_rel,
            100.0 * p.facepoints,
            100.0 * p.faces,
            100.0 * p.faces_with_cells,
            100.0 * p.centers
        );
    }
    for (ri, info) in mesh.regions.iter().enumerate() {
        let (a, b) = (
            c.regions_ours.get(&ri).cloned().unwrap_or_default(),
            c.regions_reference.get(&ri).cloned().unwrap_or_default(),
        );
        if a.cells + b.cells == 0 {
            continue;
        }
        println!(
            "  region {:<10} {:<10} cells {:>6} / {:>6} (delta {:+})  tri {:>6} / {:>6}  quad {:>6} / {:>6}  mean area {:>10.2} / {:>10.2}",
            info.name.as_deref().unwrap_or("-"),
            info.kind,
            a.cells,
            b.cells,
            c.region_cell_delta.get(&ri).copied().unwrap_or(0),
            a.triangles,
            b.triangles,
            a.quads,
            b.quads,
            a.mean_cell_area,
            b.mean_cell_area
        );
    }
    if c.reference_unassigned > 0 {
        println!(
            "  reference cells outside every generated cell: {}",
            c.reference_unassigned
        );
    }
    if let Some(out) = dump {
        std::fs::write(out, mesh.to_json().to_string()).map_err(|e| format!("{out}: {e}"))?;
    }
    if let Some(out) = json {
        let v = serde_json::to_string_pretty(&c).map_err(|e| e.to_string())?;
        std::fs::write(out, v).map_err(|e| format!("{out}: {e}"))?;
    }
    Ok(true)
}

#[cfg(feature = "hdf5")]
fn run_face_centric_export(input: &str, rest: &[String]) -> Result<bool, String> {
    use ras_commander_fast_mesh::export::{
        AreaExport, AreaSettings, dss_now, reader,
        writer::{self, StandaloneOptions},
    };
    use std::path::Path;
    let (mut out, mut into, mut area, mut locked, mut date) = (None, None, None, false, None);
    let mut opts = StandaloneOptions::default();
    let mut it = rest.iter();
    while let Some(flag) = it.next() {
        let mut val = || it.next().cloned().ok_or(format!("{flag} needs a value"));
        match flag.as_str() {
            "--out" => out = Some(val()?),
            "--into" => into = Some(val()?),
            "--area" => area = Some(val()?),
            "--data-date" => date = Some(val()?),
            "--locked" => locked = true,
            "--si" => opts.si_units = true,
            "--overwrite" => opts.overwrite = true,
            other => {
                return Err(format!(
                    "unknown option {other:?}
{USAGE}"
                ));
            }
        }
    }
    let out = out.ok_or("--out is required")?;
    let name = area.ok_or("--area is required")?;
    let text = std::fs::read_to_string(input).map_err(|e| format!("{input}: {e}"))?;
    let spec = FaceCentricInput::from_json(&text).map_err(|e| format!("{input}: {e}"))?;
    let mesh = face_centric::generate(&spec).map_err(|e| format!("{input}: {e}"))?;
    // Holes and disjoint parts become separate 2D areas.
    let (parts, split) =
        face_centric::boundary::split_parts(&mesh.topology).map_err(|e| format!("{input}: {e}"))?;
    if parts.len() > 1 {
        println!(
            "  split into {} 2D areas ({} components, {} holes cut open, {} cells in strips)",
            parts.len(),
            split.components,
            split.holes_cut,
            split.strip_cells
        );
    }
    // Replace mode keeps the target area's own settings (Manning's n, tolerances).
    let settings = match &into {
        Some(src) => {
            let a = reader::read_area(Path::new(src), &name).map_err(|e| e.to_string())?;
            let fx = a.to_fixture(src, "");
            fx.inputs.as_ref().map_or_else(AreaSettings::default, |i| {
                AreaSettings::from_fixture(&i.attributes)
            })
        }
        None => AreaSettings::default(),
    };
    let data_date = date.unwrap_or_else(dss_now);
    let exports: Vec<AreaExport> = parts
        .into_iter()
        .enumerate()
        .map(|(k, p)| AreaExport {
            name: face_centric::boundary::part_name(&name, k),
            mesh: p.topology,
            perimeter: p.perimeter,
            seeds: None,
            settings,
            effective_min_face_length_ratio: None,
            locked,
            data_date: data_date.clone(),
            layout: None,
        })
        .collect();
    let report = match &into {
        None => writer::write_standalone(Path::new(&out), &exports, &opts),
        // The first part replaces the area (with its cut perimeter, also in the
        // shared polygon tables); further parts are added.
        Some(src) => {
            writer::replace_parts_in_copy(Path::new(src), Path::new(&out), &exports, opts.overwrite)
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
    let q = &mesh.quality;
    println!(
        "  face_centric: {} cells, {} multipoint faces, orthogonality mean {:.2} deg",
        q.cells, q.curved_faces, q.orthogonality_deg.mean
    );
    Ok(true)
}

#[cfg(not(feature = "hdf5"))]
fn run_face_centric_export(_input: &str, _rest: &[String]) -> Result<bool, String> {
    Err("face-centric-export needs the `hdf5` feature".into())
}

fn parse_f64(flag: &str, v: Option<&String>) -> Result<f64, String> {
    let v = v.ok_or(format!("{flag} needs a value"))?;
    let x: f64 = v
        .parse()
        .map_err(|_| format!("{flag}: invalid number {v:?}"))?;
    if !x.is_finite() || x < 0.0 {
        return Err(format!("{flag}: must be finite and non-negative"));
    }
    Ok(x)
}

/// `ras2025-conceptual <project.ras|geometry.h5> [--out <input.json>]`: the
/// conceptual mesh of a native RAS2025 project as a face-centric input (what
/// `mesh --conceptual <area>=<project.ras>` meshes), printed or written.
#[cfg(feature = "hdf5")]
fn run_ras2025_conceptual(path: &str, rest: &[String]) -> Result<bool, String> {
    let out = match rest {
        [] => None,
        [flag, p] if flag == "--out" => Some(p.clone()),
        _ => {
            return Err(
                "usage: ras2025-conceptual <project.ras|geometry.h5> [--out <input.json>]".into(),
            );
        }
    };
    let r = face_centric::ras2025_project::read(std::path::Path::new(path))
        .map_err(|e| e.to_string())?;
    let text = serde_json::to_string_pretty(&r.input).map_err(|e| e.to_string())?;
    match out {
        Some(p) => {
            std::fs::write(&p, text.as_bytes()).map_err(|e| format!("{p}: {e}"))?;
            println!(
                "wrote {p} ({} nodes, {} arcs, {} regions) from {}",
                r.input.nodes.len(),
                r.input.arcs.len(),
                r.input.regions.len(),
                r.geometry.display()
            );
        }
        None => println!("{text}"),
    }
    Ok(true)
}

#[cfg(not(feature = "hdf5"))]
fn run_ras2025_conceptual(_path: &str, _rest: &[String]) -> Result<bool, String> {
    Err("ras2025-conceptual needs the hdf5 feature".into())
}

fn load(path: &str) -> Result<ReferenceFixture, String> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?;
    ReferenceFixture::from_json(&text).map_err(|e| format!("{path}: {e}"))
}

fn run(args: &[String]) -> Result<bool, CliError> {
    if let Some(result) = export::cli::run(args) {
        return result.map_err(CliError::from);
    }
    if let Some(result) = lts_cost::cli::run(args) {
        return result;
    }
    if let Some(result) = corridor::cli::run(args) {
        return result;
    }
    if let Some(result) = pipeline::cli::run(args) {
        return result;
    }
    match args {
        [flag] if flag == "--version" || flag == "-V" => {
            println!("{}", contract::version_line());
            Ok(true)
        }
        [cmd, rest @ ..] if cmd == "capabilities" => {
            if let Some(other) = rest.iter().find(|a| a.as_str() != "--json") {
                return Err(CliError::usage(format!(
                    "capabilities: unknown option {other:?} (it always prints JSON)"
                )));
            }
            let text = serde_json::to_string_pretty(&contract::capabilities())
                .map_err(|e| e.to_string())?;
            println!("{text}");
            Ok(true)
        }
        [cmd, h] if cmd == "face-centric" && (h == "--help" || h == "-h") => {
            println!("{USAGE}");
            Ok(true)
        }
        [cmd, path, rest @ ..] if cmd == "face-centric" => run_face_centric(path, rest),
        _ => run_research(args).map_err(CliError::from),
    }
}

/// The research subcommands, which report plain-string errors (code `error`).
fn run_research(args: &[String]) -> Result<bool, String> {
    match args {
        [cmd, path] if cmd == "validate" => {
            let fx = load(path)?;
            println!(
                "{} / {} ({})",
                fx.provenance.source_file, fx.provenance.area, fx.provenance.file_version
            );
            let topo = fx
                .topology_with_hec_faces()
                .map_err(|e| format!("topology: {e}"))?;
            let r = validate::validate(&topo, &ValidationOptions::default());
            for (k, v) in &r.metrics {
                println!("  {k:<28} {v}");
            }
            let mut codes: Vec<_> = r.counts.iter().collect();
            codes.sort_by(|a, b| b.1.0.cmp(&a.1.0).then(a.0.cmp(b.0)));
            for (code, (sev, n)) in codes {
                println!("  {sev:?} {code}: {n}");
            }
            for f in &r.findings {
                println!("    - [{:?}] {}: {}", f.severity, f.code, f.message);
            }
            Ok(r.error_count() == 0)
        }
        [cmd, path] if cmd == "conform" => {
            let fx = load(path)?;
            println!(
                "{} / {} ({})",
                fx.provenance.source_file, fx.provenance.area, fx.provenance.file_version
            );
            let mut results = conformance::check_derivation(&fx)?;
            results.push(conformance::check_rebuild(&fx)?);
            let mut ok = true;
            for r in &results {
                println!("  {r}");
                if matches!(r.outcome, Outcome::Mismatch { .. }) {
                    ok = false;
                }
            }
            Ok(ok)
        }
        [cmd, path, rest @ ..] if cmd == "repair-compare" => {
            use ras_commander_fast_mesh::pipeline::repair;
            let mut ropts = repair::RepairOptions::default();
            let (mut kept, mut regions, mut tol, mut out) = (None, false, 1e-6, None::<String>);
            let mut start_ratio: Option<f64> = None;
            let mut removed: Vec<(usize, [f64; 2])> = Vec::new();
            let mut it = rest.iter();
            let count = |flag: &str, v: Option<&String>| -> Result<usize, String> {
                v.and_then(|s| s.parse().ok())
                    .ok_or_else(|| format!("{flag} needs a non-negative integer"))
            };
            while let Some(flag) = it.next() {
                match flag.as_str() {
                    "--kept-seeds" => kept = Some(count(flag, it.next())?),
                    "--removed" => {
                        // <index>,<x>,<y>: a seed RAS Commander removed from its input.
                        let v = it.next().ok_or("--removed needs <index>,<x>,<y>")?;
                        let bad = || format!("--removed {v:?}: need <index>,<x>,<y>");
                        let p: Vec<&str> = v.split(',').collect();
                        if p.len() != 3 {
                            return Err(bad());
                        }
                        removed.push((
                            p[0].parse().map_err(|_| bad())?,
                            [
                                p[1].parse().map_err(|_| bad())?,
                                p[2].parse().map_err(|_| bad())?,
                            ],
                        ));
                    }
                    "--enforce-region-boundaries" => regions = true,
                    "--start-ratio" => start_ratio = Some(parse_f64(flag, it.next())?),
                    "--tol" => tol = parse_f64(flag, it.next())?,
                    "--max-iterations" => ropts.max_iterations = count(flag, it.next())?.max(1),
                    "--seed-budget" => ropts.seed_removal_budget = count(flag, it.next())?,
                    "--out" => out = Some(it.next().ok_or("--out needs a path")?.clone()),
                    other => return Err(format!("unknown option {other:?}\n{USAGE}")),
                }
            }
            let kept = kept.ok_or("--kept-seeds is required")?;
            let fx = load(path)?;
            let r =
                repair::compare_fixture(&fx, kept, &removed, regions, &ropts, tol, start_ratio)?;
            let text = serde_json::to_string_pretty(&r).map_err(|e| e.to_string())?;
            match out {
                Some(p) => std::fs::write(&p, &text).map_err(|e| format!("{p}: {e}"))?,
                None => println!("{text}"),
            }
            println!(
                "decisions_equal={} added {}/{} (in order: {}, max difference {}) removed {}/{} final_state={}",
                r["decisions_equal"],
                r["fast_mesh"]["added"],
                r["reference"]["added"],
                r["added_in_order"],
                r["added_max_ordered_difference"],
                r["fast_mesh"]["removed"],
                r["reference"]["removed"],
                r["fast_mesh"]["final_state"]
            );
            Ok(r["decisions_equal"].as_bool() == Some(true))
        }
        [cmd, path, rest @ ..] if cmd == "legacy-compare" => {
            let mut opts = CompareOptions::default();
            let mut dump: Option<&String> = None;
            let mut it = rest.iter();
            while let Some(flag) = it.next() {
                match flag.as_str() {
                    "--tol" => opts.tol = parse_f64(flag, it.next())?,
                    "--merge-rel" => opts.mesher.vertex_merge_rel = parse_f64(flag, it.next())?,
                    "--short-face-rel" => {
                        opts.short_face_override = Some(parse_f64(flag, it.next())?)
                    }
                    // Default since v2; accepted for compatibility.
                    "--enforce-breaklines" => opts.mesher.enforce_breaklines = true,
                    "--no-enforce-breaklines" => opts.mesher.enforce_breaklines = false,
                    "--enforce-region-boundaries" => opts.enforce_region_boundaries = true,
                    "--v1-pipeline" => opts.mesher.hec_pipeline = false,
                    "--hec-face-checks" => opts.mesher.hec_face_checks = true,
                    "--hec-host" => {
                        opts.mesher.hec_host = match it.next().map(String::as_str) {
                            Some("ras-exe") => legacy::TargetHost::RasExe,
                            Some("ras-mapper") => legacy::TargetHost::RasMapper,
                            _ => return Err("--hec-host needs ras-exe or ras-mapper".into()),
                        }
                    }
                    "--seed-rules" => {
                        opts.seed.rules = match it.next().map(String::as_str) {
                            Some("ras701") => SeedRules::Ras701,
                            Some("v6fit") => SeedRules::V6Fit,
                            _ => return Err("--seed-rules needs ras701 or v6fit".into()),
                        }
                    }
                    "--merge" => {
                        opts.mesher.interior_merge = match it.next().map(String::as_str) {
                            Some("mean") => InteriorMerge::Mean,
                            Some("equidistant") => InteriorMerge::Equidistant,
                            _ => return Err("--merge needs mean or equidistant".into()),
                        }
                    }
                    "--seeds" => {
                        opts.seed_mode = match it.next().map(String::as_str) {
                            Some("stored") => SeedMode::Stored,
                            Some("generated") => SeedMode::Generated,
                            Some("centers") => SeedMode::Centers,
                            _ => return Err("--seeds needs stored, centers or generated".into()),
                        }
                    }
                    "--perimeter-split" => {
                        opts.mesher.perimeter_split_area_frac = parse_f64(flag, it.next())?
                    }
                    "--dump" => dump = Some(it.next().ok_or("--dump needs a path")?),
                    other => {
                        return Err(format!(
                            "unknown option {other:?}
{USAGE}"
                        ));
                    }
                }
            }
            let fx = load(path)?;
            ras_commander_fast_mesh::legacy::netpow::reset_stats();
            let (c, mesh) = compare::compare_fixture(&fx, &opts)?;
            print!("{c}");
            {
                use ras_commander_fast_mesh::legacy::netpow::{self, NetHost};
                for host in [NetHost::X64, NetHost::X86] {
                    let s = netpow::stats(host);
                    if s.calls > 0 {
                        println!(
                            "  Math.Pow ({host:?}): {} calls, {} near a rounding midpoint, {} answered by the .NET runtime routine ({} differ from x*x / sqrt), {} unresolved",
                            s.calls,
                            s.in_band,
                            s.resolved,
                            s.differed,
                            s.unresolved()
                        );
                    }
                }
            }
            if let Some(out) = dump {
                let text = compare::topology_json(&mesh.topology).to_string();
                std::fs::write(out, text).map_err(|e| format!("{out}: {e}"))?;
                println!("  wrote {out}");
            }
            // Exit status reflects generated-mesh validity, not parity with HEC-RAS.
            Ok(c.validation_errors == 0)
        }
        [cmd, path] if cmd == "settings" => {
            let bytes = std::fs::read(path).map_err(|e| format!("{path}: {e}"))?;
            let text = String::from_utf8_lossy(&bytes);
            let g = gtext::parse(&text).map_err(|e| format!("{path}: {e}"))?;
            let mut ok = true;
            for a in g.areas.iter().filter(|a| a.is_2d == Some(true)) {
                // Breaklines with a vertex inside this area's perimeter.
                let bls: Vec<_> = g
                    .breaklines
                    .iter()
                    .filter(|b| {
                        a.perimeter.len() >= 3
                            && b.points
                                .iter()
                                .any(|&p| predicates::inside(p, &a.perimeter))
                    })
                    .collect();
                match LegacyMeshSettings::from_text(a, &bls, g.program_version.clone()) {
                    Ok(s) => print!("{s}"),
                    Err(e) => {
                        ok = false;
                        println!("area {:?}: {e}", a.name);
                    }
                }
            }
            Ok(ok)
        }
        [cmd, input, reference, rest @ ..] if cmd == "face-centric-compare" => {
            run_face_centric_compare(input, reference, rest)
        }
        [cmd, path, rest @ ..] if cmd == "face-centric-export" => {
            run_face_centric_export(path, rest)
        }
        [cmd, path, rest @ ..] if cmd == "ras2025-conceptual" => run_ras2025_conceptual(path, rest),
        [cmd, path] if cmd == "face-centric-measure" => {
            let fx = load(path)?;
            println!(
                "{} / {} ({})",
                fx.provenance.source_file, fx.provenance.area, fx.provenance.file_version
            );
            let topo = fx
                .topology_with_hec_faces()
                .map_err(|e| format!("topology: {e}"))?;
            print_quality(&face_centric::quality::measure(&topo));
            Ok(true)
        }
        _ => {
            println!(
                "{USAGE}{}\n{}\n{}\nEnd to end (writing needs the `hdf5` feature):\n{}",
                export::cli::USAGE,
                lts_cost::cli::USAGE,
                corridor::cli::USAGE,
                pipeline::cli::USAGE
            );
            Ok(args.is_empty() || args.iter().any(|a| a == "--help" || a == "-h"))
        }
    }
}

fn main() -> ExitCode {
    // `--json-errors` is global: accepted anywhere and removed before dispatch.
    let mut args: Vec<String> = std::env::args().skip(1).collect();
    let json_errors = args.iter().any(|a| a == contract::JSON_ERRORS_FLAG);
    args.retain(|a| a != contract::JSON_ERRORS_FLAG);
    match run(&args) {
        Ok(true) => ExitCode::SUCCESS,
        Ok(false) => ExitCode::FAILURE,
        Err(e) => {
            if json_errors {
                eprintln!("{}", e.to_json());
            } else {
                eprintln!("error: {e}");
            }
            ExitCode::from(contract::EXIT_ERROR)
        }
    }
}
