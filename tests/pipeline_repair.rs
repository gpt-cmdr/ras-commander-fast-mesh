//! `mesh --repair` end to end on a synthetic project whose stored seeds give a
//! 9-sided cell, which HEC-RAS 7.0.1 rejects (`MaxFacesPerCellExceeded`), and
//! the standalone `Projection` attribute taken from the project's `.rasmap`.

use ras_commander_fast_mesh::pipeline::{
    self, MeshRequest, Output, SeedSource, repair::RepairOptions,
};
use std::fmt::Write as _;
use std::path::{Path, PathBuf};

const WKT: &str = r#"PROJCS["Synthetic / test",GEOGCS["NAD83",DATUM["North_American_Datum_1983",SPHEROID["GRS 1980",6378137,298.257222101]],PRIMEM["Greenwich",0],UNIT["degree",0.0174532925199433]],PROJECTION["Transverse_Mercator"],UNIT["foot_survey_us",0.304800609601219]]"#;

fn f16(v: f64) -> String {
    let s = format!("{v:.6}");
    format!("{s:>16}")
}

/// One seed ringed by 9 others, then a ring of 15 and a square lattice: the
/// center cell has 9 sides (the layout of the `repair` unit tests).
fn seeds() -> Vec<[f64; 2]> {
    let c = [50.0, 50.0];
    let mut s: Vec<[f64; 2]> = vec![c];
    for k in 0..9 {
        let a = std::f64::consts::TAU * k as f64 / 9.0;
        s.push([c[0] + 10.0 * a.cos(), c[1] + 10.0 * a.sin()]);
    }
    for k in 0..15 {
        let a = std::f64::consts::TAU * (k as f64 + 0.37) / 15.0;
        let r = 21.0 + 0.11 * (k % 3) as f64;
        s.push([c[0] + r * a.cos(), c[1] + r * a.sin()]);
    }
    for i in 0..11 {
        for j in 0..11 {
            let p = [5.0 + 9.0 * i as f64 + 0.01 * j as f64, 5.0 + 9.0 * j as f64];
            if (p[0] - c[0]).hypot(p[1] - c[1]) > 30.0 {
                s.push(p);
            }
        }
    }
    s
}

fn geometry_text() -> String {
    // A 100 x 100 square, clockwise as HEC-RAS stores it.
    let per: Vec<[f64; 2]> = vec![
        [0.0, 0.0],
        [0.0, 100.0],
        [100.0, 100.0],
        [100.0, 0.0],
        [0.0, 0.0],
    ];
    let mut t =
        String::from("Geom Title=repair\r\nProgram Version=7.00\r\nStorage Area=Ring,50,50\r\n");
    let _ = write!(t, "Storage Area Surface Line= {} \r\n", per.len());
    for p in &per {
        let _ = write!(t, "{}{}\r\n", f16(p[0]), f16(p[1]));
    }
    t.push_str("Storage Area Type= 0 \r\nStorage Area Is2D=-1\r\n");
    t.push_str("Storage Area Point Generation Data=,,10,10\r\n");
    let s = seeds();
    let _ = write!(t, "Storage Area 2D Points= {} \r\n", s.len());
    for pair in s.chunks(2) {
        for p in pair {
            let _ = write!(t, "{}{}", f16(p[0]), f16(p[1]));
        }
        t.push_str("\r\n");
    }
    t.push_str("Storage Area Mannings=0.05\r\n\r\n");
    t
}

fn project(name: &str) -> (PathBuf, PathBuf) {
    let d = std::env::temp_dir().join(format!("fm-repair-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    let p = d.join("proj");
    std::fs::create_dir_all(p.join("gis")).unwrap();
    std::fs::write(
        p.join("Rep.prj"),
        "Proj Title=Rep\r\nGeom File=g01\r\nEnglish Units\r\n",
    )
    .unwrap();
    std::fs::write(
        p.join("Rep.rasmap"),
        r#"<RASMapper><RASProjectionFilename Filename=".\gis\Rep.prj" /></RASMapper>"#,
    )
    .unwrap();
    std::fs::write(p.join("gis").join("Rep.prj"), WKT).unwrap();
    let g = p.join("Rep.g01");
    std::fs::write(&g, geometry_text()).unwrap();
    (d, g)
}

fn stored(g: &Path, output: Output) -> MeshRequest {
    let mut r = MeshRequest::new(g, output);
    r.seeds = SeedSource::Stored;
    r.command = vec!["test".into()];
    r
}

#[test]
fn without_repair_the_nine_sided_cell_is_refused() {
    let (d, g) = project("norepair");
    let req = stored(&g, Output::DryRun);
    let m = pipeline::run(&req).unwrap();
    assert_eq!(m["areas"][0]["repair"]["enabled"], false);
    assert_eq!(m["repair"]["enabled"], false);
    assert!(
        m["areas"][0]["validation"]["errors"].as_u64().unwrap() > 0,
        "{}",
        m["areas"][0]["validation"]
    );
    let _ = std::fs::remove_dir_all(&d);
}

#[test]
fn repair_adds_midpoints_and_records_every_decision() {
    let (d, g) = project("dry");
    let mut req = stored(&g, Output::DryRun);
    req.repair = Some(RepairOptions::default());
    let m = pipeline::run(&req).unwrap();
    let a = &m["areas"][0];
    let r = &a["repair"];
    assert_eq!(r["schema"], "fast-mesh-repair/v1");
    assert_eq!(r["final_state"], "Complete", "{r}");
    assert_eq!(a["validation"]["errors"], 0, "{}", a["validation"]);
    let fixes: Vec<&str> = r["fixes_applied"]
        .as_array()
        .unwrap()
        .iter()
        .map(|v| v.as_str().unwrap())
        .collect();
    assert!(fixes[0].starts_with("MaxFaces:midpoints(+"), "{fixes:?}");
    let d0 = &r["decisions"][0];
    assert_eq!(d0["state"], "MaxFacesPerCellExceeded");
    let added = d0["added_points"].as_array().unwrap();
    // The 9-sided cell is cell 0 and gets its 2 longest straight faces' midpoints.
    assert_eq!(added.iter().filter(|p| p["cell"] == 0).count(), 2);
    assert_eq!(
        r["seed_count_after"].as_u64().unwrap(),
        r["seed_count_before"].as_u64().unwrap() + r["seeds_added"].as_u64().unwrap()
    );
    assert_eq!(
        a["mesh"]["real_cells"].as_u64(),
        r["seed_count_after"].as_u64()
    );
    assert_eq!(m["repair"]["enabled"], true);
    // Deterministic: the same input gives the same decisions.
    let m2 = pipeline::run(&req).unwrap();
    assert_eq!(m2["areas"][0]["repair"], m["areas"][0]["repair"]);
    let _ = std::fs::remove_dir_all(&d);
}

#[test]
fn repair_on_face_centric_is_reported_not_applicable() {
    let r = RepairOptions::default();
    let v = pipeline::repair::not_applicable("x");
    assert_eq!(v["applicable"], false);
    assert_eq!(r.max_midpoint_rounds, 5);
    assert_eq!(r.seed_removal_budget, 64);
}

#[cfg(feature = "hdf5")]
#[test]
fn repaired_standalone_project_has_seeds_and_projection() {
    use ras_commander_fast_mesh::export::reader;
    use ras_commander_fast_mesh::gtext;
    let (d, g) = project("write");
    let out = d.join("meshed");
    let mut req = stored(&g, Output::ProjectCopy(out.clone()));
    req.repair = Some(RepairOptions::default());
    let m = pipeline::run(&req).unwrap();
    assert_eq!(m["validation_passed"], true);
    let r = &m["areas"][0]["repair"];
    let n = r["seed_count_after"].as_u64().unwrap() as usize;
    // The text carries the repaired seeds and the HDF the mesh built from them.
    let text = std::fs::read_to_string(out.join("Rep.g01")).unwrap();
    let parsed = gtext::parse(&text).unwrap();
    assert_eq!(parsed.areas[0].seeds.len(), n);
    let hdf = out.join("Rep.g01.hdf");
    let back = reader::read_area(&hdf, "Ring").unwrap();
    assert_eq!(back.cell_count, n);
    // Standalone: the projection comes from the project's .rasmap.
    assert_eq!(reader::read_projection(&hdf).unwrap(), WKT);
    assert_eq!(m["hdf"]["projection"]["written"], true);
    assert_eq!(m["hdf"]["projection"]["source"], "rasmap");
    assert_eq!(m["hdf"]["projection"]["name"], "Synthetic / test");
    // Replace mode on the meshed copy keeps the source HDF's projection and
    // records which file supplied it.
    let again = d.join("again");
    let mut rep = stored(&out.join("Rep.g01"), Output::ProjectCopy(again.clone()));
    rep.hdf_mode = pipeline::HdfMode::Replace;
    let m2 = pipeline::run(&rep).unwrap();
    let pr = &m2["hdf"]["projection"];
    assert_eq!(pr["written"], true);
    assert_eq!(pr["source"], "source_hdf_copy");
    let src = pr["path"]
        .as_str()
        .expect("replace-mode projection names its source HDF");
    assert!(src.ends_with("Rep.g01.hdf"), "{src}");
    assert_eq!(
        reader::read_projection(&again.join("Rep.g01.hdf")).unwrap(),
        WKT
    );
    let _ = std::fs::remove_dir_all(&d);
}

#[cfg(feature = "hdf5")]
#[test]
fn validation_error_without_repair_is_typed() {
    let (d, g) = project("typed");
    let req = stored(&g, Output::ProjectCopy(d.join("x")));
    assert!(matches!(
        pipeline::run(&req),
        Err(pipeline::PipelineError::Validation { .. })
    ));
    assert!(!d.join("x").exists());
    let _ = std::fs::remove_dir_all(&d);
}

/// The manifest without the run's own clock readings: the top-level
/// `started_unix`, `started_dss_utc` and `finished_dss_utc`, and the stage
/// timings inside the build statistics (`timings_ms: [...]`,
/// `generation_ms: …`). Everything else must repeat byte for byte.
fn without_clock(mut m: serde_json::Value) -> String {
    if let Some(o) = m.as_object_mut() {
        for k in ["started_unix", "started_dss_utc", "finished_dss_utc"] {
            o.remove(k);
        }
    }
    let mut s = serde_json::to_string_pretty(&m).unwrap();
    while let Some(i) = s.find("timings_ms: [(") {
        let j = i + s[i..].find(']').unwrap();
        s.replace_range(i..=j, "timings_ms: <clock>");
    }
    while let Some(i) = s.find("generation_ms: ") {
        let start = i + "generation_ms: ".len();
        let len = s[start..]
            .find(|c: char| !(c.is_ascii_digit() || c == '.'))
            .unwrap_or(s.len() - start);
        s.replace_range(i..start + len, "generation_ms <clock>");
    }
    s
}

#[test]
fn the_same_run_gives_the_same_manifest_bytes() {
    let (d, g) = project("twice");
    let mut req = stored(&g, Output::DryRun);
    req.repair = Some(RepairOptions::default());
    // Pin the DSS data date; otherwise runs that straddle a second differ.
    req.data_date = Some("01Jan2000 00:00:00".into());
    let first = without_clock(pipeline::run(&req).unwrap());
    for _ in 0..3 {
        // Each run builds new hash maps with new random keys.
        let next = without_clock(pipeline::run(&req).unwrap());
        if first != next {
            let k = first
                .bytes()
                .zip(next.bytes())
                .position(|(x, y)| x != y)
                .unwrap_or(first.len().min(next.len()));
            let lo = k.saturating_sub(300);
            eprintln!(
                "DIFF at {k}:\n<<{}>>\n<<{}>>",
                &first[lo..(k + 200).min(first.len())],
                &next[lo..(k + 200).min(next.len())]
            );
        }
        assert_eq!(first.as_bytes(), next.as_bytes());
    }
    // The validator's findings are part of it.
    assert!(first.contains("\"validation\""));
    let _ = std::fs::remove_dir_all(&d);
}
