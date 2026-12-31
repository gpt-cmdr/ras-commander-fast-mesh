//! `mesh` pipeline end to end on a synthetic project (feature `hdf5`), plus an
//! env-gated run on a real HEC-RAS project:
//! `FAST_MESH_E2E_GEOMETRY=<project.g##>` (its `.g##.hdf` is used when present).

#![cfg(feature = "hdf5")]

use ras_commander_fast_hdf::hdf::ReadOnlyHdfSession;
use ras_commander_fast_hdf::hdf::metadata::MetadataValue;
use ras_commander_fast_mesh::export::reader;
use ras_commander_fast_mesh::gtext;
use ras_commander_fast_mesh::pipeline::{
    self, HdfMode, MeshRequest, Mode, Output, PipelineError, SeedSource, fsx,
};
use std::path::{Path, PathBuf};

const G: &str = "Geom Title=synthetic\r\nProgram Version=6.30\r\nStorage Area=Box,50,30\r\nStorage Area Surface Line= 5 \r\n              0.              0.\r\n              0.             60.\r\n            100.             60.\r\n            100.              0.\r\n              0.              0.\r\nStorage Area Type= 0 \r\nStorage Area Is2D=-1\r\nStorage Area Point Generation Data=,,10,10\r\nStorage Area 2D Points= 4 \r\n             25.             15.             75.             15.\r\n             25.             45.             75.             45.\r\nStorage Area 2D PointsPerimeterTime=26Dec2019 14:42:44\r\nStorage Area Mannings=0.05\r\n2D Cell Volume Filter Tolerance=0.01\r\n2D Composite LC=0\r\n\r\nStorage Area=Box2,150,30\r\nStorage Area Surface Line= 4 \r\n            200.              0.\r\n            200.             40.\r\n            240.             40.\r\n            240.              0.\r\nStorage Area Is2D=-1\r\nStorage Area Point Generation Data=,,8,8\r\nStorage Area 2D Points= 0 \r\nStorage Area Mannings=0.07\r\n\r\n";

fn tmp(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("fm-pipeline-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn project(dir: &Path) -> PathBuf {
    let p = dir.join("proj");
    std::fs::create_dir_all(p.join("Terrain")).unwrap();
    std::fs::write(
        p.join("Syn.prj"),
        "Proj Title=Syn\r\nGeom File=g01\r\nEnglish Units\r\n",
    )
    .unwrap();
    std::fs::write(p.join("Terrain").join("t.txt"), "terrain placeholder").unwrap();
    let g = p.join("Syn.g01");
    std::fs::write(&g, G).unwrap();
    g
}

#[test]
fn standalone_project_copy_then_replace() {
    let dir = tmp("copy");
    let g = project(&dir);
    let before = fsx::sha256_file(&g).unwrap();

    // 1. No source HDF: standalone, both areas, into a new project copy.
    let out1 = dir.join("meshed1");
    let mut req = MeshRequest::new(&g, Output::ProjectCopy(out1.clone()));
    req.command = vec!["test".into()];
    let m = pipeline::run(&req).unwrap();
    assert_eq!(m["hdf"]["mode"], "standalone");
    let warnings: Vec<&str> = m["warnings"]
        .as_array()
        .unwrap()
        .iter()
        .map(|w| w.as_str().unwrap())
        .collect();
    assert!(
        warnings.iter().any(|w| w.contains("land cover")),
        "{warnings:?}"
    );
    // Without a source HDF only the text breaklines and connections can be enforced.
    assert!(
        warnings
            .iter()
            .any(|w| w.contains("enforced from the text")),
        "{warnings:?}"
    );
    assert_eq!(m["enforce_breaklines"], true);
    assert_eq!(m["inputs"]["units"], "US Customary");
    assert_eq!(fsx::sha256_file(&g).unwrap(), before, "input untouched");
    let g1 = out1.join("Syn.g01");
    let h1 = out1.join("Syn.g01.hdf");
    assert!(
        out1.join("Terrain").join("t.txt").is_file(),
        "whole project copied"
    );
    assert_eq!(
        m["outputs"]["geometry_hdf"]["sha256"],
        fsx::sha256_file(&h1).unwrap()
    );
    assert_eq!(
        m["outputs"]["geometry_text"]["sha256"],
        fsx::sha256_file(&g1).unwrap()
    );
    let manifest: serde_json::Value =
        serde_json::from_slice(&std::fs::read(out1.join("Syn.g01.fast-mesh.json")).unwrap())
            .unwrap();
    assert_eq!(manifest["inputs"]["geometry_text"]["sha256"], before);
    let text = gtext::parse(&String::from_utf8(std::fs::read(&g1).unwrap()).unwrap()).unwrap();
    for name in ["Box", "Box2"] {
        let t = text.area(name).unwrap();
        let r = reader::read_area(&h1, name).unwrap();
        assert!(!r.locked, "the text does not lock the area");
        assert_eq!(t.keys.get("2D Locked"), None);
        assert_eq!(t.seeds.len(), r.cell_count);
        assert_eq!(t.seeds, r.seed_points, "text seeds = HDF Cell Points");
        assert_eq!(
            &t.seeds[..],
            &r.tables.cells_center_coordinate[..r.cell_count],
            "seeds = cell centers"
        );
    }
    assert!(
        !dir.read_dir()
            .unwrap()
            .any(|e| e.unwrap().file_name().to_string_lossy().contains(".fm-")),
        "no staging leftovers"
    );

    // 2. Re-mesh the copy with stored seeds, replace mode, explicit output paths.
    let g2 = dir.join("out.g01");
    let mut req = MeshRequest::new(
        &g1,
        Output::Paths {
            geom: g2.clone(),
            hdf: dir.join("out.g01.hdf"),
        },
    );
    req.seeds = SeedSource::Stored;
    req.areas = vec!["Box".into()];
    let m = pipeline::run(&req).unwrap();
    assert_eq!(m["hdf"]["mode"], "replace");
    assert_eq!(m["warnings"], serde_json::json!([]));
    let r = reader::read_area(&dir.join("out.g01.hdf"), "Box").unwrap();
    assert_eq!(
        r.cell_count, 60,
        "stored seeds of the copy are its 60 cells"
    );
    // Box2 is carried over from the source HDF unchanged.
    let a = reader::read_area(&h1, "Box2").unwrap();
    let b = reader::read_area(&dir.join("out.g01.hdf"), "Box2").unwrap();
    assert_eq!(a.tables, b.tables);

    // A directory is never an output file, even with --overwrite.
    let as_dir = dir.join("adir.g01");
    std::fs::create_dir_all(&as_dir).unwrap();
    let mut dreq = MeshRequest::new(
        &g1,
        Output::Paths {
            geom: as_dir.clone(),
            hdf: dir.join("adir.g01.hdf"),
        },
    );
    dreq.overwrite = true;
    let e = pipeline::run(&dreq).unwrap_err();
    assert!(e.to_string().contains("is a directory"), "{e}");
    assert!(as_dir.is_dir());

    // 3. Existing outputs are refused without --overwrite; a project copy never overwrites.
    let e = pipeline::run(&req).unwrap_err();
    assert!(matches!(e, PipelineError::Io { .. }), "{e}");
    req.overwrite = true;
    pipeline::run(&req).unwrap();
    let e = pipeline::run(&MeshRequest::new(&g, Output::ProjectCopy(out1.clone()))).unwrap_err();
    assert!(matches!(e, PipelineError::Io { .. }), "{e}");
    // Writing into the source project folder is refused.
    let inside = g.parent().unwrap().join("sub");
    let e = pipeline::run(&MeshRequest::new(&g, Output::ProjectCopy(inside))).unwrap_err();
    assert!(matches!(e, PipelineError::Io { .. }), "{e}");
    // An output that is an input is refused.
    let mut same = MeshRequest::new(
        &g1,
        Output::Paths {
            geom: g1.clone(),
            hdf: dir.join("x.hdf"),
        },
    );
    same.overwrite = true;
    assert!(pipeline::run(&same).is_err());
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn validation_gate_and_face_centric() {
    let dir = tmp("gate");
    let g = project(&dir);
    // A mesh with validator errors is refused before anything is written: a
    // legacy_701 area whose stored seeds are too few to mesh fails earlier still.
    let mut bad = MeshRequest::new(&g, Output::ProjectCopy(dir.join("bad")));
    bad.areas = vec!["Box2".into()];
    bad.seeds = SeedSource::Stored;
    assert!(matches!(
        pipeline::run(&bad),
        Err(PipelineError::Seeds { .. })
    ));
    assert!(!dir.join("bad").exists());
    // face_centric: the conceptual boundary replaces the area perimeter.
    let j = dir.join("fc.json");
    std::fs::write(
        &j,
        r#"{"schema":"face-centric-input/v0","options":{"default_spacing":10},
            "nodes":[{"id":1,"x":0,"y":0}],
            "arcs":[{"id":1,"from":1,"to":1,"vertices":[[100,0],[100,60],[0,60]]}]}"#,
    )
    .unwrap();
    let j2 = dir.join("fc2.json");
    std::fs::write(
        &j2,
        r#"{"schema":"face-centric-input/v0","options":{"default_spacing":10},
            "nodes":[{"id":1,"x":200,"y":0}],
            "arcs":[{"id":1,"from":1,"to":1,"vertices":[[240,0],[240,40],[200,40]]}]}"#,
    )
    .unwrap();
    let out = dir.join("fc");
    let mut req = MeshRequest::new(&g, Output::ProjectCopy(out.clone()));
    req.mode = Mode::FaceCentric;
    req.areas = vec!["Box".into()];
    req.conceptual = vec![pipeline::Conceptual {
        area: Some("Box".into()),
        path: j,
    }];
    req.hdf_mode = HdfMode::Standalone;
    // A standalone HDF must carry every 2D area the text keeps.
    let e = pipeline::run(&req).unwrap_err();
    assert!(matches!(e, PipelineError::Usage(_)), "{e}");
    assert!(!out.exists());
    req.areas.clear();
    req.conceptual.push(pipeline::Conceptual {
        area: Some("Box2".into()),
        path: j2,
    });
    let m = pipeline::run(&req).unwrap();
    assert_eq!(m["areas"][0]["perimeter"]["changed"], true);
    let text =
        gtext::parse(&String::from_utf8(std::fs::read(out.join("Syn.g01")).unwrap()).unwrap())
            .unwrap();
    let r = reader::read_area(&out.join("Syn.g01.hdf"), "Box").unwrap();
    assert_eq!(text.area("Box").unwrap().seeds.len(), r.cell_count);
    // The text perimeter is the mesh boundary, clockwise; the HDF one counter-clockwise.
    let mut per = text.area("Box").unwrap().perimeter.clone();
    per.reverse();
    assert_eq!(per, r.perimeter);
    assert!(fsx::sha256_file(&g).is_ok());
    let _ = std::fs::remove_dir_all(&dir);
}

/// `--profile ras2025-exact --conceptual <area>=<json>` with a readable
/// `--source-hdf`: the run takes no features from the source HDF (the JSON is
/// the whole input), so it must not report `source-hdf-skipped`. A derived
/// JSON still reports `derived-7x-conceptual-input`.
#[test]
fn explicit_conceptual_does_not_report_source_hdf_skipped() {
    use ras_commander_fast_mesh::face_centric::from701::MAPPING;
    use ras_commander_fast_mesh::pipeline::Profile;
    let dir = tmp("conceptual-src");
    let g = project(&dir);
    // A readable 7.x geometry HDF next to a copy of the text.
    let out1 = dir.join("meshed1");
    pipeline::run(&MeshRequest::new(&g, Output::ProjectCopy(out1.clone()))).unwrap();
    let g1 = out1.join("Syn.g01");
    let h1 = out1.join("Syn.g01.hdf");
    assert!(h1.is_file());
    let json = |x0: i32, x1: i32, y1: i32| {
        format!(
            r#"{{"schema":"face-centric-input/v0","options":{{"default_spacing":10}},
            "derivation":{{"mapping":"{MAPPING}"}},
            "nodes":[{{"id":1,"x":{x0},"y":0}}],
            "arcs":[{{"id":1,"from":1,"to":1,"vertices":[[{x1},0],[{x1},{y1}],[{x0},{y1}]]}}]}}"#
        )
    };
    let (j1, j2) = (dir.join("box.json"), dir.join("box2.json"));
    std::fs::write(&j1, json(0, 100, 60)).unwrap();
    std::fs::write(&j2, json(200, 240, 40)).unwrap();
    for areas in [vec!["Box".to_string()], Vec::new()] {
        let mut req = MeshRequest::new(&g1, Output::DryRun);
        req.mode = Mode::FaceCentric;
        req.profile = Some(Profile::Ras2025Exact);
        req.source_hdf = Some(h1.clone());
        req.hdf_mode = HdfMode::Replace;
        req.areas = areas.clone();
        req.conceptual = vec![pipeline::Conceptual {
            area: Some("Box".into()),
            path: j1.clone(),
        }];
        if areas.is_empty() {
            req.conceptual.push(pipeline::Conceptual {
                area: Some("Box2".into()),
                path: j2.clone(),
            });
        }
        let m = pipeline::dry_run(&req).unwrap();
        let reasons: Vec<&str> = m["equivalence_reasons"]
            .as_array()
            .unwrap()
            .iter()
            .map(|r| r.as_str().unwrap())
            .collect();
        assert!(
            reasons.contains(&"derived-7x-conceptual-input"),
            "{areas:?}: {reasons:?}"
        );
        assert!(
            !reasons.contains(&"source-hdf-skipped"),
            "{areas:?}: {reasons:?}"
        );
        assert!(!m["label"].as_str().unwrap().contains("source-hdf-skipped"));
    }
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn units_come_from_the_owning_project() {
    let dir = tmp("units");
    let g = project(&dir);
    let p = g.parent().unwrap();
    // Another project's file list is not this geometry's, even when it names
    // g01: HEC-RAS names a project's geometry files with the project stem.
    std::fs::write(
        p.join("Other.prj"),
        "Proj Title=O\r\nGeom File=g01\r\nSI Units\r\n",
    )
    .unwrap();
    assert_eq!(
        pipeline::project_units(&g).unwrap(),
        Some(pipeline::Units::UsCustomary)
    );
    let geom_other = p.join("Other.g01");
    std::fs::copy(&g, &geom_other).unwrap();
    assert_eq!(
        pipeline::project_units(&geom_other).unwrap(),
        Some(pipeline::Units::Si)
    );
    std::fs::remove_file(&geom_other).unwrap();
    // --si overrides the project for a standalone write.
    let o = dir.join("o");
    let mut req = MeshRequest::new(&g, Output::ProjectCopy(o.clone()));
    req.units = Some(pipeline::Units::Si);
    let m = pipeline::run(&req).unwrap();
    assert_eq!(m["inputs"]["units"], "SI Units");
    assert_eq!(m["inputs"]["units_source"], "command line");
    assert_eq!(m["units"]["mesher"], "SI Units");
    assert_eq!(
        reader::read_area(&o.join("Syn.g01.hdf"), "Box")
            .unwrap()
            .units_system,
        "SI Units"
    );

    // Replace mode keeps the source HDF's units. The copy's Syn.prj says
    // English but its HDF says SI: refused before anything is written.
    let og = o.join("Syn.g01");
    let paths = |n: &str| Output::Paths {
        geom: dir.join(format!("{n}.g01")),
        hdf: dir.join(format!("{n}.g01.hdf")),
    };
    let e = pipeline::run(&MeshRequest::new(&og, paths("r1"))).unwrap_err();
    assert!(
        matches!(&e, PipelineError::Input(s) if s.contains("project file")),
        "{e}"
    );
    assert!(!dir.join("r1.g01").exists());
    let mut us = MeshRequest::new(&og, paths("r1"));
    us.units = Some(pipeline::Units::UsCustomary);
    assert!(matches!(pipeline::run(&us), Err(PipelineError::Input(_))));
    // With no declaration the output reports the units it really has.
    std::fs::remove_file(o.join("Syn.prj")).unwrap();
    let m = pipeline::run(&MeshRequest::new(&og, paths("r2"))).unwrap();
    assert_eq!(m["hdf"]["mode"], "replace");
    assert_eq!(m["inputs"]["units"], "SI Units");
    assert_eq!(m["inputs"]["units_source"], "source geometry HDF");
    assert_eq!(m["inputs"]["declared_units"], serde_json::Value::Null);
    assert_eq!(m["units"]["mesher"], "SI Units");
    // A dry run resolves the same way.
    let m = pipeline::run(&MeshRequest::new(&og, Output::DryRun)).unwrap();
    assert_eq!(m["units"]["effective"], "SI Units");

    // No owning project and no source HDF: standalone output needs --si/--us.
    std::fs::remove_file(p.join("Other.prj")).unwrap();
    std::fs::remove_file(p.join("Syn.prj")).unwrap();
    assert_eq!(pipeline::project_units(&g).unwrap(), None);
    let e = pipeline::run(&MeshRequest::new(&g, Output::ProjectCopy(dir.join("o2")))).unwrap_err();
    assert!(matches!(e, PipelineError::Input(_)), "{e}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// A conceptual-mesh JSON is an input: no output, the manifest included, may
/// replace it.
#[test]
fn conceptual_inputs_are_never_outputs() {
    let dir = tmp("concept");
    let g = project(&dir);
    let j = dir.join("fc.json");
    let json = r#"{"schema":"face-centric-input/v0","options":{"default_spacing":10},
            "nodes":[{"id":1,"x":0,"y":0}],
            "arcs":[{"id":1,"from":1,"to":1,"vertices":[[100,0],[100,60],[0,60]]}]}"#;
    std::fs::write(&j, json).unwrap();
    let mut req = MeshRequest::new(
        &g,
        Output::Paths {
            geom: dir.join("c.g01"),
            hdf: dir.join("c.g01.hdf"),
        },
    );
    let j2 = dir.join("fc2.json");
    std::fs::write(
        &j2,
        r#"{"schema":"face-centric-input/v0","options":{"default_spacing":10},
            "nodes":[{"id":1,"x":200,"y":0}],
            "arcs":[{"id":1,"from":1,"to":1,"vertices":[[240,0],[240,40],[200,40]]}]}"#,
    )
    .unwrap();
    req.mode = Mode::FaceCentric;
    req.conceptual = vec![
        pipeline::Conceptual {
            area: Some("Box".into()),
            path: j.clone(),
        },
        pipeline::Conceptual {
            area: Some("Box2".into()),
            path: j2,
        },
    ];
    req.manifest = Some(j.clone());
    req.overwrite = true;
    let e = pipeline::run(&req).unwrap_err();
    assert!(e.to_string().contains("overwrite an input"), "{e}");
    assert_eq!(std::fs::read_to_string(&j).unwrap(), json);
    assert!(!dir.join("c.g01").exists());
    let _ = std::fs::remove_dir_all(&dir);
}

/// A failed publish in explicit-path mode restores the previous outputs.
#[cfg(windows)]
#[test]
fn failed_publish_restores_previous_outputs() {
    use std::os::windows::fs::OpenOptionsExt;
    let dir = tmp("publish");
    let g = project(&dir);
    let (og, oh) = (dir.join("o.g01"), dir.join("o.g01.hdf"));
    let mut req = MeshRequest::new(
        &g,
        Output::Paths {
            geom: og.clone(),
            hdf: oh.clone(),
        },
    );
    pipeline::run(&req).unwrap();
    let before = (
        fsx::sha256_file(&og).unwrap(),
        fsx::sha256_file(&oh).unwrap(),
    );
    req.overwrite = true;
    req.seeds = SeedSource::Generated;
    req.areas = vec!["Box".into(), "Box2".into()];
    req.lock = Some(true); // a different text, so a mixed publish would be visible
    {
        // Hold the old geometry text open without delete sharing: it cannot be moved.
        let _hold = std::fs::OpenOptions::new()
            .read(true)
            .share_mode(1) // FILE_SHARE_READ
            .open(&og)
            .unwrap();
        assert!(matches!(pipeline::run(&req), Err(PipelineError::Io { .. })));
    }
    assert_eq!(
        (
            fsx::sha256_file(&og).unwrap(),
            fsx::sha256_file(&oh).unwrap()
        ),
        before,
        "previous text and HDF are both kept"
    );
    assert!(
        !dir.read_dir()
            .unwrap()
            .any(|e| e.unwrap().file_name().to_string_lossy().contains(".fm-")),
        "no staging or backup leftovers"
    );
    pipeline::run(&req).unwrap();
    assert_ne!(fsx::sha256_file(&og).unwrap(), before.0);
    let _ = std::fs::remove_dir_all(&dir);
}

/// Each real cell's facepoint ring as coordinates, rotated to start at its
/// smallest point.
fn rings(t: &ras_commander_fast_mesh::topology::MeshTopology) -> Vec<Vec<[f64; 2]>> {
    t.cells
        .iter()
        .map(|c| {
            let v: Vec<[f64; 2]> = c.iter().map(|&i| t.facepoints[i as usize]).collect();
            let k = (0..v.len())
                .min_by(|&a, &b| v[a].partial_cmp(&v[b]).unwrap())
                .unwrap_or(0);
            v[k..].iter().chain(&v[..k]).copied().collect()
        })
        .collect()
}

/// `FAST_MESH_E2E_GEOMETRY=<project.g##>`: mesh every 2D area into a project
/// copy under the temp directory (inputs only read), then check the outputs.
/// With a source `.g##.hdf`, the areas are also meshed from their stored seeds
/// and compared cell by cell with the HEC-RAS mesh in that file;
/// `FAST_MESH_E2E_EXPECT_EXACT=1` requires every cell to match within 1e-6.
#[test]
fn real_project_from_env() {
    let Ok(geom) = std::env::var("FAST_MESH_E2E_GEOMETRY") else {
        eprintln!("FAST_MESH_E2E_GEOMETRY not set; skipping");
        return;
    };
    let dir = tmp("real");
    let expect_exact = std::env::var("FAST_MESH_E2E_EXPECT_EXACT").is_ok();
    check_real_project(Path::new(&geom), &dir, expect_exact);
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn generated_validation_failure_still_compares_stored_seeds() {
    let Some(corpus) = std::env::var_os("FAST_MESH_E2E_CORPUS_HDF_DIR") else {
        eprintln!("FAST_MESH_E2E_CORPUS_HDF_DIR not set; skipping");
        return;
    };
    let dir = tmp("invalid-generated");
    let input = dir.join("input");
    std::fs::create_dir(&input).unwrap();
    let corpus = PathBuf::from(corpus);
    for name in ["hec_be_g03.g03", "hec_be_g03.g03.hdf"] {
        std::fs::copy(corpus.join(name), input.join(name)).unwrap();
    }

    let (generated_error, stored_areas) =
        check_real_project(&input.join("hec_be_g03.g03"), &dir, true);
    assert!(
        generated_error
            .as_deref()
            .is_some_and(|summary| summary.contains("too_many_sides")),
        "expected an over-8-sided cell validation error, got {generated_error:?}"
    );
    assert_eq!(
        stored_areas, 1,
        "expected the BaldEagleCr stored-seed comparison"
    );
    assert!(!dir.join("meshed").exists());
    let _ = std::fs::remove_dir_all(&dir);
}

/// `check_real_project` accepts every authored lock value that the pipeline does.
#[test]
fn real_project_check_accepts_every_lock_value() {
    let dir = tmp("lock-values");
    let g = project(&dir);
    for (k, lock) in ["-1", "1", "true", "True", "0", "false"]
        .into_iter()
        .enumerate()
    {
        let key = format!("2D Composite LC=0\r\n2D Locked={lock}\r\n");
        std::fs::write(&g, G.replace("2D Composite LC=0\r\n", &key)).unwrap();
        let out = dir.join(format!("case{k}"));
        std::fs::create_dir(&out).unwrap();
        assert_eq!(check_real_project(&g, &out, false), (None, 0), "{lock}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// Report validation failures from raw generated seeds and still compare stored seeds.
fn check_real_project(geom: &Path, dir: &Path, expect_exact: bool) -> (Option<String>, usize) {
    let before = fsx::sha256_file(geom).unwrap();
    let name = geom.file_name().unwrap().to_string_lossy();
    let hdf_name = format!("{name}.hdf");
    let out = dir.join("meshed");
    let generated_error =
        match pipeline::run(&MeshRequest::new(geom, Output::ProjectCopy(out.clone()))) {
            Ok(m) => {
                let hdf = out.join(&hdf_name);
                let text = pipeline::text::decode(&std::fs::read(geom).unwrap());
                let text = gtext::parse(&text).unwrap();
                for a in m["areas"].as_array().unwrap() {
                    let area = a["name"].as_str().unwrap();
                    let r = reader::read_area(&hdf, area).unwrap();
                    let authored = text.area(area).unwrap().keys.get("2D Locked");
                    // The values that `export::parse_locked` reads as locked.
                    let locks = |v: &String| {
                        let v = v.trim().to_ascii_lowercase();
                        ["-1", "1", "true"].contains(&v.as_str())
                    };
                    assert_eq!(r.locked, authored.is_some_and(locks));
                    assert_eq!(serde_json::json!(r.cell_count), a["mesh"]["real_cells"]);
                    assert_eq!(a["validation"]["errors"], 0);
                    eprintln!(
                        "{area}: generated seeds passed validation ({} cells)",
                        r.cell_count
                    );
                }
                None
            }
            Err(PipelineError::Validation { summary }) => {
                eprintln!("{name}: generated seeds failed validation: {summary}");
                Some(summary)
            }
            Err(e) => panic!("{name}: generated-seed pipeline failed: {e}"),
        };
    let src_hdf = geom.with_file_name(&hdf_name);
    assert!(
        src_hdf.is_file() || !expect_exact,
        "FAST_MESH_E2E_EXPECT_EXACT needs the reference HDF {}",
        src_hdf.display()
    );
    let mut stored_areas = 0;
    if src_hdf.is_file() {
        let out = dir.join("stored");
        let mut req = MeshRequest::new(geom, Output::ProjectCopy(out.clone()));
        req.seeds = SeedSource::Stored;
        let m = pipeline::run(&req).unwrap();
        let hdf = out.join(&hdf_name);
        for a in m["areas"].as_array().unwrap() {
            let area = a["name"].as_str().unwrap();
            assert_eq!(
                a["enforced_lines"]["warnings"],
                serde_json::json!([]),
                "{area}"
            );
            let ours = reader::read_area(&hdf, area)
                .unwrap()
                .to_fixture("ours", "");
            let hec = reader::read_area(&src_hdf, area)
                .unwrap()
                .to_fixture("hec", "");
            let (p, q) = (
                rings(&ours.topology_with_hec_faces().unwrap()),
                rings(&hec.topology_with_hec_faces().unwrap()),
            );
            let exact = p
                .iter()
                .zip(&q)
                .filter(|(u, v)| {
                    u.len() == v.len()
                        && u.iter().zip(v.iter()).all(|(x, y)| {
                            (x[0] - y[0]).abs() <= 1e-6 && (x[1] - y[1]).abs() <= 1e-6
                        })
                })
                .count();
            eprintln!(
                "{area}: stored seeds, {} enforced line parts, {exact}/{} cells exact vs HEC-RAS",
                a["enforced_lines"]["parts"],
                q.len()
            );
            if expect_exact {
                assert_eq!((p.len(), exact), (q.len(), q.len()), "{area}");
            }
            stored_areas += 1;
        }
    }
    assert_eq!(fsx::sha256_file(geom).unwrap(), before);
    (generated_error, stored_areas)
}

#[test]

fn authored_zero_ratio_writes_exact_clamp_floor() {
    // Native HEC-RAS 7.0.2 (diagnostic rebuild, BE g09): an authored
    // `2D Face Min Length Ratio=0` clamps to exact 0.05_f64, while the
    // default 0.05 (unclamped) keeps the widened f32 bits. One effective
    // value, computed once in the pipeline, must reach the written
    // per-area `Min Face Length Ratio` attribute on both areas.
    let dir = tmp("ratio0");
    let g = project(&dir);
    let text = G.replace(
        "2D Cell Volume Filter Tolerance=0.01",
        "2D Cell Volume Filter Tolerance=0.01\r\n2D Face Min Length Ratio=0",
    );
    assert!(text.contains("2D Face Min Length Ratio=0"));
    std::fs::write(&g, text).unwrap();
    let out = dir.join("meshed");
    let req = MeshRequest::new(&g, Output::ProjectCopy(out.clone()));
    pipeline::run(&req).unwrap();
    let f = ReadOnlyHdfSession::open(out.join("Syn.g01.hdf")).unwrap();
    let ratio = |area: &str| {
        let attrs = f
            .typed_group_attributes(&format!("Geometry/2D Flow Areas/{area}"))
            .unwrap();
        match attrs
            .into_iter()
            .find(|a| a.name == "Min Face Length Ratio")
            .map(|a| a.value)
        {
            Some(MetadataValue::Float(v)) => v[0],
            other => panic!("{area}: Min Face Length Ratio = {other:?}"),
        }
    };
    assert_eq!(
        ratio("Box").to_bits(),
        0.05_f64.to_bits(),
        "authored 0 clamps to exact floor"
    );
    assert_eq!(
        ratio("Box2").to_bits(),
        (0.05_f32 as f64).to_bits(),
        "default keeps widened f32 bits"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// The HDF's `Attributes.Locked` and the text's `2D Locked=` are the authored
/// lock of each area, or what `--lock`/`--no-lock` asks for.
#[test]
fn hdf_and_text_carry_the_authored_lock_or_the_flags() {
    use ras_commander_fast_mesh::pipeline::Profile;
    let dir = tmp("lock");
    let g = project(&dir);
    let box2 = "Storage Area Mannings=0.07\r\n";
    for (case, (lock1, lock2)) in [("0", "-1"), ("1", "0")].into_iter().enumerate() {
        let text = G
            .replace(
                "2D Composite LC=0\r\n",
                &format!("2D Composite LC=0\r\n2D Locked={lock1}\r\n"),
            )
            .replace(box2, &format!("{box2}2D Locked={lock2}\r\n"));
        std::fs::write(&g, text).unwrap();
        for flag in [None, Some(true), Some(false)] {
            let geom = dir.join(format!("o{case}{flag:?}.g01"));
            let hdf = dir.join(format!("o{case}{flag:?}.g01.hdf"));
            let mut req = MeshRequest::new(
                &g,
                Output::Paths {
                    geom: geom.clone(),
                    hdf: hdf.clone(),
                },
            );
            req.profile = Some(Profile::Hec702Exact);
            req.lock = flag;
            let m = pipeline::run(&req).unwrap();
            assert_eq!(m["lock"], serde_json::json!(flag));
            let new = gtext::parse(&std::fs::read_to_string(&geom).unwrap()).unwrap();
            for (k, (area, authored)) in [("Box", lock1), ("Box2", lock2)].into_iter().enumerate() {
                let want = flag.unwrap_or(authored != "0");
                assert_eq!(reader::read_area(&hdf, area).unwrap().locked, want);
                let key = new.area(area).unwrap().keys.get("2D Locked");
                let written = if want {
                    Some("-1")
                } else {
                    (authored == "0").then_some("0")
                };
                assert_eq!(key.map(String::as_str), written, "{area} {flag:?}");
                assert_eq!(m["areas"][k]["locked"], want);
            }
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// A cold build (no source HDF) says what applies to the run: stored seeds do
/// not need refinement regions, generated ones do, and the layers that the
/// project's `.rasmap` lists are named. With a source HDF there is no warning.
#[test]
fn cold_build_warnings_are_specific_to_the_run() {
    let dir = tmp("cold");
    let g = project(&dir);
    let text = G.replace(
        "Storage Area 2D Points= 0 \r\n",
        "Storage Area 2D Points= 4 \r\n            210.             10.            230.             10.\r\n            210.             30.            230.             30.\r\n",
    );
    std::fs::write(&g, text).unwrap();
    let run = |name: &str, seeds: SeedSource| -> Vec<String> {
        let hdf = dir.join(format!("{name}.hdf"));
        let mut req = MeshRequest::new(&g, Output::HdfOnly { hdf });
        req.seeds = seeds;
        let m = pipeline::run(&req).unwrap();
        serde_json::from_value(m["warnings"].clone()).unwrap()
    };
    let one = |warnings: &[String], what: &str| -> String {
        let found: Vec<_> = warnings.iter().filter(|w| w.contains(what)).collect();
        assert_eq!(found.len(), 1, "{what}: {warnings:?}");
        found[0].clone()
    };
    let stored = run("stored", SeedSource::Stored);
    let w = one(&stored, "area \"Box\": no source geometry HDF");
    assert!(w.contains("does not depend on refinement regions"), "{w}");
    assert!(!w.contains("can differ"), "{w}");
    let w = one(&stored, "standalone geometry HDF: no land cover");
    assert!(
        w.contains("--land-cover <layer>") && !w.contains(".rasmap"),
        "{w}"
    );
    let generated = run("generated", SeedSource::Generated);
    let w = one(&generated, "area \"Box\": no source geometry HDF");
    assert!(
        w.contains("can differ") && w.contains("--seeds stored"),
        "{w}"
    );

    let rasmap = g.with_extension("rasmap");
    std::fs::write(
        &rasmap,
        r#"<RASMapper><MapLayers><Layer Name="NLCD" Type="LandCoverLayer" Filename=".\lc.hdf" />
        <Layer Name="Infiltration" Type="LandCoverLayer" /></MapLayers></RASMapper>"#,
    )
    .unwrap();
    let w = one(&run("layers", SeedSource::Stored), "no land cover");
    assert!(w.contains("Syn.rasmap lists NLCD, Infiltration"), "{w}");
    // UTF-8 as XML has it, and Latin-1 bytes, which are not UTF-8.
    let accented = r#"<RASMapper><Layer Name="Végétation" Type="LandCoverLayer" /></RASMapper>"#;
    for (name, bytes) in [
        ("utf8", accented.as_bytes().to_vec()),
        ("latin1", pipeline::text::encode(accented)),
    ] {
        std::fs::write(&rasmap, bytes).unwrap();
        let w = one(&run(name, SeedSource::Stored), "no land cover");
        assert!(w.contains("Syn.rasmap lists Végétation."), "{name}: {w}");
    }
    std::fs::write(&rasmap, "<RASMapper></RASMapper>").unwrap();
    let w = one(&run("none", SeedSource::Stored), "no land cover");
    assert!(w.contains("Syn.rasmap lists no such layer"), "{w}");
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn hec702_standalone_hdf_only_and_data_date_alignment() {
    use ras_commander_fast_mesh::export::{TARGET_FILE_VERSION, TARGET_FILE_VERSION_702};
    use ras_commander_fast_mesh::pipeline::Profile;

    let dir = tmp("hec702-coldchain");
    // Single-area geometry with stored seeds + PointsPerimeterTime
    let g_dir = dir.join("proj");
    std::fs::create_dir_all(&g_dir).unwrap();
    std::fs::write(
        g_dir.join("Syn.prj"),
        "Proj Title=Syn\r\nGeom File=g01\r\nEnglish Units\r\n",
    )
    .unwrap();
    let g_text = "Geom Title=synthetic\r\nProgram Version=6.30\r\nStorage Area=Box,50,30\r\nStorage Area Surface Line= 5 \r\n              0.              0.\r\n              0.             60.\r\n            100.             60.\r\n            100.              0.\r\n              0.              0.\r\nStorage Area Type= 0 \r\nStorage Area Is2D=-1\r\nStorage Area Point Generation Data=,,10,10\r\nStorage Area 2D Points= 4 \r\n             25.             15.             75.             15.\r\n             25.             45.             75.             45.\r\nStorage Area 2D PointsPerimeterTime=26Dec2019 14:42:44\r\nStorage Area Mannings=0.05\r\n2D Cell Volume Filter Tolerance=0.01\r\n2D Composite LC=0\r\n\r\n";
    let g = g_dir.join("Syn.g01");
    std::fs::write(&g, g_text).unwrap();

    // 1. Standalone mesh-only (--out-hdf without --out-geom) with hec702-exact + stored seeds:
    //    - File Version = HEC-RAS 7.0.2 October 2026
    //    - Data Date defaults to .g## PointsPerimeterTime ("26Dec2019 14:42:44")
    //    - No .g## output written; manifest outputs.geometry_text is null
    //    - Attributes.Shift dx/dy uses negative quiet NaN (0xFFC0_0000)
    let out_hdf = dir.join("Box.mesh.hdf");
    let out_manifest = dir.join("Box.mesh.json");
    let mut req = MeshRequest::new(
        &g,
        Output::HdfOnly {
            hdf: out_hdf.clone(),
        },
    );
    req.profile = Some(Profile::Hec702Exact);
    req.seeds = SeedSource::Stored;
    req.manifest = Some(out_manifest.clone());
    let m = pipeline::run(&req).unwrap();
    assert_eq!(m["profile"], "hec702-exact");
    assert_eq!(m["official_equivalent"], true);
    assert!(m["outputs"]["geometry_text"].is_null());
    assert!(out_hdf.is_file());
    assert!(out_manifest.is_file());
    let area = reader::read_area(&out_hdf, "Box").unwrap();
    assert_eq!(area.file_version, TARGET_FILE_VERSION_702);
    assert_eq!(area.data_date, "26Dec2019 14:42:44");
    assert!(!area.locked);
    // The reader surfaces the stored NaN sentinel as unset; the exact
    // 0xFFC0_0000 bits are pinned by export::tests::hec_f32_nan_matches_dotnet_negative_qnan.
    assert_eq!(area.attributes.shift_dx, None);
    assert_eq!(area.attributes.shift_dy, None);
    assert_eq!(
        m["areas"][0]["data_date"]["source_points_perimeter_time"],
        "26Dec2019 14:42:44"
    );
    assert_eq!(
        m["areas"][0]["data_date"]["hdf_data_date"],
        "26Dec2019 14:42:44"
    );
    assert_eq!(m["areas"][0]["data_date"]["mismatch"], false);

    // 1b. HDF-only with an explicit date: the manifest flags the mismatch
    // against the source PointsPerimeterTime and the source .g## is untouched.
    let out_hdf_x = dir.join("BoxX.mesh.hdf");
    let mut req_x = MeshRequest::new(
        &g,
        Output::HdfOnly {
            hdf: out_hdf_x.clone(),
        },
    );
    req_x.profile = Some(Profile::Hec702Exact);
    req_x.seeds = SeedSource::Stored;
    req_x.data_date = Some("07Dec2026 15:00:00".into());
    let m_x = pipeline::run(&req_x).unwrap();
    assert_eq!(
        m_x["areas"][0]["data_date"]["source_points_perimeter_time"],
        "26Dec2019 14:42:44"
    );
    assert_eq!(
        m_x["areas"][0]["data_date"]["hdf_data_date"],
        "07Dec2026 15:00:00"
    );
    assert_eq!(m_x["areas"][0]["data_date"]["mismatch"], true);
    let src_parsed = gtext::parse(&std::fs::read_to_string(&g).unwrap()).unwrap();
    assert_eq!(
        src_parsed.areas[0]
            .keys
            .get("Storage Area 2D PointsPerimeterTime")
            .map(|s| s.trim()),
        Some("26Dec2019 14:42:44"),
        "HDF-only output must not modify the source geometry text"
    );

    // 1c. --hdf replace cannot produce HDF-only output (not standalone).
    let mut req_replace = MeshRequest::new(
        &g,
        Output::HdfOnly {
            hdf: dir.join("BoxR.mesh.hdf"),
        },
    );
    req_replace.profile = Some(Profile::Hec702Exact);
    req_replace.seeds = SeedSource::Stored;
    req_replace.hdf_mode = HdfMode::Replace;
    let err = pipeline::run(&req_replace).unwrap_err();
    assert!(
        err.to_string().contains("--hdf replace"),
        "unexpected error: {err}"
    );

    // 2. Reading back the 7.0.2 HDF as --source-hdf under an exact profile succeeds.
    let out_hdf2 = dir.join("Box2.mesh.hdf");
    let mut req_src = MeshRequest::new(
        &g,
        Output::HdfOnly {
            hdf: out_hdf2.clone(),
        },
    );
    req_src.profile = Some(Profile::Hec702Exact);
    req_src.seeds = SeedSource::Stored;
    req_src.source_hdf = Some(out_hdf.clone());
    let m_src = pipeline::run(&req_src).unwrap();
    assert_eq!(m_src["official_equivalent"], true);

    // 3. Generated seeds + explicit --data-date updates both .g## PointsPerimeterTime and HDF Data Date.
    let gen_geom = dir.join("Gen.g01");
    let gen_hdf = dir.join("Gen.g01.hdf");
    let mut req_gen = MeshRequest::new(
        &g,
        Output::Paths {
            geom: gen_geom.clone(),
            hdf: gen_hdf.clone(),
        },
    );
    req_gen.profile = Some(Profile::Hec702Exact);
    req_gen.seeds = SeedSource::Generated;
    req_gen.data_date = Some("07Dec2026 15:00:00".into());
    let _ = pipeline::run(&req_gen).unwrap();
    let gen_area = reader::read_area(&gen_hdf, "Box").unwrap();
    assert_eq!(gen_area.file_version, TARGET_FILE_VERSION_702);
    assert_eq!(gen_area.data_date, "07Dec2026 15:00:00");
    let gen_parsed = gtext::parse(&std::fs::read_to_string(&gen_geom).unwrap()).unwrap();
    assert_eq!(
        gen_parsed.areas[0]
            .keys
            .get("Storage Area 2D PointsPerimeterTime")
            .map(|s| s.trim()),
        Some("07Dec2026 15:00:00")
    );

    // 4. hec701-exact remains intact and writes HEC-RAS 7.0.1 June 2026.
    let out_701 = dir.join("Box701.mesh.hdf");
    let mut req_701 = MeshRequest::new(
        &g,
        Output::HdfOnly {
            hdf: out_701.clone(),
        },
    );
    req_701.profile = Some(Profile::Hec701Exact);
    req_701.seeds = SeedSource::Stored;
    let _ = pipeline::run(&req_701).unwrap();
    let area_701 = reader::read_area(&out_701, "Box").unwrap();
    assert_eq!(area_701.file_version, TARGET_FILE_VERSION);
}
