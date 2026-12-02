//! `legacy_701` generation against HEC-RAS-written reference fixtures.
//!
//! Fixtures are retained outside the repository. Set `FAST_MESH_REFERENCE_DIR`
//! to a directory of `*.json` files from `tools/export_reference_fixture.py`
//! (subdirectories are searched too); without it this test reports a skip and
//! passes. The directory must contain at least one fixture; v1 fixtures (no
//! mesher inputs) are skipped individually and reported.
//!
//! Asserted (measured on the 2026-11-21 corpora, see `docs/legacy-mesher.md`):
//! the generated mesh validates, has one cell per seed and no cell above 8
//! sides; at least 98% of HEC-RAS's cells are reproduced exactly from the
//! stored seeds, and the adjacencies differ in at most 0.5% of the cells. When
//! the seed generator reproduces every stored seed, the mesh built from the
//! generated seeds matches at least 95% of HEC-RAS's cells exactly.

use ras_commander_fast_mesh::fixture::ReferenceFixture;
use ras_commander_fast_mesh::legacy::compare::{self, CompareOptions, SeedMode};
use std::path::{Path, PathBuf};

fn fixtures(dir: &Path, out: &mut Vec<PathBuf>) {
    let Ok(entries) = std::fs::read_dir(dir) else {
        return;
    };
    for e in entries.filter_map(Result::ok) {
        let p = e.path();
        if p.is_dir() {
            fixtures(&p, out);
        } else if p.extension().is_some_and(|x| x == "json") {
            out.push(p);
        }
    }
}

#[test]
fn legacy_matches_reference_topology() {
    let Ok(dir) = std::env::var("FAST_MESH_REFERENCE_DIR") else {
        eprintln!("skipped: FAST_MESH_REFERENCE_DIR not set");
        return;
    };
    let mut paths = Vec::new();
    fixtures(Path::new(&dir), &mut paths);
    paths.sort();
    let total = paths.len();
    let mut checked = 0;
    for path in paths {
        let fx = ReferenceFixture::from_json(&std::fs::read_to_string(&path).unwrap())
            .unwrap_or_else(|e| panic!("{}: {e}", path.display()));
        if fx.inputs.is_none() {
            eprintln!("skipped (v1, no inputs): {}", path.display());
            continue;
        }
        let (mut c, _) = compare::compare_fixture(&fx, &CompareOptions::default())
            .unwrap_or_else(|e| panic!("{}: {e}", path.display()));
        // A mesh RAS Mapper built with its region layer loaded also enforces
        // region boundaries (`GeomMesh.generate(refinement_region_constraints=
        // True)`); such an area must be exact under that line set instead.
        if c.cells_exact != c.cells.1 && !fx.inputs.as_ref().unwrap().refinement_regions.is_empty()
        {
            let opts = CompareOptions {
                enforce_region_boundaries: true,
                ..Default::default()
            };
            let (r, _) = compare::compare_fixture(&fx, &opts)
                .unwrap_or_else(|e| panic!("{}: {e}", path.display()));
            if r.cells_exact == r.cells.1 {
                eprintln!("exact with region boundaries enforced: {}", path.display());
                c = r;
            }
        }
        let show = |c: &compare::Comparison| format!("{}:\n{c}", path.display());
        assert_eq!(c.validation_errors, 0, "{}", show(&c));
        assert_eq!(c.cells.0, c.cells.1, "{}", show(&c));
        assert!(c.max_sides.0 <= 8, "{}", show(&c));
        // Since legacy_701 v3 every reference area is exact from stored seeds.
        // Fixtures before schema v4 lack the structure centerlines HEC-RAS
        // enforces, so they keep the earlier tolerance.
        let v4 = fx
            .schema
            .rsplit("/v")
            .next()
            .and_then(|v| v.parse::<u32>().ok())
            .is_some_and(|v| v >= 4);
        let cells = c.cells.1 as f64;
        if v4 {
            assert_eq!(c.cells_exact, c.cells.1, "{}", show(&c));
            assert_eq!(
                c.adjacency_hec_only + c.adjacency_ours_only,
                0,
                "{}",
                show(&c)
            );
        } else {
            assert!(c.cells_exact as f64 >= 0.98 * cells, "{}", show(&c));
            assert!(
                (c.adjacency_hec_only + c.adjacency_ours_only) as f64 <= 0.005 * cells,
                "{}",
                show(&c)
            );
        }
        if let Some(sc) = &c.seed_comparison
            && sc.stored > 0
            && sc.stored_matched == sc.stored
            && sc.generated == sc.stored
        {
            let opts = CompareOptions {
                seed_mode: SeedMode::Generated,
                ..Default::default()
            };
            let (g, _) = compare::compare_fixture(&fx, &opts)
                .unwrap_or_else(|e| panic!("{}: {e}", path.display()));
            assert_eq!(g.validation_errors, 0, "{}", show(&g));
            assert!(
                g.cells_exact as f64 >= 0.95 * sc.stored as f64,
                "{}",
                show(&g)
            );
        }
        eprintln!(
            "ok: {} cells exact {}/{}",
            path.display(),
            c.cells_exact,
            c.cells.1
        );
        checked += 1;
    }
    eprintln!("legacy fixtures checked: {checked}");
    // A configured directory without fixtures is a misconfigured job. A
    // directory of v1 fixtures only is the documented conformance-only corpus
    // (docs/ras701-corpus.md), so it is reported, not failed.
    assert!(total > 0, "FAST_MESH_REFERENCE_DIR={dir} has no fixtures");
    if checked == 0 {
        eprintln!("legacy check skipped: {dir} has only v1 fixtures (no mesher inputs)");
    }
}

/// HEC-RAS accepted every reference mesh, so the replay of its face
/// construction and perimeter checks (`legacy::cell_faces`) must accept them too.
#[test]
fn hec_face_replay_accepts_every_reference() {
    let Ok(dir) = std::env::var("FAST_MESH_REFERENCE_DIR") else {
        eprintln!("skipped: FAST_MESH_REFERENCE_DIR not set");
        return;
    };
    let mut paths = Vec::new();
    fixtures(Path::new(&dir), &mut paths);
    paths.sort();
    let mut checked = 0;
    for path in paths {
        let fx = ReferenceFixture::from_json(&std::fs::read_to_string(&path).unwrap())
            .unwrap_or_else(|e| panic!("{}: {e}", path.display()));
        if fx.inputs.is_none() {
            continue;
        }
        let mut opts = CompareOptions::default();
        opts.mesher.hec_face_checks = true;
        let (_, mesh) = compare::compare_fixture(&fx, &opts)
            .unwrap_or_else(|e| panic!("{}: {e}", path.display()));
        assert_eq!(
            mesh.stats.hec_face_verdict,
            Some(ras_commander_fast_mesh::legacy::cell_faces::Verdict::Accepted),
            "{}",
            path.display()
        );
        checked += 1;
    }
    eprintln!("HEC face replay accepted: {checked}");
}

/// Areas whose HDF tables are not yet reproduced byte for byte, with the
/// reason (see `docs/legacy-mesher.md`, "Residuals").
const NOT_BYTE_IDENTICAL: &[(&str, &str)] = &[
    // San Gabriel LBSG_503 g04 (corpus copy and original name): 13 / 15. One
    // interior face gets one line point HEC-RAS does not write, so `Faces
    // Perimeter Info` and `Values` differ (docs/line-crossings.md, "Open
    // residual: LBSG_503"). Every cell, facepoint and centre is exact.
    (
        "sg503_g04.g04.hdf",
        "LBSG_503 line point, docs/line-crossings.md",
    ),
    (
        "BLE_LBSG_503.g04.hdf",
        "LBSG_503 line point, docs/line-crossings.md",
    ),
];

/// Since legacy_701 v4 the generated mesh carries HEC-RAS's numbering: every
/// connectivity and coordinate table derived from it equals the fixture's
/// bit for bit, under the arithmetic of the program that built the mesh.
/// `Ras.exe` compiling from text seeds (the 7.0.1 corpus) or RAS Mapper
/// building from its full-precision points (the 6.x files and the RAS Mapper
/// experiments); RAS Mapper's region-ring enforcement is tried when the area
/// has regions.
#[test]
fn legacy_tables_match_reference_byte_for_byte() {
    use ras_commander_fast_mesh::conformance::Outcome;
    use ras_commander_fast_mesh::legacy::TargetHost;
    let Ok(dir) = std::env::var("FAST_MESH_REFERENCE_DIR") else {
        eprintln!("skipped: FAST_MESH_REFERENCE_DIR not set");
        return;
    };
    let mut paths = Vec::new();
    fixtures(Path::new(&dir), &mut paths);
    paths.sort();
    let mut checked = 0;
    for path in paths {
        let fx = ReferenceFixture::from_json(&std::fs::read_to_string(&path).unwrap())
            .unwrap_or_else(|e| panic!("{}: {e}", path.display()));
        let Some(inputs) = fx.inputs.as_ref() else {
            continue;
        };
        if let Some((_, why)) = NOT_BYTE_IDENTICAL
            .iter()
            .find(|(f, _)| fx.provenance.source_file == *f)
        {
            eprintln!("not checked ({why}): {}", path.display());
            continue;
        }
        let regions = [false, true];
        let regions = if inputs.refinement_regions.is_empty() {
            &regions[..1]
        } else {
            &regions[..]
        };
        let mut found = None;
        let mut tried = Vec::new();
        'configs: for (host, seeds) in [
            (TargetHost::RasExe, SeedMode::Stored),
            (TargetHost::RasMapper, SeedMode::Stored),
            (TargetHost::RasMapper, SeedMode::Centers),
        ] {
            for &enforce in regions {
                let mut opts = CompareOptions {
                    seed_mode: seeds,
                    enforce_region_boundaries: enforce,
                    ..Default::default()
                };
                opts.mesher.hec_host = host;
                let (c, _) = compare::compare_fixture(&fx, &opts)
                    .unwrap_or_else(|e| panic!("{}: {e}", path.display()));
                let exact = c
                    .tables
                    .iter()
                    .filter(|t| t.outcome == Outcome::Exact)
                    .count();
                tried.push(format!(
                    "{host:?}/{seeds:?}/regions={enforce}: {exact}/{}",
                    c.tables.len()
                ));
                if !c.tables.is_empty() && exact == c.tables.len() {
                    found = Some(format!("{host:?}/{seeds:?}/regions={enforce}"));
                    break 'configs;
                }
            }
        }
        // Fixtures before schema v4 lack the structure centerlines HEC-RAS
        // enforces (see the topology test above): reported, not required.
        let v4 = fx
            .schema
            .rsplit("/v")
            .next()
            .and_then(|v| v.parse::<u32>().ok())
            .is_some_and(|v| v >= 4);
        let Some(found) = found else {
            assert!(
                !v4,
                "{}: no configuration is byte-identical: {tried:?}",
                path.display()
            );
            eprintln!(
                "not byte-identical (pre-v4 fixture): {} {tried:?}",
                path.display()
            );
            continue;
        };
        eprintln!("byte-identical ({found}): {}", path.display());
        checked += 1;
    }
    eprintln!("byte-identical fixtures: {checked}");
}

/// Qualification runs whose generated seeds are not expected to equal
/// RAS Mapper's, keyed by a fixture path component.
const SEEDS_NOT_REPRODUCED: &[(&str, &str)] = &[(
    "rasexe",
    "carries the single-part line Ras.exe rewrote from text; RAS Mapper generated the      seeds from the HDF's two parts (see the rasmapper fixture)",
)];

/// Runs whose stored seeds include RAS Commander's repairs after RAS Mapper
/// generated them (`GeomMesh.generate`'s `fixes_applied`): midpoints appended
/// at the end, or generated points removed.
const SEED_REPAIRS: &[(&str, usize, usize)] = &[
    // (path component, appended, removed)
    ("sg_c_", 2, 0),
    ("sg_d_", 6, 0),
    ("sg_g_", 0, 4),
    ("sg_h_", 6, 0),
];

/// RAS Mapper 7.0.1's seed generation, point for point and in order, on the
/// seed-generation qualification runs (`GeomMesh.generate` with SA/2D
/// connections, multi-part breaklines and two-part regions). Set `FAST_MESH_SEEDGEN_DIR` to the
/// fixture directory (`inputs-v5-seedgen`, see `docs/legacy-mesher.md`);
/// without it the test reports a skip and passes.
#[test]
fn seed_generation_matches_ras_mapper_in_order() {
    let Ok(dir) = std::env::var("FAST_MESH_SEEDGEN_DIR") else {
        eprintln!("skipped: FAST_MESH_SEEDGEN_DIR not set");
        return;
    };
    let mut paths = Vec::new();
    fixtures(Path::new(&dir), &mut paths);
    paths.sort();
    let mut checked = 0;
    for path in paths {
        let text = path.to_string_lossy();
        if let Some((_, why)) = SEEDS_NOT_REPRODUCED.iter().find(|(k, _)| text.contains(k)) {
            eprintln!("not checked ({why}): {}", path.display());
            continue;
        }
        let fx = ReferenceFixture::from_json(&std::fs::read_to_string(&path).unwrap())
            .unwrap_or_else(|e| panic!("{}: {e}", path.display()));
        let (c, _) = compare::compare_fixture(&fx, &CompareOptions::default())
            .unwrap_or_else(|e| panic!("{}: {e}", path.display()));
        let s = c
            .seed_comparison
            .unwrap_or_else(|| panic!("{}: no seed comparison", path.display()));
        let (appended, removed) = SEED_REPAIRS
            .iter()
            .find(|(k, _, _)| text.contains(k))
            .map_or((0, 0), |&(_, a, r)| (a, r));
        // Every RAS Mapper seed is generated, and nothing else: the stored
        // list is ours with the repair's removals taken out and its midpoints
        // appended. Without removals the order is index for index.
        let ok = s.generated + appended == s.stored + removed
            && s.stored_matched == s.stored - appended
            && s.generated_matched == s.generated - removed
            && (removed > 0 || s.same_index == s.generated);
        assert!(
            ok,
            "{}: generated {} stored {} matched {}/{} same index {} (repair +{appended} -{removed})",
            path.display(),
            s.generated,
            s.stored,
            s.stored_matched,
            s.generated_matched,
            s.same_index
        );
        eprintln!("seeds in order ({}): {}", s.stored, path.display());
        checked += 1;
    }
    assert!(checked > 0, "no qualification fixture in {dir}");
}
