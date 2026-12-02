//! Conformance against HEC-RAS-written reference fixtures.
//!
//! Fixtures are retained outside the repository. Set `FAST_MESH_REFERENCE_DIR`
//! to a directory of `*.json` files produced by `tools/export_reference_fixture.py`;
//! without it this test reports a skip and passes.

use ras_commander_fast_mesh::conformance::{self, Outcome};
use ras_commander_fast_mesh::fixture::ReferenceFixture;
use ras_commander_fast_mesh::validate::{self, ValidationOptions};

#[test]
fn reference_fixtures_conform() {
    let Ok(dir) = std::env::var("FAST_MESH_REFERENCE_DIR") else {
        eprintln!("skipped: FAST_MESH_REFERENCE_DIR not set");
        return;
    };
    let mut paths: Vec<_> = std::fs::read_dir(&dir)
        .expect("read FAST_MESH_REFERENCE_DIR")
        .filter_map(|e| e.ok().map(|e| e.path()))
        .filter(|p| p.extension().is_some_and(|x| x == "json"))
        .collect();
    paths.sort();
    assert!(!paths.is_empty(), "no fixtures in {dir}");
    for path in paths {
        let fx = ReferenceFixture::from_json(&std::fs::read_to_string(&path).unwrap())
            .unwrap_or_else(|e| panic!("{}: {e}", path.display()));
        let mut results = conformance::check_derivation(&fx).unwrap();
        results.push(conformance::check_rebuild(&fx).unwrap());
        for r in &results {
            assert!(
                !matches!(r.outcome, Outcome::Mismatch { .. }),
                "{}: {r}",
                path.display()
            );
        }
        let topo = fx.topology_with_hec_faces().unwrap();
        let report = validate::validate(&topo, &ValidationOptions::default());
        assert_eq!(
            report.error_count(),
            0,
            "{}: {:?}",
            path.display(),
            report.findings
        );
        eprintln!("ok: {}", path.display());
    }
}
