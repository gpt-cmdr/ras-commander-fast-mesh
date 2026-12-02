//! RAS2025 parity regression for the `face_centric` mesher.
//!
//! The expected per-case metrics are committed in
//! `examples/face_centric/ras2025/parity_expected.json`; the RAS2025 reference
//! meshes are retained outside the repository. Set `FAST_MESH_RAS2025_DIR` to
//! the reference root (the folder holding `conceptual/` and `isolation/`, see
//! `docs/face-centric.md`); without it this test reports a skip and passes.
//!
//! Every metric is a fraction of reference elements matched within a
//! tolerance (see `face_centric::compare`). A case fails when a fraction drops
//! more than `tolerance` below its pinned value or the cell-count difference
//! to the reference grows. Improvements are reported; re-pin them with
//! `FAST_MESH_PARITY_BLESS=1`, which rewrites the JSON from the current build.

use ras_commander_fast_mesh::face_centric::{self, compare, input::FaceCentricInput};
use ras_commander_fast_mesh::fixture::ReferenceFixture;
use serde_json::{Value, json};
use std::path::{Path, PathBuf};

const EXPECTED: &str = "examples/face_centric/ras2025/parity_expected.json";
const METRICS: [(&str, f64); 5] = [
    ("facepoints_exact", 1e-6),
    ("facepoints_1pct", 0.01),
    ("facepoints_10pct", 0.1),
    ("faces_10pct", 0.1),
    ("centers_10pct", 0.1),
];

fn metric_value(c: &compare::Comparison, name: &str, tol: f64) -> f64 {
    let p = c
        .parity
        .iter()
        .find(|p| p.tol_rel == tol)
        .unwrap_or_else(|| panic!("no parity row at tolerance {tol}"));
    match name {
        "faces_10pct" => p.faces,
        "centers_10pct" => p.centers,
        _ => p.facepoints,
    }
}

/// Resolve `repo:<path>` against the repository and other paths against the
/// reference root.
fn resolve(root: &Path, s: &str) -> PathBuf {
    match s.strip_prefix("repo:") {
        Some(p) => Path::new(env!("CARGO_MANIFEST_DIR")).join(p),
        None => root.join(s),
    }
}

/// The single fixture JSON inside a reference's `fixture` folder.
fn fixture_json(dir: &Path) -> PathBuf {
    let mut v: Vec<PathBuf> = std::fs::read_dir(dir)
        .unwrap_or_else(|e| panic!("{}: {e}", dir.display()))
        .filter_map(|e| e.ok().map(|e| e.path()))
        .filter(|p| p.extension().is_some_and(|x| x == "json"))
        .collect();
    v.sort();
    assert_eq!(v.len(), 1, "{}: expected one fixture JSON", dir.display());
    v.remove(0)
}

fn measure(root: &Path, case: &Value) -> (Value, String) {
    let name = case["name"].as_str().expect("case name");
    let input = resolve(root, case["input"].as_str().expect("input"));
    let text = std::fs::read_to_string(&input).unwrap_or_else(|e| panic!("{name}: {e}"));
    let mut spec = FaceCentricInput::from_json(&text).unwrap_or_else(|e| panic!("{name}: {e}"));
    if let Some(r) = case["recipe"].as_str() {
        spec.options.recipe = r.to_string();
    }
    let mesh = face_centric::generate(&spec).unwrap_or_else(|e| panic!("{name}: {e}"));
    let fx_path = fixture_json(&resolve(
        root,
        case["reference"].as_str().expect("reference"),
    ));
    let fx = ReferenceFixture::from_json(&std::fs::read_to_string(&fx_path).unwrap())
        .unwrap_or_else(|e| panic!("{name}: {e}"));
    let topo = fx.topology_with_hec_faces().expect("reference topology");
    let c = compare::compare(&mesh.topology, &mesh.cell_region, &topo);
    let mut m = serde_json::Map::new();
    m.insert("cells".into(), json!(c.ours.cells));
    m.insert("reference_cells".into(), json!(c.reference.cells));
    let mut row = format!(
        "{name:<24} cells {:>5}/{:<5}",
        c.ours.cells, c.reference.cells
    );
    for (k, tol) in METRICS {
        let v = metric_value(&c, k, tol);
        // Rounded so the pinned file is stable to read and diff.
        m.insert(k.into(), json!((v * 1e6).round() / 1e6));
        row.push_str(&format!(" {k} {:>5.1}", 100.0 * v));
    }
    (Value::Object(m), row)
}

#[test]
fn ras2025_parity_does_not_regress() {
    let Ok(root) = std::env::var("FAST_MESH_RAS2025_DIR") else {
        eprintln!("skipped: FAST_MESH_RAS2025_DIR not set");
        return;
    };
    let root = PathBuf::from(root);
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join(EXPECTED);
    let mut doc: Value = serde_json::from_str(&std::fs::read_to_string(&path).unwrap()).unwrap();
    assert_eq!(doc["schema"], "face-centric-parity/v0");
    let tolerance = doc["tolerance"].as_f64().expect("tolerance");
    let filter = std::env::var("FAST_MESH_PARITY_FILTER").unwrap_or_default();
    let bless = std::env::var("FAST_MESH_PARITY_BLESS").is_ok();
    let mut failures = Vec::new();
    let mut improved = Vec::new();
    let cases = doc["cases"].as_array_mut().expect("cases");
    for case in cases.iter_mut() {
        let name = case["name"].as_str().unwrap().to_string();
        if !filter.is_empty() && !name.contains(&filter) {
            continue;
        }
        let (got, row) = measure(&root, case);
        eprintln!("{row}");
        if bless {
            case["expected"] = got;
            continue;
        }
        let want = &case["expected"];
        let gap = |v: &Value| {
            (v["cells"].as_i64().unwrap() - v["reference_cells"].as_i64().unwrap()).abs()
        };
        if gap(&got) > gap(want) {
            failures.push(format!(
                "{name}: cells {} vs reference {} (pinned {})",
                got["cells"], got["reference_cells"], want["cells"]
            ));
        }
        for (k, _) in METRICS {
            let (g, w) = (got[k].as_f64().unwrap(), want[k].as_f64().unwrap());
            if g < w - tolerance {
                failures.push(format!("{name}: {k} {g:.4} < pinned {w:.4}"));
            } else if g > w + tolerance {
                improved.push(format!("{name}: {k} {g:.4} > pinned {w:.4}"));
            }
        }
    }
    if bless {
        let text = serde_json::to_string_pretty(&doc).unwrap() + "\n";
        std::fs::write(&path, text).unwrap();
        eprintln!("blessed {}", path.display());
        return;
    }
    for i in &improved {
        eprintln!("improved (re-pin with FAST_MESH_PARITY_BLESS=1): {i}");
    }
    assert!(
        failures.is_empty(),
        "parity regressions:\n{}",
        failures.join("\n")
    );
}

/// Part B of reading RAS2025 directly: every parity reference was built from
/// a native RAS2025 project (`<reference>/../<name>.ras`). Its conceptual mesh,
/// read straight from the project (`face_centric::ras2025_project`), must mesh
/// at least as close to the reference as the best pinned JSON case on that
/// reference (the project carries the recipe RAS2025 used, so it matches the
/// `default_recipe_` or `raw_` case, never the plain cross-recipe one).
#[cfg(feature = "hdf5")]
#[test]
fn ras2025_projects_reproduce_their_references() {
    use ras_commander_fast_mesh::face_centric::ras2025_project;
    let Ok(root) = std::env::var("FAST_MESH_RAS2025_DIR") else {
        eprintln!("skipped: FAST_MESH_RAS2025_DIR not set");
        return;
    };
    let root = PathBuf::from(root);
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join(EXPECTED);
    let doc: Value = serde_json::from_str(&std::fs::read_to_string(&path).unwrap()).unwrap();
    let tolerance = doc["tolerance"].as_f64().unwrap();
    let filter = std::env::var("FAST_MESH_PARITY_FILTER").unwrap_or_default();
    // Best pinned value of each metric over the cases sharing a reference.
    let mut best: std::collections::BTreeMap<String, (Vec<String>, Value)> = Default::default();
    for case in doc["cases"].as_array().unwrap() {
        let r = case["reference"].as_str().unwrap().to_string();
        let e = &case["expected"];
        let entry = best.entry(r).or_insert_with(|| (Vec::new(), e.clone()));
        entry.0.push(case["name"].as_str().unwrap().to_string());
        for (k, _) in METRICS {
            if e[k].as_f64() > entry.1[k].as_f64() {
                entry.1[k] = e[k].clone();
            }
        }
    }
    let (mut failures, mut checked, mut exact) = (Vec::new(), 0usize, 0usize);
    for (reference, (names, want)) in &best {
        if !filter.is_empty() && !names.iter().any(|n| n.contains(&filter)) {
            continue;
        }
        let fixture_dir = resolve(&root, reference);
        let project_dir = fixture_dir.parent().expect("reference folder");
        let mut projects: Vec<PathBuf> = std::fs::read_dir(project_dir)
            .unwrap()
            .filter_map(|e| e.ok().map(|e| e.path()))
            .filter(|p| p.extension().is_some_and(|x| x == "ras"))
            .collect();
        projects.sort();
        let Some(project) = projects.first() else {
            failures.push(format!(
                "{reference}: no RAS2025 project next to the reference"
            ));
            continue;
        };
        let read =
            ras2025_project::read(project).unwrap_or_else(|e| panic!("{}: {e}", project.display()));
        let mesh = face_centric::generate(&read.input)
            .unwrap_or_else(|e| panic!("{}: {e}", project.display()));
        let fx = ReferenceFixture::from_json(
            &std::fs::read_to_string(fixture_json(&fixture_dir)).unwrap(),
        )
        .unwrap();
        let topo = fx.topology_with_hec_faces().expect("reference topology");
        let c = compare::compare(&mesh.topology, &mesh.cell_region, &topo);
        let mut row = format!(
            "{:<34} cells {:>5}/{:<5}",
            names[0], c.ours.cells, c.reference.cells
        );
        let mut all_exact = true;
        for (k, tol) in METRICS {
            let g = metric_value(&c, k, tol);
            row.push_str(&format!(" {k} {:>5.1}", 100.0 * g));
            let w = want[k].as_f64().unwrap();
            if g < w - tolerance {
                failures.push(format!(
                    "{reference} ({}): {k} {g:.4} < best pinned {w:.4}",
                    names.join(", ")
                ));
            }
            if k == "facepoints_exact" && g < 1.0 {
                all_exact = false;
            }
        }
        eprintln!("{row}");
        checked += 1;
        exact += usize::from(all_exact);
    }
    eprintln!("{checked} RAS2025 projects read; facepoints bit-exact on {exact}");
    assert!(
        failures.is_empty(),
        "RAS2025 project regressions:\n{}",
        failures.join("\n")
    );
}
