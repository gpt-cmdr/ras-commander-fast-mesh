//! Check the HDF reader against reference fixtures: every mesh table and stored
//! mesher input a fixture recorded must equal, value for value, what
//! [`reader::read_area`] reads from the fixture's source HDF.
//!
//! ```text
//! cargo run --release --features hdf --example hdf_fixture_check -- FIXTURES.txt HDFS.txt
//! ```
//!
//! `FIXTURES.txt` lists fixture JSON files; `HDFS.txt` lists candidate HDF files.
//! A fixture's source is the candidate whose SHA-256 is the fixture's
//! `provenance.source_sha256` (candidates are hashed only when their file name
//! matches `provenance.source_file`). Prints one line per fixture and exits
//! non-zero on any difference.

use ras_commander_fast_mesh::export::reader;
use ras_commander_fast_mesh::fixture::ReferenceFixture;
use sha2::{Digest, Sha256};
use std::collections::HashMap;
use std::path::{Path, PathBuf};

fn sha256(p: &Path) -> String {
    let bytes = std::fs::read(p).unwrap();
    Sha256::digest(&bytes)
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect()
}

/// Exact comparison through the shortest round-trip `Debug` text (NaN equals NaN).
fn same<T: std::fmt::Debug>(a: &T, b: &T) -> bool {
    format!("{a:?}") == format!("{b:?}")
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let lines = |p: &str| -> Vec<PathBuf> {
        std::fs::read_to_string(p)
            .unwrap()
            .lines()
            .map(str::trim)
            .filter(|l| !l.is_empty())
            .map(PathBuf::from)
            .collect()
    };
    let fixtures = lines(&args[0]);
    let candidates = lines(&args[1]);
    let mut hashes: HashMap<PathBuf, String> = HashMap::new();
    let (mut checked, mut failed, mut unmatched) = (0, 0, 0);
    for fx_path in fixtures {
        let fx = match ReferenceFixture::from_json(&std::fs::read_to_string(&fx_path).unwrap()) {
            Ok(f) => f,
            Err(e) => {
                println!("SKIP {} (not a fixture: {e})", fx_path.display());
                continue;
            }
        };
        let pv = &fx.provenance;
        let src = candidates.iter().find(|c| {
            c.file_name().and_then(|n| n.to_str()) == Some(pv.source_file.as_str())
                && *hashes.entry((*c).clone()).or_insert_with(|| sha256(c)) == pv.source_sha256
        });
        let Some(src) = src else {
            unmatched += 1;
            println!(
                "NOSOURCE {} ({} {})",
                fx_path.display(),
                pv.source_file,
                pv.source_sha256
            );
            continue;
        };
        let r = reader::read_area(src, &pv.area).unwrap_or_else(|e| panic!("{e}"));
        let got = r.to_fixture(&pv.source_file, &pv.source_sha256);
        let mut bad = Vec::new();
        macro_rules! cmp {
            ($($f:ident),*) => {$(
                if !same(&got.$f, &fx.$f) { bad.push(stringify!($f)); }
            )*};
        }
        cmp!(
            cell_count,
            facepoints_coordinate,
            cells_center_coordinate,
            cells_facepoint_indexes,
            cells_face_and_orientation_info,
            cells_face_and_orientation_values,
            faces_facepoint_indexes,
            faces_cell_indexes,
            faces_normal_unit_vector_and_length,
            faces_perimeter_info,
            faces_perimeter_values,
            facepoints_is_perimeter,
            facepoints_cell_info,
            facepoints_cell_index_values,
            facepoints_face_and_orientation_info,
            facepoints_face_and_orientation_values
        );
        let mut inputs = 0;
        if let (Some(a), Some(b)) = (&got.inputs, &fx.inputs) {
            inputs = 1;
            if !same(&a.seed_points, &b.seed_points) {
                bad.push("inputs.seed_points");
            }
            if !same(&a.perimeter, &b.perimeter) {
                bad.push("inputs.perimeter");
            }
            if !b.polygon_points.is_empty() && !same(&a.polygon_points, &b.polygon_points) {
                bad.push("inputs.polygon_points");
            }
            if !same(&a.attributes, &b.attributes) {
                bad.push("inputs.attributes");
            }
        }
        if pv.file_version != got.provenance.file_version {
            bad.push("provenance.file_version");
        }
        if pv.units_system != got.provenance.units_system {
            bad.push("provenance.units_system");
        }
        checked += 1;
        if bad.is_empty() {
            println!(
                "OK {} [{} / {}] {} cells, inputs={inputs}",
                fx_path.display(),
                src.display(),
                pv.area,
                fx.cell_count
            );
        } else {
            failed += 1;
            println!("DIFF {} [{}]: {bad:?}", fx_path.display(), src.display());
        }
    }
    println!("checked {checked}, differing {failed}, without a source on disk {unmatched}");
    if failed > 0 {
        std::process::exit(1);
    }
}
