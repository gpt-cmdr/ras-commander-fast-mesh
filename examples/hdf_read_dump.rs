//! Dump everything fast-mesh reads from geometry HDF files, one SHA-256 per item,
//! so two builds of the reader can be compared value for value.
//!
//! ```text
//! cargo run --release --features hdf --example hdf_read_dump -- LIST OUT.tsv [FULL_DIR]
//! ```
//!
//! `LIST` holds one HDF path per line. Each output row is
//! `path <TAB> item <TAB> sha256 <TAB> length`, where the hashed text is the Rust
//! `Debug` form of what the reader returned (floats print in shortest round-trip
//! form, so equal text means equal values) or `ERR` for a refusal. With
//! `FULL_DIR`, the text of every item is also written there for diffing.

use ras_commander_fast_mesh::export::reader;
use sha2::{Digest, Sha256};
use std::fmt::Write as _;
use std::io::Write as _;
use std::path::Path;

const FEATURES: [(&str, &str); 3] = [
    ("Geometry/2D Flow Area Break Lines", "Polyline"),
    ("Geometry/2D Flow Area Refinement Regions", "Polygon"),
    ("Geometry/Structures", "Centerline"),
];

fn item<T: std::fmt::Debug, E: std::fmt::Display>(r: Result<T, E>) -> (String, String) {
    match r {
        Ok(v) => (format!("{v:?}"), String::new()),
        Err(e) => ("ERR".to_string(), e.to_string()),
    }
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let (list, out) = (&args[0], &args[1]);
    let full = args.get(2).map(Path::new);
    if let Some(d) = full {
        std::fs::create_dir_all(d).unwrap();
    }
    let mut o = std::fs::File::create(out).unwrap();
    let mut n = 0usize;
    for line in std::fs::read_to_string(list).unwrap().lines() {
        let path = line.trim();
        if path.is_empty() {
            continue;
        }
        let p = Path::new(path);
        let mut items: Vec<(String, (String, String))> = Vec::new();
        let names = reader::area_names(p);
        items.push(("area_names".into(), item(names.clone())));
        for name in names.unwrap_or_default() {
            items.push((format!("area:{name}"), item(reader::read_area(p, &name))));
        }
        items.push(("projection".into(), item(reader::read_projection(p))));
        items.push(("units_system".into(), item(reader::read_units_system(p))));
        items.push(("shared_tables".into(), item(reader::read_shared_tables(p))));
        for (g, k) in FEATURES {
            items.push((
                format!("features:{k}"),
                item(reader::read_features(p, g, k)),
            ));
        }
        for (key, (text, err)) in &items {
            let h = Sha256::digest(text.as_bytes());
            let mut hex = String::new();
            for b in h {
                let _ = write!(hex, "{b:02x}");
            }
            writeln!(o, "{path}\t{key}\t{hex}\t{}\t{err}", text.len()).unwrap();
            if let Some(d) = full {
                let f = format!("{n:05}-{}.txt", key.replace([':', '/', '\\', ' '], "_"));
                std::fs::write(d.join(f), format!("{path}\n{text}\n{err}\n")).unwrap();
            }
        }
        n += 1;
    }
    eprintln!("{n} files");
}
