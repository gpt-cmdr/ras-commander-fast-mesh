//! The `mesh` pipeline and `legacy-compare` must build the same `legacy_701`
//! mesh from the same inputs, so the two paths cannot drift.
//!
//! For each reference fixture under `FAST_MESH_REFERENCE_DIR` that carries its
//! `.g##` text blocks (schema v3+), the pipeline meshes the area from that text
//! with stored seeds and the fixture's HDF feature rows (breaklines, refinement
//! regions, structures) as its "source HDF". `legacy-compare` meshes the same
//! fixture with stored seeds. The two topologies must be identical: same cells,
//! same facepoint rings, facepoints within `TOL`. `TOL` allows only for the
//! 16-character text precision of seeds and perimeter, which the pipeline reads
//! from the text and `legacy-compare` from the HDF.
//!
//! `FAST_MESH_PIPELINE_COMPARE_FILTER` (substring of the path) narrows the set;
//! the Muncie fixtures must be among those checked when the directory has them.

use ras_commander_fast_mesh::fixture::ReferenceFixture;
use ras_commander_fast_mesh::gtext::{self, GeometryText};
use ras_commander_fast_mesh::legacy::compare::{self, CompareOptions, SeedMode};
use ras_commander_fast_mesh::pipeline::lines::{Feature, SourceFeatures};
use ras_commander_fast_mesh::pipeline::{self, MeshRequest, Mode, Output, SeedSource, Units};
use std::path::{Path, PathBuf};

const TOL: f64 = 1e-6;

fn fixtures(dir: &Path, out: &mut Vec<PathBuf>) {
    let Ok(rd) = std::fs::read_dir(dir) else {
        return;
    };
    for e in rd.flatten() {
        let p = e.path();
        if p.is_dir() {
            fixtures(&p, out);
        } else if p.extension().is_some_and(|x| x == "json") {
            out.push(p);
        }
    }
}

fn feature(
    index: usize,
    attributes: serde_json::Map<String, serde_json::Value>,
    points: &[[f64; 2]],
    parts: &[[i64; 2]],
) -> Feature {
    Feature {
        index,
        attributes,
        points: points.to_vec(),
        parts: parts.to_vec(),
    }
}

#[test]
fn pipeline_matches_legacy_compare_stored_seeds() {
    let Ok(dir) = std::env::var("FAST_MESH_REFERENCE_DIR") else {
        eprintln!("skipped: FAST_MESH_REFERENCE_DIR not set");
        return;
    };
    let filter = std::env::var("FAST_MESH_PIPELINE_COMPARE_FILTER").unwrap_or_default();
    let mut paths = Vec::new();
    fixtures(Path::new(&dir), &mut paths);
    paths.sort();
    let (mut checked, mut muncie, mut muncie_present) = (0, 0, 0);
    for path in paths {
        let name = path.display().to_string();
        if !name.contains(&filter) {
            continue;
        }
        let Ok(fx) = ReferenceFixture::from_json(&std::fs::read_to_string(&path).unwrap()) else {
            continue;
        };
        let Some(inputs) = &fx.inputs else { continue };
        let Some(gt) = inputs
            .geometry_text
            .as_ref()
            .filter(|t| !t.area_block.is_empty())
        else {
            continue;
        };
        if inputs.polygon_parts.len() > 1 {
            continue;
        }
        // A multi-part HDF breakline has no text form: the pipeline, which
        // builds what HEC-RAS compiles from the .g## text, enforces the text
        // line and warns. `legacy-compare` meshes the HDF row instead.
        if inputs.breaklines.iter().any(|b| b.parts.len() > 1) {
            eprintln!("skipped (multi-part HDF breakline, text has one part): {name}");
            continue;
        }
        let is_muncie = name.contains("Muncie");
        muncie_present += usize::from(is_muncie);
        let (area, bls) = gtext::parse_blocks(&gt.area_block, &gt.breakline_blocks)
            .unwrap_or_else(|e| panic!("{name}: {e}"));
        if area.seeds.len() != inputs.seed_points.len() {
            eprintln!("skipped (text and HDF seed counts differ): {name}");
            continue;
        }
        let g = GeometryText {
            program_version: None,
            areas: vec![area],
            breaklines: bls,
            ..Default::default()
        };
        let bl_attrs = |b: &ras_commander_fast_mesh::fixture::Breakline| {
            let a = &b.attributes;
            let mut m = serde_json::Map::new();
            m.insert("Name".into(), a.name.clone().into());
            for (k, v) in [
                ("Cell Spacing Near", a.cell_spacing_near),
                ("Cell Spacing Far", a.cell_spacing_far),
                ("Near Repeats", a.near_repeats.map(|x| x as f64)),
                ("Protection Radius", a.protection_radius.map(|x| x as f64)),
            ] {
                if let Some(v) = v.and_then(serde_json::Number::from_f64) {
                    m.insert(k.into(), v.into());
                }
            }
            m
        };
        let src = SourceFeatures {
            source: Some(path.clone()),
            unavailable: None,
            not_needed: false,
            skipped: Vec::new(),
            // Schema v5 fixtures carry every breakline of the file
            // (`other_breaklines`), as `Ras.exe` passes them; the source HDF
            // holds them all, in file order.
            breaklines: Some({
                let mut all: Vec<_> = inputs
                    .breaklines
                    .iter()
                    .chain(&inputs.other_breaklines)
                    .collect();
                all.sort_by_key(|b| b.index);
                all.into_iter()
                    .map(|b| feature(b.index, bl_attrs(b), &b.points, &b.parts))
                    .collect()
            }),
            regions: Some(
                inputs
                    .refinement_regions
                    .iter()
                    .map(|r| feature(r.index, r.attributes.clone(), &r.points, &r.parts))
                    .collect(),
            ),
            structures: Some(
                inputs
                    .structures
                    .iter()
                    .map(|s| feature(s.index, s.attributes.clone(), &s.points, &s.parts))
                    .collect(),
            ),
        };
        let mut req = MeshRequest::new(format!("{}.g01", fx.provenance.area), Output::DryRun);
        req.mode = Mode::Legacy701;
        req.seeds = SeedSource::Stored;
        req.units = Some(
            if fx
                .provenance
                .units_system
                .to_ascii_uppercase()
                .contains("SI")
            {
                Units::Si
            } else {
                Units::UsCustomary
            },
        );
        let ours =
            pipeline::mesh_geometry(&g, &req, &src).unwrap_or_else(|e| panic!("{name}: {e}"));
        assert_eq!(ours.len(), 1);
        let a = &ours[0];
        assert!(
            a.warnings.is_empty(),
            "{name}: pipeline warnings {:?}",
            a.warnings
        );
        let (c, theirs) = compare::compare_fixture(
            &fx,
            &CompareOptions {
                seed_mode: SeedMode::Stored,
                ..Default::default()
            },
        )
        .unwrap_or_else(|e| panic!("{name}: {e}"));
        assert_eq!(
            a.info["enforced_lines"]["parts"].as_u64(),
            Some(c.enforced_lines as u64),
            "{name}: enforced line parts"
        );
        let (p, q) = (&a.export.mesh, &theirs.topology);
        assert_eq!(p.cells, q.cells, "{name}: cell facepoint rings differ");
        assert_eq!(p.facepoints.len(), q.facepoints.len(), "{name}");
        let dev = p
            .facepoints
            .iter()
            .zip(&q.facepoints)
            .map(|(u, v)| (u[0] - v[0]).abs().max((u[1] - v[1]).abs()))
            .fold(0.0, f64::max);
        assert!(dev <= TOL, "{name}: facepoints differ by up to {dev}");
        let fdev = p.faces.len() == q.faces.len()
            && p.faces.iter().zip(&q.faces).all(|(u, v)| {
                (u.a, u.b, u.cell0, u.cell1) == (v.a, v.b, v.cell0, v.cell1)
                    && u.interior.len() == v.interior.len()
                    && u.interior
                        .iter()
                        .zip(&v.interior)
                        .all(|(x, y)| (x[0] - y[0]).abs() <= TOL && (x[1] - y[1]).abs() <= TOL)
            });
        assert!(fdev, "{name}: faces differ");
        eprintln!(
            "ok: {name}: {} cells, {} enforced line parts, max facepoint deviation {dev:.3e}, \
             cells exact vs HEC-RAS {}/{}",
            p.cells.len(),
            c.enforced_lines,
            c.cells_exact,
            c.cells.1
        );
        checked += 1;
        muncie += usize::from(is_muncie);
    }
    eprintln!("pipeline vs legacy-compare: {checked} fixtures checked");
    // A filter that matches nothing is a failure too, not a silent pass.
    assert!(
        checked > 0,
        "no fixture with text blocks under {dir} (filter {filter:?})"
    );
    assert_eq!(
        muncie, muncie_present,
        "every Muncie fixture must be checked"
    );
}
