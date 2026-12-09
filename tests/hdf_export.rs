//! HEC-RAS 7.x HDF export round trips (feature `hdf5`).
//!
//! Always runs a synthetic round trip in a temporary directory. With
//! `FAST_MESH_REFERENCE_DIR` set to a directory of schema-v2 fixtures, every
//! fixture's HEC-RAS mesh is written as a standalone file, read back, and must
//! conform exactly as the source fixture does; a legacy_701 mesh is written too.
//! With `FAST_MESH_GEOMETRY_HDF=<g##.hdf>` and `FAST_MESH_GEOMETRY_AREA=<name>`,
//! the replace-in-copy mode is exercised on a copy of that file (never modified).
#![cfg(feature = "hdf5")]

use ras_commander_fast_hdf::hdf::ReadOnlyHdfSession;
use ras_commander_fast_hdf::hdf::metadata::StoredFileType;
use ras_commander_fast_mesh::conformance::{self, Outcome};
use ras_commander_fast_mesh::export::cli::area_from_fixture;
use ras_commander_fast_mesh::export::reader::read_area;
use ras_commander_fast_mesh::export::writer::{
    StandaloneOptions, replace_area_in_copy, write_standalone,
};
use ras_commander_fast_mesh::export::{AreaExport, AreaSettings};
use ras_commander_fast_mesh::fixture::ReferenceFixture;
use ras_commander_fast_mesh::topology::MeshTopology;
use std::path::{Path, PathBuf};

fn tmpdir(tag: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("fm-hdf-export-{tag}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// 3x2 grid with a curved bottom-left perimeter face.
fn grid() -> AreaExport {
    let mut fps = Vec::new();
    for j in 0..3 {
        for i in 0..4 {
            fps.push([i as f64 * 10.0, j as f64 * 10.0]);
        }
    }
    let cell = |i: u32, j: u32| {
        let p = j * 4 + i;
        vec![p, p + 1, p + 5, p + 4]
    };
    let cells = vec![
        cell(0, 0),
        cell(1, 0),
        cell(2, 0),
        cell(0, 1),
        cell(1, 1),
        cell(2, 1),
    ];
    let centers = (0..6)
        .map(|c| [5.0 + 10.0 * (c % 3) as f64, 5.0 + 10.0 * (c / 3) as f64])
        .collect();
    let mut mesh = MeshTopology::from_cells(fps, cells, centers).unwrap();
    // Face 0->1 is on the perimeter; give it an intermediate point.
    let f0 = mesh
        .faces
        .iter()
        .position(|f| f.a == 0 && f.b == 1)
        .unwrap();
    mesh.faces[f0].interior = vec![[5.0, -1.0]];
    let perimeter = vec![
        [0.0, 0.0],
        [5.0, -1.0],
        [10.0, 0.0],
        [30.0, 0.0],
        [30.0, 20.0],
        [0.0, 20.0],
    ];
    AreaExport {
        name: "Grid Area".into(),
        mesh,
        perimeter,
        seeds: None,
        settings: AreaSettings::default(),
        effective_min_face_length_ratio: None,
        locked: true,
        data_date: "21Nov2026 01:02:03".into(),
        layout: None,
    }
}

fn assert_conforms(fx: &ReferenceFixture, label: &str) {
    let mut results = conformance::check_derivation(fx).unwrap();
    results.push(conformance::check_rebuild(fx).unwrap());
    for r in &results {
        assert!(
            !matches!(r.outcome, Outcome::Mismatch { .. }),
            "{label}: {r}"
        );
    }
}

#[test]
fn synthetic_standalone_round_trip() {
    let d = tmpdir("synthetic");
    let out = d.join("grid.g01.hdf");
    let area = grid();
    let report = write_standalone(
        &out,
        std::slice::from_ref(&area),
        &StandaloneOptions::default(),
    )
    .unwrap();
    assert_eq!(report.areas[0].real_cells, 6);
    assert_eq!(report.areas[0].ghost_cells, 10);
    let back = read_area(&out, "Grid Area").unwrap();
    assert!(back.locked);
    assert_eq!(back.cell_count, 6);
    assert_eq!(back.version, "1.0");
    assert_eq!(back.data_date, "21Nov2026 01:02:03");
    assert_eq!(back.extents, vec![0.0, 30.0, -1.0, 20.0]);
    assert_eq!(back.facepoints_coordinate, area.mesh.facepoints);
    let mut poly = area.perimeter.clone();
    poly.reverse();
    assert_eq!(back.polygon_points, poly);
    assert_eq!(back.seed_points, area.mesh.centers);
    assert_conforms(&back.to_fixture("grid", ""), "synthetic");

    // Chunking/compression style matches HEC-RAS (64 KiB rule, uncapped ragged values).
    let f = ReadOnlyHdfSession::open(&out).unwrap();
    let g = "Geometry/2D Flow Areas/Grid Area";
    let cap = |n: &str| f.numeric_capability(&format!("{g}/{n}")).unwrap();
    assert_eq!(cap("Cells Center Coordinate").chunks, Some(vec![16, 2]));
    assert_eq!(cap("Faces Perimeter Values").chunks, Some(vec![4096, 2]));
    assert_eq!(
        cap("FacePoints Cell Index Values").chunks,
        Some(vec![16384])
    );
    assert_eq!(cap("Cells FacePoint Indexes").shape, vec![16, 4]);
    assert_eq!(
        f.hec_ras_file_type().unwrap(),
        StoredFileType::HecRas("HEC-RAS Results".into())
    );
    drop(f);

    // Never overwrite without asking; staged temp files never linger.
    assert!(
        write_standalone(
            &out,
            std::slice::from_ref(&area),
            &StandaloneOptions::default()
        )
        .is_err()
    );
    let leftovers: Vec<_> = std::fs::read_dir(&d)
        .unwrap()
        .filter_map(|e| e.ok())
        .filter(|e| e.file_name().to_string_lossy().contains("fm-tmp"))
        .collect();
    assert!(leftovers.is_empty());

    // Replace mode on a copy of the standalone file: source bytes stay identical.
    let before = std::fs::read(&out).unwrap();
    let mut unlocked = area.clone();
    unlocked.locked = false;
    unlocked.data_date = "22Nov2026 00:00:00".into();
    let copy = d.join("copy.g01.hdf");
    replace_area_in_copy(&out, &copy, &unlocked, false).unwrap();
    assert_eq!(std::fs::read(&out).unwrap(), before);
    let back2 = read_area(&copy, "Grid Area").unwrap();
    assert!(!back2.locked);
    assert_eq!(back2.data_date, "22Nov2026 00:00:00");
    assert!(replace_area_in_copy(&out, &out, &unlocked, true).is_err());
    let _ = std::fs::remove_dir_all(&d);
}

fn set_readonly(path: &Path, readonly: bool) {
    let mut perm = std::fs::metadata(path).unwrap().permissions();
    #[allow(clippy::permissions_set_readonly_false)]
    perm.set_readonly(readonly);
    std::fs::set_permissions(path, perm).unwrap();
}

/// A read-only source `.g##.hdf` (for example one extracted or archived with
/// the read-only attribute) must not make replace mode fail: the staged copy
/// inherits the source's permissions and HDF5 then could not open it for
/// writing ("hdf5: open ...fm-tmp"). The source stays read-only and unchanged.
#[test]
fn replace_from_read_only_source() {
    let d = tmpdir("readonly");
    let src = d.join("ro.g01.hdf");
    let area = grid();
    write_standalone(
        &src,
        std::slice::from_ref(&area),
        &StandaloneOptions::default(),
    )
    .unwrap();
    set_readonly(&src, true);
    let before = std::fs::read(&src).unwrap();

    let mut unlocked = area.clone();
    unlocked.locked = false;
    let out = d.join("out.g01.hdf");
    replace_area_in_copy(&src, &out, &unlocked, false).unwrap();
    assert!(!read_area(&out, "Grid Area").unwrap().locked);
    assert!(!std::fs::metadata(&out).unwrap().permissions().readonly());
    assert!(std::fs::metadata(&src).unwrap().permissions().readonly());
    assert_eq!(std::fs::read(&src).unwrap(), before);
    let leftovers = std::fs::read_dir(&d)
        .unwrap()
        .filter_map(|e| e.ok())
        .filter(|e| e.file_name().to_string_lossy().contains(".fm-"))
        .count();
    assert_eq!(leftovers, 0);

    // The same mesh as from a writable source.
    set_readonly(&src, false);
    let out_rw = d.join("out_rw.g01.hdf");
    replace_area_in_copy(&src, &out_rw, &unlocked, false).unwrap();
    assert_eq!(
        read_area(&out, "Grid Area").unwrap().facepoints_coordinate,
        read_area(&out_rw, "Grid Area")
            .unwrap()
            .facepoints_coordinate
    );
    let _ = std::fs::remove_dir_all(&d);
}

#[test]
fn rejects_bad_names() {
    let d = tmpdir("names");
    for bad in ["", "this name is far too long", "a/b", " pad"] {
        let mut a = grid();
        a.name = bad.into();
        assert!(
            write_standalone(&d.join("x.hdf"), &[a], &StandaloneOptions::default()).is_err(),
            "{bad:?}"
        );
    }
    assert!(!d.join("x.hdf").exists());
    let _ = std::fs::remove_dir_all(&d);
}

fn fixtures() -> Option<Vec<PathBuf>> {
    let dir = std::env::var("FAST_MESH_REFERENCE_DIR").ok()?;
    let mut v: Vec<_> = std::fs::read_dir(&dir)
        .unwrap()
        .filter_map(|e| e.ok().map(|e| e.path()))
        .filter(|p| p.extension().is_some_and(|x| x == "json"))
        .collect();
    v.sort();
    Some(v)
}

#[test]
fn reference_fixtures_round_trip() {
    let Some(paths) = fixtures() else {
        eprintln!("skipped: FAST_MESH_REFERENCE_DIR not set");
        return;
    };
    let d = tmpdir("fixtures");
    let mut done = 0;
    for path in paths {
        let fx = ReferenceFixture::from_json(&std::fs::read_to_string(&path).unwrap()).unwrap();
        if fx.inputs.is_none() {
            continue;
        }
        let label = path.file_name().unwrap().to_string_lossy().to_string();
        let area = area_from_fixture(&fx, "hec").unwrap();
        let out = d.join(format!("{done}.hdf"));
        write_standalone(
            &out,
            std::slice::from_ref(&area),
            &StandaloneOptions::default(),
        )
        .unwrap();
        let back = read_area(&out, &area.name).unwrap();
        // The HEC mesh written by us conforms exactly as HEC's own tables do.
        assert_conforms(&back.to_fixture(&label, ""), &label);
        assert_eq!(
            back.facepoints_coordinate, fx.facepoints_coordinate,
            "{label}"
        );
        assert_eq!(
            back.tables.cells_face_orientation.values, fx.cells_face_and_orientation_values,
            "{label}"
        );
        assert_eq!(
            back.tables.faces_facepoint_indexes, fx.faces_facepoint_indexes,
            "{label}"
        );
        assert_eq!(
            back.tables.faces_cell_indexes, fx.faces_cell_indexes,
            "{label}"
        );
        assert_eq!(
            back.tables.cells_center_coordinate.len(),
            fx.cells_center_coordinate.len(),
            "{label}"
        );
        // Same cells renumbered from rings keep every face intermediate point.
        let rings = area_from_fixture(&fx, "rings").unwrap();
        let out_r = d.join(format!("{done}.rings.hdf"));
        write_standalone(
            &out_r,
            std::slice::from_ref(&rings),
            &StandaloneOptions::default(),
        )
        .unwrap();
        let back_r = read_area(&out_r, &rings.name).unwrap();
        assert_eq!(
            back_r.tables.faces_perimeter.values.len(),
            fx.faces_perimeter_values.len(),
            "{label}"
        );
        assert_conforms(&back_r.to_fixture(&label, ""), &label);
        // Legacy mesh from the same seeds also writes and reads back conformant.
        if let Ok(leg) = area_from_fixture(&fx, "legacy") {
            let out2 = d.join(format!("{done}.legacy.hdf"));
            write_standalone(
                &out2,
                std::slice::from_ref(&leg),
                &StandaloneOptions::default(),
            )
            .unwrap();
            assert_conforms(
                &read_area(&out2, &leg.name).unwrap().to_fixture(&label, ""),
                &label,
            );
        }
        done += 1;
    }
    assert!(done > 0, "no schema-v2 fixtures");
    let _ = std::fs::remove_dir_all(&d);
}

#[test]
fn replace_in_geometry_copy() {
    let (Ok(src), Ok(area)) = (
        std::env::var("FAST_MESH_GEOMETRY_HDF"),
        std::env::var("FAST_MESH_GEOMETRY_AREA"),
    ) else {
        eprintln!("skipped: FAST_MESH_GEOMETRY_HDF / FAST_MESH_GEOMETRY_AREA not set");
        return;
    };
    let src = Path::new(&src);
    let before = std::fs::read(src).unwrap();
    let orig = read_area(src, &area).unwrap();
    let fx = orig.to_fixture("src", "");
    let mut a = area_from_fixture(&fx, "hec").unwrap();
    a.locked = true;
    let d = tmpdir("replace");
    let out = d.join(src.file_name().unwrap());
    replace_area_in_copy(src, &out, &a, false).unwrap();
    assert_eq!(std::fs::read(src).unwrap(), before, "source modified");
    let back = read_area(&out, &area).unwrap();
    assert!(back.locked);
    assert_eq!(back.facepoints_coordinate, orig.facepoints_coordinate);
    assert_eq!(
        back.tables.faces_facepoint_indexes,
        orig.tables.faces_facepoint_indexes
    );
    assert_conforms(&back.to_fixture("out", ""), "replace");
    let _ = std::fs::remove_dir_all(&d);
}

/// A face_centric mesh with a hole (`examples/face_centric/square_hole.json`)
/// and one with a hole plus a disjoint part used to be rejected by the export
/// (`DegenerateRegion`: several boundary loops). They are now split into simply
/// connected parts, each written as its own 2D area, standalone and added
/// into a copy, and read back with every cell accounted for.
#[test]
fn face_centric_holes_and_parts_export_as_separate_areas() {
    use ras_commander_fast_mesh::export::writer::replace_or_add_area_in_copy;
    use ras_commander_fast_mesh::face_centric::{self, boundary, input::FaceCentricInput};
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let text =
        std::fs::read_to_string(root.join("examples/face_centric/square_hole.json")).unwrap();
    let spec = FaceCentricInput::from_json(&text).unwrap();
    let mesh = face_centric::generate(&spec).unwrap();
    // The single-perimeter path still refuses it: the split is what makes it writable.
    assert!(boundary::outer_perimeter(&mesh.topology).is_err());
    let (parts, rep) = boundary::split_parts(&mesh.topology).unwrap();
    assert_eq!((rep.components, rep.holes_cut), (1, 1));
    assert_eq!(parts.len(), 2);
    let total: usize = parts.iter().map(|p| p.topology.n_real_cells()).sum();
    assert_eq!(total, mesh.topology.n_real_cells());
    let exports: Vec<AreaExport> = parts
        .iter()
        .enumerate()
        .map(|(k, p)| AreaExport {
            name: boundary::part_name("Hole Area", k),
            mesh: p.topology.clone(),
            perimeter: p.perimeter.clone(),
            seeds: None,
            settings: AreaSettings::default(),
            effective_min_face_length_ratio: None,
            locked: true,
            data_date: "01JAN2026 00:00:00".into(),
            layout: None,
        })
        .collect();
    let dir = tmpdir("fc-hole");
    let out = dir.join("hole.hdf");
    write_standalone(&out, &exports, &StandaloneOptions::default()).unwrap();
    for e in &exports {
        let r = read_area(&out, &e.name).unwrap();
        assert_eq!(r.cell_count, e.mesh.n_real_cells(), "{}", e.name);
        assert!(r.locked);
    }
    // Replace the first area of a one-area file and add the second part.
    let one = dir.join("one.hdf");
    write_standalone(&one, &exports[..1], &StandaloneOptions::default()).unwrap();
    let two = dir.join("two.hdf");
    replace_or_add_area_in_copy(&one, &two, &exports[1], false, false, true).unwrap();
    for e in &exports {
        assert_eq!(
            read_area(&two, &e.name).unwrap().cell_count,
            e.mesh.n_real_cells()
        );
    }
    // Without `add_missing` an unknown area is still an error.
    let three = dir.join("three.hdf");
    assert!(replace_or_add_area_in_copy(&one, &three, &exports[1], false, false, false).is_err());
    let _ = std::fs::remove_dir_all(&dir);
}

/// Undirected edges of a closed ring, by exact coordinates.
type EdgeSet = std::collections::BTreeSet<([u64; 2], [u64; 2])>;

fn edge_key(a: [f64; 2], b: [f64; 2]) -> ([u64; 2], [u64; 2]) {
    let (a, b) = (
        [a[0].to_bits(), a[1].to_bits()],
        [b[0].to_bits(), b[1].to_bits()],
    );
    if a <= b { (a, b) } else { (b, a) }
}

fn ring_edges(ring: &[[f64; 2]]) -> EdgeSet {
    let mut v: Vec<[f64; 2]> = ring.to_vec();
    if v.len() > 1 && v.first() == v.last() {
        v.pop();
    }
    (0..v.len())
        .map(|i| edge_key(v[i], v[(i + 1) % v.len()]))
        .collect()
}

/// Shared `Polygon Info`/`Polygon Parts`/`Polygon Points` ring of each area.
fn shared_polygons(path: &Path) -> std::collections::BTreeMap<String, Vec<[f64; 2]>> {
    use ras_commander_fast_hdf::hdf::NumericValues;
    let names = ras_commander_fast_mesh::export::reader::area_names(path).unwrap();
    let f = ReadOnlyHdfSession::open(path).unwrap();
    let base = "Geometry/2D Flow Areas";
    let i32s = |n: &str| match f.read_numeric(&format!("{base}/{n}"), None).unwrap().values {
        NumericValues::I32(v) => v,
        other => panic!("{n}: {other:?}"),
    };
    let info = i32s("Polygon Info");
    let parts = i32s("Polygon Parts");
    let pts = match f
        .read_numeric(&format!("{base}/Polygon Points"), None)
        .unwrap()
        .values
    {
        NumericValues::F64(v) => v,
        other => panic!("Polygon Points: {other:?}"),
    };
    let mut out = std::collections::BTreeMap::new();
    for (r, name) in names.into_iter().enumerate() {
        let (s, n) = (info[4 * r] as usize, info[4 * r + 1] as usize);
        let (ps, pn) = (info[4 * r + 2] as usize, info[4 * r + 3] as usize);
        assert_eq!(pn, 1, "{name}: polygon parts");
        assert_eq!(
            (parts[2 * ps], parts[2 * ps + 1]),
            (0, n as i32),
            "{name}: part row"
        );
        let ring: Vec<[f64; 2]> = (s..s + n).map(|k| [pts[2 * k], pts[2 * k + 1]]).collect();
        out.insert(name, ring);
    }
    out
}

/// Boundary of the real cells: the polylines of the perimeter faces.
fn mesh_boundary_edges(m: &MeshTopology) -> EdgeSet {
    let mut out = EdgeSet::new();
    for (fi, f) in m.faces.iter().enumerate() {
        if m.is_ghost(f.cell1) {
            for w in m.face_polyline(fi).windows(2) {
                out.insert(edge_key(w[0], w[1]));
            }
        }
    }
    out
}

/// Review finding on PR #18: `face-centric-export --into` replaced the area's
/// mesh and per-area `Perimeter` with the cut boundary of a split mesh but
/// left the area's row of the shared `Polygon Points` table at the source's
/// uncut polygon. Every written area's shared polygon must now be exactly the
/// boundary of its real cells (as in a standalone file), and an area after it
/// in the tables keeps its own polygon at shifted offsets.
#[test]
fn split_parts_into_copy_rewrite_shared_polygons() {
    use ras_commander_fast_mesh::export::writer::replace_parts_in_copy;
    use ras_commander_fast_mesh::face_centric::{self, boundary, input::FaceCentricInput};
    let generate =
        |text: &str| face_centric::generate(&FaceCentricInput::from_json(text).unwrap()).unwrap();
    let export = |name: String, mesh: MeshTopology, perimeter: Vec<[f64; 2]>| AreaExport {
        name,
        mesh,
        perimeter,
        seeds: None,
        settings: AreaSettings::default(),
        effective_min_face_length_ratio: None,
        locked: true,
        data_date: "01JAN2026 00:00:00".into(),
        layout: None,
    };
    let square = |x0: f64, y0: f64, w: f64, id: u32| {
        format!(
            r#"{{"id": {id}, "from": {id}, "to": {id}, "vertices": [[{}, {y0}], [{}, {}], [{x0}, {}]]}}"#,
            x0 + w,
            x0 + w,
            y0 + w,
            y0 + w
        )
    };
    // Source: FloodplainNorth is the full, uncut square; Other follows it.
    let plain = format!(
        r#"{{"schema": "face-centric-input/v0", "options": {{"default_spacing": 100.0}},
            "nodes": [{{"id": 1, "x": 0, "y": 0}}], "arcs": [{}],
            "regions": [{{"seed": [500, 500], "type": "triangular", "max_size": 100}}]}}"#,
        square(0.0, 0.0, 1000.0, 1)
    );
    let other = format!(
        r#"{{"schema": "face-centric-input/v0", "options": {{"default_spacing": 50.0}},
            "nodes": [{{"id": 1, "x": 3000, "y": 0}}], "arcs": [{}],
            "regions": [{{"seed": [3100, 100], "type": "triangular", "max_size": 50}}]}}"#,
        square(3000.0, 0.0, 200.0, 1)
    );
    let (pm, om) = (generate(&plain), generate(&other));
    let src_areas = [
        export(
            "FloodplainNorth".into(),
            pm.topology.clone(),
            boundary::outer_perimeter(&pm.topology).unwrap(),
        ),
        export(
            "Other".into(),
            om.topology.clone(),
            boundary::outer_perimeter(&om.topology).unwrap(),
        ),
    ];
    let dir = tmpdir("fc-split-into");
    let source = dir.join("source.hdf");
    write_standalone(&source, &src_areas, &StandaloneOptions::default()).unwrap();
    let before = shared_polygons(&source);
    assert_eq!(before["FloodplainNorth"].len(), 40);
    // The split mesh: the square with an enclosed square hole, plus a
    // detached square.
    let split = format!(
        r#"{{"schema": "face-centric-input/v0", "options": {{"default_spacing": 50.0}},
            "nodes": [{{"id": 1, "x": 0, "y": 0}}, {{"id": 2, "x": 400, "y": 400}}, {{"id": 3, "x": 1400, "y": 0}}],
            "arcs": [{}, {}, {}],
            "regions": [{{"seed": [100, 100], "type": "triangular", "max_size": 50}},
                        {{"seed": [500, 500], "type": "hole"}},
                        {{"seed": [1500, 100], "type": "triangular", "max_size": 50}}]}}"#,
        square(0.0, 0.0, 1000.0, 1),
        square(400.0, 400.0, 200.0, 2),
        square(1400.0, 0.0, 400.0, 3)
    );
    let mesh = generate(&split);
    let (parts, rep) = boundary::split_parts(&mesh.topology).unwrap();
    assert_eq!((rep.components, rep.holes_cut), (2, 1));
    assert_eq!(parts.len(), 3);
    let exports: Vec<AreaExport> = parts
        .iter()
        .enumerate()
        .map(|(k, p)| {
            export(
                boundary::part_name("FloodplainNorth", k),
                p.topology.clone(),
                p.perimeter.clone(),
            )
        })
        .collect();
    let copied = dir.join("copied.hdf");
    replace_parts_in_copy(&source, &copied, &exports, false).unwrap();
    let after = shared_polygons(&copied);
    assert_eq!(after.len(), 4, "{:?}", after.keys().collect::<Vec<_>>());
    for e in &exports {
        assert_eq!(
            ring_edges(&after[&e.name]),
            mesh_boundary_edges(&e.mesh),
            "{}: shared polygon against the real cells' boundary",
            e.name
        );
        assert_eq!(
            read_area(&copied, &e.name).unwrap().cell_count,
            e.mesh.n_real_cells()
        );
    }
    // The replaced area no longer carries the uncut source square.
    assert_ne!(after["FloodplainNorth"], before["FloodplainNorth"]);
    // The area after it keeps its polygon, at its new offset.
    assert_eq!(after["Other"], before["Other"]);
    // A standalone export of the same parts writes the same shared polygons.
    let alone = dir.join("alone.hdf");
    write_standalone(&alone, &exports, &StandaloneOptions::default()).unwrap();
    let a2 = shared_polygons(&alone);
    for e in &exports {
        assert_eq!(a2[&e.name], after[&e.name], "{}", e.name);
    }
    // No intermediate copies are left behind.
    let left: Vec<String> = std::fs::read_dir(&dir)
        .unwrap()
        .filter_map(|e| e.ok())
        .map(|e| e.file_name().to_string_lossy().into_owned())
        .filter(|n| n.contains(".part"))
        .collect();
    assert!(left.is_empty(), "{left:?}");
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn pzip_precompression_matches_single_thread_and_parallel_read_area() {
    // 130x130 grid -> 16,900 cells, 34,060 faces, 17,161 facepoints: i32, f32,
    // and f64 datasets all exceed pzip's 256 KiB / >= 2-chunk threshold.
    let k = 130u32;
    let mut fps = Vec::with_capacity(((k + 1) * (k + 1)) as usize);
    for j in 0..=k {
        for i in 0..=k {
            fps.push([i as f64 * 10.0, j as f64 * 10.0]);
        }
    }
    let mut cells = Vec::with_capacity((k * k) as usize);
    let mut centers = Vec::with_capacity((k * k) as usize);
    for j in 0..k {
        for i in 0..k {
            let p = j * (k + 1) + i;
            cells.push(vec![p, p + 1, p + k + 2, p + k + 1]);
            centers.push([i as f64 * 10.0 + 5.0, j as f64 * 10.0 + 5.0]);
        }
    }
    let mesh = MeshTopology::from_cells(fps, cells, centers).unwrap();
    let per = vec![
        [0.0, 0.0],
        [k as f64 * 10.0, 0.0],
        [k as f64 * 10.0, k as f64 * 10.0],
        [0.0, k as f64 * 10.0],
        [0.0, 0.0],
    ];
    let area = AreaExport {
        name: "PzipGrid".into(),
        mesh,
        perimeter: per,
        seeds: None,
        settings: AreaSettings::default(),
        effective_min_face_length_ratio: None,
        locked: true,
        data_date: "23Nov2026 00:00:00".into(),
        layout: None,
    };
    let d = tmpdir("pzip-parity");
    let p1 = d.join("t1.hdf");
    let p8 = d.join("t8.hdf");
    ras_commander_fast_mesh::par::with_threads(1, || {
        write_standalone(
            &p1,
            std::slice::from_ref(&area),
            &StandaloneOptions::default(),
        )
        .unwrap()
    });
    ras_commander_fast_mesh::par::with_threads(8, || {
        write_standalone(
            &p8,
            std::slice::from_ref(&area),
            &StandaloneOptions::default(),
        )
        .unwrap()
    });
    let b1 = std::fs::read(&p1).unwrap();
    let b8 = std::fs::read(&p8).unwrap();
    assert_eq!(
        b1.len(),
        b8.len(),
        "HDF file size differs between 1-thread inline deflate and 8-thread pzip precompression"
    );
    let r1 = ras_commander_fast_mesh::par::with_threads(1, || read_area(&p1, "PzipGrid").unwrap());
    let r8 = ras_commander_fast_mesh::par::with_threads(8, || read_area(&p8, "PzipGrid").unwrap());
    assert_eq!(r1.facepoints_coordinate, r8.facepoints_coordinate);
    assert_eq!(r1.cells_facepoint_indexes, r8.cells_facepoint_indexes);
    assert_eq!(
        r1.tables.cells_center_coordinate,
        r8.tables.cells_center_coordinate
    );
    assert_eq!(
        r1.tables.cells_face_orientation,
        r8.tables.cells_face_orientation
    );
    assert_eq!(
        r1.tables.faces_facepoint_indexes,
        r8.tables.faces_facepoint_indexes
    );
    assert_eq!(r1.tables.faces_cell_indexes, r8.tables.faces_cell_indexes);
    assert_eq!(r1.tables.faces_normal_length, r8.tables.faces_normal_length);
    assert_eq!(r1.tables.facepoints_cells, r8.tables.facepoints_cells);
    assert_eq!(
        r1.tables.facepoints_face_orientation,
        r8.tables.facepoints_face_orientation
    );
    let r8_1 =
        ras_commander_fast_mesh::par::with_threads(1, || read_area(&p8, "PzipGrid").unwrap());
    assert_eq!(
        r1.tables.faces_normal_length,
        r8_1.tables.faces_normal_length
    );
    let _ = std::fs::remove_dir_all(&d);
}
