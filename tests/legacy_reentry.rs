//! A Voronoi edge that leaves the area, comes back in through a perimeter
//! notch and leaves again. HEC-RAS 7.0.1 makes one face per TIN edge: the face
//! ends at the first crossing, and the strip beyond it belongs to the
//! neighbouring cell whose perimeter face runs round it. Found on regional-watershed Mermentau
//! (`CellAreaTotal { cell: Some(11105) }` before the fix); see
//! `docs/corpus-expanded.md`, regional-watershed defect 1, and `docs/legacy-mesher.md`.
//!
//! The geometry is synthetic. `Ras.exe` 7.0.1 (through RAS Commander:
//! `GeomStorage.set_2d_flow_area_perimeter`, `GeomMesh.write_computation_points`,
//! `GeomPreprocessor.run_geometry_preprocessor` on a copy of the Chippewa_2D
//! example, 2026-11-25) meshed these 12 seeds: 12 cells, 34 faces, and the 15
//! mesh tables fast-mesh writes from them are byte-identical to HEC's.

use ras_commander_fast_mesh::legacy::{self, LegacyOptions};
use sha2::{Digest, Sha256};

type P = [f64; 2];
const O: P = [1025000.0, 7852700.0];

/// A 1000 x 1200 ft L with a sharp notch: the boundary comes down the strip's
/// west side to a tip at (505, 605) and goes back west along y ~ 600.
fn perimeter() -> Vec<P> {
    [
        [0.0, 0.0],
        [1000.0, 0.0],
        [1000.0, 1200.0],
        [560.0, 1200.0],
        [560.0, 760.0],
        [480.0, 680.0],
        [495.0, 650.0],
        [505.0, 605.0],
        [0.0, 600.0],
    ]
    .iter()
    .map(|p| [p[0] + O[0], p[1] + O[1]])
    .collect()
}

/// Seeds 5 (350, 450) and 6 (650, 450) share the bisector x = 500. Going up
/// from its inside end at y = 300, it leaves the area at y = 604.95, comes
/// back in at 627.5 across the notch's upper wall and leaves at 700.
fn seeds() -> Vec<P> {
    let mut s: Vec<P> = Vec::new();
    for y in [150.0, 450.0] {
        for x in [50.0, 350.0, 650.0, 950.0] {
            s.push([x, y]);
        }
    }
    s.extend([
        [800.0, 900.0],
        [800.0, 1100.0],
        [950.0, 700.0],
        [650.0, 1000.0],
    ]);
    s.iter().map(|p| [p[0] + O[0], p[1] + O[1]]).collect()
}

fn shoelace(p: &[P]) -> f64 {
    (0..p.len())
        .map(|i| {
            let (a, b) = (p[i], p[(i + 1) % p.len()]);
            a[0] * b[1] - b[0] * a[1]
        })
        .sum::<f64>()
        / 2.0
}

/// Cell polygon from its facepoint ring and each face's intermediate points.
fn cell_polygon(m: &legacy::LegacyMesh, cell: usize) -> Vec<P> {
    let t = &m.topology;
    let ring = &t.cells[cell];
    let mut out = Vec::new();
    for (k, &u) in ring.iter().enumerate() {
        let w = ring[(k + 1) % ring.len()];
        out.push(t.facepoints[u as usize]);
        let f = t
            .faces
            .iter()
            .find(|f| {
                (f.cell0 as usize == cell || f.cell1 as usize == cell)
                    && ((f.a, f.b) == (u, w) || (f.a, f.b) == (w, u))
            })
            .expect("a face per ring edge");
        let mut pts = f.interior.clone();
        if (f.a, f.b) != (u, w) {
            pts.reverse();
        }
        out.extend(pts);
    }
    out
}

fn digest(m: &legacy::LegacyMesh) -> String {
    let t = &m.topology;
    let mut h = Sha256::new();
    for p in &t.facepoints {
        h.update(p[0].to_le_bytes());
        h.update(p[1].to_le_bytes());
    }
    for f in &t.faces {
        for v in [f.a as i32, f.b as i32, f.cell0 as i32, f.cell1 as i32] {
            h.update(v.to_le_bytes());
        }
        h.update((f.interior.len() as i32).to_le_bytes());
        for p in &f.interior {
            h.update(p[0].to_le_bytes());
            h.update(p[1].to_le_bytes());
        }
    }
    for c in &t.centers {
        h.update(c[0].to_le_bytes());
        h.update(c[1].to_le_bytes());
    }
    h.finalize().iter().map(|b| format!("{b:02x}")).collect()
}

#[test]
fn reentering_voronoi_edge_ends_at_its_first_crossing() {
    let per = perimeter();
    let m = legacy::generate(&seeds(), &per, &LegacyOptions::default())
        .expect("HEC-RAS 7.0.1 meshes these seeds");
    assert_eq!(m.stats.reentries_dropped, 2);
    assert_eq!(m.stats.disconnected_cells, 0);
    let t = &m.topology;
    assert_eq!(t.cells.len(), 12);
    assert_eq!(t.faces.len(), 34);
    // HEC's cell 5: four faces; its face to cell 6 ends at the first crossing.
    assert_eq!(t.cells[5].len(), 4);
    let shared: Vec<_> = t
        .faces
        .iter()
        .filter(|f| (f.cell0, f.cell1) == (5, 6) || (f.cell0, f.cell1) == (6, 5))
        .collect();
    assert_eq!(shared.len(), 1);
    let top = [shared[0].a, shared[0].b]
        .map(|v| t.facepoints[v as usize][1] - O[1])
        .into_iter()
        .fold(f64::MIN, f64::max);
    assert!((top - 604.950495049505).abs() < 1e-6, "{top}");
    // The strip west of x = 500 between y = 627.5 and 700 is in cell 6:
    // cell 6's perimeter face runs through the notch's tip and upper wall.
    let p6 = cell_polygon(&m, 6);
    for v in [[505.0, 605.0], [495.0, 650.0], [480.0, 680.0]] {
        let v = [v[0] + O[0], v[1] + O[1]];
        assert!(p6.contains(&v), "cell 6 lacks perimeter vertex {v:?}");
    }
    // Cells tile the area (HEC's the area check).
    let cells: f64 = (0..t.cells.len())
        .map(|c| shoelace(&cell_polygon(&m, c)).abs())
        .sum();
    let area = shoelace(&per).abs();
    assert!((cells - area).abs() <= 1e-6 * area, "{cells} vs {area}");
    // Pinned to the mesh whose 15 tables equal Ras.exe 7.0.1's.
    assert_eq!(
        digest(&m),
        "0d1fad5b4e7f4eea069a2ba7238776de276728d9757aed17fbf0de43f835c14e"
    );
}
