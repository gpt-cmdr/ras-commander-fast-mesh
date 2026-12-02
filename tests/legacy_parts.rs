//! Perimeters of several parts: holes and disjoint polygons. HEC-RAS 7.0.1's
//! RAS Mapper's mesher runs on the polygon as a whole. The expected meshes and verdicts
//! are RAS Mapper 7.0.1's for the same inputs, built in memory through RAS
//! Commander's native mesh preview; see `docs/legacy-mesher.md`, "Holes and
//! multi-part perimeters (v5)".

use ras_commander_fast_mesh::legacy::{self, LegacyError, LegacyOptions};
use sha2::{Digest, Sha256};

type P = [f64; 2];
const O: P = [1025000.0, 7852700.0];

fn rect(x0: f64, y0: f64, x1: f64, y1: f64, hole: bool) -> Vec<P> {
    let r = vec![
        [x0 + O[0], y0 + O[1]],
        [x1 + O[0], y0 + O[1]],
        [x1 + O[0], y1 + O[1]],
        [x0 + O[0], y1 + O[1]],
    ];
    if hole {
        // Clockwise, starting at the lower-left corner.
        vec![r[0], r[3], r[2], r[1]]
    } else {
        r
    }
}

fn inside(p: P, parts: &[Vec<P>]) -> bool {
    let mut c = false;
    for poly in parts {
        for i in 0..poly.len() {
            let (a, b) = (poly[i], poly[(i + 1) % poly.len()]);
            if (a[1] > p[1]) != (b[1] > p[1])
                && p[0] < (b[0] - a[0]) * (p[1] - a[1]) / (b[1] - a[1]) + a[0]
            {
                c = !c;
            }
        }
    }
    c
}

/// A 50 ft lattice over 1000 x 600 ft, rows from the top, keeping the points
/// inside the area.
fn lattice(parts: &[Vec<P>]) -> Vec<P> {
    let mut seeds = Vec::new();
    let mut y = 575.0;
    while y > 0.0 {
        let mut x = 25.0;
        while x < 1000.0 {
            let p = [x + O[0], y + O[1]];
            if inside(p, parts) {
                seeds.push(p);
            }
            x += 50.0;
        }
        y -= 50.0;
    }
    seeds
}

/// SHA-256 over the facepoints, then each face's facepoints, cells (ghost
/// cells numbered after the real ones, as `AddVirtualCells` does) and
/// intermediate points, then the cell centres; little-endian, in table order.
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
fn rectangle_with_a_hole_matches_ras_mapper() {
    // RAS Mapper 7.0.1: Complete, 224 cells, 268 facepoints, 492 faces. One
    // facepoint lies on a hole corner and repeats it as an intermediate point.
    let parts = vec![
        rect(0.0, 0.0, 1000.0, 600.0, false),
        rect(410.0, 210.0, 590.0, 390.0, true),
    ];
    let seeds = lattice(&parts);
    assert_eq!(seeds.len(), 224);
    let m =
        legacy::generate_with_parts(&seeds, &parts, &[], &LegacyOptions::default()).expect("mesh");
    assert_eq!(m.stats.perimeter_parts, 2);
    assert_eq!(m.topology.cells.len(), 224);
    assert_eq!(m.topology.facepoints.len(), 268);
    assert_eq!(m.topology.faces.len(), 492);
    assert_eq!(
        digest(&m),
        "c791a8bb6aade71d5f14b5467ddaeae1aae0de98e03896c66d5a28a2a6c2f336"
    );
}

/// Cells `9..18` of each 18-cell row from the top, of `rows` rows.
fn right_half(rows: u32) -> Vec<u32> {
    (0..rows)
        .flat_map(|r| (9..18).map(move |c| 18 * r + c))
        .collect()
}

#[test]
fn two_disjoint_parts_are_disconnected_graphs() {
    // RAS Mapper 7.0.1: DisconnectedGraphs, "108 cell(s) are not connected to
    // the mesh": the two groups tie, so the first (holding cell 0) is kept.
    let parts = vec![
        rect(0.0, 0.0, 450.0, 600.0, false),
        rect(560.0, 0.0, 1000.0, 600.0, false),
    ];
    let seeds = lattice(&parts);
    assert_eq!(seeds.len(), 216);
    let err =
        legacy::generate_with_parts(&seeds, &parts, &[], &LegacyOptions::default()).unwrap_err();
    assert_eq!(
        err,
        LegacyError::DisconnectedGraphs {
            cells: right_half(12)
        }
    );
}

#[test]
fn smaller_part_with_a_hole_is_the_disconnected_graph() {
    // RAS Mapper 7.0.1: DisconnectedGraphs with the 92 cells of the left part
    // (which holds the hole), the smaller group.
    let parts = vec![
        rect(0.0, 0.0, 450.0, 600.0, false),
        rect(560.0, 0.0, 1000.0, 600.0, false),
        rect(110.0, 210.0, 290.0, 390.0, true),
    ];
    let seeds = lattice(&parts);
    assert_eq!(seeds.len(), 200);
    let err =
        legacy::generate_with_parts(&seeds, &parts, &[], &LegacyOptions::default()).unwrap_err();
    let LegacyError::DisconnectedGraphs { cells } = err else {
        panic!("{err:?}");
    };
    // Rows 0-3 and 8-11 have 9 cells a side; rows 4-7 lose 4 cells to the hole.
    let mut expect = Vec::new();
    let mut first = 0;
    for r in 0..12 {
        let left = if (4..8).contains(&r) { 5 } else { 9 };
        expect.extend(first..first + left);
        first += left + 9;
    }
    assert_eq!(cells, expect);
}

#[test]
fn part_winding_must_follow_nesting() {
    // A hole that winds like its outer ring leaves the interior ambiguous.
    let parts = vec![
        rect(0.0, 0.0, 1000.0, 600.0, false),
        rect(410.0, 210.0, 590.0, 390.0, false),
    ];
    let seeds = lattice(&[parts[0].clone(), rect(410.0, 210.0, 590.0, 390.0, true)]);
    let err =
        legacy::generate_with_parts(&seeds, &parts, &[], &LegacyOptions::default()).unwrap_err();
    assert_eq!(err, LegacyError::InconsistentPerimeterParts { part: 1 });
}
