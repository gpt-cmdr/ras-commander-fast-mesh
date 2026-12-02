//! Compare derived 7.x connectivity tables with tables HEC-RAS wrote.

use crate::fixture::ReferenceFixture;
use crate::table_layout::{self, LayoutTables, Ragged};
use std::collections::HashMap;
use std::fmt;

#[derive(Debug, Clone, PartialEq)]
pub enum Outcome {
    Exact,
    /// Matches after a documented equivalence (for example cyclic rotation).
    Equivalent(String),
    Mismatch {
        rows: usize,
        total: usize,
        first: String,
    },
}

#[derive(Debug, Clone)]
pub struct TableResult {
    pub table: &'static str,
    pub outcome: Outcome,
}

impl fmt::Display for TableResult {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match &self.outcome {
            Outcome::Exact => write!(f, "{:<44} exact", self.table),
            Outcome::Equivalent(why) => write!(f, "{:<44} equivalent ({why})", self.table),
            Outcome::Mismatch { rows, total, first } => {
                write!(
                    f,
                    "{:<44} MISMATCH {rows}/{total} rows; first: {first}",
                    self.table
                )
            }
        }
    }
}

fn compare_rows<T: PartialEq + fmt::Debug>(
    table: &'static str,
    ours: &[T],
    hec: &[T],
) -> TableResult {
    if ours.len() != hec.len() {
        return TableResult {
            table,
            outcome: Outcome::Mismatch {
                rows: ours.len().abs_diff(hec.len()),
                total: hec.len(),
                first: format!("row count {} vs {}", ours.len(), hec.len()),
            },
        };
    }
    let bad: Vec<usize> = (0..hec.len()).filter(|&i| ours[i] != hec[i]).collect();
    match bad.first() {
        None => TableResult {
            table,
            outcome: Outcome::Exact,
        },
        Some(&i) => TableResult {
            table,
            outcome: Outcome::Mismatch {
                rows: bad.len(),
                total: hec.len(),
                first: format!("row {i}: ours {:?} hec {:?}", ours[i], hec[i]),
            },
        },
    }
}

fn rows<T: Clone>(r: &Ragged<T>) -> Vec<Vec<T>> {
    (0..r.info.len()).map(|i| r.row(i).to_vec()).collect()
}

fn is_rotation<T: PartialEq>(a: &[T], b: &[T]) -> bool {
    a.len() == b.len()
        && (a.is_empty()
            || (0..a.len()).any(|k| (0..a.len()).all(|i| a[(i + k) % a.len()] == b[i])))
}

/// Facepoint fans: perimeter facepoints must match exactly; interior fans start at a
/// facepoint-specific face HEC-RAS chooses by an unresolved rule, so they are compared
/// up to the same cyclic rotation of faces and cells.
fn compare_fans(ours: &LayoutTables, hec: &LayoutTables) -> Vec<TableResult> {
    let of = rows(&ours.facepoints_face_orientation);
    let hf = rows(&hec.facepoints_face_orientation);
    let oc = rows(&ours.facepoints_cells);
    let hc = rows(&hec.facepoints_cells);
    let n = hf.len();
    if of.len() != n || oc.len() != n || hc.len() != n {
        return vec![TableResult {
            table: "facepoints fans",
            outcome: Outcome::Mismatch {
                rows: n,
                total: n,
                first: "row count".into(),
            },
        }];
    }
    let (mut exact, mut rotated, mut bad, mut first) = (0, 0, 0, String::new());
    for p in 0..n {
        if of[p] == hf[p] && oc[p] == hc[p] {
            exact += 1;
            continue;
        }
        let interior = hec.facepoints_is_perimeter[p] == 0;
        if interior && is_rotation(&of[p], &hf[p]) && is_rotation(&oc[p], &hc[p]) {
            // Require the same rotation offset for faces and cells.
            let k = (0..of[p].len())
                .find(|&k| (0..of[p].len()).all(|i| of[p][(i + k) % of[p].len()] == hf[p][i]));
            let ok = k.is_some_and(|k| {
                (0..oc[p].len()).all(|i| oc[p][(i + k) % oc[p].len()] == hc[p][i])
            });
            if ok {
                rotated += 1;
                continue;
            }
        }
        bad += 1;
        if first.is_empty() {
            first = format!(
                "fp {p}: ours faces {:?} cells {:?}; hec faces {:?} cells {:?}",
                of[p], oc[p], hf[p], hc[p]
            );
        }
    }
    let outcome = if bad > 0 {
        Outcome::Mismatch {
            rows: bad,
            total: n,
            first,
        }
    } else if rotated > 0 {
        Outcome::Equivalent(format!(
            "{exact} exact, {rotated} interior fans cyclically rotated"
        ))
    } else {
        Outcome::Exact
    };
    vec![TableResult {
        table: "FacePoints Face/Cell fans",
        outcome,
    }]
}

fn compare_normals(ours: &LayoutTables, hec: &LayoutTables) -> TableResult {
    let (o, h) = (&ours.faces_normal_length, &hec.faces_normal_length);
    if o.len() != h.len() {
        return compare_rows("Faces NormalUnitVector and Length", o, h);
    }
    let mut worst: f32 = 0.0;
    let mut bad = Vec::new();
    for i in 0..h.len() {
        let dn = (o[i][0] - h[i][0]).abs().max((o[i][1] - h[i][1]).abs());
        let dl = (o[i][2] - h[i][2]).abs() / h[i][2].abs().max(1.0);
        worst = worst.max(dn).max(dl);
        if dn > 1e-5 || dl > 1e-5 {
            bad.push(i);
        }
    }
    let outcome = match bad.first() {
        None => Outcome::Equivalent(format!("float32 within 1e-5, worst {worst:.2e}")),
        Some(&i) => Outcome::Mismatch {
            rows: bad.len(),
            total: h.len(),
            first: format!("face {i}: ours {:?} hec {:?}", o[i], h[i]),
        },
    };
    TableResult {
        table: "Faces NormalUnitVector and Length",
        outcome,
    }
}

fn compare_centers(
    ours: &LayoutTables,
    hec: &LayoutTables,
    curved_ghost: &[bool],
) -> Vec<TableResult> {
    let n_real = hec.n_real_cells;
    let (o, h) = (&ours.cells_center_coordinate, &hec.cells_center_coordinate);
    if o.len() != h.len() {
        return vec![compare_rows("Cells Center Coordinate", o, h)];
    }
    let mut out = vec![compare_rows(
        "Cells Center Coordinate (real)",
        &o[..n_real],
        &h[..n_real],
    )];
    for (label, want_curved) in [
        ("Ghost centers (straight faces)", false),
        ("Ghost centers (faces with interior points)", true),
    ] {
        let (mut bad, mut worst, mut total, mut first) = (0usize, 0f64, 0usize, String::new());
        for (g, &curved) in curved_ghost.iter().enumerate() {
            if curved != want_curved {
                continue;
            }
            total += 1;
            let i = n_real + g;
            let d = (o[i][0] - h[i][0]).hypot(o[i][1] - h[i][1]);
            worst = worst.max(d);
            // Relative to coordinate magnitude: values are float64 state-plane coordinates.
            if d > 1e-9 * h[i][0].abs().max(h[i][1].abs()).max(1.0) {
                bad += 1;
                if first.is_empty() {
                    first = format!("cell {i}: ours {:?} hec {:?}", o[i], h[i]);
                }
            }
        }
        let outcome = if bad == 0 {
            Outcome::Equivalent(format!(
                "arc-length midpoint over {total}, worst {worst:.2e}"
            ))
        } else {
            Outcome::Mismatch {
                rows: bad,
                total,
                first,
            }
        };
        out.push(TableResult {
            table: label,
            outcome,
        });
    }
    out
}

/// Results of deriving tables from HEC-RAS's own face numbering.
pub fn check_derivation(fx: &ReferenceFixture) -> Result<Vec<TableResult>, String> {
    let topo = fx.topology_with_hec_faces().map_err(|e| e.to_string())?;
    let ours = table_layout::derive(&topo).map_err(|e| e.to_string())?;
    let hec = fx.hec_tables();
    let curved_ghost: Vec<bool> = topo
        .faces
        .iter()
        .filter(|f| topo.is_ghost(f.cell1))
        .map(|f| !f.interior.is_empty())
        .collect();

    let mut out = vec![
        compare_rows(
            "Cells FacePoint Indexes",
            &ours.cells_facepoint_indexes,
            &hec.cells_facepoint_indexes,
        ),
        compare_rows(
            "Cells Face and Orientation Info",
            &ours.cells_face_orientation.info,
            &hec.cells_face_orientation.info,
        ),
        compare_rows(
            "Cells Face and Orientation Values",
            &ours.cells_face_orientation.values,
            &hec.cells_face_orientation.values,
        ),
        compare_rows(
            "Faces FacePoint Indexes",
            &ours.faces_facepoint_indexes,
            &hec.faces_facepoint_indexes,
        ),
        compare_rows(
            "Faces Cell Indexes",
            &ours.faces_cell_indexes,
            &hec.faces_cell_indexes,
        ),
        compare_normals(&ours, &hec),
        compare_rows(
            "Faces Perimeter Info",
            &ours.faces_perimeter.info,
            &hec.faces_perimeter.info,
        ),
        compare_rows(
            "Faces Perimeter Values",
            &ours.faces_perimeter.values,
            &hec.faces_perimeter.values,
        ),
        compare_rows(
            "FacePoints Is Perimeter",
            &ours.facepoints_is_perimeter,
            &hec.facepoints_is_perimeter,
        ),
    ];
    out.extend(compare_fans(&ours, &hec));
    out.extend(compare_centers(&ours, &hec, &curved_ghost));
    Ok(out)
}

/// Rebuild faces from rings alone and compare semantically against HEC-RAS faces.
/// Face numbering differs, and an interior face reversed together with its two
/// cells is equivalent: HEC-RAS's interior face direction rule is unresolved.
pub fn check_rebuild(fx: &ReferenceFixture) -> Result<TableResult, String> {
    let ours = fx.topology_from_rings().map_err(|e| e.to_string())?;
    let n_real = fx.cell_count as i32;
    let ours_by_edge: HashMap<(u32, u32), usize> = ours
        .faces
        .iter()
        .enumerate()
        .map(|(i, f)| ((f.a.min(f.b), f.a.max(f.b)), i))
        .collect();
    let total = fx.faces_facepoint_indexes.len();
    let (mut bad, mut flipped) = (0usize, 0usize);
    let mut first = String::new();
    for (fi, (fp, fc)) in fx
        .faces_facepoint_indexes
        .iter()
        .zip(&fx.faces_cell_indexes)
        .enumerate()
    {
        let (a, b) = (fp[0] as u32, fp[1] as u32);
        let verdict = ours_by_edge.get(&(a.min(b), a.max(b))).map(|&oi| {
            let f = &ours.faces[oi];
            if fc[1] >= n_real {
                // Perimeter: the real cell must be on the left, so direction is fixed.
                (
                    f.a == a && f.b == b && f.cell0 as i32 == fc[0] && ours.is_ghost(f.cell1),
                    false,
                )
            } else if f.a == a && f.b == b {
                (f.cell0 as i32 == fc[0] && f.cell1 as i32 == fc[1], false)
            } else {
                (
                    f.a == b && f.b == a && f.cell0 as i32 == fc[1] && f.cell1 as i32 == fc[0],
                    true,
                )
            }
        });
        match verdict {
            Some((true, flip)) => flipped += flip as usize,
            _ => {
                bad += 1;
                if first.is_empty() {
                    first = format!("hec face {fi} {fp:?} cells {fc:?}");
                }
            }
        }
    }
    let extra = ours.faces.len() as i64 - total as i64;
    let outcome = if bad == 0 && extra == 0 {
        Outcome::Equivalent(format!(
            "same faces and incidence; numbering differs; {flipped} interior faces reversed"
        ))
    } else {
        Outcome::Mismatch {
            rows: bad,
            total,
            first: if first.is_empty() {
                format!("face count differs by {extra}")
            } else {
                first
            },
        }
    };
    Ok(TableResult {
        table: "Rebuilt faces (from rings only)",
        outcome,
    })
}

fn bits_f64(v: &[[f64; 2]]) -> Vec<[u64; 2]> {
    v.iter().map(|p| [p[0].to_bits(), p[1].to_bits()]).collect()
}

/// Every connectivity table and coordinate dataset, compared exactly (floats by
/// bit pattern), as `h5diff` would: our tables against HEC-RAS's.
pub fn compare_exact(
    ours: &LayoutTables,
    ours_facepoints: &[[f64; 2]],
    hec: &LayoutTables,
    hec_facepoints: &[[f64; 2]],
) -> Vec<TableResult> {
    let nl = |t: &LayoutTables| -> Vec<[u32; 3]> {
        t.faces_normal_length
            .iter()
            .map(|v| [v[0].to_bits(), v[1].to_bits(), v[2].to_bits()])
            .collect()
    };
    vec![
        compare_rows(
            "FacePoints Coordinate",
            &bits_f64(ours_facepoints),
            &bits_f64(hec_facepoints),
        ),
        compare_rows(
            "FacePoints Is Perimeter",
            &ours.facepoints_is_perimeter,
            &hec.facepoints_is_perimeter,
        ),
        compare_rows(
            "FacePoints Cell Info",
            &ours.facepoints_cells.info,
            &hec.facepoints_cells.info,
        ),
        compare_rows(
            "FacePoints Cell Index Values",
            &ours.facepoints_cells.values,
            &hec.facepoints_cells.values,
        ),
        compare_rows(
            "FacePoints Face and Orientation Info",
            &ours.facepoints_face_orientation.info,
            &hec.facepoints_face_orientation.info,
        ),
        compare_rows(
            "FacePoints Face and Orientation Values",
            &ours.facepoints_face_orientation.values,
            &hec.facepoints_face_orientation.values,
        ),
        compare_rows(
            "Faces FacePoint Indexes",
            &ours.faces_facepoint_indexes,
            &hec.faces_facepoint_indexes,
        ),
        compare_rows(
            "Faces Cell Indexes",
            &ours.faces_cell_indexes,
            &hec.faces_cell_indexes,
        ),
        compare_rows("Faces NormalUnitVector and Length", &nl(ours), &nl(hec)),
        compare_rows(
            "Faces Perimeter Info",
            &ours.faces_perimeter.info,
            &hec.faces_perimeter.info,
        ),
        compare_rows(
            "Faces Perimeter Values",
            &bits_f64(&ours.faces_perimeter.values),
            &bits_f64(&hec.faces_perimeter.values),
        ),
        compare_rows(
            "Cells Center Coordinate",
            &bits_f64(&ours.cells_center_coordinate),
            &bits_f64(&hec.cells_center_coordinate),
        ),
        compare_rows(
            "Cells FacePoint Indexes",
            &ours.cells_facepoint_indexes,
            &hec.cells_facepoint_indexes,
        ),
        compare_rows(
            "Cells Face and Orientation Info",
            &ours.cells_face_orientation.info,
            &hec.cells_face_orientation.info,
        ),
        compare_rows(
            "Cells Face and Orientation Values",
            &ours.cells_face_orientation.values,
            &hec.cells_face_orientation.values,
        ),
    ]
}
