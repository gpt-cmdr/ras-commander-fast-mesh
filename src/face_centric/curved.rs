//! Multipoint (curved) faces and full cell polygons.
//!
//! A face may carry intermediate points between its facepoints (HEC-RAS 7.x
//! `Faces Perimeter Info/Values`). RAS2025 writes them for faces that follow an
//! arc ("Follow arc exactly") and for curvilinear quad-region faces. The cell
//! rings stay facepoint-only; the true cell polygon replaces each face chord by
//! the face polyline.

use super::predicates::{SegRelation, seg_relation, winding_inside};
use crate::geom::Point;
use crate::topology::MeshTopology;
use std::collections::HashMap;

fn edge_key(a: u32, b: u32) -> (u32, u32) {
    if a < b { (a, b) } else { (b, a) }
}

/// Face index of every ring edge (edge t = ring[t] -> ring[t + 1]) of every real cell.
pub fn cell_faces(m: &MeshTopology) -> Vec<Vec<usize>> {
    let mut lookup: crate::fxhash::FxHashMap<(u32, u32), usize> =
        crate::fxhash::map_with_capacity(m.faces.len());
    for (i, f) in m.faces.iter().enumerate() {
        lookup.insert(edge_key(f.a, f.b), i);
    }
    crate::par::map(m.cells.len(), 8192, |ci| {
        let ring = &m.cells[ci];
        (0..ring.len())
            .filter_map(|t| {
                lookup
                    .get(&edge_key(ring[t], ring[(t + 1) % ring.len()]))
                    .copied()
            })
            .collect()
    })
}

/// Cell polygon with every face's intermediate points, counter-clockwise.
pub fn cell_polygon(m: &MeshTopology, faces_of_cell: &[usize], cell: usize) -> Vec<Point> {
    let ring = &m.cells[cell];
    let mut out = Vec::with_capacity(ring.len() * 2);
    for (t, &p) in ring.iter().enumerate() {
        out.push(m.facepoints[p as usize]);
        let Some(&fi) = faces_of_cell.get(t) else {
            continue;
        };
        let f = &m.faces[fi];
        if f.a == p {
            out.extend_from_slice(&f.interior);
        } else {
            out.extend(f.interior.iter().rev());
        }
    }
    out
}

/// Statistics of [`attach`].
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, serde::Serialize)]
pub struct CurvedStats {
    /// Faces that received intermediate points.
    pub curved_faces: usize,
    /// Faces whose intermediate points were dropped because the polyline would
    /// cross another face of an adjacent cell or leave both adjacent cells.
    pub straightened_faces: usize,
}

/// Attach intermediate points to faces. `points` maps a facepoint pair (in
/// polyline order `a -> b`) to the points strictly between them. A face keeps
/// its points only when its polyline stays planar: it must not cross or touch
/// any other face of its adjacent real cells, and each intermediate point of an
/// interior face must lie strictly inside one of the two adjacent cells.
pub fn attach(m: &mut MeshTopology, points: &HashMap<(u32, u32), Vec<Point>>) -> CurvedStats {
    attach_listing(m, points).0
}

/// [`attach`], and the facepoint pairs whose face lost its points.
pub(super) fn attach_listing(
    m: &mut MeshTopology,
    points: &HashMap<(u32, u32), Vec<Point>>,
) -> (CurvedStats, Vec<(u32, u32)>) {
    let mut stats = CurvedStats::default();
    let mut straightened = Vec::new();
    if points.is_empty() {
        return (stats, straightened);
    }
    let faces_of = cell_faces(m);
    let mut keys: Vec<&(u32, u32)> = points.keys().collect();
    keys.sort_unstable();
    let lookup: HashMap<(u32, u32), usize> = m
        .faces
        .iter()
        .enumerate()
        .map(|(i, f)| (edge_key(f.a, f.b), i))
        .collect();
    for &&(a, b) in &keys {
        let pts = &points[&(a, b)];
        if pts.is_empty() {
            continue;
        }
        let Some(&fi) = lookup.get(&edge_key(a, b)) else {
            continue;
        };
        let f = &m.faces[fi];
        let oriented: Vec<Point> = if f.a == a {
            pts.clone()
        } else {
            pts.iter().rev().copied().collect()
        };
        let mut poly = Vec::with_capacity(oriented.len() + 2);
        poly.push(m.facepoints[f.a as usize]);
        poly.extend_from_slice(&oriented);
        poly.push(m.facepoints[f.b as usize]);
        let cells: Vec<usize> = [f.cell0, f.cell1]
            .into_iter()
            .filter(|&c| !m.is_ghost(c))
            .map(|c| c as usize)
            .collect();
        let interior_face = cells.len() == 2;
        let mut ok = true;
        'cells: for &c in &cells {
            for &g in &faces_of[c] {
                if g == fi {
                    continue;
                }
                let other = m.face_polyline(g);
                for s in poly.windows(2) {
                    for o in other.windows(2) {
                        match seg_relation(s[0], s[1], o[0], o[1]) {
                            SegRelation::Disjoint => {}
                            SegRelation::Touch => {
                                // Only the shared facepoints may touch.
                                let shared = [s[0], s[1]]
                                    .iter()
                                    .any(|p| (*p == o[0] || *p == o[1]) && is_facepoint(m, f, *p));
                                if !shared {
                                    ok = false;
                                    break 'cells;
                                }
                            }
                            _ => {
                                ok = false;
                                break 'cells;
                            }
                        }
                    }
                }
            }
        }
        if ok && interior_face {
            let rings: Vec<Vec<Point>> = cells.iter().map(|&c| m.ring_points(c)).collect();
            ok = oriented
                .iter()
                .all(|p| rings.iter().any(|r| winding_inside(*p, r) == Some(true)));
        }
        if ok {
            m.faces[fi].interior = oriented;
            stats.curved_faces += 1;
        } else {
            stats.straightened_faces += 1;
            straightened.push((a, b));
        }
    }
    (stats, straightened)
}

fn is_facepoint(m: &MeshTopology, f: &crate::topology::Face, p: Point) -> bool {
    p == m.facepoints[f.a as usize] || p == m.facepoints[f.b as usize]
}

/// Arc-length midpoint of a polyline (RAS2025 v5: an exact hit on a vertex
/// returns that vertex).
fn polyline_midpoint(line: &[Point]) -> Point {
    let seg = |a: Point, b: Point| {
        let (dx, dy) = (a[0] - b[0], a[1] - b[1]);
        (dx * dx + dy * dy).sqrt()
    };
    let mut total = 0.0;
    for w in line.windows(2) {
        total += seg(w[0], w[1]);
    }
    let d = 0.5 * total;
    let mut cum = 0.0;
    for w in line.windows(2) {
        let l = seg(w[0], w[1]);
        if d == cum {
            return w[0];
        }
        if d < cum + l {
            let t = (d - cum) / l;
            return [
                w[0][0] + t * (w[1][0] - w[0][0]),
                w[0][1] + t * (w[1][1] - w[0][1]),
            ];
        }
        cum += l;
    }
    line[line.len() - 1]
}

/// Area centroid of an open ring, fanned from its first point (RAS2025 v5).
pub fn fan_centroid(p: &[Point]) -> Point {
    let (mut a, mut sx, mut sy) = (0.0, 0.0, 0.0);
    let o = p[0];
    for i in 0..p.len().saturating_sub(1) {
        let (u, v) = (p[i], p[i + 1]);
        let tx = (o[0] + u[0]) + v[0];
        let ty = (o[1] + u[1]) + v[1];
        let c = (u[0] - o[0]) * (v[1] - o[1]) - (v[0] - o[0]) * (u[1] - o[1]);
        sx += c * tx;
        sy += c * ty;
        a += c;
    }
    [sx / (3.0 * a), sy / (3.0 * a)]
}

/// Even-odd point-in-polygon test of an open ring.
fn ring_contains(ring: &[Point], q: Point) -> bool {
    let mut inside = false;
    let n = ring.len();
    for i in 0..n {
        let (a, b) = (ring[i], ring[(i + 1) % n]);
        if (a[0] <= q[0] && q[0] < b[0]) || (b[0] <= q[0] && q[0] < a[0]) {
            let y = a[1] + (q[0] - a[0]) * (b[1] - a[1]) / (b[0] - a[0]);
            if q[1] > y {
                inside = !inside;
            }
        }
    }
    inside
}

/// RAS2025's center of a cell with at least one multipoint face (v5), or
/// `None` when every face of the cell is straight. Quads: the bilinear-patch
/// center `(m0 + m2) / 2 + (m1 + m3) / 2 - corner mean` from the faces'
/// arc-length midpoints; triangles: `sum_k (w c_k + (1 - w) m_opposite(k)) -
/// 2 w sum_k c_k` with RAS2025's literal `w = 0.33333333333333`, falling back
/// to the true-polygon centroid when that point leaves the cell; other cells:
/// the true-polygon centroid. Faces are used in stored direction, as RAS2025
/// does; our cell face order differs from RAS2025's, so results agree to
/// rounding (about 1e-12), not bit for bit.
pub fn ras2025_smooth_center(
    m: &MeshTopology,
    faces_of_cell: &[usize],
    cell: usize,
) -> Option<Point> {
    if faces_of_cell
        .iter()
        .all(|&f| m.faces[f].interior.is_empty())
    {
        return None;
    }
    let ring = &m.cells[cell];
    let line = |fi: usize| -> Vec<Point> {
        let f = &m.faces[fi];
        let mut v = Vec::with_capacity(f.interior.len() + 2);
        v.push(m.facepoints[f.a as usize]);
        v.extend_from_slice(&f.interior);
        v.push(m.facepoints[f.b as usize]);
        v
    };
    let poly = cell_polygon(m, faces_of_cell, cell);
    let k = faces_of_cell.len();
    if k != ring.len() {
        return Some(fan_centroid(&poly));
    }
    let lines: Vec<Vec<Point>> = faces_of_cell.iter().map(|&f| line(f)).collect();
    let add = |a: Point, b: Point| [a[0] + b[0], a[1] + b[1]];
    let mul = |s: f64, a: Point| [a[0] * s, a[1] * s];
    match k {
        4 => {
            let mid: Vec<Point> = lines.iter().map(|l| polyline_midpoint(l)).collect();
            let p = mul(0.5, add(mid[0], mid[2]));
            let p2 = mul(0.5, add(mid[1], mid[3]));
            let (f0, f2) = (&lines[0], &lines[2]);
            let p3 = mul(
                0.25,
                add(add(add(f0[0], f0[f0.len() - 1]), f2[0]), f2[f2.len() - 1]),
            );
            Some(add(add(p, p2), mul(-1.0, p3)))
        }
        3 => {
            let w = 0.33333333333333;
            // Corner t is ring[t]; face t joins ring[t] and ring[t + 1].
            let c: Vec<Point> = ring.iter().map(|&v| m.facepoints[v as usize]).collect();
            let mid: Vec<Point> = lines.iter().map(|l| polyline_midpoint(l)).collect();
            let p8 = add(mul(w, c[0]), mul(1.0 - w, mid[1]));
            let p9 = add(mul(w, c[1]), mul(1.0 - w, mid[2]));
            let p10 = add(mul(w, c[2]), mul(1.0 - w, mid[0]));
            let p11 = mul(w, add(add(c[0], c[1]), c[2]));
            let center = add(add(add(p8, p9), p10), mul(-2.0, p11));
            Some(if ring_contains(&poly, center) {
                center
            } else {
                fan_centroid(&poly)
            })
        }
        _ => Some(fan_centroid(&poly)),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::topology::tests::grid2x2;

    #[test]
    fn attaches_and_orients_points() {
        let mut m = grid2x2();
        // Interior face between cells 0 and 1: facepoints 1 (1,0) and 4 (1,1).
        let mut map = HashMap::new();
        map.insert((4u32, 1u32), vec![[1.1, 0.5]]);
        let s = attach(&mut m, &map);
        assert_eq!(s.curved_faces, 1);
        let fi = m
            .faces
            .iter()
            .position(|f| edge_key(f.a, f.b) == (1, 4))
            .unwrap();
        assert_eq!(m.faces[fi].interior, vec![[1.1, 0.5]]);
        let faces = cell_faces(&m);
        let c1 = m.faces[fi].cell1 as usize;
        let poly = cell_polygon(&m, &faces[c1], c1);
        assert_eq!(poly.len(), 5);
        assert!(crate::geom::signed_area(&poly) > 0.0);
        assert!((crate::geom::signed_area(&poly) - (1.0 - 0.05)).abs() < 1e-12);
    }

    #[test]
    fn rejects_crossing_polyline() {
        let mut m = grid2x2();
        // Bulge past the far side of cell 1 (x = 2): crosses its perimeter face.
        let mut map = HashMap::new();
        map.insert((1u32, 4u32), vec![[2.5, 0.5]]);
        let s = attach(&mut m, &map);
        assert_eq!((s.curved_faces, s.straightened_faces), (0, 1));
        assert!(m.faces.iter().all(|f| f.interior.is_empty()));
    }
}
