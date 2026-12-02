//! Cells from the final triangulation, optional triangle-pair merging, and
//! computational centers.
//!
//! Cells are the polygons bounded by the generated faces: triangles in
//! triangular regions and transition bands, quadrilaterals in structured
//! regions (the two triangles of each structured quad are recombined), and
//! merged triangle pairs when requested.

use super::FcError;
use super::input::CenterRule;
use super::mesh::{Cdt, FaceMode, MeshInput, quad_lookup, tri_key};
use super::predicates::orient;
use crate::geom::{self, Point};
use spade::Triangulation;
use std::collections::BTreeMap;

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum CellKind {
    Triangle,
    /// Structured quadrilateral (Cartesian block or quad region).
    Structured,
    /// Two triangles merged into a convex quadrilateral.
    Merged,
}

impl CellKind {
    pub fn label(self) -> &'static str {
        match self {
            Self::Triangle => "triangle",
            Self::Structured => "structured",
            Self::Merged => "merged",
        }
    }
}

#[derive(Debug, Clone, Default)]
pub struct Cells {
    /// CCW rings of mesh vertex indexes.
    pub rings: Vec<Vec<usize>>,
    pub face: Vec<usize>,
    pub kind: Vec<CellKind>,
    pub merged_pairs: usize,
}

fn interior_angle_deg(prev: Point, p: Point, next: Point) -> f64 {
    let (ux, uy) = (prev[0] - p[0], prev[1] - p[1]);
    let (vx, vy) = (next[0] - p[0], next[1] - p[1]);
    (ux * vy - uy * vx)
        .abs()
        .atan2(ux * vx + uy * vy)
        .to_degrees()
}

/// Strictly convex CCW ring: largest interior angle, else `None`.
fn convex_max_angle(r: &[Point]) -> Option<f64> {
    let n = r.len();
    let mut worst: f64 = 0.0;
    for k in 0..n {
        let (a, b, c) = (r[(k + n - 1) % n], r[k], r[(k + 1) % n]);
        if orient(a, b, c) <= 0.0 {
            return None;
        }
        worst = worst.max(interior_angle_deg(a, b, c));
    }
    Some(worst)
}

/// (circumcenter separation, shared edge, triangle, triangle, merged ring).
type MergeCandidate = (f64, (usize, usize), usize, usize, Vec<usize>);

pub fn build_cells(
    cdt: &Cdt,
    label: &[Option<usize>],
    input: &MeshInput,
    merge: Option<MergeParams>,
) -> Result<Cells, FcError> {
    let ql = quad_lookup(&input.quads);
    let mut tris: Vec<([usize; 3], usize)> = Vec::new();
    let mut quad_hits = vec![0u8; input.quads.len()];
    for face in cdt.inner_faces() {
        let Some(f) = label[face.fix().index()] else {
            continue;
        };
        if input.face_mode[f] == FaceMode::None {
            continue;
        }
        let v = face.vertices().map(|x| x.fix().index());
        if input.face_mode[f] == FaceMode::Structured
            && let Some(&qi) = ql.get(&tri_key(v))
        {
            if input.quads[qi].1 != f {
                return Err(FcError::Internal(format!(
                    "structured quad {qi} in wrong face"
                )));
            }
            quad_hits[qi] += 1;
            continue;
        }
        tris.push((v, f));
    }
    if let Some(qi) = quad_hits.iter().position(|&h| h != 2) {
        return Err(FcError::Internal(format!(
            "structured quad {qi} covered by {} triangles",
            quad_hits[qi]
        )));
    }

    let mut out = Cells::default();
    let mut used = vec![false; tris.len()];
    if let Some(mp) = merge {
        // Interior non-constraint edges shared by two triangles of one face.
        let mut edge_tris: BTreeMap<(usize, usize), Vec<usize>> = BTreeMap::new();
        for (ti, (v, _)) in tris.iter().enumerate() {
            for k in 0..3 {
                let (a, b) = (v[k], v[(k + 1) % 3]);
                edge_tris.entry((a.min(b), a.max(b))).or_default().push(ti);
            }
        }
        let mut cands: Vec<MergeCandidate> = Vec::new();
        for (&(a, b), ts) in &edge_tris {
            let [t0, t1] = ts[..] else { continue };
            if tris[t0].1 != tris[t1].1 || is_constraint(cdt, a, b) {
                continue;
            }
            let Some(ring) = merged_ring(tris[t0].0, tris[t1].0, a, b) else {
                continue;
            };
            let pts: Vec<Point> = ring.iter().map(|&i| input.points[i]).collect();
            let tri_pts = |t: [usize; 3]| t.map(|i| input.points[i]);
            let Some(sep) = separation(
                tri_pts(tris[t0].0),
                tri_pts(tris[t1].0),
                input.points[a],
                input.points[b],
            ) else {
                continue;
            };
            if sep < mp.threshold
                && let Some(worst) = convex_max_angle(&pts)
                && worst <= mp.max_angle_deg
            {
                cands.push((sep, (a, b), t0, t1, ring));
            }
        }
        cands.sort_by(|x, y| x.0.total_cmp(&y.0).then(x.1.cmp(&y.1)));
        for (_, _, t0, t1, ring) in cands {
            if used[t0] || used[t1] {
                continue;
            }
            used[t0] = true;
            used[t1] = true;
            out.rings.push(ring);
            out.face.push(tris[t0].1);
            out.kind.push(CellKind::Merged);
            out.merged_pairs += 1;
        }
    }
    for (ti, (v, f)) in tris.iter().enumerate() {
        if !used[ti] {
            out.rings.push(v.to_vec());
            out.face.push(*f);
            out.kind.push(CellKind::Triangle);
        }
    }
    for (q, f) in &input.quads {
        out.rings.push(q.to_vec());
        out.face.push(*f);
        out.kind.push(CellKind::Structured);
    }
    Ok(out)
}

/// Merge parameters (see `Options::merge_threshold`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MergeParams {
    pub threshold: f64,
    pub max_angle_deg: f64,
}

/// Circumcenter separation across the shared face {a, b} of two triangles:
/// signed distance from the first circumcenter to the second along the face
/// normal pointing from the first triangle into the second, over the face
/// length. Negative for a non-Delaunay (obtuse) pair; 0 when the circumcenters
/// coincide (e.g. two halves of a rectangle).
pub fn separation(t0: [Point; 3], t1: [Point; 3], a: Point, b: Point) -> Option<f64> {
    use super::predicates::circumcenter;
    let c0 = circumcenter(t0[0], t0[1], t0[2])?;
    let c1 = circumcenter(t1[0], t1[1], t1[2])?;
    let len = geom::distance(a, b);
    if len == 0.0 {
        return None;
    }
    let mut n = [-(b[1] - a[1]) / len, (b[0] - a[0]) / len];
    // Orient n from t0's opposite vertex side toward t1.
    let apex0 = t0.iter().copied().find(|p| *p != a && *p != b)?;
    if (apex0[0] - a[0]) * n[0] + (apex0[1] - a[1]) * n[1] > 0.0 {
        n = [-n[0], -n[1]];
    }
    Some(((c1[0] - c0[0]) * n[0] + (c1[1] - c0[1]) * n[1]) / len)
}

fn is_constraint(cdt: &Cdt, a: usize, b: usize) -> bool {
    use spade::handles::FixedVertexHandle as V;
    cdt.get_edge_from_neighbors(V::from_index(a), V::from_index(b))
        .is_some_and(|e| cdt.is_constraint_edge(e.as_undirected().fix()))
}

/// Ring of two CCW triangles sharing edge {a, b}.
fn merged_ring(t0: [usize; 3], t1: [usize; 3], a: usize, b: usize) -> Option<Vec<usize>> {
    // Rotate t0 so it reads (x, y, c) with x->y the shared edge.
    let rot = |t: [usize; 3], x: usize, y: usize| -> Option<[usize; 3]> {
        (0..3)
            .map(|k| [t[k], t[(k + 1) % 3], t[(k + 2) % 3]])
            .find(|r| r[0] == x && r[1] == y)
    };
    let (x, y) = if rot(t0, a, b).is_some() {
        (a, b)
    } else {
        (b, a)
    };
    let r0 = rot(t0, x, y)?; // x, y, c
    let r1 = rot(t1, y, x)?; // y, x, d
    Some(vec![r0[1], r0[2], r0[0], r1[2]])
}

/// Area centroid of a polygon given in local coordinates (vertex mean when degenerate).
fn area_centroid(local: &[Point]) -> Point {
    let n = local.len();
    let (mut a2, mut cx, mut cy) = (0.0, 0.0, 0.0);
    for k in 0..n {
        let (p, q) = (local[k], local[(k + 1) % n]);
        let w = p[0] * q[1] - q[0] * p[1];
        a2 += w;
        cx += (p[0] + q[0]) * w;
        cy += (p[1] + q[1]) * w;
    }
    if a2 != 0.0 {
        [cx / (3.0 * a2), cy / (3.0 * a2)]
    } else {
        let s = local
            .iter()
            .fold([0.0, 0.0], |s, p| [s[0] + p[0], s[1] + p[1]]);
        [s[0] / n as f64, s[1] / n as f64]
    }
}

/// Computational center of a cell with facepoint ring `ring` and true polygon
/// `full` (the ring with face intermediate points; equal to `ring` when every
/// face is straight).
///
/// - `Ras2025`: area centroid of `full`.
/// - `Orthogonal`: the point minimizing the length-weighted squared distances
///   to the perpendicular bisectors of the ring's edges (exactly the
///   circumcenter of a triangle or any cyclic polygon).
/// - `Centroid`: area centroid of `ring`.
///
/// The target is pulled toward the ring centroid until it keeps `margin` x the
/// centroid's distance to every ring edge (`Centroid` needs no pull).
pub fn center(ring: &[Point], full: &[Point], margin: f64, rule: CenterRule) -> Point {
    let n = ring.len();
    let o = ring[0];
    let local: Vec<Point> = ring.iter().map(|p| [p[0] - o[0], p[1] - o[1]]).collect();
    let centroid = area_centroid(&local);
    let (mut m00, mut m01, mut m11, mut b0, mut b1) = (0.0, 0.0, 0.0, 0.0, 0.0);
    for k in 0..n {
        let (p, q) = (local[k], local[(k + 1) % n]);
        let len = geom::distance(p, q);
        if len == 0.0 {
            continue;
        }
        let t = [(q[0] - p[0]) / len, (q[1] - p[1]) / len];
        let m = geom::midpoint(p, q);
        let tm = t[0] * m[0] + t[1] * m[1];
        m00 += len * t[0] * t[0];
        m01 += len * t[0] * t[1];
        m11 += len * t[1] * t[1];
        b0 += len * t[0] * tm;
        b1 += len * t[1] * tm;
    }
    let ortho = match rule {
        CenterRule::Centroid => return [centroid[0] + o[0], centroid[1] + o[1]],
        CenterRule::Ras2025 => {
            let lf: Vec<Point> = full.iter().map(|p| [p[0] - o[0], p[1] - o[1]]).collect();
            area_centroid(&lf)
        }
        CenterRule::Orthogonal => {
            let det = m00 * m11 - m01 * m01;
            let scale = m00 + m11;
            if det.abs() > 1e-12 * scale * scale {
                [(m11 * b0 - m01 * b1) / det, (m00 * b1 - m01 * b0) / det]
            } else {
                centroid
            }
        }
    };
    // Largest t in [0, 1] with centroid + t (ortho - centroid) keeping the margin.
    // Signed distance to each edge is linear in t; the ring is convex.
    let mut t_max: f64 = 1.0;
    for k in 0..n {
        let (p, q) = (local[k], local[(k + 1) % n]);
        let len = geom::distance(p, q);
        if len == 0.0 {
            continue;
        }
        let nrm = [-(q[1] - p[1]) / len, (q[0] - p[0]) / len]; // inward for CCW
        let d = |x: Point| (x[0] - p[0]) * nrm[0] + (x[1] - p[1]) * nrm[1];
        let d0 = d(centroid);
        let d1 = d(ortho);
        let need = margin * d0;
        if d1 < need && d0 > d1 {
            t_max = t_max.min(((d0 - need) / (d0 - d1)).max(0.0));
        }
    }
    let c = [
        centroid[0] + t_max * (ortho[0] - centroid[0]),
        centroid[1] + t_max * (ortho[1] - centroid[1]),
    ];
    [c[0] + o[0], c[1] + o[1]]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn center_is_circumcenter_for_acute_triangle() {
        let t = [[0.0, 0.0], [4.0, 0.0], [1.0, 3.0]];
        let c = center(&t, &t, 0.1, CenterRule::Orthogonal);
        let cc = super::super::predicates::circumcenter(t[0], t[1], t[2]).unwrap();
        assert!(geom::distance(c, cc) < 1e-12);
    }

    #[test]
    fn center_stays_inside_obtuse_triangle() {
        let t = [[0.0, 0.0], [10.0, 0.0], [5.0, 0.5]];
        let c = center(&t, &t, 0.1, CenterRule::Orthogonal);
        assert!(super::super::predicates::winding_inside(c, &t) == Some(true));
        // Distance to the long edge is at least 10% of the centroid's (0.5/3).
        assert!(c[1] >= 0.1 * 0.5 / 3.0 - 1e-12);
    }

    #[test]
    fn center_of_rectangle() {
        let r = [[0.0, 0.0], [4.0, 0.0], [4.0, 2.0], [0.0, 2.0]];
        let c = center(&r, &r, 0.1, CenterRule::Orthogonal);
        assert!(geom::distance(c, [2.0, 1.0]) < 1e-12);
    }

    #[test]
    fn separation_signs() {
        let (a, b) = ([0.0, 0.0], [2.0, 0.0]);
        // Two halves of a square split by its diagonal: circumcenters coincide.
        let (p, q) = ([0.0, 0.0], [2.0, 2.0]);
        let s = separation([p, q, [2.0, 0.0]], [p, q, [0.0, 2.0]], p, q);
        assert!(s.unwrap().abs() < 1e-12);
        // Equilateral pair: separation 1/sqrt(3).
        let h = 3f64.sqrt();
        let s = separation([a, b, [1.0, h]], [a, b, [1.0, -h]], a, b).unwrap();
        assert!((s - 1.0 / 3f64.sqrt()).abs() < 1e-12);
        // Obtuse (non-Delaunay) pair: negative.
        let s = separation([a, b, [1.0, 0.2]], [a, b, [1.0, -0.2]], a, b).unwrap();
        assert!(s < 0.0);
        let r = [[0.0, 0.0], [4.0, 0.0], [4.0, 2.0], [0.0, 2.0]];
        let t = [r[0], r[1], [1.0, 3.0]];
        let c = center(&t, &t, 0.1, CenterRule::Centroid);
        assert!(geom::distance(c, [5.0 / 3.0, 1.0]) < 1e-12);
        assert!(geom::distance(center(&t, &t, 0.1, CenterRule::Ras2025), c) < 1e-12);
    }

    #[test]
    fn ras2025_center_uses_true_polygon_and_stays_inside() {
        let r = [[0.0, 0.0], [4.0, 0.0], [4.0, 2.0], [0.0, 2.0]];
        // Bottom face bulges outward to y = -2: the centroid moves down.
        let full = [[0.0, 0.0], [2.0, -2.0], [4.0, 0.0], [4.0, 2.0], [0.0, 2.0]];
        let c = center(&r, &full, 0.1, CenterRule::Ras2025);
        assert!((c[0] - 2.0).abs() < 1e-12);
        // Full centroid: (8 * 1 + 4 * (-2/3)) / 12 = 4/9 > 0.1 margin floor.
        assert!((c[1] - 4.0 / 9.0).abs() < 1e-12, "{c:?}");
        // A deep bulge would put the centroid outside the ring; it is clamped.
        let deep = [[0.0, 0.0], [2.0, -20.0], [4.0, 0.0], [4.0, 2.0], [0.0, 2.0]];
        let c = center(&r, &deep, 0.1, CenterRule::Ras2025);
        assert!((c[1] - 0.1).abs() < 1e-12, "{c:?}");
    }

    #[test]
    fn merged_ring_order() {
        // t0 = (0,1,2) CCW, t1 = (1,0,3) CCW sharing 0-1.
        let r = merged_ring([0, 1, 2], [1, 0, 3], 0, 1).unwrap();
        assert_eq!(r, vec![1, 2, 0, 3]);
    }
}
