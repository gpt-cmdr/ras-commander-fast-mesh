//! Mesh quality metrics for face-centric output (any [`MeshTopology`]).
//!
//! - Orthogonality: angle between an interior face's unit normal and the line
//!   joining the two computational centers it separates (0 = orthogonal).
//! - Growth ratio: larger over smaller area of the two cells sharing an
//!   interior face.
//! - Face length: chord length, absolute and relative to sqrt(mean area) of
//!   the adjacent real cells.
//! - Side counts, triangle count, smallest triangle angle, centers inside cells.

use super::predicates::point_segment_distance;
use crate::geom::{self, Point, distance};
use crate::topology::MeshTopology;
use serde::Serialize;
use std::collections::BTreeMap;

#[derive(Debug, Clone, Default, Serialize, PartialEq)]
pub struct Summary {
    pub n: usize,
    pub min: f64,
    pub mean: f64,
    pub p95: f64,
    pub max: f64,
}

impl Summary {
    pub fn of(mut v: Vec<f64>) -> Self {
        v.retain(|x| x.is_finite());
        if v.is_empty() {
            return Self::default();
        }
        // Equal keys under `total_cmp` are the same bits, so an unstable sort
        // gives the same sequence as a stable one.
        v.sort_unstable_by(f64::total_cmp);
        let n = v.len();
        let p95 = v[((n as f64 * 0.95).ceil() as usize).clamp(1, n) - 1];
        Self {
            n,
            min: v[0],
            mean: v.iter().sum::<f64>() / n as f64,
            p95,
            max: v[n - 1],
        }
    }
}

#[derive(Debug, Clone, Default, Serialize, PartialEq)]
pub struct Quality {
    pub cells: usize,
    pub faces: usize,
    pub interior_faces: usize,
    pub triangles: usize,
    /// Cell count by side count.
    pub sides: BTreeMap<usize, usize>,
    pub orthogonality_deg: Summary,
    /// Interior faces deviating more than 10 / 30 degrees.
    pub orthogonality_over_10deg: usize,
    pub orthogonality_over_30deg: usize,
    pub growth_ratio: Summary,
    pub face_length: Summary,
    pub face_length_ratio: Summary,
    pub cell_area: Summary,
    pub triangle_min_angle_deg: Summary,
    pub centers_outside: usize,
    /// Faces with intermediate points (multipoint faces).
    pub curved_faces: usize,
}

fn min_angle_deg(t: &[Point]) -> f64 {
    let mut m = f64::INFINITY;
    for k in 0..3 {
        let (a, b, c) = (t[(k + 2) % 3], t[k], t[(k + 1) % 3]);
        let (ux, uy) = (a[0] - b[0], a[1] - b[1]);
        let (vx, vy) = (c[0] - b[0], c[1] - b[1]);
        m = m.min(
            (ux * vy - uy * vx)
                .abs()
                .atan2(ux * vx + uy * vy)
                .to_degrees(),
        );
    }
    m
}

/// Where a cell is narrow: a facepoint of it is `width` away from another of its
/// faces.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Narrow {
    pub width: f64,
    pub facepoint: u32,
    /// The end of that face that is there, or both when it is in between.
    pub ends: Vec<u32>,
}

/// The cells that are at most `limit` wide somewhere, each with its narrowest
/// place: the cells at a face that is so short, and those that are almost flat.
pub(crate) fn narrow_cells(m: &MeshTopology, limit: f64) -> BTreeMap<usize, Narrow> {
    let point = |v: u32| m.facepoints[v as usize];
    let mut narrow: BTreeMap<usize, Narrow> = BTreeMap::new();
    for (i, f) in m.faces.iter().enumerate() {
        let line = m.face_polyline(i);
        for c in [f.cell0 as usize, f.cell1 as usize] {
            // A ghost cell has no ring.
            for &v in m.cells.get(c).into_iter().flatten() {
                let to = |s: &[Point]| point_segment_distance(point(v), s[0], s[1]);
                let width = line.windows(2).map(to).fold(f64::INFINITY, f64::min);
                let known = narrow.get(&c).is_some_and(|n| n.width <= width);
                if v == f.a || v == f.b || width > limit || known {
                    continue;
                }
                let near = |&e: &u32| distance(point(e), point(v)) <= limit.hypot(width);
                let mut ends = vec![f.a, f.b];
                if ends.iter().any(near) {
                    ends.retain(near);
                }
                let facepoint = v;
                narrow.insert(
                    c,
                    Narrow {
                        width,
                        facepoint,
                        ends,
                    },
                );
            }
        }
    }
    narrow
}

pub fn measure(m: &MeshTopology) -> Quality {
    let n = m.n_real_cells();
    let mut q = Quality {
        cells: n,
        faces: m.faces.len(),
        ..Default::default()
    };
    // Per-cell values in parallel (each depends on its own cell only), then
    // collected in cell order exactly as the sequential loop did.
    struct CellQ {
        area: f64,
        sides: usize,
        tri_angle: Option<f64>,
        inside: bool,
    }
    let cq: Vec<CellQ> = crate::par::map(n, 4096, |c| {
        let ring = m.ring_points(c);
        CellQ {
            area: geom::signed_area(&ring),
            sides: ring.len(),
            tri_angle: (ring.len() == 3).then(|| min_angle_deg(&ring)),
            inside: super::predicates::winding_inside(m.centers[c], &ring) == Some(true),
        }
    });
    let areas: Vec<f64> = cq.iter().map(|c| c.area).collect();
    let mut tri_angles = Vec::new();
    for c in &cq {
        *q.sides.entry(c.sides).or_default() += 1;
        if let Some(a) = c.tri_angle {
            q.triangles += 1;
            tri_angles.push(a);
        }
        if !c.inside {
            q.centers_outside += 1;
        }
    }
    q.curved_faces = m.faces.iter().filter(|f| !f.interior.is_empty()).count();
    // Per-face values in parallel, collected in face order.
    struct FaceQ {
        len: f64,
        interior: bool,
        dev: Option<f64>,
        growth: Option<f64>,
        ratio: Option<f64>,
    }
    let fq: Vec<FaceQ> = crate::par::map(m.faces.len(), 4096, |fi| {
        let f = &m.faces[fi];
        let len = m.face_chord_length(fi);
        let c0 = f.cell0 as usize;
        if m.is_ghost(f.cell1) {
            return FaceQ {
                len,
                interior: false,
                dev: None,
                growth: None,
                ratio: (areas[c0] > 0.0).then(|| len / areas[c0].sqrt()),
            };
        }
        let c1 = f.cell1 as usize;
        let (a, b) = (m.facepoints[f.a as usize], m.facepoints[f.b as usize]);
        // Unit normal (right of a->b, from cell0 toward cell1).
        let nrm = [(b[1] - a[1]) / len, -(b[0] - a[0]) / len];
        let (p, r) = (m.centers[c0], m.centers[c1]);
        let d = geom::distance(p, r);
        let dev = (d > 0.0 && len > 0.0).then(|| {
            let cosv = ((r[0] - p[0]) * nrm[0] + (r[1] - p[1]) * nrm[1]) / d;
            cosv.abs().clamp(0.0, 1.0).acos().to_degrees()
        });
        let (s0, s1) = (areas[c0], areas[c1]);
        let pos = s0 > 0.0 && s1 > 0.0;
        FaceQ {
            len,
            interior: true,
            dev,
            growth: pos.then(|| s0.max(s1) / s0.min(s1)),
            ratio: pos.then(|| len / (0.5 * (s0 + s1)).sqrt()),
        }
    });
    let (mut ortho, mut growth, mut flen, mut fratio) = (vec![], vec![], vec![], vec![]);
    for f in &fq {
        flen.push(f.len);
        if f.interior {
            q.interior_faces += 1;
        }
        if let Some(dev) = f.dev {
            if dev > 10.0 {
                q.orthogonality_over_10deg += 1;
            }
            if dev > 30.0 {
                q.orthogonality_over_30deg += 1;
            }
            ortho.push(dev);
        }
        if let Some(g) = f.growth {
            growth.push(g);
        }
        if let Some(r) = f.ratio {
            fratio.push(r);
        }
    }
    q.orthogonality_deg = Summary::of(ortho);
    q.growth_ratio = Summary::of(growth);
    q.face_length = Summary::of(flen);
    q.face_length_ratio = Summary::of(fratio);
    q.cell_area = Summary::of(areas);
    q.triangle_min_angle_deg = Summary::of(tri_angles);
    q
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::topology::tests::grid2x2;

    #[test]
    fn grid_is_orthogonal_and_uniform() {
        let q = measure(&grid2x2());
        assert_eq!(q.cells, 4);
        assert_eq!(q.interior_faces, 4);
        assert_eq!(q.triangles, 0);
        assert_eq!(q.sides.get(&4), Some(&4));
        assert!(q.orthogonality_deg.max < 1e-9);
        assert!((q.growth_ratio.max - 1.0).abs() < 1e-12);
        assert_eq!(q.centers_outside, 0);
    }

    /// A cell is narrow at a short face, and where it is almost flat. A bend of a
    /// face counts, and each cell is listed once, at its narrowest place.
    #[test]
    fn cells_are_narrow_at_short_faces_and_where_they_are_flat() {
        let place = |width, facepoint, ends: &[u32]| Narrow {
            width,
            facepoint,
            ends: ends.to_vec(),
        };
        let mut m = grid2x2();
        assert!(narrow_cells(&m, 0.999).is_empty());
        assert_eq!(narrow_cells(&m, 1.0).len(), 4);
        // The face between the lower two cells becomes 0.25 long.
        m.facepoints[4] = [1.0, 0.25];
        let narrow = narrow_cells(&m, 0.25);
        assert_eq!(narrow.keys().copied().collect::<Vec<_>>(), [0, 1]);
        for n in narrow.values() {
            let short = [n.facepoint, n.ends[0]];
            assert!(
                n.ends.len() == 1 && (short == [1, 4] || short == [4, 1]),
                "{n:?}"
            );
            assert_eq!(n.width, 0.25);
        }
        assert!(narrow_cells(&m, 0.249).is_empty());
        // Each cell at its narrowest place, not at the first one.
        let all = narrow_cells(&m, 1.0);
        let widths: Vec<f64> = all.values().map(|n| n.width).collect();
        assert_eq!(widths, [0.25, 0.25, 1.0, 1.0]);
        // Three long faces, and nothing between them.
        let points = vec![[0.0, 0.0], [60.0, 0.0], [30.0, 0.05], [30.0, 50.0]];
        let cells = vec![vec![0, 1, 2], vec![0, 2, 3], vec![2, 1, 3]];
        let mut m = MeshTopology::from_cells(points, cells, vec![[0.0; 2]; 3]).unwrap();
        let flat = |width| BTreeMap::from([(0, place(width, 2, &[0, 1]))]);
        assert_eq!(narrow_cells(&m, 0.05), flat(0.05));
        // A bend of the lower face goes round the facepoint, 0.25 below it.
        let lower = m.faces.iter_mut().find(|f| (f.a, f.b) == (0, 1)).unwrap();
        lower.interior = vec![[29.0, -0.2], [31.0, -0.2]];
        assert!(narrow_cells(&m, 0.2).is_empty());
        assert_eq!(narrow_cells(&m, 0.25), flat(0.25));
    }

    #[test]
    fn skewed_centers_are_reported() {
        let mut m = grid2x2();
        m.centers[1] = [1.5, 0.9];
        let q = measure(&m);
        assert!(q.orthogonality_deg.max > 20.0);
        assert!(q.orthogonality_over_10deg >= 1);
    }
}
