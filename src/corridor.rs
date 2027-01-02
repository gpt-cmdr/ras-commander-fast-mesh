//! A mesh that is fine only where water collects, from a cheap coarse run.
//!
//! The cells of a coarse run whose mean depth at the crest passes a limit are the corridor. Inside
//! it the seeds of a fine mesh of the same area are used, outside it the coarse ones. Measured in
//! `docs/corridor-mesh.md`.

pub mod cli;

use crate::geom::Point;
use crate::legacy::compare::PointGrid;
use crate::lts_cost::{CostMesh, Hydraulics};

/// A coarse seed this close to a fine one, as a share of its cell's side, would only make a sliver.
pub const SEAM_SHARE: f64 = 0.1;

/// Volume over plan area of every cell at the water level `stage`.
pub fn mean_depth(hyd: &Hydraulics, stage: &[f64]) -> Vec<f64> {
    stage
        .iter()
        .zip(&hyd.cell_surface)
        .enumerate()
        .map(|(c, (&z, &area))| {
            if area > 0.0 {
                hyd.cell_volume.look(c, z, area).0 / area
            } else {
                0.0
            }
        })
        .collect()
}

/// Cells deeper than `min_depth` and `rings` rings of neighbours around them.
pub fn corridor(mesh: &CostMesh, depth: &[f64], min_depth: f64, rings: usize) -> Vec<bool> {
    let mut inside: Vec<bool> = (0..mesh.n_cells)
        .map(|c| depth.get(c).is_some_and(|&d| d > min_depth))
        .collect();
    let real = |c: i64| usize::try_from(c).ok().filter(|&c| c < mesh.n_cells);
    for _ in 0..rings {
        let before = inside.clone();
        for &[a, b] in &mesh.face_cells {
            if let (Some(a), Some(b)) = (real(a), real(b)) {
                inside[a] |= before[b];
                inside[b] |= before[a];
            }
        }
    }
    inside
}

/// The seeds of a corridor mesh.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Merged {
    /// Coarse seeds outside the corridor, then the fine ones inside it.
    pub seeds: Vec<Point>,
    pub coarse: usize,
    pub fine: usize,
    /// Coarse seeds left out because a fine one is almost on them.
    pub seam: usize,
}

/// The centres of the real cells. HEC-RAS stores those of the ghost cells after them.
fn centers<'a>(mesh: &'a CostMesh, side: &[f64]) -> Result<&'a [Point], String> {
    mesh.centers
        .get(..mesh.n_cells)
        .filter(|_| side.len() == mesh.n_cells)
        .ok_or_else(|| "the cell sides do not fit the coarse mesh".into())
}

/// How many seeds are not at the centre of a cell, or at one that already has a seed. None are when
/// the mesh was made from them.
pub fn off_center(mesh: &CostMesh, side: &[f64], seeds: &[Point]) -> Result<usize, String> {
    let centers = centers(mesh, side)?;
    let grid = PointGrid::new(centers, crate::lts_cost::median(side).unwrap_or(1.0));
    let mut taken = vec![false; centers.len()];
    Ok(seeds
        .iter()
        .filter(|&&s| {
            grid.nearest(centers, s)
                .is_none_or(|(c, d)| d > 0.01 * side[c] || std::mem::replace(&mut taken[c], true))
        })
        .count())
}

/// Whether two perimeters are the same ring, whatever its start and direction. HEC-RAS stores it
/// differently in the text and the HDF.
pub fn same_perimeter(a: &[Point], b: &[Point]) -> bool {
    let near = |p: Point, q: Point| crate::geom::distance(p, q) < 0.01;
    // Without the closing vertex.
    let open = |r: &[Point]| match r {
        [first, .., last] if near(*first, *last) => r.len() - 1,
        _ => r.len(),
    };
    let n = open(a);
    if n == 0 || n != open(b) {
        return false;
    }
    (0..n).filter(|&s| near(a[0], b[s])).any(|s| {
        (0..n).all(|i| near(a[i], b[(s + i) % n])) || (0..n).all(|i| near(a[i], b[(s + n - i) % n]))
    })
}

/// Put the two sets of seeds together. `side` is the side of each coarse cell, as the root of its
/// area. Every seed belongs to the coarse cell with the nearest centre, which is the cell that
/// holds it except beside an enforced line.
pub fn merge(
    mesh: &CostMesh,
    side: &[f64],
    inside: &[bool],
    coarse: &[Point],
    fine: &[Point],
) -> Result<Merged, String> {
    let centers = centers(mesh, side)?;
    if inside.len() != centers.len() {
        return Err("the corridor does not fit the coarse mesh".into());
    }
    let typical = crate::lts_cost::median(side).ok_or("the coarse mesh has no cells")?;
    let cells = PointGrid::new(centers, typical);
    let cell_of = |p: Point| cells.nearest(centers, p).map(|(c, _)| c);
    let fine: Vec<Point> = (fine.iter().copied())
        .filter(|&p| cell_of(p).is_some_and(|c| inside[c]))
        .collect();
    let near = PointGrid::new(&fine, typical);
    let (mut seeds, mut seam) = (Vec::new(), 0);
    for &p in coarse {
        let Some(c) = cell_of(p).filter(|&c| !inside[c]) else {
            continue;
        };
        if near
            .nearest(&fine, p)
            .is_some_and(|(_, d)| d < SEAM_SHARE * side[c])
        {
            seam += 1;
        } else {
            seeds.push(p);
        }
    }
    let (coarse, fine_kept) = (seeds.len(), fine.len());
    seeds.extend(fine);
    Ok(Merged {
        seeds,
        coarse,
        fine: fine_kept,
        seam,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::lts_cost::Tables;

    /// Four cells of side 10 in a row, and the centre of a ghost cell.
    fn row() -> CostMesh {
        CostMesh {
            n_cells: 4,
            centers: (0..5).map(|i| [10.0 * i as f64 + 5.0, 5.0]).collect(),
            face_cells: vec![[0, 1], [1, 2], [2, 3], [3, -1], [0, 9]],
            face_ends: Vec::new(),
        }
    }

    #[test]
    fn mean_depth_is_volume_over_area() {
        // A cell whose lower half fills first, and one that stays dry.
        let hyd = Hydraulics {
            cell_volume: Tables {
                start: vec![0, 3],
                count: vec![3, 2],
                z: vec![0.0, 2.0, 4.0, 5.0, 6.0],
                v: vec![0.0, 100.0, 300.0, 0.0, 100.0],
            },
            cell_surface: vec![100.0, 100.0],
            ..Hydraulics::default()
        };
        assert_eq!(mean_depth(&hyd, &[2.0, 4.0]), [1.0, 0.0]);
        assert_eq!(mean_depth(&hyd, &[5.0, 6.0]), [4.0, 1.0]);
    }

    #[test]
    fn the_corridor_grows_by_rings_and_ignores_the_edge() {
        let d = [0.0, 0.0, 0.1, 0.5];
        assert_eq!(corridor(&row(), &d, 0.25, 0), [false, false, false, true]);
        assert_eq!(corridor(&row(), &d, 0.25, 1), [false, false, true, true]);
        assert_eq!(corridor(&row(), &d, 0.25, 2), [false, true, true, true]);
        // The limit itself does not count, nor does a depth that is no number.
        assert_eq!(
            corridor(&row(), &[0.25, f64::NAN, 0.3, 0.0], 0.25, 0)[..3],
            [false, false, true]
        );
    }

    #[test]
    fn fine_seeds_replace_the_coarse_ones_inside_only() {
        let m = row();
        let fine: Vec<Point> = (0..8).map(|i| [5.0 * i as f64 + 2.5, 5.0]).collect();
        let inside = [false, false, true, true];
        let r = merge(&m, &[10.0; 4], &inside, &m.centers[..4], &fine).unwrap();
        assert_eq!((r.coarse, r.fine, r.seam), (2, 4, 0));
        assert_eq!(r.seeds[..2], m.centers[..2]);
        assert!(r.seeds[2..].iter().all(|p| p[0] > 20.0));
        // Nothing inside leaves the coarse seeds; everything inside, the fine ones.
        let none = merge(&m, &[10.0; 4], &[false; 4], &m.centers[..4], &fine).unwrap();
        assert_eq!(none.seeds, m.centers[..4]);
        let all = merge(&m, &[10.0; 4], &[true; 4], &m.centers[..4], &fine).unwrap();
        assert_eq!(all.seeds, fine);
    }

    #[test]
    fn a_coarse_seed_beside_a_fine_one_is_dropped() {
        let m = row();
        // A coarse seed close to the edge of its cell, and a fine one just across it.
        let coarse = [[5.0, 5.0], [19.6, 5.0]];
        let r = merge(
            &m,
            &[10.0; 4],
            &[false, false, true, true],
            &coarse,
            &[[20.4, 5.0]],
        )
        .unwrap();
        assert_eq!((r.coarse, r.fine, r.seam), (1, 1, 1));
        assert_eq!(r.seeds, [[5.0, 5.0], [20.4, 5.0]]);
    }

    #[test]
    fn seeds_of_another_mesh_are_noticed() {
        let m = row();
        assert_eq!(off_center(&m, &[10.0; 4], &m.centers[..4]), Ok(0));
        // A ghost cell is no cell to match.
        assert_eq!(off_center(&m, &[10.0; 4], &m.centers), Ok(1));
        assert_eq!(
            off_center(&m, &[10.0; 4], &[[5.05, 5.0], [5.2, 5.0]]),
            Ok(1)
        );
        // Two seeds in one cell leave another without.
        let c = &m.centers;
        assert_eq!(off_center(&m, &[10.0; 4], &[c[0], c[0], c[2], c[3]]), Ok(1));
        assert!(off_center(&m, &[10.0; 5], &[]).is_err());
    }

    #[test]
    fn a_perimeter_may_start_and_run_elsewhere() {
        let a = [
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 10.0],
            [0.0, 10.0],
            [0.0, 0.0],
        ];
        let turned = [
            [10.0, 10.0],
            [10.0, 0.004],
            [0.0, 0.0],
            [0.0, 10.0],
            [10.0, 10.0],
        ];
        assert!(same_perimeter(&a, &turned));
        // The closing vertex may be left out, but no other, and the order counts.
        assert!(same_perimeter(&a, &a[..4]));
        assert!(!same_perimeter(&a, &a[..3]));
        let crossed = [a[0], a[2], a[1], a[3], a[0]];
        assert!(!same_perimeter(&a, &crossed));
        assert!(!same_perimeter(&[], &[]));
        let mut moved = a;
        moved[2][0] = 11.0;
        assert!(!same_perimeter(&a, &moved));
    }

    #[test]
    fn a_corridor_of_another_mesh_is_refused() {
        let m = row();
        assert!(merge(&m, &[10.0; 4], &[true; 3], &m.centers[..4], &[]).is_err());
        assert!(merge(&m, &[10.0; 5], &[true; 4], &[], &[]).is_err());
        assert!(merge(&CostMesh::default(), &[], &[], &[], &[]).is_err());
    }
}
