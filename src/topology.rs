//! Shared mesh topology used by both meshing modes and the 7.x exporter.
//!
//! Conventions match those observed in HEC-RAS-written geometry HDF files
//! (see `docs/hdf-schema-inventory.md`):
//!
//! - Real cell rings are counter-clockwise lists of facepoint indexes.
//! - A face runs from facepoint `a` to `b`; `cell0` lies on its left and the
//!   unit normal (right of a->b) points from `cell0` to `cell1`.
//! - Every perimeter face has `cell0` real and `cell1` a ghost cell. Ghost
//!   cells are numbered after the real cells, in face order, one per
//!   perimeter face.

use crate::fxhash::FxHashMap as HashMap;
use crate::geom::{self, Point};
use std::fmt;

/// Cell index that may refer to a real or ghost cell.
pub type CellIndex = u32;

#[derive(Debug, Clone, PartialEq)]
pub struct Face {
    pub a: u32,
    pub b: u32,
    /// Cell on the left of a->b (always real).
    pub cell0: CellIndex,
    /// Cell on the right of a->b; `>= n_real_cells` denotes a ghost cell.
    pub cell1: CellIndex,
    /// Intermediate polyline vertices between `a` and `b`, in a->b order.
    pub interior: Vec<Point>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct MeshTopology {
    pub facepoints: Vec<Point>,
    /// Counter-clockwise facepoint rings, one per real cell.
    pub cells: Vec<Vec<u32>>,
    /// Computational centers of real cells (not necessarily centroids).
    pub centers: Vec<Point>,
    pub faces: Vec<Face>,
}

#[derive(Debug, Clone, PartialEq)]
pub enum TopologyError {
    LengthMismatch {
        what: &'static str,
        expected: usize,
        found: usize,
    },
    TooManyElements {
        what: &'static str,
        count: usize,
    },
    IndexOutOfRange {
        what: &'static str,
        row: usize,
        index: i64,
        limit: usize,
    },
    DegenerateRing {
        cell: usize,
        len: usize,
    },
    RepeatedVertex {
        cell: usize,
        facepoint: u32,
    },
    InconsistentOrientation {
        cell: usize,
        a: u32,
        b: u32,
    },
    NonManifoldEdge {
        a: u32,
        b: u32,
    },
    DuplicateFace {
        first: usize,
        second: usize,
    },
    InvalidFaceCells {
        face: usize,
        cell0: i64,
        cell1: i64,
    },
    FaceNotInRing {
        cell: usize,
        face: usize,
    },
}

impl fmt::Display for TopologyError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{self:?}")
    }
}

impl std::error::Error for TopologyError {}

fn edge_key(a: u32, b: u32) -> (u32, u32) {
    if a < b { (a, b) } else { (b, a) }
}

fn checked_u32(what: &'static str, count: usize) -> Result<u32, TopologyError> {
    // Leave headroom so ghost numbering (real + perimeter) cannot overflow i32 storage.
    if count > (i32::MAX as usize) / 2 {
        return Err(TopologyError::TooManyElements { what, count });
    }
    Ok(count as u32)
}

impl MeshTopology {
    pub fn n_real_cells(&self) -> usize {
        self.cells.len()
    }

    pub fn n_ghost_cells(&self) -> usize {
        self.faces.iter().filter(|f| self.is_ghost(f.cell1)).count()
    }

    pub fn n_total_cells(&self) -> usize {
        self.n_real_cells() + self.n_ghost_cells()
    }

    pub fn is_ghost(&self, cell: CellIndex) -> bool {
        cell as usize >= self.cells.len()
    }

    pub fn ring_points(&self, cell: usize) -> Vec<Point> {
        self.cells[cell]
            .iter()
            .map(|&i| self.facepoints[i as usize])
            .collect()
    }

    fn validate_ring(facepoints: &[Point], ci: usize, ring: &[u32]) -> Result<(), TopologyError> {
        if ring.len() < 3 {
            return Err(TopologyError::DegenerateRing {
                cell: ci,
                len: ring.len(),
            });
        }
        for &p in ring {
            if p as usize >= facepoints.len() {
                return Err(TopologyError::IndexOutOfRange {
                    what: "cell facepoint",
                    row: ci,
                    index: p as i64,
                    limit: facepoints.len(),
                });
            }
        }
        // The smallest repeated facepoint (what sorting and scanning finds),
        // without allocating for the usual short rings.
        let repeated = if ring.len() <= 32 {
            let mut best: Option<u32> = None;
            for i in 0..ring.len() {
                for j in i + 1..ring.len() {
                    if ring[i] == ring[j] && best.is_none_or(|b| ring[i] < b) {
                        best = Some(ring[i]);
                    }
                }
            }
            best
        } else {
            let mut sorted = ring.to_vec();
            sorted.sort_unstable();
            sorted.windows(2).find(|w| w[0] == w[1]).map(|w| w[0])
        };
        if let Some(facepoint) = repeated {
            return Err(TopologyError::RepeatedVertex {
                cell: ci,
                facepoint,
            });
        }
        Ok(())
    }

    fn validate_rings(facepoints: &[Point], cells: &[Vec<u32>]) -> Result<(), TopologyError> {
        // Rings are independent; the first error in cell order is returned.
        crate::par::map_ranges(cells.len(), 16384, |range| {
            for ci in range {
                Self::validate_ring(facepoints, ci, &cells[ci])?;
            }
            Ok(())
        })
        .into_iter()
        .collect()
    }

    /// Build faces and ghost cells from counter-clockwise cell rings.
    ///
    /// Faces are created in first-encounter order (cells ascending, ring edges
    /// in ring order). HEC-RAS uses a different, not yet identified, face order;
    /// consumers must not depend on face numbering matching HEC-RAS.
    pub fn from_cells(
        facepoints: Vec<Point>,
        cells: Vec<Vec<u32>>,
        centers: Vec<Point>,
    ) -> Result<Self, TopologyError> {
        checked_u32("facepoints", facepoints.len())?;
        let n_cells = checked_u32("cells", cells.len())?;
        if centers.len() != cells.len() {
            return Err(TopologyError::LengthMismatch {
                what: "centers",
                expected: cells.len(),
                found: centers.len(),
            });
        }
        Self::validate_rings(&facepoints, &cells)?;

        let n_edges: usize = cells.iter().map(Vec::len).sum();
        let mut lookup: crate::fxhash::FxHashMap<(u32, u32), usize> =
            crate::fxhash::map_with_capacity(n_edges / 2 + 1);
        let mut faces: Vec<Face> = Vec::with_capacity(n_edges / 2 + 1);
        let mut has_cell1: Vec<bool> = Vec::with_capacity(n_edges / 2 + 1);

        for (ci, ring) in cells.iter().enumerate() {
            let ci = ci as u32;
            for t in 0..ring.len() {
                let (a, b) = (ring[t], ring[(t + 1) % ring.len()]);
                match lookup.get(&edge_key(a, b)) {
                    None => {
                        lookup.insert(edge_key(a, b), faces.len());
                        faces.push(Face {
                            a,
                            b,
                            cell0: ci,
                            cell1: u32::MAX,
                            interior: Vec::new(),
                        });
                        has_cell1.push(false);
                    }
                    Some(&fi) => {
                        let face = &mut faces[fi];
                        if has_cell1[fi] {
                            return Err(TopologyError::NonManifoldEdge { a, b });
                        }
                        if face.a != b || face.b != a {
                            return Err(TopologyError::InconsistentOrientation {
                                cell: ci as usize,
                                a,
                                b,
                            });
                        }
                        face.cell1 = ci;
                        has_cell1[fi] = true;
                    }
                }
            }
        }

        let mut next_ghost = n_cells;
        for (face, set) in faces.iter_mut().zip(&has_cell1) {
            if !set {
                face.cell1 = next_ghost;
                next_ghost = next_ghost
                    .checked_add(1)
                    .ok_or(TopologyError::TooManyElements {
                        what: "ghost cells",
                        count: usize::MAX,
                    })?;
            }
        }
        checked_u32("faces", faces.len())?;
        Ok(Self {
            facepoints,
            cells,
            centers,
            faces,
        })
    }

    /// Exact sequential face-table validation used when any face-table check
    /// fails, guaranteeing exact first-error precedence across interleaved
    /// `IndexOutOfRange`, `DuplicateFace`, and `InvalidFaceCells`.
    fn from_faces_seq_check(
        facepoints_len: usize,
        n_real: usize,
        faces: &[Face],
    ) -> Result<(), TopologyError> {
        let mut lookup: HashMap<(u32, u32), usize> =
            HashMap::with_capacity_and_hasher(faces.len(), Default::default());
        let mut next_ghost = n_real as u64;
        for (fi, f) in faces.iter().enumerate() {
            for p in [f.a, f.b] {
                if p as usize >= facepoints_len {
                    return Err(TopologyError::IndexOutOfRange {
                        what: "face facepoint",
                        row: fi,
                        index: p as i64,
                        limit: facepoints_len,
                    });
                }
            }
            if let Some(prev) = lookup.insert(edge_key(f.a, f.b), fi) {
                return Err(TopologyError::DuplicateFace {
                    first: prev,
                    second: fi,
                });
            }
            let ghost_ok = f.cell1 as usize >= n_real && f.cell1 as u64 == next_ghost;
            if f.cell0 as usize >= n_real
                || f.cell0 == f.cell1
                || (f.cell1 as usize >= n_real && !ghost_ok)
            {
                return Err(TopologyError::InvalidFaceCells {
                    face: fi,
                    cell0: f.cell0 as i64,
                    cell1: f.cell1 as i64,
                });
            }
            if ghost_ok {
                next_ghost += 1;
            }
        }
        Ok(())
    }

    /// Adopt an existing face table (for example one read from HEC-RAS),
    /// checking it against the cell rings. Ghost cells must already be numbered
    /// `n_real..` in face order.
    pub fn from_faces(
        facepoints: Vec<Point>,
        cells: Vec<Vec<u32>>,
        centers: Vec<Point>,
        faces: Vec<Face>,
    ) -> Result<Self, TopologyError> {
        checked_u32("facepoints", facepoints.len())?;
        checked_u32("faces", faces.len())?;
        let n_real = cells.len();
        if centers.len() != n_real {
            return Err(TopologyError::LengthMismatch {
                what: "centers",
                expected: n_real,
                found: centers.len(),
            });
        }
        Self::validate_rings(&facepoints, &cells)?;

        let n_fp = facepoints.len();
        // 1. Check face bounds, cell0/cell1 validity and sequential ghost numbering
        //    in parallel using chunk prefix sums; any anomaly falls back to the
        //    exact sequential pass so error precedence never changes.
        let chunk_stats: Vec<Option<(u64, Option<u64>)>> =
            crate::par::map_ranges(faces.len(), 8192, |range| {
                let mut ghosts = 0u64;
                let mut first_ghost: Option<u64> = None;
                for f in &faces[range] {
                    if f.a as usize >= n_fp
                        || f.b as usize >= n_fp
                        || f.cell0 as usize >= n_real
                        || f.cell0 == f.cell1
                    {
                        return None;
                    }
                    if f.cell1 as usize >= n_real {
                        let g = f.cell1 as u64;
                        match first_ghost {
                            None => first_ghost = Some(g),
                            Some(base) if g != base + ghosts => return None,
                            Some(_) => {}
                        }
                        ghosts += 1;
                    }
                }
                Some((ghosts, first_ghost))
            });
        let mut expected_ghost = n_real as u64;
        let mut face_checks_ok = true;
        for st in chunk_stats {
            let Some((ghosts, first_ghost)) = st else {
                face_checks_ok = false;
                break;
            };
            if ghosts > 0 && first_ghost != Some(expected_ghost) {
                face_checks_ok = false;
                break;
            }
            expected_ghost += ghosts;
        }
        if !face_checks_ok {
            Self::from_faces_seq_check(n_fp, n_real, &faces)?;
        }

        // 2. Build a flat CSR edge lookup keyed by `min(f.a, f.b)` -> `(max(f.a, f.b), fi)`.
        //    Bucket degrees are O(1) (typically 1-4), so checking duplicates per
        //    bucket in parallel and probing each cell's ring edges in parallel
        //    avoids a multi-million-entry hash table.
        let mut start = vec![0usize; n_fp + 1];
        for f in &faces {
            let lo = f.a.min(f.b) as usize;
            start[lo + 1] += 1;
        }
        for i in 0..n_fp {
            start[i + 1] += start[i];
        }
        let mut fill = start.clone();
        let mut entries: Vec<(u32, u32)> = vec![(0, 0); faces.len()];
        for (fi, f) in faces.iter().enumerate() {
            let (lo, hi) = edge_key(f.a, f.b);
            let slot = &mut fill[lo as usize];
            entries[*slot] = (hi, fi as u32);
            *slot += 1;
        }
        drop(fill);
        let dup_found = crate::par::map_ranges(n_fp, 8192, |range| {
            for v in range {
                let slice = &entries[start[v]..start[v + 1]];
                if slice.len() > 1 {
                    for i in 0..slice.len() {
                        let hi = slice[i].0;
                        for &(other, _) in &slice[i + 1..] {
                            if other == hi {
                                return true;
                            }
                        }
                    }
                }
            }
            false
        })
        .into_iter()
        .any(|d| d);
        if dup_found {
            Self::from_faces_seq_check(n_fp, n_real, &faces)?;
        }

        // 3. Verify every real cell's ring edges in parallel, returning the
        //    earliest error in ascending `(cell, t)` order.
        let ring_errs: Vec<Option<TopologyError>> =
            crate::par::map_ranges(cells.len(), 4096, |range| {
                for ci in range {
                    let ring = &cells[ci];
                    let k = ring.len();
                    for t in 0..k {
                        let (a, b) = (ring[t], ring[(t + 1) % k]);
                        let (lo, hi) = edge_key(a, b);
                        let slice = &entries[start[lo as usize]..start[lo as usize + 1]];
                        let Some(&(_, fi32)) = slice.iter().find(|&&(h, _)| h == hi) else {
                            return Some(TopologyError::NonManifoldEdge { a, b });
                        };
                        let fi = fi32 as usize;
                        let f = &faces[fi];
                        let left = f.cell0 as usize == ci && f.a == a && f.b == b;
                        let right = f.cell1 as usize == ci && f.a == b && f.b == a;
                        if !(left || right) {
                            return Some(TopologyError::FaceNotInRing { cell: ci, face: fi });
                        }
                    }
                }
                None
            });
        if let Some(e) = ring_errs.into_iter().flatten().next() {
            return Err(e);
        }
        Ok(Self {
            facepoints,
            cells,
            centers,
            faces,
        })
    }

    /// Face chord length (HEC-RAS face length uses the a-b chord, not the polyline).
    pub fn face_chord_length(&self, face: usize) -> f64 {
        let f = &self.faces[face];
        geom::distance(self.facepoints[f.a as usize], self.facepoints[f.b as usize])
    }

    /// Face polyline including intermediate points.
    pub fn face_polyline(&self, face: usize) -> Vec<Point> {
        let f = &self.faces[face];
        let mut pts = Vec::with_capacity(f.interior.len() + 2);
        pts.push(self.facepoints[f.a as usize]);
        pts.extend_from_slice(&f.interior);
        pts.push(self.facepoints[f.b as usize]);
        pts
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    /// 2x2 grid of unit squares; facepoints row-major on a 3x3 lattice.
    pub fn grid2x2() -> MeshTopology {
        let mut fps = Vec::new();
        for j in 0..3 {
            for i in 0..3 {
                fps.push([i as f64, j as f64]);
            }
        }
        let cell = |i: u32, j: u32| {
            let p = j * 3 + i;
            vec![p, p + 1, p + 4, p + 3]
        };
        let cells = vec![cell(0, 0), cell(1, 0), cell(0, 1), cell(1, 1)];
        let centers = vec![[0.5, 0.5], [1.5, 0.5], [0.5, 1.5], [1.5, 1.5]];
        MeshTopology::from_cells(fps, cells, centers).unwrap()
    }

    #[test]
    fn grid_counts_and_ghosts() {
        let m = grid2x2();
        assert_eq!(m.faces.len(), 12);
        assert_eq!(m.n_ghost_cells(), 8);
        let ghosts: Vec<u32> = m
            .faces
            .iter()
            .map(|f| f.cell1)
            .filter(|&c| c >= 4)
            .collect();
        assert_eq!(ghosts, (4..12).collect::<Vec<_>>());
        for f in &m.faces {
            assert!(!m.is_ghost(f.cell0));
        }
    }

    #[test]
    fn rejects_clockwise_neighbor() {
        let fps = vec![
            [0.0, 0.0],
            [1.0, 0.0],
            [1.0, 1.0],
            [0.0, 1.0],
            [2.0, 0.0],
            [2.0, 1.0],
        ];
        // Second cell is clockwise, so the shared edge 1-2 is traversed in the same direction.
        let cells = vec![vec![0, 1, 2, 3], vec![1, 2, 5, 4]];
        let err = MeshTopology::from_cells(fps, cells, vec![[0.5, 0.5], [1.5, 0.5]]).unwrap_err();
        assert!(matches!(err, TopologyError::InconsistentOrientation { .. }));
    }

    #[test]
    fn from_faces_roundtrip() {
        let m = grid2x2();
        let again = MeshTopology::from_faces(
            m.facepoints.clone(),
            m.cells.clone(),
            m.centers.clone(),
            m.faces.clone(),
        )
        .unwrap();
        assert_eq!(m, again);
    }

    #[test]
    fn from_faces_threaded_and_error_precedence() {
        // Large enough to exercise multiple ranges in `par::map_ranges`.
        let k = 80u32;
        let mut fps = Vec::with_capacity(((k + 1) * (k + 1)) as usize);
        for j in 0..=k {
            for i in 0..=k {
                fps.push([i as f64, j as f64]);
            }
        }
        let mut cells = Vec::with_capacity((k * k) as usize);
        let mut centers = Vec::with_capacity((k * k) as usize);
        for j in 0..k {
            for i in 0..k {
                let p = j * (k + 1) + i;
                cells.push(vec![p, p + 1, p + k + 2, p + k + 1]);
                centers.push([i as f64 + 0.5, j as f64 + 0.5]);
            }
        }
        let base = MeshTopology::from_cells(fps, cells, centers).unwrap();
        let one = crate::par::with_threads(1, || {
            MeshTopology::from_faces(
                base.facepoints.clone(),
                base.cells.clone(),
                base.centers.clone(),
                base.faces.clone(),
            )
            .unwrap()
        });
        let eight = crate::par::with_threads(8, || {
            MeshTopology::from_faces(
                base.facepoints.clone(),
                base.cells.clone(),
                base.centers.clone(),
                base.faces.clone(),
            )
            .unwrap()
        });
        assert_eq!(one, base);
        assert_eq!(one, eight);

        // Interleaved face errors: DuplicateFace at fi=1 must win over
        // InvalidFaceCells at fi=2 (exact sequential precedence).
        let mut bad_faces = base.faces.clone();
        bad_faces[1].a = bad_faces[0].a;
        bad_faces[1].b = bad_faces[0].b;
        bad_faces[2].cell0 = u32::MAX;
        let e1 = crate::par::with_threads(1, || {
            MeshTopology::from_faces(
                base.facepoints.clone(),
                base.cells.clone(),
                base.centers.clone(),
                bad_faces.clone(),
            )
            .unwrap_err()
        });
        let e8 = crate::par::with_threads(8, || {
            MeshTopology::from_faces(
                base.facepoints.clone(),
                base.cells.clone(),
                base.centers.clone(),
                bad_faces,
            )
            .unwrap_err()
        });
        assert_eq!(e1, e8);
        assert_eq!(
            e8,
            TopologyError::DuplicateFace {
                first: 0,
                second: 1
            }
        );

        // Ring-edge error: flipped face orientation in a later cell reports
        // exact earliest `FaceNotInRing`.
        let mut flipped = base.faces.clone();
        let target = flipped
            .iter()
            .position(|f| !base.is_ghost(f.cell1))
            .unwrap();
        let f = &mut flipped[target];
        std::mem::swap(&mut f.a, &mut f.b);
        let r1 = crate::par::with_threads(1, || {
            MeshTopology::from_faces(
                base.facepoints.clone(),
                base.cells.clone(),
                base.centers.clone(),
                flipped.clone(),
            )
            .unwrap_err()
        });
        let r8 = crate::par::with_threads(8, || {
            MeshTopology::from_faces(
                base.facepoints.clone(),
                base.cells.clone(),
                base.centers.clone(),
                flipped,
            )
            .unwrap_err()
        });
        assert_eq!(r1, r8);
        assert!(matches!(r8, TopologyError::FaceNotInRing { .. }));
    }
}
