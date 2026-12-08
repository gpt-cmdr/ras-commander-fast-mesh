//! Derivation of the HEC-RAS 7.x `Geometry/2D Flow Areas/<area>` connectivity
//! tables from a [`MeshTopology`]. The HDF writer in `crate::export` writes them.
//!
//! Table names, shapes and conventions follow `docs/hdf-schema-inventory.md`.

use crate::geom;
use crate::topology::{MeshTopology, TopologyError};

trait SignumOrZero {
    fn signum_or_zero(self) -> f64;
}

impl SignumOrZero for f64 {
    /// .NET `Math.Sign`: -1, 0 or 1.
    fn signum_or_zero(self) -> f64 {
        if self > 0.0 {
            1.0
        } else if self < 0.0 {
            -1.0
        } else {
            0.0
        }
    }
}

/// Start/count rows paired with a flat value table, as HEC-RAS stores ragged arrays.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Ragged<T> {
    pub info: Vec<[i32; 2]>,
    pub values: Vec<T>,
}

impl<T: Clone> Ragged<T> {
    fn push_row(&mut self, row: &[T]) {
        self.info.push([self.values.len() as i32, row.len() as i32]);
        self.values.extend_from_slice(row);
    }

    pub fn row(&self, i: usize) -> &[T] {
        let [s, c] = self.info[i];
        &self.values[s as usize..(s + c) as usize]
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct LayoutTables {
    pub n_real_cells: usize,
    /// `Cells FacePoint Indexes`: rows = all cells, width = max real ring length, pad -1.
    pub cells_facepoint_indexes: Vec<Vec<i32>>,
    /// `Cells Center Coordinate`: real centers then ghost centers.
    pub cells_center_coordinate: Vec<[f64; 2]>,
    /// `Cells Face and Orientation Info/Values`; orientation +1 when the cell is `cell0`.
    pub cells_face_orientation: Ragged<[i32; 2]>,
    pub faces_facepoint_indexes: Vec<[i32; 2]>,
    pub faces_cell_indexes: Vec<[i32; 2]>,
    /// `Faces NormalUnitVector and Length` (stored as float32 by HEC-RAS).
    pub faces_normal_length: Vec<[f32; 3]>,
    /// `Faces Perimeter Info/Values`: intermediate face points.
    pub faces_perimeter: Ragged<[f64; 2]>,
    /// `FacePoints Is Perimeter`: -1 on the perimeter, 0 otherwise.
    pub facepoints_is_perimeter: Vec<i32>,
    /// `FacePoints Cell Info / Cell Index Values`.
    pub facepoints_cells: Ragged<i32>,
    /// `FacePoints Face and Orientation Info/Values`; +1 when the face points toward the facepoint.
    pub facepoints_face_orientation: Ragged<[i32; 2]>,
}

/// How ghost-cell computational centers are evaluated.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum GhostCenterRule {
    /// IEEE binary64 arithmetic: every profile except `hec702-exact` with an
    /// in-process `Ras.exe` mesh.
    #[default]
    Binary64,
    /// The same arc-length midpoint with x87 extended-precision intermediates
    /// (64-bit significand, ties to even; [`crate::legacy::x87`]) and `double`
    /// locals stored as binary64 between statements ([`arc_midpoint_x87`]).
    ///
    /// Used only by `hec702-exact` when 32-bit `Ras.exe` meshes the area in
    /// process (`TinArithmetic::X87Extended`, up to 5500 seeds). Leading
    /// hypothesis: 1 discriminating reference ghost (HEC-RAS 7.0.2 Klawitter
    /// g01, cell 4623) of 31,372 ghosts (10,704 curved) in the 32 reference
    /// geometry HDFs held; `examples/ghost_center_diff` re-checks every new
    /// reference and fails on a contradiction. Above 5500 seeds the binary64
    /// choice rests on the TIN host evidence, not on ghost evidence: both rules
    /// agree on every ghost of the large-mesh references held. The Windows x86 default
    /// precision control is 53 bits, under which this rule equals `Binary64`;
    /// the observed reference therefore implies precision control 64 here.
    X87Ext64,
}

/// Ghost cell computational center: the arc-length midpoint of the face polyline
/// (the chord midpoint for straight faces). Matches every HEC-RAS 6.2/6.3
/// reference face examined, including faces with intermediate points.
fn ghost_center(m: &MeshTopology, face: usize, rule: GhostCenterRule) -> [f64; 2] {
    ghost_center_of(&m.face_polyline(face), rule)
}

/// [`ghost_center`] for a face polyline (first facepoint, interior points,
/// second facepoint).
pub fn ghost_center_of(poly: &[[f64; 2]], rule: GhostCenterRule) -> [f64; 2] {
    if rule == GhostCenterRule::X87Ext64 {
        return arc_midpoint_x87(poly);
    }
    let total: f64 = poly.windows(2).map(|w| geom::distance(w[0], w[1])).sum();
    let half = 0.5 * total;
    let mut walked = 0.0;
    for w in poly.windows(2) {
        let len = geom::distance(w[0], w[1]);
        if len > 0.0 && walked + len >= half {
            let t = (half - walked) / len;
            return [
                w[0][0] + t * (w[1][0] - w[0][0]),
                w[0][1] + t * (w[1][1] - w[0][1]),
            ];
        }
        walked += len;
    }
    geom::midpoint(poly[0], poly[poly.len() - 1])
}

/// The binary64 arc-length midpoint with each expression evaluated in x87
/// registers (64-bit significand) and each `double` local stored as binary64:
/// segment lengths `sqrt(dx^2 + dy^2)`, the running sums `total` and
/// `walked`, `half`, and `t`. Same statements and walk as the binary64 rule.
pub fn arc_midpoint_x87(poly: &[[f64; 2]]) -> [f64; 2] {
    use crate::legacy::x87::Ext;
    use std::cmp::Ordering;
    let x = Ext::from_f64;
    let length = |p: [f64; 2], q: [f64; 2]| {
        let dx = x(p[0]).minus(x(q[0]));
        let dy = x(p[1]).minus(x(q[1]));
        dx.times(dx).plus(dy.times(dy)).sqrt().to_f64()
    };
    let mut total = 0.0;
    for w in poly.windows(2) {
        total = x(total).plus(x(length(w[0], w[1]))).to_f64();
    }
    let half = x(0.5).times(x(total)).to_f64();
    let mut walked = 0.0;
    for w in poly.windows(2) {
        let len = length(w[0], w[1]);
        if len > 0.0 && x(walked).plus(x(len)).compare(x(half)) != Ordering::Less {
            let t = x(half).minus(x(walked)).over(x(len)).to_f64();
            let lerp = |a: f64, b: f64| x(a).plus(x(t).times(x(b).minus(x(a)))).to_f64();
            return [lerp(w[0][0], w[1][0]), lerp(w[0][1], w[1][1])];
        }
        walked = x(walked).plus(x(len)).to_f64();
    }
    let (a, b) = (poly[0], poly[poly.len() - 1]);
    let mid = |p: f64, q: f64| x(0.5).times(x(p).plus(x(q))).to_f64();
    [mid(a[0], b[0]), mid(a[1], b[1])]
}

/// Numbering details a [`MeshTopology`] cannot carry.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct LayoutHints {
    /// First face of each facepoint's fan (`u32::MAX`: use the default rule).
    /// Used for interior facepoints only; a face not incident to the
    /// facepoint is ignored.
    pub fan_start: Vec<u32>,
    /// Evaluation rule for ghost-cell centers (`Binary64` by default).
    pub ghost_center: GhostCenterRule,
}

/// [`derive_with`] without hints.
pub fn derive(m: &MeshTopology) -> Result<LayoutTables, TopologyError> {
    derive_with(m, None)
}

/// True when every non-perimeter fan in `tables` closed as a single cycle
/// without hitting a ghost cell.
///
/// Proof that `derive_with(m, hints) == Ok(tables)` plus this check guarantees
/// `derive(m).is_ok()` (allowing `validate` and the writer to share one
/// derivation):
/// - Step 1 (`cell_faces`) does not read `hints`, so it succeeds identically.
/// - For each facepoint `p` with empty `incident` or `perimeter_start.is_some()`,
///   `derive_with` ignores `hints` and executes the exact same walk as `derive`.
///   When `perimeter_start.is_some()`, `sides(start).1` is a ghost cell, so
///   `cells[0]` is a ghost cell.
/// - For each facepoint `p` with `perimeter_start.is_none()`, `cells[0]` is
///   real. The walk pushes one entry to `cells_out` per face plus one extra
///   entry only when it breaks on `m.is_ghost(left)`. Thus
///   `cells.len() == faces.len()` holds iff the walk broke on `cur == start`
///   with `faces.len() == incident.len()` and zero `FaceNotInRing` errors.
///   Because the transition `cur -> next(cur)` is a deterministic function on
///   the finite set `incident`, returning to `start` after `|incident|` steps
///   without revisiting `start` earlier implies all `|incident|` visited faces
///   are distinct: the transition is a single cycle covering all of `incident`.
///   Since `derive`'s default start is always an element of `incident`, walking
///   from it traverses the exact same cycle of length `|incident|` and succeeds.
pub(crate) fn all_interior_fans_closed(m: &MeshTopology, tables: &LayoutTables) -> bool {
    (0..m.facepoints.len()).all(|p| {
        let cells = tables.facepoints_cells.row(p);
        let faces = tables.facepoints_face_orientation.row(p);
        cells.is_empty() || m.is_ghost(cells[0] as u32) || cells.len() == faces.len()
    })
}

/// Derive the tables. Facepoint fans run counter-clockwise. A perimeter fan
/// starts at the perimeter face whose right side (seen from the facepoint)
/// is a ghost cell. An interior fan starts at the hinted face, or by
/// default where HEC-RAS 7.0.1 starts it when no face at the facepoint was
/// collapsed: at the face entering the facepoint in the ring of the
/// lowest-index cell around it.
pub fn derive_with(
    m: &MeshTopology,
    hints: Option<&LayoutHints>,
) -> Result<LayoutTables, TopologyError> {
    let n_real = m.n_real_cells();
    let ghost_rule = hints.map_or(GhostCenterRule::Binary64, |h| h.ghost_center);
    let n_fp = m.facepoints.len();
    let n_faces = m.faces.len();

    // Flat CSR edge lookup keyed by `min(f.a, f.b)` (counting sort in face
    // order). Reverse scan on lookup matches HashMap last-insert-wins if any
    // duplicate face exists on an externally mutated MeshTopology.
    let mut edge_start = vec![0usize; n_fp + 1];
    let mut fp_start = vec![0usize; n_fp + 1];
    let mut n_ghost = 0usize;
    for f in &m.faces {
        let (a, b) = (f.a as usize, f.b as usize);
        if a.min(b) < n_fp {
            edge_start[a.min(b) + 1] += 1;
        }
        fp_start[a + 1] += 1;
        fp_start[b + 1] += 1;
        if m.is_ghost(f.cell1) {
            n_ghost += 1;
        }
    }
    for i in 0..n_fp {
        edge_start[i + 1] += edge_start[i];
        fp_start[i + 1] += fp_start[i];
    }
    let mut edge_fill = edge_start.clone();
    let mut edge_flat = vec![(0u32, 0usize); edge_start[n_fp]];
    let mut fp_fill = fp_start.clone();
    let mut fp_flat = vec![0usize; fp_start[n_fp]];
    let mut ffp = Vec::with_capacity(n_faces);
    let mut fci = Vec::with_capacity(n_faces);
    let mut fper = Ragged {
        info: Vec::with_capacity(n_faces),
        values: Vec::with_capacity(m.faces.iter().map(|f| f.interior.len()).sum()),
    };
    let mut is_per = vec![0i32; n_fp];
    for (fi, f) in m.faces.iter().enumerate() {
        let (a, b) = (f.a as usize, f.b as usize);
        let (u, v) = (f.a.min(f.b), f.a.max(f.b));
        if (u as usize) < n_fp {
            let k = &mut edge_fill[u as usize];
            edge_flat[*k] = (v, fi);
            *k += 1;
        }
        fp_flat[fp_fill[a]] = fi;
        fp_fill[a] += 1;
        fp_flat[fp_fill[b]] = fi;
        fp_fill[b] += 1;

        ffp.push([f.a as i32, f.b as i32]);
        fci.push([f.cell0 as i32, f.cell1 as i32]);
        fper.push_row(&f.interior);
        if m.is_ghost(f.cell1) {
            is_per[a] = -1;
            is_per[b] = -1;
        }
    }
    drop(edge_fill);
    drop(fp_fill);

    let find_face = |a: u32, b: u32| -> Option<usize> {
        let (u, v) = (a.min(b) as usize, a.max(b));
        if u >= n_fp {
            return None;
        }
        edge_flat[edge_start[u]..edge_start[u + 1]]
            .iter()
            .rev()
            .find(|&&(w, _)| w == v)
            .map(|&(_, fi)| fi)
    };

    // Faces of each real cell, in ring-edge order (edge t = ring[t] -> ring[t+1]).
    // Cells are independent: computed in parallel, the first error in cell
    // order is returned.
    let cell_faces: Vec<Vec<usize>> = crate::par::map_ranges(n_real, 8192, |range| {
        let mut out = Vec::with_capacity(range.len());
        for ci in range {
            let ring = &m.cells[ci];
            let mut fs = Vec::with_capacity(ring.len());
            for t in 0..ring.len() {
                let (a, b) = (ring[t], ring[(t + 1) % ring.len()]);
                fs.push(find_face(a, b).ok_or(TopologyError::NonManifoldEdge { a, b })?);
            }
            out.push(fs);
        }
        Ok::<Vec<Vec<usize>>, TopologyError>(out)
    })
    .into_iter()
    .collect::<Result<Vec<_>, _>>()?
    .into_iter()
    .flatten()
    .collect();

    // Face normals and lengths: independent per face, merged in face order.
    let fnl: Vec<[f32; 3]> = crate::par::map(n_faces, 8192, |fi| {
        let f = &m.faces[fi];
        let (pa, pb) = (m.facepoints[f.a as usize], m.facepoints[f.b as usize]);
        let len = geom::distance(pa, pb);
        // HEC-RAS negates the left-hand unit normal, so axis-parallel faces
        // carry a negative zero.
        let (dx, dy) = (pb[0] - pa[0], pb[1] - pa[1]);
        let (nx, ny) = if dx == 0.0 {
            (-(-dy).signum_or_zero(), -0.0)
        } else if dy == 0.0 {
            (-0.0, -dx.signum())
        } else {
            (dy / len, -dx / len)
        };
        [nx as f32, ny as f32, len as f32]
    });

    let width = m.cells.iter().map(Vec::len).max().unwrap_or(2).max(2);
    let total_real_edges: usize = m.cells.iter().map(Vec::len).sum();
    let mut cfp: Vec<Vec<i32>> = Vec::with_capacity(n_real + n_ghost);
    let mut centers = Vec::with_capacity(n_real + n_ghost);
    centers.extend_from_slice(&m.centers);
    let mut cfo = Ragged {
        info: Vec::with_capacity(n_real + n_ghost),
        values: Vec::with_capacity(total_real_edges + n_ghost),
    };
    for (ci, ring) in m.cells.iter().enumerate() {
        let mut row = vec![-1i32; width];
        for (dst, &p) in row.iter_mut().zip(ring) {
            *dst = p as i32;
        }
        cfp.push(row);
        let fs = &cell_faces[ci];
        cfo.info.push([cfo.values.len() as i32, fs.len() as i32]);
        for &fi in fs {
            cfo.values.push([
                fi as i32,
                if m.faces[fi].cell0 as usize == ci {
                    1
                } else {
                    -1
                },
            ]);
        }
    }
    for (fi, f) in m.faces.iter().enumerate() {
        if m.is_ghost(f.cell1) {
            let mut row = vec![-1i32; width];
            row[0] = f.a as i32;
            row[1] = f.b as i32;
            cfp.push(row);
            centers.push(ghost_center(m, fi, ghost_rule));
            cfo.push_row(&[[fi as i32, -1]]);
        }
    }

    // Walk each facepoint's fan counter-clockwise using cell topology (no
    // angle sorting). Fans are independent: walked in parallel per contiguous
    // facepoint range into flat chunk buffers (avoiding per-facepoint heap
    // allocations), concatenated in facepoint order, and the first error in
    // facepoint order is returned.
    struct FanChunk {
        cell_counts: Vec<i32>,
        cells_vals: Vec<i32>,
        fo_counts: Vec<i32>,
        fo_vals: Vec<[i32; 2]>,
    }
    let chunks: Vec<FanChunk> = crate::par::map_ranges(n_fp, 8192, |range| {
        let n_chunk = range.len();
        let edge_est = fp_start[range.end] - fp_start[range.start];
        let mut cell_counts = Vec::with_capacity(n_chunk);
        let mut cells_vals = Vec::with_capacity(edge_est + n_chunk);
        let mut fo_counts = Vec::with_capacity(n_chunk);
        let mut fo_vals = Vec::with_capacity(edge_est);
        let mut faces_out = Vec::with_capacity(16);
        for p in range {
            let incident = &fp_flat[fp_start[p]..fp_start[p + 1]];
            if incident.is_empty() {
                cell_counts.push(0);
                fo_counts.push(0);
                continue;
            }
            let p32 = p as u32;
            // (left, right) cells seen when looking from p along the face.
            let sides = |fi: usize| {
                let f = &m.faces[fi];
                if f.a == p32 {
                    (f.cell0, f.cell1)
                } else {
                    (f.cell1, f.cell0)
                }
            };
            let perimeter_start = incident.iter().copied().find(|&fi| m.is_ghost(sides(fi).1));
            let start = match perimeter_start {
                Some(f) => f,
                None => {
                    let hinted = hints
                        .and_then(|h| h.fan_start.get(p))
                        .map(|&f| f as usize)
                        .filter(|f| incident.contains(f));
                    match hinted {
                        Some(f) => f,
                        None => interior_fan_start(m, &cell_faces, incident, p32)
                            .unwrap_or_else(|| *incident.iter().min().expect("non-empty")),
                    }
                }
            };
            faces_out.clear();
            let cells_start = cells_vals.len();
            let mut cur = start;
            loop {
                let (left, right) = sides(cur);
                faces_out.push(cur);
                cells_vals.push(right as i32);
                if m.is_ghost(left) {
                    cells_vals.push(left as i32);
                    break;
                }
                let ring = &m.cells[left as usize];
                let k =
                    ring.iter()
                        .position(|&q| q == p32)
                        .ok_or(TopologyError::FaceNotInRing {
                            cell: left as usize,
                            face: cur,
                        })?;
                let fs = &cell_faces[left as usize];
                let (prev, next) = (fs[(k + ring.len() - 1) % ring.len()], fs[k]);
                cur = if prev == cur { next } else { prev };
                if cur == start || faces_out.len() > incident.len() {
                    break;
                }
            }
            if faces_out.len() != incident.len() {
                // Fan did not close over all incident faces: non-manifold vertex (e.g. bow-tie).
                let f = &m.faces[incident[0]];
                return Err(TopologyError::NonManifoldEdge { a: f.a, b: f.b });
            }
            cell_counts.push((cells_vals.len() - cells_start) as i32);
            fo_counts.push(faces_out.len() as i32);
            for &fi in &faces_out {
                fo_vals.push([fi as i32, if m.faces[fi].b == p32 { 1 } else { -1 }]);
            }
        }
        Ok(FanChunk {
            cell_counts,
            cells_vals,
            fo_counts,
            fo_vals,
        })
    })
    .into_iter()
    .collect::<Result<Vec<_>, TopologyError>>()?;

    let total_fp_cells: usize = chunks.iter().map(|c| c.cells_vals.len()).sum();
    let total_fp_fo: usize = chunks.iter().map(|c| c.fo_vals.len()).sum();
    let mut fp_cells = Ragged {
        info: Vec::with_capacity(n_fp),
        values: Vec::with_capacity(total_fp_cells),
    };
    let mut fp_fo = Ragged {
        info: Vec::with_capacity(n_fp),
        values: Vec::with_capacity(total_fp_fo),
    };
    let mut cell_off = 0i32;
    let mut fo_off = 0i32;
    for chunk in chunks {
        for c in chunk.cell_counts {
            fp_cells.info.push([cell_off, c]);
            cell_off += c;
        }
        fp_cells.values.extend_from_slice(&chunk.cells_vals);
        for c in chunk.fo_counts {
            fp_fo.info.push([fo_off, c]);
            fo_off += c;
        }
        fp_fo.values.extend_from_slice(&chunk.fo_vals);
    }

    Ok(LayoutTables {
        n_real_cells: n_real,
        cells_facepoint_indexes: cfp,
        cells_center_coordinate: centers,
        cells_face_orientation: cfo,
        faces_facepoint_indexes: ffp,
        faces_cell_indexes: fci,
        faces_normal_length: fnl,
        faces_perimeter: fper,
        facepoints_is_perimeter: is_per,
        facepoints_cells: fp_cells,
        facepoints_face_orientation: fp_fo,
    })
}

/// The face entering `p` in the ring of the lowest-index real cell around `p`.
fn interior_fan_start(
    m: &MeshTopology,
    cell_faces: &[Vec<usize>],
    incident: &[usize],
    p: u32,
) -> Option<usize> {
    let c = incident
        .iter()
        .flat_map(|&fi| [m.faces[fi].cell0, m.faces[fi].cell1])
        .filter(|&c| !m.is_ghost(c))
        .min()? as usize;
    let ring = &m.cells[c];
    let k = ring.iter().position(|&q| q == p)?;
    let f = cell_faces[c][(k + ring.len() - 1) % ring.len()];
    incident.contains(&f).then_some(f)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::topology::tests::grid2x2;

    /// HEC-RAS 7.0.2 Klawitter g01, area `Perimeter 1`, face 8970: the
    /// polyline of ghost cell 4623 as stored in the reference geometry HDF
    /// (facepoints 4725 and 2741 with one interior perimeter point).
    const KLW_4623: [[f64; 2]; 3] = [
        [480772.57, 204339.683000001],
        [480777.264999998, 204365.423000002],
        [480793.21636340296, 204368.33263660004],
    ];

    fn bits(p: [f64; 2]) -> [u64; 2] {
        [p[0].to_bits(), p[1].to_bits()]
    }

    /// The stored `Cells Center Coordinate` of cell 4623 is reproduced by the
    /// x87 rule. The binary64 rule (the precision-53 control) lands one ULP
    /// above it in X.
    #[test]
    fn klawitter_ghost_4623_x87_and_binary64_control() {
        let reference = [0x411d58217d35349a, 0x4108f2443ac1c762];
        let binary64 = [0x411d58217d35349b, 0x4108f2443ac1c762];
        assert_eq!(
            bits(ghost_center_of(&KLW_4623, GhostCenterRule::X87Ext64)),
            reference
        );
        assert_eq!(
            bits(ghost_center_of(&KLW_4623, GhostCenterRule::Binary64)),
            binary64
        );
    }

    /// Straight faces and exact cases agree under both rules; the default
    /// hints keep binary64 ghost centers.
    #[test]
    fn ghost_rules_agree_off_the_rounding_edge() {
        let straight = [[10.0, 20.0], [30.0, 60.0]];
        let curved = [[0.0, 0.0], [3.0, 4.0], [6.0, 0.0]];
        for poly in [&straight[..], &curved[..]] {
            assert_eq!(
                bits(ghost_center_of(poly, GhostCenterRule::X87Ext64)),
                bits(ghost_center_of(poly, GhostCenterRule::Binary64))
            );
        }
        assert_eq!(
            bits(ghost_center_of(&curved, GhostCenterRule::X87Ext64)),
            bits([3.0, 4.0])
        );
        assert_eq!(
            LayoutHints::default().ghost_center,
            GhostCenterRule::Binary64
        );
        let m = grid2x2();
        let hinted = LayoutHints {
            ghost_center: GhostCenterRule::X87Ext64,
            ..Default::default()
        };
        let a = derive(&m).unwrap();
        let b = derive_with(&m, Some(&hinted)).unwrap();
        assert_eq!(a, b, "axis-aligned grid: both rules give the same tables");
    }

    #[test]
    fn grid_tables() {
        let m = grid2x2();
        let t = derive(&m).unwrap();
        assert_eq!(t.cells_facepoint_indexes.len(), 12);
        assert_eq!(t.cells_facepoint_indexes[4][..2].len(), 2);
        assert_eq!(t.cells_face_orientation.info.len(), 12);
        // Center facepoint 4 is interior: 4 faces, 4 cells, no ghosts.
        assert_eq!(t.facepoints_is_perimeter[4], 0);
        assert_eq!(t.facepoints_face_orientation.row(4).len(), 4);
        let mut cells: Vec<i32> = t.facepoints_cells.row(4).to_vec();
        cells.sort();
        assert_eq!(cells, vec![0, 1, 2, 3]);
        // Corner facepoint 0: two perimeter faces, one real cell between two ghosts.
        assert_eq!(t.facepoints_is_perimeter[0], -1);
        let c0 = t.facepoints_cells.row(0);
        assert_eq!(c0.len(), 3);
        assert!(c0[0] >= 4 && c0[1] == 0 && c0[2] >= 4);
        // Normals are unit length and point from cell0 toward cell1.
        for (fi, f) in m.faces.iter().enumerate() {
            let [nx, ny, len] = t.faces_normal_length[fi];
            assert!(((nx * nx + ny * ny).sqrt() - 1.0).abs() < 1e-6 && len == 1.0);
            let c0 = t.cells_center_coordinate[f.cell0 as usize];
            let c1 = t.cells_center_coordinate[f.cell1 as usize];
            assert!((c1[0] - c0[0]) * nx as f64 + (c1[1] - c0[1]) * ny as f64 > 0.0);
            // Axis-parallel faces carry HEC's negative zero.
            assert!((nx == 0.0 && nx.is_sign_negative()) || (ny == 0.0 && ny.is_sign_negative()));
        }
        assert!(all_interior_fans_closed(&m, &t));
    }

    /// The default interior fan starts with the lowest-index cell around the
    /// facepoint, at the face entering the facepoint in that cell's ring; a
    /// hint moves the start, and a hint that is not incident is ignored. Any
    /// start keeps the fan a valid counter-clockwise cycle.
    #[test]
    fn interior_fan_start_rule_and_hints() {
        let m = grid2x2();
        let t = derive(&m).unwrap();
        let ring = &m.cells[0];
        let k = ring.iter().position(|&q| q == 4).unwrap();
        let (a, b) = (ring[(k + ring.len() - 1) % ring.len()], 4u32);
        let entering = m
            .faces
            .iter()
            .position(|f| (f.a, f.b) == (a, b) || (f.a, f.b) == (b, a))
            .unwrap() as i32;
        assert_eq!(t.facepoints_face_orientation.row(4)[0][0], entering);
        assert_eq!(t.facepoints_cells.row(4)[0], 0);

        let default_row = t.facepoints_face_orientation.row(4).to_vec();
        let other = default_row[2][0] as u32;
        let mut fan_start = vec![u32::MAX; m.facepoints.len()];
        fan_start[4] = other;
        let h = derive_with(
            &m,
            Some(&LayoutHints {
                fan_start,
                ..Default::default()
            }),
        )
        .unwrap();
        assert!(all_interior_fans_closed(&m, &h));
        let row = h.facepoints_face_orientation.row(4);
        assert_eq!(row[0][0], other as i32);
        // Same cycle, rotated by two.
        for i in 0..row.len() {
            assert_eq!(row[i], default_row[(i + 2) % row.len()]);
        }
        // A face that does not touch facepoint 4 is ignored.
        let far = m.faces.iter().position(|f| f.a != 4 && f.b != 4).unwrap() as u32;
        let mut fan_start = vec![u32::MAX; m.facepoints.len()];
        fan_start[4] = far;
        let i = derive_with(
            &m,
            Some(&LayoutHints {
                fan_start,
                ..Default::default()
            }),
        )
        .unwrap();
        assert_eq!(i, t);
    }

    #[test]
    fn derive_threaded_matches_single_threaded() {
        let n = 40usize;
        let w = n + 1;
        let mut fps = Vec::with_capacity(w * w);
        for j in 0..=n {
            for i in 0..=n {
                fps.push([i as f64, j as f64]);
            }
        }
        let mut cells = Vec::with_capacity(n * n);
        let mut centers = Vec::with_capacity(n * n);
        for j in 0..n {
            for i in 0..n {
                let k = (j * w + i) as u32;
                cells.push(vec![k, k + 1, k + 1 + w as u32, k + w as u32]);
                centers.push([i as f64 + 0.5, j as f64 + 0.5]);
            }
        }
        let m = MeshTopology::from_cells(fps, cells, centers).unwrap();
        let t1 = crate::par::with_threads(1, || derive(&m).unwrap());
        let t8 = crate::par::with_threads(8, || derive(&m).unwrap());
        assert_eq!(t1, t8);
        assert!(all_interior_fans_closed(&m, &t8));
    }

    /// On a malformed mutated topology where an interior facepoint has a ghost
    /// cell on the left of one face and no perimeter start (ghost on the
    /// right), a hint can start at the head of the open chain (`derive_with`
    /// succeeds) while the default start lands mid-chain (`derive` fails).
    /// `all_interior_fans_closed` detects this open fan so `validate` falls
    /// back to `derive(m)`.
    #[test]
    fn all_interior_fans_closed_detects_open_hinted_fan() {
        // 3x3 grid so interior facepoints (5, 6, 9, 10) share interior faces
        // that do not touch the outer perimeter.
        let mut fps = Vec::new();
        for j in 0..4 {
            for i in 0..4 {
                fps.push([i as f64, j as f64]);
            }
        }
        let mut cells = Vec::new();
        let mut centers = Vec::new();
        for j in 0..3 {
            for i in 0..3 {
                let k = (j * 4 + i) as u32;
                cells.push(vec![k, k + 1, k + 5, k + 4]);
                centers.push([i as f64 + 0.5, j as f64 + 0.5]);
            }
        }
        let mut m = MeshTopology::from_cells(fps, cells, centers).unwrap();
        // Facepoint 9 has default start at the face entering 9 in cell 3
        // (its lowest incident cell), which is interior face 5 -> 9 (shared
        // with interior facepoint 5). Setting that face's left side seen from
        // 9 to a ghost cell makes facepoint 5 start a closed perimeter-like
        // fan there (succeeds), while facepoint 9 becomes an open chain whose
        // default start fails and whose hinted start at `default_row[1]` walks
        // all 4 faces with `cells.len() == faces.len() + 1`.
        let default_row = derive(&m)
            .unwrap()
            .facepoints_face_orientation
            .row(9)
            .to_vec();
        let f_end = default_row[0][0] as usize;
        let f_head = default_row[1][0] as usize;
        let ghost = m.n_real_cells() as u32;
        if m.faces[f_end].a == 9 {
            m.faces[f_end].cell0 = ghost;
        } else {
            m.faces[f_end].cell1 = ghost;
        }
        // Default start is `f_end`: hits ghost on step 1 -> Err.
        assert!(derive(&m).is_err());
        // Hinted start at `f_head` walks all 4 faces -> Ok,
        // and `all_interior_fans_closed` returns false.
        let mut fan_start = vec![u32::MAX; m.facepoints.len()];
        fan_start[9] = f_head as u32;
        let h = derive_with(
            &m,
            Some(&LayoutHints {
                fan_start,
                ..Default::default()
            }),
        )
        .unwrap();
        assert!(!all_interior_fans_closed(&m, &h));
    }
}
