//! What a mesh costs a local-time-stepping (LTS) solver, and which cells set the price.
//!
//! An implicit solver pays for its worst cell through the one step all cells share. A
//! power-of-two LTS solver lets each cell take its own step, but only up to `2^l_max` times
//! the smallest one: cells beyond that range are held back by the smallest cell in the mesh.
//! On HEC-RAS meshes a few slivers do that to every other cell.
//!
//! The step limit is the one of the `swe-sx` LTS engine of fast-unsteady:
//!
//! ```text
//! 1/dt = sqrt(g * sum(A_f / d_f) / (2 S)) + Q_out / (V + S * film)
//! ```
//!
//! with `A_f` the wet area of a face, `d_f` the distance of the two cell *centroids* along the
//! face normal, `S = dV/dz` the storage slope, `V` the volume and `Q_out` the outflow.
//!
//! With the depth taken out, the wave part leaves a length that needs no solve and no terrain:
//!
//! ```text
//! h_e = sqrt(2 A / sum(L_f / d_f))        dt ~ h_e / sqrt(g D)
//! ```
//!
//! (`A` plan area, `L_f` face length). A square of side `h` has `h_e = h / sqrt(2)`.
//!
//! This module ranks cells and predicts work. It does not change a mesh.

pub mod cli;
#[cfg(feature = "hdf")]
pub mod hdf;

use crate::topology::MeshTopology;
use serde::Serialize;

/// Depth of the film the solver lets a cell drain within one step, by unit system.
const FILM_FT: f64 = 0.01;
const FILM_M: f64 = 0.003_048;
/// `h_e` under this share of the mesh median is reported as a sliver.
pub const SLIVER_SHARE: f64 = 0.05;

/// The mesh as the cost model needs it. Cells `0..n_cells` are real; a face with a cell index
/// outside that range lies on the edge of the area and carries no wave to a neighbour.
#[derive(Debug, Clone, Default)]
pub struct CostMesh {
    pub n_cells: usize,
    /// A point inside each real cell (the HEC-RAS cell centre will do).
    pub centers: Vec<[f64; 2]>,
    pub face_cells: Vec<[i64; 2]>,
    pub face_ends: Vec<[[f64; 2]; 2]>,
}

impl From<&MeshTopology> for CostMesh {
    fn from(m: &MeshTopology) -> Self {
        Self {
            n_cells: m.n_real_cells(),
            centers: m.centers.clone(),
            face_cells: m
                .faces
                .iter()
                .map(|f| [f.cell0 as i64, f.cell1 as i64])
                .collect(),
            face_ends: m
                .faces
                .iter()
                .map(|f| [m.facepoints[f.a as usize], m.facepoints[f.b as usize]])
                .collect(),
        }
    }
}

/// Lengths that depend on the mesh alone.
#[derive(Debug, Clone)]
pub struct Shape {
    pub area: Vec<f64>,
    pub centroid: Vec<[f64; 2]>,
    pub sides: Vec<u32>,
    /// `h_e` of each cell; infinite for a cell without an interior face.
    pub h_e: Vec<f64>,
    pub face_length: Vec<f64>,
    /// Centroid distance along the normal; 0 on faces that are not interior.
    pub face_dist: Vec<f64>,
}

fn interior(mesh: &CostMesh, f: usize) -> Option<(usize, usize)> {
    let [a, b] = mesh.face_cells[f];
    let real = |c: i64| usize::try_from(c).ok().filter(|&c| c < mesh.n_cells);
    Some((real(a)?, real(b)?))
}

/// Signed area and first moment about `o` of the polygon that `edges` close. The edges come in any
/// order and direction; `None` when they do not close. Signed, because a cell cut by a bend of the
/// perimeter can be concave, and its centre then does not see every face.
fn outline(mut edges: Vec<[[f64; 2]; 2]>, o: [f64; 2]) -> Option<(f64, [f64; 2])> {
    let (mut area, mut moment) = (0.0, [0.0; 2]);
    while let Some([start, mut tip]) = edges.pop() {
        let mut from = start;
        loop {
            let (px, py) = (from[0] - o[0], from[1] - o[1]);
            let (qx, qy) = (tip[0] - o[0], tip[1] - o[1]);
            let t = 0.5 * (px * qy - qx * py);
            area += t;
            moment[0] += t * (px + qx) / 3.0;
            moment[1] += t * (py + qy) / 3.0;
            if tip == start {
                break;
            }
            let next = edges.iter().position(|e| e.contains(&tip))?;
            let [a, b] = edges.swap_remove(next);
            (from, tip) = if a == tip { (a, b) } else { (b, a) };
        }
    }
    Some((area, moment))
}

/// Areas, centroids and effective lengths, from the face chords.
pub fn shape(mesh: &CostMesh) -> Result<Shape, String> {
    let (nc, nf) = (mesh.n_cells, mesh.face_cells.len());
    if mesh.centers.len() < nc || mesh.face_ends.len() != nf {
        return Err(format!(
            "{} centres for {nc} cells, {} face chords for {nf} faces",
            mesh.centers.len(),
            mesh.face_ends.len()
        ));
    }
    let mut edges = vec![Vec::new(); nc];
    for f in 0..nf {
        for c in mesh.face_cells[f] {
            if let Some(e) = usize::try_from(c).ok().and_then(|c| edges.get_mut(c)) {
                e.push(mesh.face_ends[f]);
            }
        }
    }
    let sides: Vec<u32> = edges.iter().map(|e| e.len() as u32).collect();
    let mut area = vec![0.0; nc];
    let mut centroid = mesh.centers[..nc].to_vec();
    for (c, e) in edges.into_iter().enumerate() {
        let o = mesh.centers[c];
        let (a, m) = outline(e, o).ok_or_else(|| format!("the faces of cell {c} do not close"))?;
        if a != 0.0 {
            area[c] = a.abs();
            centroid[c] = [o[0] + m[0] / a, o[1] + m[1] / a];
        }
    }
    let mut sum = vec![0.0; nc];
    let mut face_length = vec![0.0; nf];
    let mut face_dist = vec![0.0; nf];
    for f in 0..nf {
        let [p, q] = mesh.face_ends[f];
        let (tx, ty) = (q[0] - p[0], q[1] - p[1]);
        let l = tx.hypot(ty);
        face_length[f] = l;
        let Some((a, b)) = interior(mesh, f) else {
            continue;
        };
        if l <= 0.0 {
            return Err(format!("face {f} has no length"));
        }
        let (dx, dy) = (
            centroid[b][0] - centroid[a][0],
            centroid[b][1] - centroid[a][1],
        );
        let d = (dx * ty - dy * tx).abs() / l;
        if d <= 0.0 {
            return Err(format!(
                "face {f}: the centroids of cells {a} and {b} are not apart along its normal"
            ));
        }
        face_dist[f] = d;
        sum[a] += l / d;
        sum[b] += l / d;
    }
    let h_e = (0..nc)
        .map(|c| {
            if sum[c] > 0.0 && area[c] > 0.0 {
                (2.0 * area[c] / sum[c]).sqrt()
            } else {
                f64::INFINITY
            }
        })
        .collect();
    Ok(Shape {
        area,
        centroid,
        sides,
        h_e,
        face_length,
        face_dist,
    })
}

/// Rows of a HEC-RAS property table: `rows[start[i]..start[i] + count[i]]` belong to element `i`.
#[derive(Debug, Clone, Default)]
pub struct Tables {
    pub start: Vec<usize>,
    pub count: Vec<usize>,
    pub z: Vec<f64>,
    pub v: Vec<f64>,
}

impl Tables {
    /// Value and slope at `z`; above the last row the value goes on with `beyond`.
    pub(crate) fn look(&self, i: usize, z: f64, beyond: f64) -> (f64, f64) {
        let (s, n) = (self.start[i], self.count[i]);
        if n == 0 {
            return (0.0, beyond);
        }
        let (zs, vs) = (&self.z[s..s + n], &self.v[s..s + n]);
        let k = zs.partition_point(|&x| x <= z);
        if k == 0 {
            // Below the table nothing is stored; the slope is that of the first segment.
            let slope = if n > 1 && zs[1] > zs[0] {
                (vs[1] - vs[0]) / (zs[1] - zs[0])
            } else {
                beyond
            };
            return (0.0, slope);
        }
        let k = k - 1;
        let slope = if k + 1 < n && zs[k + 1] > zs[k] {
            (vs[k + 1] - vs[k]) / (zs[k + 1] - zs[k])
        } else {
            beyond
        };
        (vs[k] + (z - zs[k]) * slope, slope)
    }

    fn check(&self, n: usize, what: &str) -> Result<(), String> {
        let ok = self.start.len() == n
            && self.count.len() == n
            && self.z.len() == self.v.len()
            && (0..n).all(|i| {
                self.start[i]
                    .checked_add(self.count[i])
                    .is_some_and(|end| end <= self.z.len())
            });
        ok.then_some(())
            .ok_or_else(|| format!("the {what} tables do not fit the mesh"))
    }
}

/// The property tables of a compiled geometry.
#[derive(Debug, Clone, Default)]
pub struct Hydraulics {
    pub cell_volume: Tables,
    pub cell_bed: Vec<f64>,
    pub cell_surface: Vec<f64>,
    pub face_area: Tables,
    pub face_crest: Vec<f64>,
    pub gravity: f64,
}

/// The water level that opens a face. Over a bed that steps down steeply the solver blends the
/// upper stage towards the crest.
fn face_stage(ea: f64, eb: f64, bed_a: f64, bed_b: f64, crest: f64) -> f64 {
    let (upper, lower, hi, lo) = if ea >= eb {
        (ea, eb, bed_a, bed_b)
    } else {
        (eb, ea, bed_b, bed_a)
    };
    let (step, depth) = (hi - lo, upper - hi);
    if step <= 0.0 || upper <= crest || depth >= 2.0 * step {
        return upper;
    }
    let base = crest.max(lower);
    let b = base - hi;
    let limited = base + (depth * depth - b * b) / (2.0 * step);
    let z = if depth > step {
        ((2.0 * step - depth) * limited + (depth - step) * upper) / step
    } else {
        limited
    };
    z.min(upper)
}

/// Step limit of every cell, in seconds, at Courant number 1. Infinite where a cell holds no
/// more than the film or nothing moves. `velocity` is positive from the first cell of a face to
/// the second.
pub fn step_limits(
    mesh: &CostMesh,
    shape: &Shape,
    hyd: &Hydraulics,
    stage: &[f64],
    velocity: &[f64],
) -> Result<Vec<f64>, String> {
    let (nc, nf) = (mesh.n_cells, mesh.face_cells.len());
    hyd.cell_volume.check(nc, "cell volume")?;
    hyd.face_area.check(nf, "face area")?;
    if stage.len() < nc
        || velocity.len() != nf
        || hyd.cell_bed.len() < nc
        || hyd.cell_surface.len() < nc
        || hyd.face_crest.len() != nf
    {
        return Err("the saved state does not fit the mesh".into());
    }
    let film = if hyd.gravity > 20.0 { FILM_FT } else { FILM_M };
    let (mut sum, mut out) = (vec![0.0; nc], vec![0.0; nc]);
    for (f, &u) in velocity.iter().enumerate() {
        let Some((a, b)) = interior(mesh, f) else {
            continue;
        };
        if hyd.face_area.count[f] == 0 {
            continue;
        }
        let z = face_stage(
            stage[a],
            stage[b],
            hyd.cell_bed[a],
            hyd.cell_bed[b],
            hyd.face_crest[f],
        );
        let area = hyd.face_area.look(f, z, shape.face_length[f]).0.max(0.0);
        sum[a] += area / shape.face_dist[f];
        sum[b] += area / shape.face_dist[f];
        let q = area * u;
        if q > 0.0 {
            out[a] += q;
        } else {
            out[b] -= q;
        }
    }
    Ok((0..nc)
        .map(|c| {
            if stage[c] - hyd.cell_bed[c] <= film {
                return f64::INFINITY;
            }
            let (v, s) = hyd.cell_volume.look(c, stage[c], hyd.cell_surface[c]);
            if s <= 0.0 {
                return f64::INFINITY;
            }
            let mut rate = (hyd.gravity * sum[c] / (2.0 * s)).sqrt();
            if v > 0.0 {
                rate += out[c] / (v + s * film);
            }
            if rate > 0.0 {
                1.0 / rate
            } else {
                f64::INFINITY
            }
        })
        .collect())
}

/// Work of one simulated second.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct Work {
    /// Cells with a finite step limit.
    pub active_cells: usize,
    pub base_step_s: f64,
    /// Cell updates per simulated second with levels `0..=l_max`.
    pub lts: f64,
    /// The same if every cell took exactly its own step: the floor no solver goes under.
    pub ideal: f64,
    /// The same with one step for all.
    pub global: f64,
}

/// Work for the given step limits. Neighbour rules (halo and rings) are left out, so a real run
/// does somewhat more. `None` when nothing moves.
pub fn work(limits: &[f64], cfl: f64, l_max: u32) -> Option<Work> {
    let live = || limits.iter().filter(|d| d.is_finite()).map(|d| d * cfl);
    let base = live().fold(f64::INFINITY, f64::min);
    if !(base.is_finite() && base > 0.0) {
        return None;
    }
    let (mut lts, mut ideal, mut n) = (0.0, 0.0, 0usize);
    for d in live() {
        let mut step = base;
        for _ in 0..l_max {
            if 2.0 * step > d {
                break;
            }
            step *= 2.0;
        }
        lts += 1.0 / step;
        ideal += 1.0 / d;
        n += 1;
    }
    Some(Work {
        active_cells: n,
        base_step_s: base,
        lts,
        ideal,
        global: n as f64 / base,
    })
}

/// Cells by rising value, ties by index; cells without a finite value are left out.
pub fn ranked(values: &[f64]) -> Vec<usize> {
    let mut o: Vec<usize> = (0..values.len())
        .filter(|&c| values[c].is_finite())
        .collect();
    o.sort_by(|&a, &b| values[a].total_cmp(&values[b]).then(a.cmp(&b)));
    o
}

/// Work if the first `k` cells of `order` no longer limited anyone, for each `k`. An upper bound
/// on what repairing them brings: a merged cell still has a step limit of its own.
pub fn repair_curve(
    limits: &[f64],
    order: &[usize],
    counts: &[usize],
    cfl: f64,
    l_max: u32,
) -> Vec<(usize, Work)> {
    counts
        .iter()
        .filter_map(|&k| {
            let mut left = limits.to_vec();
            for &c in order.iter().take(k) {
                left[c] = f64::INFINITY;
            }
            Some((k.min(order.len()), work(&left, cfl, l_max)?))
        })
        .collect()
}

/// Cells whose `h_e` is under `share` of the mesh median, worst first.
pub fn slivers(shape: &Shape, share: f64) -> Vec<usize> {
    let mut o = ranked(&shape.h_e);
    let Some(&mid) = o.get(o.len() / 2) else {
        return o;
    };
    let limit = share * shape.h_e[mid];
    o.retain(|&c| shape.h_e[c] < limit);
    o
}

/// One round of [`drop_slivers`].
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct DropRound {
    pub slivers: usize,
    /// The seeds taken out after this round's mesh.
    pub dropped: Vec<[f64; 2]>,
}

/// What [`drop_slivers`] leaves.
#[derive(Debug, Clone)]
pub struct Dropped {
    pub seeds: Vec<[f64; 2]>,
    pub mesh: MeshTopology,
    pub rounds: Vec<DropRound>,
}

/// Take out the seeds of sliver cells and mesh again, until none is left, `rounds` meshes with a
/// change were made, or `budget` seeds are gone. `mesh` turns seeds into a mesh whose cell `i`
/// belongs to seed `i`. A sliver that shares a face with a worse one stays for the next round:
/// its neighbour takes over that area and it may be fine then.
///
/// The mesh may still hold slivers; the last round says how many.
pub fn drop_slivers<E>(
    seeds: &[[f64; 2]],
    share: f64,
    rounds: usize,
    budget: usize,
    mut mesh: impl FnMut(&[[f64; 2]]) -> Result<MeshTopology, E>,
) -> Result<Dropped, E>
where
    E: From<String>,
{
    let mut seeds = seeds.to_vec();
    let (mut log, mut gone) = (Vec::new(), 0usize);
    loop {
        let m = mesh(&seeds)?;
        if m.n_real_cells() != seeds.len() {
            return Err(E::from(format!(
                "{} cells for {} seeds",
                m.n_real_cells(),
                seeds.len()
            )));
        }
        let cost = CostMesh::from(&m);
        let bad = slivers(&shape(&cost).map_err(E::from)?, share);
        let mut near = std::collections::HashSet::new();
        let mut drop = Vec::new();
        if log.len() < rounds {
            let mut around: std::collections::HashMap<usize, Vec<usize>> =
                bad.iter().map(|&c| (c, Vec::new())).collect();
            for f in 0..cost.face_cells.len() {
                if let Some((a, b)) = interior(&cost, f) {
                    if let Some(v) = around.get_mut(&a) {
                        v.push(b);
                    }
                    if let Some(v) = around.get_mut(&b) {
                        v.push(a);
                    }
                }
            }
            for &c in &bad {
                if drop.len() + gone >= budget {
                    break;
                }
                if !near.contains(&c) {
                    near.extend(around[&c].iter().copied());
                    drop.push(c);
                }
            }
        }
        log.push(DropRound {
            slivers: bad.len(),
            dropped: drop.iter().map(|&c| seeds[c]).collect(),
        });
        if drop.is_empty() {
            return Ok(Dropped {
                seeds,
                mesh: m,
                rounds: log,
            });
        }
        gone += drop.len();
        drop.sort_unstable();
        let mut k = 0;
        seeds = seeds
            .iter()
            .enumerate()
            .filter(|(i, _)| {
                let out = drop.get(k) == Some(i);
                k += usize::from(out);
                !out
            })
            .map(|(_, &p)| p)
            .collect();
    }
}

/// Median of the finite values.
pub fn median(values: &[f64]) -> Option<f64> {
    let o = ranked(values);
    o.get(o.len() / 2).map(|&c| values[c])
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `nx` by `ny` rectangles whose column widths are `w` and whose height is `h`.
    fn grid(w: &[f64], ny: usize, h: f64) -> CostMesh {
        let nx = w.len();
        let x: Vec<f64> = std::iter::once(0.0)
            .chain(w.iter().scan(0.0, |s, v| {
                *s += v;
                Some(*s)
            }))
            .collect();
        let id = |i: i64, j: i64| {
            if i < 0 || j < 0 || i >= nx as i64 || j >= ny as i64 {
                -1
            } else {
                j * nx as i64 + i
            }
        };
        let mut m = CostMesh {
            n_cells: nx * ny,
            ..CostMesh::default()
        };
        for j in 0..ny {
            for i in 0..nx {
                m.centers
                    .push([0.5 * (x[i] + x[i + 1]), (j as f64 + 0.5) * h]);
            }
        }
        for j in 0..ny as i64 {
            for i in 0..=nx as i64 {
                m.face_cells.push([id(i - 1, j), id(i, j)]);
                let at = x[i as usize];
                m.face_ends
                    .push([[at, j as f64 * h], [at, (j + 1) as f64 * h]]);
            }
        }
        for j in 0..=ny as i64 {
            for i in 0..nx as i64 {
                m.face_cells.push([id(i, j - 1), id(i, j)]);
                let y = j as f64 * h;
                m.face_ends
                    .push([[x[i as usize], y], [x[i as usize + 1], y]]);
            }
        }
        m
    }

    /// Flat bed at 0: a cell stores `area * z`, a face opens `length * z`.
    fn flat(m: &CostMesh, s: &Shape) -> Hydraulics {
        let table = |per: &[f64]| Tables {
            start: (0..per.len()).map(|i| 2 * i).collect(),
            count: vec![2; per.len()],
            z: per.iter().flat_map(|_| [0.0, 100.0]).collect(),
            v: per.iter().flat_map(|a| [0.0, 100.0 * a]).collect(),
        };
        Hydraulics {
            cell_volume: table(&s.area),
            cell_bed: vec![0.0; m.n_cells],
            cell_surface: s.area.clone(),
            face_area: table(&s.face_length),
            face_crest: vec![0.0; m.face_cells.len()],
            gravity: 32.2,
        }
    }

    #[test]
    fn a_square_has_the_effective_length_of_its_side_over_root_two() {
        let s = shape(&grid(&[10.0; 3], 3, 10.0)).unwrap();
        assert!((s.h_e[4] - 10.0 / 2f64.sqrt()).abs() < 1e-12);
        assert_eq!(s.sides[4], 4);
        assert!((s.area[4] - 100.0).abs() < 1e-12);
    }

    #[test]
    fn the_centroid_does_not_depend_on_the_given_centre() {
        let mut m = grid(&[10.0; 3], 3, 10.0);
        m.centers[4] = [11.0, 18.5];
        let s = shape(&m).unwrap();
        assert!((s.centroid[4][0] - 15.0).abs() < 1e-12);
        assert!((s.centroid[4][1] - 15.0).abs() < 1e-12);
    }

    /// An L of three squares and the square in its corner. The second centre lies in the L but
    /// does not see every face.
    #[test]
    fn a_concave_cell_measures_the_same_from_any_centre() {
        let mut m = grid(&[10.0; 2], 2, 10.0);
        for c in m.face_cells.iter_mut().flatten() {
            *c = [-1, 0, 0, 0, 1][(*c + 1) as usize];
        }
        let keep: Vec<bool> = m.face_cells.iter().map(|c| c[0] != c[1]).collect();
        let mut k = keep.iter();
        m.face_cells.retain(|_| *k.next().unwrap());
        let mut k = keep.iter();
        m.face_ends.retain(|_| *k.next().unwrap());
        m.n_cells = 2;
        let mut h_e = Vec::new();
        for centre in [[1.0, 1.0], [18.0, 2.0]] {
            m.centers = vec![centre, [15.0, 15.0]];
            let s = shape(&m).unwrap();
            assert!((s.area[0] - 300.0).abs() < 1e-9, "{}", s.area[0]);
            for x in s.centroid[0] {
                assert!((x - 25.0 / 3.0).abs() < 1e-9, "{x}");
            }
            h_e.push(s.h_e[0]);
        }
        assert!((h_e[0] - h_e[1]).abs() < 1e-9);
        m.face_cells.pop();
        m.face_ends.pop();
        assert!(shape(&m).unwrap_err().contains("do not close"));
    }

    #[test]
    fn still_water_steps_by_effective_length_over_wave_speed() {
        let m = grid(&[10.0; 3], 3, 10.0);
        let s = shape(&m).unwrap();
        let dt = step_limits(&m, &s, &flat(&m, &s), &[4.0; 9], &[0.0; 24]).unwrap();
        let want = s.h_e[4] / (32.2f64 * 4.0).sqrt();
        assert!((dt[4] - want).abs() < 1e-12, "{} {want}", dt[4]);
    }

    #[test]
    fn outflow_shortens_the_donor_only_and_dry_cells_have_no_limit() {
        let m = grid(&[10.0, 10.0], 1, 10.0);
        let s = shape(&m).unwrap();
        let hyd = flat(&m, &s);
        let mut u = vec![0.0; m.face_cells.len()];
        let still = step_limits(&m, &s, &hyd, &[4.0, 4.0], &u).unwrap();
        u[1] = 3.0;
        let moving = step_limits(&m, &s, &hyd, &[4.0, 4.0], &u).unwrap();
        // 3 ft/s through 40 ft2 out of 400 ft3 (and the film)
        let want = 1.0 / (1.0 / still[0] + 120.0 / 401.0);
        assert!((moving[0] - want).abs() < 1e-12);
        assert_eq!(moving[1], still[1]);
        let dry = step_limits(&m, &s, &hyd, &[4.0, 0.005], &u).unwrap();
        assert!(dry[1].is_infinite());
    }

    #[test]
    fn the_face_stage_is_the_upper_one_on_flat_ground_and_lower_on_a_drop() {
        assert_eq!(face_stage(5.0, 3.0, 0.0, 0.0, 0.0), 5.0);
        // bed drops 10 under 1 ft of water, crest at the upper bed: 0 + (1 - 0) / 20
        assert!((face_stage(11.0, 1.0, 10.0, 0.0, 10.0) - 10.05).abs() < 1e-12);
        assert_eq!(
            face_stage(11.0, 1.0, 10.0, 0.0, 10.0),
            face_stage(1.0, 11.0, 0.0, 10.0, 10.0)
        );
    }

    #[test]
    fn one_sliver_holds_the_whole_mesh_back() {
        // 1000 cells of 8 s and one of 1/64 s: the cap of 32 leaves everyone at half a second.
        let mut dt = vec![8.0; 1000];
        dt.push(1.0 / 64.0);
        let w = work(&dt, 1.0, 5).unwrap();
        assert_eq!(w.lts, 1000.0 / 0.5 + 64.0);
        assert_eq!(w.ideal, 1000.0 / 8.0 + 64.0);
        assert_eq!(w.global, 1001.0 * 64.0);
        let fixed = repair_curve(&dt, &ranked(&dt), &[0, 1], 1.0, 5);
        assert_eq!(fixed[0].1, w);
        assert_eq!(fixed[1].1.lts, 1000.0 / 8.0);
    }

    #[test]
    fn work_is_ordered_and_levels_only_help() {
        let dt: Vec<f64> = (1..200).map(|i| 0.01 * f64::from(i)).collect();
        let mut last = f64::INFINITY;
        for l in 0..7 {
            let w = work(&dt, 0.7, l).unwrap();
            assert!(w.ideal <= w.lts && w.lts <= w.global && w.lts <= last);
            last = w.lts;
        }
        let one = work(&dt, 0.7, 0).unwrap();
        assert!((one.lts / one.global - 1.0).abs() < 1e-12);
        assert!(work(&[f64::INFINITY], 0.7, 5).is_none());
    }

    #[test]
    fn a_thin_column_ranks_first_by_shape() {
        let s = shape(&grid(&[100.0, 100.0, 1.0, 100.0], 3, 100.0)).unwrap();
        let first = ranked(&s.h_e)[..3].to_vec();
        assert_eq!(first.iter().map(|c| c % 4).collect::<Vec<_>>(), [2, 2, 2]);
    }

    /// Voronoi cells of the seeds in a 40 by 30 box.
    fn voronoi(seeds: &[[f64; 2]]) -> Result<MeshTopology, String> {
        let ring = [[0.0, 0.0], [40.0, 0.0], [40.0, 30.0], [0.0, 30.0]];
        crate::legacy::generate(seeds, &ring, &Default::default())
            .map(|m| m.topology)
            .map_err(|e| e.to_string())
    }

    #[test]
    fn dropping_the_seed_of_a_sliver_repairs_the_mesh() {
        let mut seeds: Vec<[f64; 2]> = (0..12)
            .map(|k| [5.0 + 10.0 * f64::from(k % 4), 5.0 + 10.0 * f64::from(k / 4)])
            .collect();
        // a strip half as wide as the squares on both sides of it
        seeds.push([10.05, 15.0]);
        let before = shape(&CostMesh::from(&voronoi(&seeds).unwrap())).unwrap();
        let share = 0.65;
        assert_eq!(slivers(&before, share), [12]);
        let Dropped {
            seeds: left,
            mesh: m,
            rounds: log,
        } = drop_slivers(&seeds, share, 4, 10, voronoi).unwrap();
        assert_eq!(left, seeds[..12]);
        assert_eq!(m.n_real_cells(), 12);
        assert_eq!(log[0].dropped, [[10.05, 15.0]]);
        assert_eq!(log.last().unwrap().slivers, 0);
        // no budget: nothing changes and the sliver is reported
        let same = drop_slivers(&seeds, share, 4, 0, voronoi).unwrap();
        assert_eq!(same.seeds, seeds);
        assert_eq!((same.rounds.len(), same.rounds[0].slivers), (1, 1));
    }

    #[test]
    fn a_state_of_the_wrong_size_is_refused() {
        let m = grid(&[10.0; 2], 1, 10.0);
        let s = shape(&m).unwrap();
        assert!(step_limits(&m, &s, &flat(&m, &s), &[1.0], &[0.0; 7]).is_err());
    }
}
