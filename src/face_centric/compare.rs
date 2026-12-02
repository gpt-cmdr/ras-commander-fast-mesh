//! Input-to-output parity metrics between a generated face-centric mesh and a
//! reference mesh generated from the same conceptual input (for example a
//! RAS2025 export, read through `tools/export_reference_fixture.py`).
//!
//! The meshes are compared geometrically; cell and face numbering never match.

use super::quality::{self, Quality, Summary};
use crate::geom::{self, Point};
use crate::topology::MeshTopology;
use serde::Serialize;
use std::collections::{BTreeMap, HashMap};

/// Uniform bucket grid over polyline segments (or points, as zero-length segments).
struct Grid {
    cell: f64,
    buckets: HashMap<(i64, i64), Vec<usize>>,
    segs: Vec<(Point, Point)>,
}

impl Grid {
    fn new(segs: Vec<(Point, Point)>, cell: f64) -> Self {
        let mut buckets: HashMap<(i64, i64), Vec<usize>> = HashMap::new();
        for (i, &(a, b)) in segs.iter().enumerate() {
            let (i0, j0) = key(cell, [a[0].min(b[0]), a[1].min(b[1])]);
            let (i1, j1) = key(cell, [a[0].max(b[0]), a[1].max(b[1])]);
            for x in i0..=i1 {
                for y in j0..=j1 {
                    buckets.entry((x, y)).or_default().push(i);
                }
            }
        }
        Self {
            cell,
            buckets,
            segs,
        }
    }

    /// Distance from `p` to the nearest segment, searching outward ring by ring.
    fn nearest(&self, p: Point) -> (f64, usize) {
        let mut best = (f64::INFINITY, usize::MAX);
        if self.segs.is_empty() {
            return best;
        }
        let (ci, cj) = key(self.cell, p);
        for r in 0i64..=4096 {
            for x in ci - r..=ci + r {
                for y in cj - r..=cj + r {
                    if (x - ci).abs() != r && (y - cj).abs() != r {
                        continue;
                    }
                    if let Some(v) = self.buckets.get(&(x, y)) {
                        for &s in v {
                            let (a, b) = self.segs[s];
                            let d = super::predicates::point_segment_distance(p, a, b);
                            if d < best.0 || (d == best.0 && s < best.1) {
                                best = (d, s);
                            }
                        }
                    }
                }
            }
            // Everything within r * cell has been seen.
            if best.0 <= r as f64 * self.cell {
                break;
            }
        }
        best
    }
}

fn key(cell: f64, p: Point) -> (i64, i64) {
    ((p[0] / cell).floor() as i64, (p[1] / cell).floor() as i64)
}

fn polyline_segments(m: &MeshTopology) -> Vec<(Point, Point)> {
    let mut out = Vec::new();
    for fi in 0..m.faces.len() {
        let p = m.face_polyline(fi);
        out.extend(p.windows(2).map(|w| (w[0], w[1])));
    }
    out
}

/// Points along every face polyline, at most `step` apart (endpoints included).
fn samples(m: &MeshTopology, step: f64) -> Vec<Point> {
    let mut out = Vec::new();
    for fi in 0..m.faces.len() {
        let p = m.face_polyline(fi);
        for w in p.windows(2) {
            let n = (geom::distance(w[0], w[1]) / step).ceil().clamp(1.0, 1e4) as usize;
            for k in 0..n {
                let t = k as f64 / n as f64;
                out.push([
                    w[0][0] + t * (w[1][0] - w[0][0]),
                    w[0][1] + t * (w[1][1] - w[0][1]),
                ]);
            }
        }
        out.push(p[p.len() - 1]);
    }
    out
}

#[derive(Debug, Clone, Default, Serialize, PartialEq)]
pub struct Directed {
    pub max: f64,
    pub mean: f64,
    pub p95: f64,
}

fn directed(from: &[Point], to: &Grid) -> Directed {
    let d: Vec<f64> = from.iter().map(|&p| to.nearest(p).0).collect();
    let s = Summary::of(d);
    Directed {
        max: s.max,
        mean: s.mean,
        p95: s.p95,
    }
}

#[derive(Debug, Clone, Default, Serialize, PartialEq)]
pub struct RegionStats {
    pub cells: usize,
    pub triangles: usize,
    pub quads: usize,
    pub mean_cell_area: f64,
}

#[derive(Debug, Clone, Default, Serialize, PartialEq)]
pub struct Comparison {
    pub ours: Quality,
    pub reference: Quality,
    /// ours / reference.
    pub cell_ratio: f64,
    pub face_ratio: f64,
    /// Face sets as point sets: distance from our faces to the reference faces,
    /// the reverse, and the symmetric Hausdorff distance (max of both maxima).
    pub faces_to_reference: Directed,
    pub reference_to_faces: Directed,
    pub hausdorff: f64,
    /// Median reference face length (the scale for the distances above).
    pub reference_median_face: f64,
    /// For each reference cell, the distance from its center to the nearest of
    /// our centers over sqrt(reference cell area).
    pub center_offset_rel: Summary,
    /// Per region of our mesh (index = our region); reference cells are
    /// assigned by the region of our cell containing their center.
    pub regions_ours: BTreeMap<usize, RegionStats>,
    pub regions_reference: BTreeMap<usize, RegionStats>,
    /// Reference cells whose center lies in none of our cells.
    pub reference_unassigned: usize,
    /// Our cells minus reference cells, per region of our mesh.
    pub region_cell_delta: BTreeMap<usize, i64>,
    /// Symmetric Hausdorff distance between the two facepoint sets.
    pub facepoint_hausdorff: f64,
    /// Per-element matching at increasing tolerances (relative to the median
    /// reference face length).
    pub parity: Vec<Parity>,
}

/// Matching of individual elements within a tolerance.
#[derive(Debug, Clone, Default, Serialize, PartialEq)]
pub struct Parity {
    /// Tolerance over the median reference face length.
    pub tol_rel: f64,
    /// Fraction of reference facepoints with one of ours within the tolerance.
    pub facepoints: f64,
    /// Fraction of reference faces whose two facepoints both match the two
    /// facepoints of one of our faces (face intermediate points not compared).
    pub faces: f64,
    /// Fraction of reference faces matched as above whose two cells match too
    /// (cells match by center within the tolerance; ghost cells match ghosts).
    pub faces_with_cells: f64,
    /// Fraction of reference cell centers with one of ours within the tolerance.
    pub centers: f64,
}

/// Tolerances reported in [`Comparison::parity`].
pub const PARITY_TOLERANCES: [f64; 3] = [1e-6, 0.01, 0.1];

fn point_grid(points: &[Point], cell: f64) -> Grid {
    Grid::new(points.iter().map(|&p| (p, p)).collect(), cell)
}

/// Nearest point of `grid` to `p` if within `tol`.
fn matched(grid: &Grid, p: Point, tol: f64) -> Option<usize> {
    let (d, i) = grid.nearest(p);
    (d <= tol).then_some(i)
}

/// Element matching between `ours` and `reference` at `tol_rel * med`.
fn parity(ours: &MeshTopology, reference: &MeshTopology, med: f64, tol_rel: f64) -> Parity {
    let tol = tol_rel * med;
    let (n_ours, n_ref) = (ours.n_real_cells(), reference.n_real_cells());
    let g_ref = point_grid(&reference.facepoints, med);
    let g_ours = point_grid(&ours.facepoints, med);
    let fp_match: Vec<Option<usize>> = ours
        .facepoints
        .iter()
        .map(|&p| matched(&g_ref, p, tol))
        .collect();
    let fp_hit = reference
        .facepoints
        .iter()
        .filter(|&&p| matched(&g_ours, p, tol).is_some())
        .count();
    let g_ref_c = point_grid(&reference.centers[..n_ref], med);
    let g_our_c = point_grid(&ours.centers[..n_ours], med);
    let cell_match: Vec<Option<usize>> = (0..n_ours)
        .map(|c| matched(&g_ref_c, ours.centers[c], tol))
        .collect();
    let center_hit = (0..n_ref)
        .filter(|&c| matched(&g_our_c, reference.centers[c], tol).is_some())
        .count();
    // A cell side of a face: Some(Some(ref cell)) for a matched real cell,
    // Some(None) for a ghost, None for an unmatched real cell.
    let ukey = |a: usize, b: usize| if a < b { (a, b) } else { (b, a) };
    let side_ours = |c: u32| -> Option<Option<usize>> {
        let c = c as usize;
        if c < n_ours {
            cell_match[c].map(Some)
        } else {
            Some(None)
        }
    };
    let side_ref = |c: u32| -> Option<Option<usize>> {
        let c = c as usize;
        Some((c < n_ref).then_some(c))
    };
    let mut ours_faces: HashMap<(usize, usize), [Option<Option<usize>>; 2]> = HashMap::new();
    for f in &ours.faces {
        if let (Some(a), Some(b)) = (fp_match[f.a as usize], fp_match[f.b as usize]) {
            let mut cells = [side_ours(f.cell0), side_ours(f.cell1)];
            cells.sort();
            ours_faces.insert(ukey(a, b), cells);
        }
    }
    let (mut faces, mut faces_cells) = (0usize, 0usize);
    for f in &reference.faces {
        if let Some(got) = ours_faces.get(&ukey(f.a as usize, f.b as usize)) {
            faces += 1;
            let mut want = [side_ref(f.cell0), side_ref(f.cell1)];
            want.sort();
            if got.iter().all(Option::is_some) && *got == want {
                faces_cells += 1;
            }
        }
    }
    let frac = |n: usize, d: usize| n as f64 / d.max(1) as f64;
    Parity {
        tol_rel,
        facepoints: frac(fp_hit, reference.facepoints.len()),
        faces: frac(faces, reference.faces.len()),
        faces_with_cells: frac(faces_cells, reference.faces.len()),
        centers: frac(center_hit, n_ref),
    }
}

fn region_stats(
    m: &MeshTopology,
    region: impl Fn(usize) -> Option<usize>,
) -> (BTreeMap<usize, RegionStats>, usize) {
    let mut out: BTreeMap<usize, RegionStats> = BTreeMap::new();
    let mut unassigned = 0usize;
    for c in 0..m.n_real_cells() {
        let Some(r) = region(c) else {
            unassigned += 1;
            continue;
        };
        let e = out.entry(r).or_default();
        e.cells += 1;
        match m.cells[c].len() {
            3 => e.triangles += 1,
            4 => e.quads += 1,
            _ => {}
        }
        e.mean_cell_area += geom::signed_area(&m.ring_points(c));
    }
    for e in out.values_mut() {
        e.mean_cell_area /= e.cells.max(1) as f64;
    }
    (out, unassigned)
}

/// Compare `ours` (with its per-cell region labels) to `reference`.
pub fn compare(ours: &MeshTopology, our_region: &[usize], reference: &MeshTopology) -> Comparison {
    let q_ours = quality::measure(ours);
    let q_ref = quality::measure(reference);
    let med = {
        let mut l: Vec<f64> = (0..reference.faces.len())
            .map(|f| reference.face_chord_length(f))
            .collect();
        l.sort_by(f64::total_cmp);
        l.get(l.len() / 2).copied().unwrap_or(1.0).max(1e-9)
    };
    let step = 0.25 * med;
    let g_ref = Grid::new(polyline_segments(reference), med);
    let g_ours = Grid::new(polyline_segments(ours), med);
    let a = directed(&samples(ours, step), &g_ref);
    let b = directed(&samples(reference, step), &g_ours);

    // Center offsets.
    let ours_centers = Grid::new(ours.centers.iter().map(|&c| (c, c)).collect(), med);
    let offs: Vec<f64> = (0..reference.n_real_cells())
        .map(|c| {
            let area = geom::signed_area(&reference.ring_points(c))
                .abs()
                .max(1e-300);
            ours_centers.nearest(reference.centers[c]).0 / area.sqrt()
        })
        .collect();

    // Region of the reference cells: our cell containing the reference center.
    let our_cells = Grid::new(
        (0..ours.n_real_cells())
            .map(|c| {
                let r = ours.ring_points(c);
                let lo = r
                    .iter()
                    .fold([f64::MAX; 2], |m, p| [m[0].min(p[0]), m[1].min(p[1])]);
                let hi = r
                    .iter()
                    .fold([f64::MIN; 2], |m, p| [m[0].max(p[0]), m[1].max(p[1])]);
                (lo, hi)
            })
            .collect(),
        med,
    );
    let locate = |p: Point| -> Option<usize> {
        let (i, j) = key(our_cells.cell, p);
        let mut hits: Vec<usize> = our_cells.buckets.get(&(i, j))?.clone();
        hits.sort_unstable();
        hits.into_iter()
            .find(|&c| geom::point_in_polygon(p, &ours.ring_points(c)))
            .map(|c| our_region[c])
    };
    let (regions_ours, _) = region_stats(ours, |c| our_region.get(c).copied());
    let (regions_reference, unassigned) = region_stats(reference, |c| locate(reference.centers[c]));
    let region_cell_delta = regions_ours
        .keys()
        .chain(regions_reference.keys())
        .map(|&r| {
            let n = |m: &BTreeMap<usize, RegionStats>| m.get(&r).map_or(0, |s| s.cells as i64);
            (r, n(&regions_ours) - n(&regions_reference))
        })
        .collect();
    let facepoint_hausdorff = {
        let (gr, go) = (
            point_grid(&reference.facepoints, med),
            point_grid(&ours.facepoints, med),
        );
        let far = |pts: &[Point], g: &Grid| pts.iter().map(|&p| g.nearest(p).0).fold(0.0, f64::max);
        far(&ours.facepoints, &gr).max(far(&reference.facepoints, &go))
    };
    let parity = PARITY_TOLERANCES
        .iter()
        .map(|&t| parity(ours, reference, med, t))
        .collect();
    Comparison {
        region_cell_delta,
        facepoint_hausdorff,
        parity,
        cell_ratio: q_ours.cells as f64 / q_ref.cells.max(1) as f64,
        face_ratio: q_ours.faces as f64 / q_ref.faces.max(1) as f64,
        hausdorff: a.max.max(b.max),
        faces_to_reference: a,
        reference_to_faces: b,
        reference_median_face: med,
        center_offset_rel: Summary::of(offs),
        regions_ours,
        regions_reference,
        reference_unassigned: unassigned,
        ours: q_ours,
        reference: q_ref,
    }
}

/// Topology and per-cell region labels from a `face-centric-mesh/v0` dump
/// (`face-centric --dump`).
pub fn from_dump(v: &serde_json::Value) -> Result<(MeshTopology, Vec<usize>), String> {
    fn get<T: serde::de::DeserializeOwned>(v: &serde_json::Value, k: &str) -> Result<T, String> {
        serde_json::from_value(v.get(k).cloned().ok_or(format!("missing {k}"))?)
            .map_err(|e| format!("{k}: {e}"))
    }
    if v.get("schema").and_then(|s| s.as_str()) != Some("face-centric-mesh/v0") {
        return Err("not a face-centric-mesh/v0 dump".into());
    }
    #[derive(serde::Deserialize)]
    struct F {
        a: u32,
        b: u32,
        cell0: u32,
        cell1: u32,
        #[serde(default)]
        interior: Vec<Point>,
    }
    let faces: Vec<F> = get(v, "faces")?;
    let m = MeshTopology {
        facepoints: get(v, "facepoints")?,
        cells: get(v, "cells")?,
        centers: get(v, "centers")?,
        faces: faces
            .into_iter()
            .map(|f| crate::topology::Face {
                a: f.a,
                b: f.b,
                cell0: f.cell0,
                cell1: f.cell1,
                interior: f.interior,
            })
            .collect(),
    };
    let region: Vec<usize> = get(v, "cell_region")?;
    if region.len() != m.cells.len() || m.centers.len() != m.cells.len() {
        return Err("cells, centers and cell_region lengths differ".into());
    }
    let nf = m.facepoints.len();
    let nc = m.cells.len() as u32;
    if m.cells.iter().flatten().any(|&i| i as usize >= nf)
        || m.faces
            .iter()
            .any(|f| f.a as usize >= nf || f.b as usize >= nf || f.cell0 >= nc)
    {
        return Err("index out of range".into());
    }
    Ok((m, region))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::topology::tests::grid2x2;

    #[test]
    fn identical_meshes_have_zero_distance() {
        let m = grid2x2();
        let c = compare(&m, &[0, 0, 0, 0], &m);
        assert_eq!(c.hausdorff, 0.0);
        assert_eq!(c.cell_ratio, 1.0);
        assert_eq!(c.center_offset_rel.max, 0.0);
        assert_eq!(c.regions_reference[&0].cells, 4);
        assert_eq!(c.reference_unassigned, 0);
        assert_eq!(c.facepoint_hausdorff, 0.0);
        for p in &c.parity {
            assert_eq!(
                (p.facepoints, p.faces, p.faces_with_cells, p.centers),
                (1.0, 1.0, 1.0, 1.0)
            );
        }
        assert_eq!(c.region_cell_delta[&0], 0);
    }

    #[test]
    fn dump_round_trip() {
        let m = grid2x2();
        let faces: Vec<serde_json::Value> = m
            .faces
            .iter()
            .map(|f| serde_json::json!({"a": f.a, "b": f.b, "cell0": f.cell0, "cell1": f.cell1, "interior": f.interior}))
            .collect();
        let v = serde_json::json!({
            "schema": "face-centric-mesh/v0", "facepoints": m.facepoints, "cells": m.cells,
            "centers": m.centers, "faces": faces, "cell_region": [0, 0, 0, 0]
        });
        let (t, r) = from_dump(&v).unwrap();
        assert_eq!(t, m);
        assert_eq!(r, vec![0; 4]);
        assert!(from_dump(&serde_json::json!({"schema": "x"})).is_err());
        let mut bad = v.clone();
        bad["cell_region"] = serde_json::json!([0]);
        assert!(from_dump(&bad).is_err());
    }

    #[test]
    fn shifted_mesh_distance() {
        let m = grid2x2();
        let mut s = m.clone();
        for p in &mut s.facepoints {
            p[0] += 0.25;
        }
        for c in &mut s.centers {
            c[0] += 0.25;
        }
        let c = compare(&s, &[0; 4], &m);
        assert!((c.hausdorff - 0.25).abs() < 1e-12, "{}", c.hausdorff);
        assert!((c.facepoint_hausdorff - 0.25).abs() < 1e-12);
        // Shifted by a quarter of a unit face: nothing matches below 0.25 x median.
        assert_eq!(c.parity[1].faces, 0.0);
        assert_eq!(c.parity[1].facepoints, 0.0);
        assert!((c.center_offset_rel.max - 0.25).abs() < 1e-12);
    }
}
