//! Harmonic along-channel coordinate of a quad region (v4).
//!
//! RAS2025 places the bank facepoints of a quad region with a harmonic
//! coordinate `X`: the solution of Laplace's equation that is 0 on the
//! upstream end side, 1 on the downstream end side, and has zero normal flux
//! on the banks. This module computes `X` with linear (P1) finite elements on
//! a constrained Delaunay triangulation of the region (boundary sampled at
//! spacing `h`, interior an equilateral lattice), solved by
//! Jacobi-preconditioned conjugate gradients, and returns `X` along both
//! banks as a function of bank arc length.

use super::mesh::Cdt;
use super::predicates::point_segment_distance;
use crate::geom::{self, Point};
use std::collections::{BTreeMap, HashMap};

/// `X` along a bank: `(arc length, X)` knots, increasing arc length.
pub type BankCoordinate = Vec<(f64, f64)>;

/// Densify a polyline into segments of about `h`.
fn densify(poly: &[Point], h: f64) -> Vec<Point> {
    let mut out = vec![poly[0]];
    for w in poly.windows(2) {
        let len = geom::distance(w[0], w[1]);
        let k = ((len / h).round() as usize).max(1);
        for i in 1..=k {
            let t = i as f64 / k as f64;
            out.push([
                w[0][0] + t * (w[1][0] - w[0][0]),
                w[0][1] + t * (w[1][1] - w[0][1]),
            ]);
        }
    }
    out
}

fn arc_params(p: &[Point]) -> Vec<f64> {
    let mut s = vec![0.0];
    for w in p.windows(2) {
        s.push(s[s.len() - 1] + geom::distance(w[0], w[1]));
    }
    s
}

/// Harmonic along-coordinate on the two banks of a quad region. `bottom`
/// runs c0 -> c1, `right` c1 -> c2, `top` c3 -> c2 and `left` c0 -> c3 (all
/// polylines, corners shared). `X` is 0 on `left` and 1 on `right`; the
/// banks (`bottom`, `top`) are natural (zero-flux) boundaries. `h` is the
/// target element size; it is raised so the triangulation has at most about
/// `max_nodes` nodes.
pub fn harmonic_bank_coordinates(
    bottom: &[Point],
    right: &[Point],
    top: &[Point],
    left: &[Point],
    h: f64,
    max_nodes: usize,
) -> Result<(BankCoordinate, BankCoordinate), String> {
    if [bottom, right, top, left].iter().any(|s| s.len() < 2) || !(h > 0.0 && h.is_finite()) {
        return Err("degenerate quad sides".into());
    }
    // Boundary ring c0 -> c1 -> c2 -> c3 -> c0.
    let mut ring: Vec<Point> = Vec::new();
    ring.extend_from_slice(bottom);
    ring.extend_from_slice(&right[1..]);
    ring.extend(top.iter().rev().skip(1));
    ring.extend(left.iter().rev().skip(1));
    ring.pop(); // closing c0
    let area = geom::signed_area(&ring).abs();
    if area.is_nan() || area <= 0.0 {
        return Err("quad region has no area".into());
    }
    let h = h.max((area / (0.866 * max_nodes.max(100) as f64)).sqrt());

    // Boundary nodes with Dirichlet values (left 0, right 1) and bank params.
    let db = densify(bottom, h);
    let dr = densify(right, h);
    let dt = densify(top, h);
    let dl = densify(left, h);
    let mut pts: Vec<Point> = Vec::new();
    let mut fixed: Vec<Option<f64>> = Vec::new();
    let mut index: HashMap<(u64, u64), usize> = HashMap::new();
    let mut add = |p: Point, v: Option<f64>, pts: &mut Vec<Point>, fixed: &mut Vec<Option<f64>>| {
        let key = (p[0].to_bits(), p[1].to_bits());
        if let Some(&i) = index.get(&key) {
            if v.is_some() {
                fixed[i] = v;
            }
            return i;
        }
        index.insert(key, pts.len());
        pts.push(p);
        fixed.push(v);
        pts.len() - 1
    };
    let ib: Vec<usize> = db
        .iter()
        .map(|&p| add(p, None, &mut pts, &mut fixed))
        .collect();
    let it: Vec<usize> = dt
        .iter()
        .map(|&p| add(p, None, &mut pts, &mut fixed))
        .collect();
    let ir: Vec<usize> = dr
        .iter()
        .map(|&p| add(p, Some(1.0), &mut pts, &mut fixed))
        .collect();
    let il: Vec<usize> = dl
        .iter()
        .map(|&p| add(p, Some(0.0), &mut pts, &mut fixed))
        .collect();
    let mut constraints: Vec<[usize; 2]> = Vec::new();
    for side in [&ib, &ir, &it, &il] {
        for w in side.windows(2) {
            if w[0] != w[1] {
                constraints.push([w[0], w[1]]);
            }
        }
    }
    let nb = pts.len();
    // Interior: equilateral lattice, kept at least h / 2 from boundary nodes.
    let (mut lo, mut hi) = ([f64::MAX; 2], [f64::MIN; 2]);
    for p in &ring {
        for k in 0..2 {
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
        }
    }
    let cell = h;
    let key = |p: Point| ((p[0] / cell).floor() as i64, (p[1] / cell).floor() as i64);
    // Boundary segments bucketed by their end cells (segments are about h).
    let mut buckets: HashMap<(i64, i64), Vec<usize>> = HashMap::new();
    for (k, c) in constraints.iter().enumerate() {
        for &e in c {
            let v = buckets.entry(key(pts[e])).or_default();
            if v.last() != Some(&k) {
                v.push(k);
            }
        }
    }
    let near_boundary = |p: Point| {
        let (cx, cy) = key(p);
        for dx in -2..=2 {
            for dy in -2..=2 {
                if let Some(v) = buckets.get(&(cx + dx, cy + dy))
                    && v.iter().any(|&k| {
                        let [a, b] = constraints[k];
                        point_segment_distance(p, pts[a], pts[b]) < 0.5 * h
                    })
                {
                    return true;
                }
            }
        }
        false
    };
    let dy = h * 3f64.sqrt() / 2.0;
    let rows = ((hi[1] - lo[1]) / dy).ceil() as usize + 1;
    let cols = ((hi[0] - lo[0]) / h).ceil() as usize + 2;
    if rows.saturating_mul(cols) > 8 * max_nodes.max(100) {
        return Err("quad region too large for the Laplace solve".into());
    }
    let mut interior: Vec<Point> = Vec::new();
    for r in 0..rows {
        let y = lo[1] + (r as f64 + 0.5) * dy;
        let off = if r % 2 == 1 { 0.5 * h } else { 0.0 };
        for c in 0..cols {
            let p = [lo[0] - 0.5 * h + off + c as f64 * h, y];
            if geom::point_in_polygon(p, &ring) && !near_boundary(p) {
                interior.push(p);
            }
        }
    }
    for p in interior {
        pts.push(p);
        fixed.push(None);
    }
    // A boundary sample may split another side's segment (a constraint
    // through a vertex); the solve does not need constraint identity, only
    // that no constraint crosses another.
    let mut conflicts = 0usize;
    let cdt = Cdt::try_bulk_load_cdt(
        pts.iter().map(|p| spade::Point2::new(p[0], p[1])).collect(),
        constraints.clone(),
        |_| conflicts += 1,
    )
    .map_err(|e| format!("{e:?}"))?;
    if conflicts > 0 || spade::Triangulation::num_vertices(&cdt) != pts.len() {
        return Err(
            "quad region boundary is not a simple polygon at the Laplace resolution".into(),
        );
    }
    use spade::Triangulation;

    // P1 stiffness on triangles inside the ring.
    let n = pts.len();
    let mut diag = vec![0.0; n];
    // Ordered, so every sum below runs in a fixed order (deterministic output).
    let mut off: Vec<BTreeMap<usize, f64>> = vec![BTreeMap::new(); n];
    for f in cdt.inner_faces() {
        let v = f.vertices().map(|x| x.fix().index());
        let p = v.map(|i| pts[i]);
        let c = [
            (p[0][0] + p[1][0] + p[2][0]) / 3.0,
            (p[0][1] + p[1][1] + p[2][1]) / 3.0,
        ];
        if !geom::point_in_polygon(c, &ring) {
            continue;
        }
        let a2 =
            (p[1][0] - p[0][0]) * (p[2][1] - p[0][1]) - (p[2][0] - p[0][0]) * (p[1][1] - p[0][1]);
        // Slivers (collinear boundary samples) carry no area but huge
        // stiffness; leaving them out changes the solution negligibly.
        if a2.abs() <= 1e-3 * h * h {
            continue;
        }
        let b = [p[1][1] - p[2][1], p[2][1] - p[0][1], p[0][1] - p[1][1]];
        let cc = [p[2][0] - p[1][0], p[0][0] - p[2][0], p[1][0] - p[0][0]];
        let s = 1.0 / (2.0 * a2.abs());
        for i in 0..3 {
            for j in 0..3 {
                let k = (b[i] * b[j] + cc[i] * cc[j]) * s;
                if i == j {
                    diag[v[i]] += k;
                } else {
                    *off[v[i]].entry(v[j]).or_insert(0.0) += k;
                }
            }
        }
    }
    // Free unknowns.
    let free: Vec<usize> = (0..n)
        .filter(|&i| fixed[i].is_none() && diag[i] > 0.0)
        .collect();
    let mut slot = vec![usize::MAX; n];
    for (k, &i) in free.iter().enumerate() {
        slot[i] = k;
    }
    let mut x: Vec<f64> = (0..n).map(|i| fixed[i].unwrap_or(0.5)).collect();
    // Right-hand side from Dirichlet values: b_i = -sum_j K_ij x_j (j fixed).
    let m = free.len();
    let mut rhs = vec![0.0; m];
    for (k, &i) in free.iter().enumerate() {
        for (&j, &kij) in &off[i] {
            if let Some(vj) = fixed[j] {
                rhs[k] -= kij * vj;
            }
        }
    }
    // Compressed free-free couplings for the iterations.
    let rows: Vec<Vec<(usize, f64)>> = free
        .iter()
        .map(|&i| {
            let mut v: Vec<(usize, f64)> = off[i]
                .iter()
                .filter(|(j, _)| slot[**j] != usize::MAX)
                .map(|(&j, &k)| (slot[j], k))
                .collect();
            v.sort_by_key(|e| e.0);
            v
        })
        .collect();
    let dfree: Vec<f64> = free.iter().map(|&i| diag[i]).collect();
    let apply = |u: &[f64], out: &mut [f64]| {
        for k in 0..u.len() {
            let mut s = dfree[k] * u[k];
            for &(j, kij) in &rows[k] {
                s += kij * u[j];
            }
            out[k] = s;
        }
    };
    let pre: Vec<f64> = free.iter().map(|&i| 1.0 / diag[i]).collect();
    let mut u: Vec<f64> = free.iter().map(|&i| x[i]).collect();
    let mut au = vec![0.0; m];
    apply(&u, &mut au);
    let mut r: Vec<f64> = (0..m).map(|k| rhs[k] - au[k]).collect();
    let mut z: Vec<f64> = (0..m).map(|k| pre[k] * r[k]).collect();
    let mut p = z.clone();
    let mut rz: f64 = r.iter().zip(&z).map(|(a, b)| a * b).sum();
    let r0 = rhs.iter().map(|v| v * v).sum::<f64>().sqrt().max(1e-300);
    let mut ap = vec![0.0; m];
    for _ in 0..(20 * m + 100) {
        let rn = r.iter().map(|v| v * v).sum::<f64>().sqrt();
        if rn <= 1e-12 * r0 {
            break;
        }
        apply(&p, &mut ap);
        let pap: f64 = p.iter().zip(&ap).map(|(a, b)| a * b).sum();
        if pap.is_nan() || pap <= 0.0 {
            break;
        }
        let alpha = rz / pap;
        for k in 0..m {
            u[k] += alpha * p[k];
            r[k] -= alpha * ap[k];
        }
        for k in 0..m {
            z[k] = pre[k] * r[k];
        }
        let rz2: f64 = r.iter().zip(&z).map(|(a, b)| a * b).sum();
        let beta = rz2 / rz;
        rz = rz2;
        for k in 0..m {
            p[k] = z[k] + beta * p[k];
        }
    }
    for (k, &i) in free.iter().enumerate() {
        x[i] = u[k];
    }
    if x.iter().any(|v| !v.is_finite()) {
        return Err("Laplace solve diverged".into());
    }
    let bank = |ids: &[usize], poly: &[Point]| -> BankCoordinate {
        let s = arc_params(poly);
        let mut out: BankCoordinate = ids
            .iter()
            .zip(&s)
            .map(|(&i, &si)| (si, x[i].clamp(0.0, 1.0)))
            .collect();
        out[0].1 = 0.0;
        let last = out.len() - 1;
        out[last].1 = 1.0;
        out
    };
    let _ = nb;
    Ok((bank(&ib, &db), bank(&it, &dt)))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A rectangle: X is linear along both banks.
    #[test]
    fn rectangle_is_linear() {
        let (b, t) = harmonic_bank_coordinates(
            &[[0.0, 0.0], [100.0, 0.0]],
            &[[100.0, 0.0], [100.0, 20.0]],
            &[[0.0, 20.0], [100.0, 20.0]],
            &[[0.0, 0.0], [0.0, 20.0]],
            2.0,
            100_000,
        )
        .unwrap();
        for (s, x) in b.iter().chain(&t) {
            assert!((x - s / 100.0).abs() < 1e-6, "{s} {x}");
        }
    }

    /// An annulus sector: X is the angle fraction on both banks.
    #[test]
    fn sector_is_angular() {
        let arc = |r: f64| -> Vec<Point> {
            (0..=90)
                .map(|k| {
                    let a = (k as f64).to_radians();
                    [r * a.cos(), r * a.sin()]
                })
                .collect()
        };
        let (b, t) = harmonic_bank_coordinates(
            &arc(400.0),
            &[[0.0, 400.0], [0.0, 600.0]],
            &arc(600.0),
            &[[400.0, 0.0], [600.0, 0.0]],
            8.0,
            200_000,
        )
        .unwrap();
        let lb = b.last().unwrap().0;
        let lt = t.last().unwrap().0;
        for (s, x) in &b {
            assert!((x - s / lb).abs() < 5e-3, "inner {s} {x}");
        }
        for (s, x) in &t {
            assert!((x - s / lt).abs() < 5e-3, "outer {s} {x}");
        }
    }

    /// The solve is deterministic: every sum runs in a fixed order (a
    /// hash-ordered sum made v4 drafts differ between runs).
    #[test]
    fn solve_is_deterministic() {
        let bank = |y0: f64| -> Vec<Point> {
            (0..=40)
                .map(|k| {
                    let x = k as f64 * 50.0;
                    [x, y0 + 150.0 * (x / 2000.0 * std::f64::consts::TAU).sin()]
                })
                .collect()
        };
        let (b, t) = (bank(0.0), bank(200.0));
        let run = || {
            harmonic_bank_coordinates(&b, &[b[40], t[40]], &t, &[b[0], t[0]], 8.0, 100_000).unwrap()
        };
        let first = run();
        for _ in 0..4 {
            let again = run();
            assert!(
                first
                    .0
                    .iter()
                    .zip(&again.0)
                    .all(|(x, y)| x.1.to_bits() == y.1.to_bits()),
                "bottom bank X differs between runs"
            );
            assert!(
                first
                    .1
                    .iter()
                    .zip(&again.1)
                    .all(|(x, y)| x.1.to_bits() == y.1.to_bits())
            );
        }
    }
}
