//! RAS2025's quad-region harmonic map (v5): the Laplace TIN, its solve and
//! the cubic interpolation of the two harmonic coordinates.
//!
//! Independent implementation of the behavior of RAS2025 0.1.0.5048's
//! quad-region transform. A quad region with sides S, E, N, W gets its own
//! TIN, paved at a constant size `h` (a third of the smallest mean side face,
//! with an area floor) inside the region and closed by the usual octagon.
//! Two harmonic coordinates are solved on it with P1 finite elements: `X`
//! (0 on W, 1 on E, zero flux on the banks) and `Y` (0 on S, 1 on N, linear in
//! arc length on E and W). The linear system is solved by conjugate gradients
//! with a shifted incomplete-Cholesky preconditioner that stops at a residual
//! of 1e-5, so the coordinates are that iterate, not the exact solution.
//! The coordinates are then interpolated by a Clough-Tocher cubic element on
//! every TIN triangle. [`QuadMap::forward`] maps unit `(X, Y)` to the plane
//! (a linear inverse in `(X, Y)` space refined by Newton steps on the
//! cubic); [`QuadMap::reverse`] evaluates the cubic at a point.

use super::paver::Paver;
use super::sizefn::ConstantSize;
use super::tin::{SUPER, Tin, cross, dist};
use crate::geom::Point;

fn nmax(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() {
        f64::NAN
    } else if a > b {
        a
    } else {
        b
    }
}

fn nmin(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() {
        f64::NAN
    } else if a < b {
        a
    } else {
        b
    }
}

/// Sequential polyline length.
pub fn length(p: &[Point]) -> f64 {
    let mut s = 0.0;
    for w in p.windows(2) {
        s += dist(w[0], w[1]);
    }
    s
}

/// RAS2025's barycentric weights of `q` in triangle `(p0, p1, p2)`.
pub fn bary(p0: Point, p1: Point, p2: Point, q: Point) -> [f64; 3] {
    let (x0, y0, x1, y1, x2, y2) = (p0[0], p0[1], p1[0], p1[1], p2[0], p2[1]);
    let a = y1 - y2;
    let b = x0 - x2;
    let c = x2 - x1;
    let d = y0 - y2;
    let den = a * b + c * d;
    let ex = q[0] - x2;
    let ey = q[1] - y2;
    let w0 = (a * ex + c * ey) / den;
    let w1 = (b * ey - d * ex) / den;
    [w0, w1, 1.0 - w0 - w1]
}

/// Unsigned triangle area `|cross| * 0.5`.
fn area(a: Point, b: Point, c: Point) -> f64 {
    cross(a, b, c).abs() * 0.5
}

// ---------------------------------------------------------------------------
// Sparse solve.

/// Row-sorted CSR matrix.
struct Csr {
    rp: Vec<usize>,
    ci: Vec<usize>,
    v: Vec<f64>,
}

impl Csr {
    fn n(&self) -> usize {
        self.rp.len() - 1
    }
    fn row(&self, i: usize) -> std::ops::Range<usize> {
        self.rp[i]..self.rp[i + 1]
    }
}

/// Lane order of the horizontal sum of a 4-lane .NET `Vector<double>`.
const HSUM_PAIRWISE_ADJACENT: bool = true;

/// .NET `SparseMatrix.DotProduct` on x64 (4-lane SIMD, two accumulators).
fn dot(a: &[f64], b: &[f64]) -> f64 {
    const W: usize = 4;
    let n = a.len();
    let mut i = 0;
    let mut res = 0.0;
    if n >= 4 * W {
        let mut acc1 = [0.0f64; W];
        let mut acc2 = [0.0f64; W];
        while i + 2 * W <= n {
            for l in 0..W {
                acc1[l] = acc1[l] + a[i + l] * b[i + l];
            }
            for l in 0..W {
                acc2[l] = acc2[l] + a[i + W + l] * b[i + W + l];
            }
            i += 2 * W;
        }
        let s: [f64; W] = std::array::from_fn(|l| acc1[l] + acc2[l]);
        res = if HSUM_PAIRWISE_ADJACENT {
            (s[0] + s[1]) + (s[2] + s[3])
        } else {
            (s[0] + s[2]) + (s[1] + s[3])
        };
    }
    while i < n {
        res = res + a[i] * b[i];
        i += 1;
    }
    res
}

/// RAS2025's shifted IC(0) preconditioner.
struct Ic {
    m: Vec<f64>,
    inv: Vec<f64>,
    /// Position of the diagonal in each row.
    diag: Vec<usize>,
}

impl Ic {
    fn prepare(a: &Csr) -> Result<Ic, String> {
        let n = a.n();
        let fail = || "incomplete Cholesky factorization failed".to_string();
        let mut diag = vec![usize::MAX; n];
        for i in 0..n {
            for k in a.row(i) {
                if a.ci[k] == i {
                    diag[i] = k;
                }
            }
            if diag[i] == usize::MAX {
                return Err(fail());
            }
        }
        let mut alpha = 0.0f64;
        for i in 0..n {
            let mut rs = 0.0;
            for k in a.row(i) {
                rs = rs + a.v[k].abs();
            }
            let d = a.v[diag[i]].abs();
            if !d.is_finite() || d <= 0.0 {
                return Err(fail());
            }
            let off = rs - d;
            if d < off {
                alpha = nmax(alpha, off / d - 1.0);
            }
        }
        if !alpha.is_finite() {
            return Err(fail());
        }
        let sc = alpha + 1.0;
        let mut m = vec![0.0f64; a.v.len()];
        let mut inv = vec![0.0f64; n];
        for i in 0..n {
            let mut v = a.v[diag[i]] * sc;
            for k in a.rp[i]..diag[i] {
                v = v - m[k] * m[k];
            }
            if !v.is_finite() || v <= 0.0 {
                return Err(fail());
            }
            let lii = v.sqrt();
            if !lii.is_finite() || lii <= 0.0 {
                return Err(fail());
            }
            m[diag[i]] = lii;
            inv[i] = 1.0 / lii;
            for k in diag[i] + 1..a.rp[i + 1] {
                let j = a.ci[k];
                // Transposed position (j, i).
                let kt = (a.rp[j]..a.rp[j + 1])
                    .find(|&q| a.ci[q] == i)
                    .ok_or_else(fail)?;
                let mut v = a.v[kt];
                let (mut pi, mut pj) = (a.rp[i], a.rp[j]);
                while pi < diag[i] && pj < diag[j] {
                    let (ci, cj) = (a.ci[pi], a.ci[pj]);
                    if ci == cj {
                        v = v - m[pi] * m[pj];
                        pi += 1;
                        pj += 1;
                    } else if cj < ci {
                        pj += 1;
                    } else {
                        pi += 1;
                    }
                }
                let l = v * inv[i];
                if !l.is_finite() {
                    return Err(fail());
                }
                m[k] = l;
                m[kt] = l;
            }
        }
        Ok(Ic { m, inv, diag })
    }

    /// `yv` is scratch of length `n` (every entry is written before it is read).
    fn apply(&self, a: &Csr, z: &mut [f64], r: &[f64], yv: &mut [f64]) {
        let n = a.n();
        for i in 0..n {
            let mut y = r[i];
            for k in a.rp[i]..self.diag[i] {
                y = y - self.m[k] * yv[a.ci[k]];
            }
            yv[i] = y * self.inv[i];
        }
        for i in (0..n).rev() {
            let mut v = yv[i];
            for k in self.diag[i] + 1..a.rp[i + 1] {
                v = v - self.m[k] * z[a.ci[k]];
            }
            z[i] = v * self.inv[i];
        }
    }
}

/// RAS2025's preconditioned conjugate gradients; returns the iteration count.
fn pcg(a: &Csr, x: &mut [f64], rhs: &[f64]) -> Result<usize, String> {
    let n = a.n();
    let max_iter = n.max(4);
    let min_iter = 2;
    let ic = Ic::prepare(a)?;
    let mut r = vec![0.0f64; n];
    for i in 0..n {
        let mut v = rhs[i];
        for k in a.row(i) {
            v = v - a.v[k] * x[a.ci[k]];
        }
        r[i] = v;
    }
    let mut hist0 = 0.0;
    // Returns Some(ok) when the solve stops.
    let check = |r: &[f64], iter: usize, hist0: &mut f64| -> Option<Result<(), String>> {
        let mut e = -1e10;
        for &v in r {
            let a = v.abs();
            if a > e {
                e = a;
            }
        }
        if iter == 0 {
            *hist0 = e;
        }
        if e.is_nan() {
            return Some(Err("Laplace solve crashed".into()));
        }
        if e < 1e-12 {
            return Some(Ok(()));
        }
        if iter < min_iter {
            return None;
        }
        if e > 100.0 * *hist0 {
            return Some(Err("Laplace solve diverged".into()));
        }
        if e <= 1e-5 {
            return Some(Ok(()));
        }
        if e <= 1e-3 {
            let rmse = (dot(r, r) / n as f64).sqrt();
            if rmse <= 1e-8 {
                return Some(Ok(()));
            }
        }
        if iter == max_iter {
            return Some(Err("Laplace solve did not converge".into()));
        }
        None
    };
    if let Some(res) = check(&r, 0, &mut hist0) {
        return res.map(|_| 0);
    }
    let mut z = vec![0.0f64; n];
    let mut yv = vec![0.0f64; n];
    ic.apply(a, &mut z, &r, &mut yv);
    let mut p = z.clone();
    let mut rz = dot(&r, &z);
    let mut t = vec![0.0f64; n];
    let mut iter = 1;
    while iter <= max_iter {
        for i in 0..n {
            let mut v = 0.0;
            for k in a.row(i) {
                v = v + a.v[k] * p[a.ci[k]];
            }
            t[i] = v;
        }
        let alpha = rz / dot(&p, &t);
        for i in 0..n {
            x[i] = x[i] + alpha * p[i];
            r[i] = r[i] - alpha * t[i];
        }
        if let Some(res) = check(&r, iter, &mut hist0) {
            return res.map(|_| iter);
        }
        ic.apply(a, &mut z, &r, &mut yv);
        let rz2 = dot(&r, &z);
        let beta = rz2 / rz;
        rz = rz2;
        for i in 0..n {
            p[i] = z[i] + beta * p[i];
        }
        iter += 1;
    }
    Err("Laplace solve did not converge".into())
}

/// RAS2025's TIN Laplacian solve: `values` holds the Dirichlet
/// values (NaN elsewhere) and receives the solution.
pub(crate) fn solve_laplacian(tin: &Tin, values: &mut [f64]) -> Result<usize, String> {
    let n = tin.pts.len();
    let mut nb: Vec<Vec<usize>> = vec![Vec::new(); n];
    let mut kv: Vec<Vec<f64>> = vec![Vec::new(); n];
    for t in &tin.tris {
        if t.deleted {
            continue;
        }
        let [a, b, c] = [tin.pts[t.p[0]], tin.pts[t.p[1]], tin.pts[t.p[2]]];
        let bb = [b[1] - c[1], c[1] - a[1], a[1] - b[1]];
        let cc = [b[0] - c[0], c[0] - a[0], a[0] - b[0]];
        let w = 0.5 * area(a, b, c);
        if w == 0.0 {
            continue;
        }
        for r in 0..3 {
            let g = t.p[r];
            for s in 0..3 {
                if s == r {
                    continue;
                }
                let q = t.p[s];
                let j = match nb[g].iter().position(|&x| x == q) {
                    Some(j) => j,
                    None => {
                        nb[g].push(q);
                        kv[g].push(0.0);
                        nb[g].len() - 1
                    }
                };
                kv[g][j] = kv[g][j] + (bb[r] * bb[s] + cc[r] * cc[s]) / w;
            }
        }
    }
    let (mut lo, mut hi) = (f64::MAX, -f64::MAX);
    for &v in values.iter() {
        if v.is_finite() {
            if v < lo {
                lo = v;
            }
            if v > hi {
                hi = v;
            }
        }
    }
    let mid = (lo + hi) * 0.5;
    // Rows: (sorted entries, rhs, initial guess).
    let mut rows: Vec<Vec<(usize, f64)>> = Vec::with_capacity(n);
    let mut b = vec![0.0f64; n];
    let mut x = vec![0.0f64; n];
    let mut fixed = 0;
    for i in 0..n {
        if values[i].is_finite() {
            rows.push(vec![(i, 1.0)]);
            b[i] = values[i];
            x[i] = values[i];
            fixed += 1;
        } else {
            let mut s = 0.0;
            let mut row = Vec::with_capacity(nb[i].len() + 1);
            for j in 0..nb[i].len() {
                row.push((nb[i][j], kv[i][j]));
                s = s + kv[i][j];
            }
            if s == 0.0 {
                rows.push(vec![(i, 1.0)]);
                fixed += 1;
            } else {
                row.push((i, 0.0 - s));
                row.sort_by_key(|e| e.0);
                rows.push(row);
                x[i] = mid;
            }
        }
    }
    if fixed == n {
        return Ok(0);
    }
    // Dirichlet elimination.
    let bound: Vec<bool> = rows.iter().map(|r| r.len() == 1 && r[0].1 != 0.0).collect();
    let mut map = vec![0isize; n];
    let mut rhs_bound = Vec::new();
    let mut nf = 0usize;
    for i in 0..n {
        if bound[i] {
            map[i] = !(rhs_bound.len() as isize);
            rhs_bound.push(b[i] / rows[i][0].1);
        } else {
            map[i] = nf as isize;
            nf += 1;
        }
    }
    let mut a = Csr {
        rp: vec![0],
        ci: Vec::new(),
        v: Vec::new(),
    };
    let mut rhs = Vec::with_capacity(nf);
    let mut xf = Vec::with_capacity(nf);
    for i in 0..n {
        if bound[i] {
            continue;
        }
        let mut r = b[i];
        for &(c, v) in &rows[i] {
            if bound[c] {
                r = r - v * rhs_bound[!map[c] as usize];
            } else {
                a.ci.push(map[c] as usize);
                a.v.push(v);
            }
        }
        a.rp.push(a.ci.len());
        rhs.push(r);
        xf.push(x[i]);
    }
    let iters = if nf == 1 {
        xf[0] = rhs[0] / a.v[0];
        1
    } else {
        pcg(&a, &mut xf, &rhs)?
    };
    let (mut lo2, mut hi2) = (f64::MAX, -f64::MAX);
    for &v in values.iter() {
        if !v.is_nan() {
            lo2 = nmin(lo2, v);
            hi2 = nmax(hi2, v);
        }
    }
    let rng = hi2 - lo2;
    let mut out = vec![0.0f64; n];
    for k in 0..n {
        if map[k] >= 0 {
            let mut v = xf[map[k] as usize];
            if v < lo2 {
                v = lo2 + 1e-6 * rng;
            } else if v > hi2 {
                v = hi2 - 1e-6 * rng;
            }
            out[k] = v;
        } else {
            out[k] = rhs_bound[!map[k] as usize];
        }
    }
    for l in 0..SUPER.min(n) {
        let mut s = 0.0;
        let mut c = 0usize;
        let st = tin
            .locate(tin.pts[l], 0)
            .ok_or("octagon point outside the TIN")?;
        for (q, _) in tin.points_around(l, st) {
            if q >= SUPER {
                c += 1;
                s = s + out[q];
            }
        }
        values[l] = if c > 0 { s / c as f64 } else { f64::NAN };
    }
    values[SUPER..n].copy_from_slice(&out[SUPER..n]);
    Ok(iters)
}

// ---------------------------------------------------------------------------
// Clough-Tocher cubic.

const T_DOF: [[usize; 3]; 3] = [[0, 6, 8], [7, 0, 10], [9, 11, 0]];
const I1: [usize; 3] = [12, 14, 16];

/// A 4D point `(x, y, z, m)`.
type P4 = [f64; 4];

fn add4(a: P4, b: P4) -> P4 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3]]
}
fn sub4(a: P4, b: P4) -> P4 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2], a[3] - b[3]]
}

/// RAS2025's 4D plane through three points: `(z(x, y), m(x, y))`.
fn plane_zm(p0: P4, p1: P4, p2: P4, x: f64, y: f64) -> (f64, f64) {
    let d1 = sub4(p1, p0);
    let d2 = sub4(p2, p0);
    let a = d1[1] * d2[2] - d1[2] * d2[1];
    let b = d1[2] * d2[0] - d1[0] * d2[2];
    let c = d1[0] * d2[1] - d1[1] * d2[0];
    let d = (0.0 - a) * p0[0] - b * p0[1] - c * p0[2];
    let e = d1[1] * d2[3] - d1[3] * d2[1];
    let f = d1[3] * d2[0] - d1[0] * d2[3];
    let g = c;
    let h = (0.0 - e) * p0[0] - f * p0[1] - g * p0[3];
    let z = if c == 0.0 {
        0.0
    } else {
        (((0.0 - d) - a * x) - b * y) / c
    };
    let m = if g == 0.0 {
        0.0
    } else {
        (((0.0 - h) - e * x) - f * y) / g
    };
    (z, m)
}

fn sc(p: Point, s: f64) -> Point {
    [p[0] * s, p[1] * s]
}
fn ad(p: Point, q: Point) -> Point {
    [p[0] + q[0], p[1] + q[1]]
}

/// Position of degree of freedom `dof` in the triangle `(a, b, c)`.
fn dof_pos(a: Point, b: Point, c: Point, dof: usize) -> Point {
    const T2: f64 = 2.0 / 3.0;
    const T1: f64 = 1.0 / 3.0;
    const N4: f64 = 4.0 / 9.0;
    const N1: f64 = 1.0 / 9.0;
    const N7: f64 = 7.0 / 9.0;
    const N5: f64 = 5.0 / 9.0;
    const N2: f64 = 2.0 / 9.0;
    let l2 = |p: Point, sp: f64, q: Point, sq: f64| ad(sc(p, sp), sc(q, sq));
    let l3 = |p: Point, sp: f64, q: Point, sq: f64, r: Point, sr: f64| {
        ad(ad(sc(p, sp), sc(q, sq)), sc(r, sr))
    };
    match dof {
        0 => a,
        1 => b,
        2 => c,
        3 => l3(b, N4, c, N4, a, N1),
        4 => l3(c, N4, a, N4, b, N1),
        5 => l3(a, N4, b, N4, c, N1),
        6 => l2(a, T2, b, T1),
        7 => l2(b, T2, a, T1),
        8 => l2(a, T2, c, T1),
        9 => l2(c, T2, a, T1),
        10 => l2(b, T2, c, T1),
        11 => l2(c, T2, b, T1),
        12 => l3(a, N7, b, N1, c, N1),
        13 => l3(a, N5, b, N2, c, N2),
        14 => l3(b, N7, c, N1, a, N1),
        15 => l3(b, N5, c, N2, a, N2),
        16 => l3(c, N7, a, N1, b, N1),
        17 => l3(c, N5, a, N2, b, N2),
        _ => sc(ad(ad(a, b), c), T1),
    }
}

const SUB_IDX: [[usize; 10]; 3] = [
    [18, 1, 2, 15, 17, 14, 10, 16, 11, 3],
    [18, 2, 0, 17, 13, 16, 9, 12, 8, 4],
    [18, 0, 1, 13, 15, 12, 6, 14, 7, 5],
];

/// Cubic value and optional Jacobian.
type Evaluated = ((f64, f64), Option<[(f64, f64); 2]>);

/// RAS2025's quad-region harmonic map.
pub struct QuadMap {
    pub tin: Tin,
    /// Bezier ordinates per triangle: 19 for X then 19 for Y.
    zc: Vec<[f64; 19]>,
    mc: Vec<[f64; 19]>,
    /// PCG iterations of the X and Y solves.
    pub iterations: [usize; 2],
    /// Constant TIN size.
    pub h: f64,
}

/// One side of a quad region for the transform.
pub struct MapSide {
    /// The side's raw polyline (its arcs' vertices, joined).
    pub smooth: Vec<Point>,
    /// The node strings of its arcs as they are when the TIN is built (the
    /// arc's own discretization for arcs not yet discretized).
    pub pieces: Vec<Vec<Point>>,
}

/// RAS2025 `UpsampleBySize` with a constant size.
fn upsample(src: &[Point], h: f64) -> Vec<Point> {
    let mut out = vec![src[0]];
    for w in src.windows(2) {
        let (a, b) = (w[0], w[1]);
        let l = dist(a, b);
        let k = (l / (0.5 * (h + h))).round_ties_even() as i64;
        if k > 1 {
            for i in 1..k {
                let f = i as f64 / k as f64;
                out.push([a[0] * (1.0 - f) + b[0] * f, a[1] * (1.0 - f) + b[1] * f]);
            }
        }
        out.push(b);
    }
    out
}

impl QuadMap {
    /// Build the map of a quad region from its sides S, E, N, W (each in
    /// ring direction: S west to east, E south to north, N east to west,
    /// W north to south).
    pub fn build(
        sides: &[MapSide; 4],
        multipoint: bool,
        tin_resolution: f32,
    ) -> Result<QuadMap, String> {
        let mut res = tin_resolution;
        if res.is_nan() || res <= 0.0 {
            res = 1.0;
        } else if (res as f64) < 0.05 {
            res = 0.05;
        }
        res *= if multipoint { 3.0 } else { 1.5 };
        let per_cell = res as f64;
        let mut m = f64::MAX;
        for s in sides {
            let (mut l, mut n) = (0.0, 0usize);
            for p in &s.pieces {
                l += length(p);
                n += p.len().saturating_sub(1);
            }
            let r = l / n as f64;
            if r < m {
                m = r;
            }
        }
        let mut h = m / per_cell;
        // Area floor: the smooth ring, clockwise.
        let mut ring: Vec<Point> = Vec::new();
        for s in sides {
            ring.extend_from_slice(&s.smooth[..s.smooth.len() - 1]);
        }
        ring.reverse();
        let mut a2 = 0.0;
        for i in 0..ring.len() {
            let (p, q) = (ring[i], ring[(i + 1) % ring.len()]);
            a2 += (p[1] + q[1]) * (q[0] - p[0]);
        }
        let hmin = (a2 * 0.5 / 50000.0).sqrt();
        if h < hmin {
            h = hmin;
        }
        let local: Vec<Vec<Point>> = sides.iter().map(|s| upsample(&s.smooth, h)).collect();
        let mut ring0: Vec<Point> = Vec::new();
        for l in &local {
            ring0.extend_from_slice(&l[..l.len() - 1]);
        }
        ring0.reverse();
        let mut e = [f64::MAX, f64::MAX, -f64::MAX, -f64::MAX];
        for p in &ring0 {
            if p[0] < e[0] {
                e[0] = p[0];
            }
            if p[0] > e[2] {
                e[2] = p[0];
            }
            if p[1] < e[1] {
                e[1] = p[1];
            }
            if p[1] > e[3] {
                e[3] = p[1];
            }
        }
        let (cx, cy) = ((e[2] + e[0]) * 0.5, (e[3] + e[1]) * 0.5);
        let (w, hh) = ((e[2] - e[0]) * 5.0, (e[3] - e[1]) * 5.0);
        let mbr = [cx - w * 0.5, cy - hh * 0.5, cx + w * 0.5, cy + hh * 0.5];
        let size = ConstantSize(h);
        let mut paver = Paver::with_mbr(&[ring0], &[], 0.2f32, &size, Some(mbr))?;
        paver.run()?;
        let mut tin = paver.tin;
        let n = tin.pts.len();
        // Boundary values.
        let mut ext = [f64::MAX, f64::MAX, -f64::MAX, -f64::MAX];
        for p in &tin.pts {
            ext = [
                ext[0].min(p[0]),
                ext[1].min(p[1]),
                ext[2].max(p[0]),
                ext[3].max(p[1]),
            ];
        }
        let tol = 1e-15
            * nmax(
                nmax(ext[0].abs(), ext[2].abs()),
                nmax(ext[1].abs(), ext[3].abs()),
            );
        let set = |vals: &mut Vec<f64>, s: usize, a: f64, b: f64| -> Result<(), String> {
            let nodes = &local[s];
            let l = length(nodes);
            let mut acc = 0.0;
            let mut t = 0usize;
            for i in 0..nodes.len() {
                if i > 0 {
                    acc = acc + dist(nodes[i - 1], nodes[i]);
                }
                let f = acc / l;
                let (tri, corner) = tin.locate_near(nodes[i], tol, t);
                let p = corner.ok_or("quad side node not in the Laplace TIN")?;
                t = tri.unwrap_or(0);
                vals[p] = (1.0 - f) * a + f * b;
            }
            Ok(())
        };
        let mut we = vec![f64::NAN; n];
        let mut sn = vec![f64::NAN; n];
        set(&mut we, 3, 0.0, 0.0)?;
        set(&mut we, 1, 1.0, 1.0)?;
        set(&mut sn, 0, 0.0, 0.0)?;
        set(&mut sn, 2, 1.0, 1.0)?;
        set(&mut sn, 3, 1.0, 0.0)?;
        set(&mut sn, 1, 0.0, 1.0)?;
        let i0 = solve_laplacian(&tin, &mut we)?;
        let i1 = solve_laplacian(&tin, &mut sn)?;
        tin.z = we;
        tin.m = sn;
        let mut q = QuadMap {
            tin,
            zc: Vec::new(),
            mc: Vec::new(),
            iterations: [i0, i1],
            h,
        };
        q.build_cubic()?;
        Ok(q)
    }

    fn deleted(&self, t: isize) -> bool {
        t < 0 || self.tin.tris[t as usize].deleted
    }

    fn p3(&self, i: usize, zm: usize) -> [f64; 3] {
        let p = self.tin.pts[i];
        [
            p[0],
            p[1],
            if zm == 0 {
                self.tin.z[i]
            } else {
                self.tin.m[i]
            },
        ]
    }

    /// Plane gradient of Z (`zm == 0`) or M over triangle `t`.
    fn grad(&self, t: usize, zm: usize) -> (f64, f64) {
        let r = self.tin.tris[t].p;
        let (p0, p1, p2) = (self.p3(r[0], zm), self.p3(r[1], zm), self.p3(r[2], zm));
        let a = [p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2]];
        let b = [p2[0] - p0[0], p2[1] - p0[1], p2[2] - p0[2]];
        let n = [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ];
        ((0.0 - n[0]) / n[2], (0.0 - n[1]) / n[2])
    }

    fn pos(&self, t: usize, dof: usize) -> Point {
        let [a, b, c] = self.tin.tri_pts(t);
        dof_pos(a, b, c, dof)
    }

    fn s4(&self, t: usize, dof: usize) -> P4 {
        let p = self.pos(t, dof);
        [p[0], p[1], self.zc[t][dof], self.mc[t][dof]]
    }

    fn build_cubic(&mut self) -> Result<(), String> {
        let nt = self.tin.tris.len();
        let n = self.tin.pts.len();
        self.zc = vec![[f64::NAN; 19]; nt];
        self.mc = vec![[f64::NAN; 19]; nt];
        for t in 0..nt {
            let r = self.tin.tris[t].p;
            for k in 0..3 {
                self.zc[t][k] = self.tin.z[r[k]];
                self.mc[t][k] = self.tin.m[r[k]];
            }
        }
        // Vertex gradients.
        let mut gz = vec![(f64::NAN, f64::NAN); n];
        let mut gm = vec![(f64::NAN, f64::NAN); n];
        // The triangle the walk finds for each vertex, reused by the second
        // loop below instead of a second walk. That loop's walks started
        // from the previous vertex's last fan triangle, so they could stop
        // in another triangle around the vertex, but its result does not
        // depend on which: `tris_around` returns the vertex's whole fan
        // from any incident start, and each fan triangle's writes depend
        // only on that triangle and the vertex.
        let mut located = vec![0usize; n];
        let mut t = 0usize;
        for j in SUPER..n {
            t = self
                .tin
                .locate(self.tin.pts[j], t)
                .ok_or("TIN point not located")?;
            located[j] = t;
            let (mut sw, mut sgx, mut sgy, mut smx, mut smy) = (0.0, 0.0, 0.0, 0.0, 0.0);
            let mut boundary = false;
            for tri in self.tin.tris_around(j, t) {
                if self.tin.tris[tri].deleted {
                    boundary = true;
                    break;
                }
                let [a, b, c] = self.tin.tri_pts(tri);
                let w = 1.0 / (1e-8 + area(a, b, c));
                sw = sw + w;
                let (gx, gy) = self.grad(tri, 0);
                sgx = sgx + w * gx;
                sgy = sgy + w * gy;
                let (gx, gy) = self.grad(tri, 1);
                smx = smx + w * gx;
                smy = smy + w * gy;
            }
            if !boundary && sw > 0.0 {
                gz[j] = (sgx / sw, sgy / sw);
                gm[j] = (smx / sw, smy / sw);
            }
        }
        // Edge (T) and first inner (I1) ordinates.
        const T13: f64 = 1.0 / 3.0;
        const T23: f64 = 2.0 / 3.0;
        for i in SUPER..n {
            let t = located[i];
            let pi = self.tin.pts[i];
            for tri in self.tin.tris_around(i, t) {
                if self.tin.tris[tri].deleted {
                    continue;
                }
                let r = self.tin.tris[tri];
                let k = (0..3)
                    .find(|&k| r.p[k] == i)
                    .ok_or("fan triangle without its vertex")?;
                let kn = (k + 1) % 3;
                let kp = (k + 2) % 3;
                for (o, nbr) in [(kn, r.at[k]), (kp, r.at[kp])] {
                    let d = T_DOF[k][o];
                    if self.deleted(nbr) {
                        self.zc[tri][d] = T23 * self.zc[tri][k] + T13 * self.zc[tri][o];
                        self.mc[tri][d] = T23 * self.mc[tri][k] + T13 * self.mc[tri][o];
                    } else {
                        let q = self.pos(tri, d);
                        let ((zx, zy), (mx, my)) = if gz[i].0.is_nan() {
                            let (a, b) = (self.grad(tri, 0), self.grad(nbr as usize, 0));
                            let (c, e) = (self.grad(tri, 1), self.grad(nbr as usize, 1));
                            (
                                ((a.0 + b.0) * 0.5, (a.1 + b.1) * 0.5),
                                ((c.0 + e.0) * 0.5, (c.1 + e.1) * 0.5),
                            )
                        } else {
                            (gz[i], gm[i])
                        };
                        self.zc[tri][d] = self.tin.z[i] + (q[0] - pi[0]) * zx + (q[1] - pi[1]) * zy;
                        self.mc[tri][d] = self.tin.m[i] + (q[0] - pi[0]) * mx + (q[1] - pi[1]) * my;
                    }
                }
                let (dn, dp) = (T_DOF[k][kn], T_DOF[k][kp]);
                self.zc[tri][I1[k]] =
                    T13 * ((self.zc[tri][k] + self.zc[tri][dn]) + self.zc[tri][dp]);
                self.mc[tri][I1[k]] =
                    T13 * ((self.mc[tri][k] + self.mc[tri][dn]) + self.mc[tri][dp]);
            }
        }
        // C ordinates.
        for tri in 0..nt {
            if self.tin.tris[tri].deleted {
                continue;
            }
            let r = self.tin.tris[tri];
            for j in 0..3 {
                let a = (j + 1) % 3;
                let b = (j + 2) % 3;
                let nbr = r.at[a];
                let p1 = self.s4(tri, T_DOF[a][b]);
                let p2 = self.s4(tri, T_DOF[b][a]);
                let p3 = self.s4(tri, I1[a]);
                let p4 = self.s4(tri, I1[b]);
                let v = if !self.deleted(nbr) {
                    let nr = self.tin.tris[nbr as usize].p;
                    let slot = |g: usize| (0..3).find(|&s| nr[s] == g);
                    let (sa, sb) = (
                        slot(r.p[a]).ok_or("neighbor without shared vertex")?,
                        slot(r.p[b]).ok_or("neighbor without shared vertex")?,
                    );
                    let p5 = self.s4(nbr as usize, I1[sa]);
                    let p6 = self.s4(nbr as usize, I1[sb]);
                    sub4(add4(p3, p4), add4(p5, p6))
                } else {
                    sub4(add4(p3, p4), add4(p1, p2))
                };
                let p7 = add4(p1, v);
                let q = self.pos(tri, 3 + j);
                let (z, m) = plane_zm(p1, p2, p7, q[0], q[1]);
                self.zc[tri][3 + j] = z;
                self.mc[tri][3 + j] = m;
            }
        }
        // Second inner ordinates and the center.
        for tri in 0..nt {
            if self.tin.tris[tri].deleted {
                continue;
            }
            for (d, a, b, c) in [(13, 4, 5, 12), (15, 5, 3, 14), (17, 3, 4, 16)] {
                let q = self.pos(tri, d);
                let (z, m) = plane_zm(
                    self.s4(tri, a),
                    self.s4(tri, b),
                    self.s4(tri, c),
                    q[0],
                    q[1],
                );
                self.zc[tri][d] = z;
                self.mc[tri][d] = m;
            }
            self.zc[tri][18] = T13 * ((self.zc[tri][13] + self.zc[tri][15]) + self.zc[tri][17]);
            self.mc[tri][18] = T13 * ((self.mc[tri][13] + self.mc[tri][15]) + self.mc[tri][17]);
        }
        Ok(())
    }

    /// Cubic value `(X, Y)` at `p` in triangle `t`, and optionally its
    /// Jacobian `((dX/dx, dX/dy), (dY/dx, dY/dy))`.
    fn eval(&self, t: usize, p: Point, jac: bool) -> Result<Evaluated, String> {
        let [a, b, c] = self.tin.tri_pts(t);
        let l = bary(a, b, c, p);
        let s18 = self.pos(t, 18);
        let (sub, idx) = if l[0] <= l[1] && l[0] <= l[2] {
            ([s18, b, c], &SUB_IDX[0])
        } else if l[1] <= l[0] && l[1] <= l[2] {
            ([s18, c, a], &SUB_IDX[1])
        } else if l[2] <= l[0] && l[2] <= l[1] {
            ([s18, a, b], &SUB_IDX[2])
        } else {
            return Err("cubic map: invalid point".into());
        };
        let [u, v, w] = bary(sub[0], sub[1], sub[2], p);
        if u < -1e-6 || v < -1e-6 || w < -1e-6 {
            return Err("cubic map: sub-triangle failure".into());
        }
        let f = |cf: &[f64; 19]| -> f64 {
            let c = |k: usize| cf[idx[k]];
            1.0 * u * u * u * c(0)
                + 1.0 * v * v * v * c(1)
                + 1.0 * w * w * w * c(2)
                + 3.0 * u * u * v * c(3)
                + 3.0 * u * u * w * c(4)
                + 3.0 * u * v * v * c(5)
                + 3.0 * v * v * w * c(6)
                + 3.0 * u * w * w * c(7)
                + 3.0 * v * w * w * c(8)
                + 6.0 * u * v * w * c(9)
        };
        let val = (f(&self.zc[t]), f(&self.mc[t]));
        if !jac {
            return Ok((val, None));
        }
        let k = 0.5 / area(sub[0], sub[1], sub[2]);
        let e = |a: Point, b: Point| (b[0] - a[0], b[1] - a[1]);
        let e12 = e(sub[1], sub[2]);
        let e20 = e(sub[2], sub[0]);
        let e01 = e(sub[0], sub[1]);
        let du = ((0.0 - e12.1) * k, e12.0 * k);
        let dv = ((0.0 - e20.1) * k, e20.0 * k);
        let dw = ((0.0 - e01.1) * k, e01.0 * k);
        let df = |cf: &[f64; 19], du: f64, dv: f64, dw: f64| -> f64 {
            let c = |k: usize| cf[idx[k]];
            let n1 = 3.0 * u * u * du * c(0)
                + 6.0 * u * du * v * c(3)
                + 6.0 * u * du * w * c(4)
                + 3.0 * du * v * v * c(5)
                + 3.0 * du * w * w * c(7)
                + 6.0 * du * v * w * c(9);
            let n2 = 3.0 * v * v * dv * c(1)
                + 3.0 * u * u * dv * c(3)
                + 6.0 * u * v * dv * c(5)
                + 6.0 * v * dv * w * c(6)
                + 3.0 * dv * w * w * c(8)
                + 6.0 * u * dv * w * c(9);
            let n3 = 3.0 * w * w * dw * c(2)
                + 3.0 * u * u * dw * c(4)
                + 3.0 * v * v * dw * c(6)
                + 6.0 * u * w * dw * c(7)
                + 6.0 * v * w * dw * c(8)
                + 6.0 * u * v * dw * c(9);
            (n1 + n2) + n3
        };
        let gzv = (
            df(&self.zc[t], du.0, dv.0, dw.0),
            df(&self.zc[t], du.1, dv.1, dw.1),
        );
        let gmv = (
            df(&self.mc[t], du.0, dv.0, dw.0),
            df(&self.mc[t], du.1, dv.1, dw.1),
        );
        Ok((val, Some([gzv, gmv])))
    }

    fn zm(&self, i: usize) -> Point {
        [self.tin.z[i], self.tin.m[i]]
    }

    /// Linear inverse in triangle `t`: the plane point with harmonic
    /// coordinates `q` (RAS2025 `Triangle4D.ComputeXY`), `None` if `q` is
    /// outside the triangle.
    fn compute_xy(&self, t: usize, q: Point) -> Option<Point> {
        let r = self.tin.tris[t].p;
        let (a, b, c) = (self.zm(r[0]), self.zm(r[1]), self.zm(r[2]));
        let l = bary(a, b, c, q);
        let tol = 1e-6;
        let l = if l.iter().any(|&w| !(w >= -tol) || !(w <= 1.0 + tol)) {
            if q[1] == a[1] && a[1] == b[1] && b[1] == c[1] {
                collinear(a[0], b[0], c[0], q[0])?
            } else if q[0] == a[0] && a[0] == b[0] && b[0] == c[0] {
                collinear(a[1], b[1], c[1], q[1])?
            } else {
                return None;
            }
        } else {
            l
        };
        let [pa, pb, pc] = self.tin.tri_pts(t);
        Some(ad(ad(sc(pa, l[0]), sc(pb, l[1])), sc(pc, l[2])))
    }

    /// RAS2025 `FindTriangleContainingZMPoint`.
    fn locate_zm(&self, q: Point, t: &mut isize) -> Result<(), String> {
        let nt = self.tin.tris.len();
        if *t < 0 || self.deleted(*t) {
            *t = (0..nt)
                .find(|&i| !self.tin.tris[i].deleted)
                .map_or(-1, |i| i as isize);
        }
        let mut steps = 0usize;
        let mut prev: isize = -1;
        while *t != -1 && steps != nt {
            let tt = *t as usize;
            let r = self.tin.tris[tt];
            let (a, b, c) = (self.zm(r.p[0]), self.zm(r.p[1]), self.zm(r.p[2]));
            let d0 = cross(a, b, q);
            let d1 = cross(b, c, q);
            let d2 = cross(c, a, q);
            let (mut idx, val) = if d0 < d1 {
                if d0 < d2 { (0, d0) } else { (2, d2) }
            } else if d1 < d2 {
                (1, d1)
            } else {
                (2, d2)
            };
            let mut nxt;
            if val >= 0.0 {
                if cross(a, b, c) != 0.0 {
                    return Ok(());
                }
                if self.compute_xy(tt, q).is_some() {
                    return Ok(());
                }
                let ds = [a, b, c].map(|p| {
                    let (dx, dy) = (p[0] - q[0], p[1] - q[1]);
                    dx * dx + dy * dy
                });
                let v = if ds[0] < ds[1] {
                    if ds[0] < ds[2] { r.p[0] } else { r.p[2] }
                } else if ds[1] < ds[2] {
                    r.p[1]
                } else {
                    r.p[2]
                };
                nxt = *t;
                loop {
                    nxt = self.tin.tris[nxt as usize].ccw_tri(v);
                    if !(nxt != -1 && nxt != *t && self.deleted(nxt)) {
                        break;
                    }
                }
                if nxt == *t || nxt == -1 {
                    return Err("likely invalid triangulation".into());
                }
            } else {
                nxt = r.at[idx];
            }
            if self.deleted(nxt) {
                if d0 < 0.0 && idx != 0 {
                    idx = 0;
                } else if d1 < 0.0 && idx != 1 {
                    idx = 1;
                } else if d2 < 0.0 && idx != 2 {
                    idx = 2;
                } else {
                    return Ok(());
                }
                nxt = r.at[idx];
                if self.deleted(nxt) {
                    return Ok(());
                }
            }
            if nxt == prev {
                *t = nxt.min(*t);
                return Ok(());
            }
            prev = *t;
            *t = nxt;
            steps += 1;
        }
        *t = -1;
        Ok(())
    }

    /// Unit `(X, Y)` to the plane (RAS2025 `Transform`); `t` is the walk
    /// hint carried within one call.
    pub fn forward(&self, q: Point, t: &mut isize) -> Result<Point, String> {
        let q = [nmin(1.0, nmax(0.0, q[0])), nmin(1.0, nmax(0.0, q[1]))];
        self.locate_zm(q, t)?;
        if *t == -1 {
            return Err("quad transform failed".into());
        }
        let x0 = self
            .compute_xy(*t as usize, q)
            .ok_or("quad transform failed: numerical error")?;
        if self.deleted(*t) {
            return Ok(x0);
        }
        let mut x = x0;
        for _ in 0..10 {
            let Some(tt) = self.tin.locate(x, (*t).max(0) as usize) else {
                return Err("quad transform: point outside the TIN".into());
            };
            *t = tt as isize;
            if self.tin.tris[tt].deleted {
                return Ok(x0);
            }
            let ((z, m), j) = self.eval(tt, x, true)?;
            let [gz, gm] = j.expect("jacobian");
            let d = (z - q[0], m - q[1]);
            if d.0 * d.0 + d.1 * d.1 < 1e-12 {
                break;
            }
            let k = 1.0 / (gz.0 * gm.1 - gz.1 * gm.0);
            if !k.is_finite() {
                return Err("quad transform: singular Jacobian".into());
            }
            x = [
                x[0] - k * (gm.1 * d.0 - gz.1 * d.1),
                x[1] - k * ((0.0 - gm.0) * d.0 + gz.0 * d.1),
            ];
        }
        if !(x[0].is_finite() && x[1].is_finite()) {
            return Err("quad transform: invalid point".into());
        }
        Ok(x)
    }

    /// Plane to unit `(X, Y)` (RAS2025 `ReverseTransform`); `start` is the
    /// walk start carried within one call. NaN outside the TIN.
    pub fn reverse(&self, p: Point, start: &mut usize) -> Result<Point, String> {
        let Some(t) = self.tin.locate(p, *start) else {
            return Ok([f64::NAN, f64::NAN]);
        };
        *start = t;
        if self.tin.tris[t].deleted {
            return Ok(self.zm_safe(t, p));
        }
        Ok(self.eval(t, p, false)?.0.into())
    }

    /// RAS2025 `Triangle4D.ComputeZMSafe`.
    fn zm_safe(&self, t: usize, p: Point) -> Point {
        let [a, b, c] = self.tin.tri_pts(t);
        let l = bary(a, b, c, p);
        if l.iter().any(|w| !(-1e-6..=1.0 + 1e-6).contains(w)) {
            return [f64::NAN, f64::NAN];
        }
        let r = self.tin.tris[t].p;
        let (mut sz, mut sm, mut sl) = (0.0, 0.0, 0.0);
        for k in 0..3 {
            if l[k] > 0.0 && !self.tin.m[r[k]].is_nan() {
                sz = sz + l[k] * self.tin.z[r[k]];
                sm = sm + l[k] * self.tin.m[r[k]];
                sl = sl + l[k];
            }
        }
        [sz / sl, sm / sl]
    }

    /// Single-point forward map (fresh walk hint).
    pub fn t(&self, q: Point) -> Result<Point, String> {
        let mut t = 0isize;
        self.forward(q, &mut t)
    }

    /// Single-point reverse map (fresh walk start).
    pub fn t_inv(&self, p: Point) -> Result<Point, String> {
        let mut s = 0usize;
        self.reverse(p, &mut s)
    }
}

/// RAS2025 `CollinearWeights`: weights of `q` on the line through three
/// collinear values (the two extreme ones carry the weight).
fn collinear(a: f64, b: f64, c: f64, q: f64) -> Option<[f64; 3]> {
    let v = [a, b, c];
    let (mut lo, mut hi) = (0usize, 0usize);
    for k in 1..3 {
        if v[k] < v[lo] {
            lo = k;
        }
        if v[k] > v[hi] {
            hi = k;
        }
    }
    if v[hi] == v[lo] {
        return None;
    }
    let f = (q - v[lo]) / (v[hi] - v[lo]);
    if !(-1e-6..=1.0 + 1e-6).contains(&f) {
        return None;
    }
    let mut w = [0.0; 3];
    w[lo] = 1.0 - f;
    w[hi] = f;
    Some(w)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dot_matches_plain_sum_on_short_vectors() {
        let a: Vec<f64> = (0..10).map(|i| i as f64 * 0.1).collect();
        let s: f64 = a.iter().fold(0.0, |s, x| s + x * x);
        assert_eq!(dot(&a, &a), s);
    }

    #[test]
    fn rectangle_map_is_nearly_affine() {
        let line = |a: Point, b: Point| vec![a, b];
        let (sw, se, ne, nw) = ([0.0, 0.0], [400.0, 0.0], [400.0, 100.0], [0.0, 100.0]);
        let side = |a: Point, b: Point, n: usize| MapSide {
            smooth: line(a, b),
            pieces: vec![
                (0..=n)
                    .map(|k| {
                        let f = k as f64 / n as f64;
                        [a[0] + f * (b[0] - a[0]), a[1] + f * (b[1] - a[1])]
                    })
                    .collect(),
            ],
        };
        let sides = [
            side(sw, se, 16),
            side(se, ne, 4),
            side(ne, nw, 16),
            side(nw, sw, 4),
        ];
        let q = QuadMap::build(&sides, true, 1.0).unwrap();
        for &(x, y) in &[(0.25, 0.5), (0.5, 0.1), (0.9, 0.9)] {
            let p = q.t([x, y]).unwrap();
            assert!(
                (p[0] - 400.0 * x).abs() < 0.05 && (p[1] - 100.0 * y).abs() < 0.05,
                "{p:?}"
            );
            let u = q.t_inv(p).unwrap();
            assert!((u[0] - x).abs() < 1e-6 && (u[1] - y).abs() < 1e-6, "{u:?}");
        }
    }
}
