//! RAS2025's cell-size inference (spec from v5): sizes for arcs without a
//! cell size and for regions without one, from a sparse linear system over
//! the arc end sizes.
//!
//! Independent implementation of RAS2025 0.1.0.5048's size interpolation
//! (non-quad pass from v5; the quad pass and the combine step from the v5
//! follow-up). Every arc has two unknowns, its size at the start and
//! at the end node; an arc with a size (constant, count or bias) fixes both.
//! Each unknown is the weighted mean of its neighbors:
//!
//! - its own arc's other end, weight `0.2 / L`;
//! - around each node, consecutive arc ends (sorted by bearing), weight
//!   `0.05 / (L1 + L2)` across a region, `0.005 / (L1 + L2)` across the
//!   exterior or a hole;
//! - a sized triangular or Cartesian region pulls both ends of every arc of
//!   its outer ring toward its size, weight `0.1 / sqrt(area)`;
//! - the start of a breakline or island arc is tied to the ring arc end
//!   nearest to it (weight `0.1 / d`, `d` the distance plus half the arc
//!   length; `0.001 / d` back).
//!
//! The quad pass adds two unknowns per quad region (its primary and secondary
//! cell size) and ties: the ends of consecutive arcs along a side, weight
//! `0.2 / (L1 + L2)`; both ends of every side arc to the region size of its
//! direction, `1 / side length` (sides 0 and 2 primary, 1 and 3
//! secondary); the end of each side to the start of the opposite side,
//! `1 / length of the side between`; and neighboring quad regions to each
//! other (corner arc ends, and the region sizes at `40 / total side
//! lengths`).
//!
//! First, blank arcs on the outer boundary of a sized region take the region
//! size. Solved arcs take a constant size with bias from their two end sizes
//! (RAS2025 "SetSizes"), and regions without a size take the largest end size
//! along their outer ring. Arcs and regions that no size reaches are left
//! unset.

use super::sizefn::{ArcSize, CellKind};
use crate::geom::Point;

/// Arc as the inference sees it.
#[derive(Debug, Clone)]
pub struct IArc {
    pub from: usize,
    pub to: usize,
    /// Polyline from the start node to the end node.
    pub line: Vec<Point>,
    /// Region on the left of the arc (`[0]`) and on the right; `None` outside.
    pub cells: [Option<usize>; 2],
    pub size: ArcSize,
}

/// Region as the inference sees it.
#[derive(Debug, Clone)]
pub struct IRegion {
    pub kind: CellKind,
    /// User cell size (float32 in RAS2025; NaN when unset).
    pub size: f32,
    /// Outer ring as half-edges `(arc, orient)`, region on the left.
    pub ring: Vec<(usize, usize)>,
    /// Arcs of island rings and breaklines (region on both sides).
    pub inner: Vec<usize>,
    /// Area of the outer ring.
    pub area: f64,
    /// Quad regions: secondary cell size (NaN when unset).
    pub secondary: f32,
    /// Quad regions: the four sides as half-edges in ring order (side 0 and
    /// 2 opposite), region on the left; `None` for other regions.
    pub sides: Option<[Vec<(usize, usize)>; 4]>,
}

/// Inferred sizes: per arc a size for arcs that had none, per region a size
/// for regions that had none.
#[derive(Debug, Clone, Default)]
pub struct Inferred {
    pub arcs: Vec<Option<ArcSize>>,
    pub regions: Vec<Option<f32>>,
    /// Quad regions: inferred secondary cell size.
    pub secondary: Vec<Option<f32>>,
}

fn dist(a: Point, b: Point) -> f64 {
    let dx = a[0] - b[0];
    let dy = a[1] - b[1];
    (dx * dx + dy * dy).sqrt()
}

fn length(line: &[Point]) -> f64 {
    line.windows(2).map(|w| dist(w[0], w[1])).sum()
}

fn seg_dist(p: Point, a: Point, b: Point) -> f64 {
    let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
    let l2 = dx * dx + dy * dy;
    if l2 == 0.0 {
        return dist(p, a);
    }
    let t = (((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / l2).clamp(0.0, 1.0);
    dist(p, [a[0] + t * dx, a[1] + t * dy])
}

fn line_dist(line: &[Point], p: Point) -> f64 {
    line.windows(2)
        .map(|w| seg_dist(p, w[0], w[1]))
        .fold(f64::INFINITY, f64::min)
}

/// `(start size, end size)` of a sized arc (RAS2025 "StartEndSize").
fn end_sizes(size: ArcSize, len: f64) -> Option<(f64, f64)> {
    let (npts, bias, h) = match size {
        ArcSize::Constant { h, bias } => {
            if !(h.is_finite() && h > 0.0 && bias.is_finite() && bias > 0.0) {
                return None;
            }
            if bias == 1.0 {
                return Some((h, h));
            }
            (1.0 + len / h, bias, h)
        }
        ArcSize::Count { faces, bias } => {
            if faces < 1 || !(bias.is_finite() && bias > 0.0) {
                return None;
            }
            if bias == 1.0 {
                let h = len / faces as f64;
                return Some((h, h));
            }
            ((faces + 1) as f64, bias, 0.0)
        }
        ArcSize::Unset => return None,
    };
    let _ = h;
    if npts <= 2.05 {
        return Some((len, len));
    }
    let r = bias.powf(1.0 / (npts - 2.0));
    let start = len * (1.0 - r) / (1.0 - r.powf(npts - 1.0));
    Some((start, bias * start))
}

/// RAS2025 "SetSizes": a constant size with bias from two end sizes.
pub fn set_sizes(a: f64, b: f64, len: f64) -> ArcSize {
    let lim = 0.99 * len;
    if a >= lim || b >= lim {
        return ArcSize::Constant { h: len, bias: 1.0 };
    }
    let bias = b / a;
    if (bias - 1.0).abs() < 0.001 {
        return ArcSize::Constant { h: a, bias: 1.0 };
    }
    let d = (len - a) / (len - b);
    let n = 2.0 + bias.ln() / d.ln();
    ArcSize::Constant {
        h: len / (n - 1.0),
        bias,
    }
}

/// Row equations: `x_i = sum_j w_ij x_j / W_i + c_i / W_i` for unknown rows.
struct Rows {
    /// `(row, lhs weight, rhs weight)` neighbors of each row.
    adj: Vec<Vec<(usize, f64)>>,
    /// Constant pulls `(size, weight)`.
    consts: Vec<Vec<(f64, f64)>>,
    known: Vec<Option<f64>>,
}

impl Rows {
    fn add(&mut self, r: usize, s: usize, w: f64) {
        if let Some(e) = self.adj[r].iter_mut().find(|e| e.0 == s) {
            e.1 += w;
        } else {
            self.adj[r].push((s, w));
        }
    }
    fn sym(&mut self, a: usize, b: usize, w: f64) {
        self.add(a, b, w);
        self.add(b, a, w);
    }
}

/// One interpolation pass: which sizes are read (fixed rows).
#[derive(Clone, Copy)]
struct Pass {
    read_quad: bool,
    read_nonquad: bool,
}

/// Run the inference. `nodes` are node positions; region indexes in
/// `IArc::cells` refer to `regions`.
///
/// Like RAS2025 there are two passes over the same rows: a quad pass that
/// reads only quad elements (quad side arcs and quad region sizes) and sets
/// blank quad arcs and quad regions, and a non-quad pass that reads only the
/// other arcs and regions and sets the rest. Rows that a pass leaves unset
/// fall back to the other pass, and, for non-quad arcs, to the largest size
/// the quad pass knows.
pub fn infer(nodes: &[Point], arcs: &[IArc], regions: &[IRegion]) -> Result<Inferred, String> {
    let n_arcs = arcs.len();
    let has_size = |r: &IRegion| r.size.is_finite() && r.size > 0.0;
    let non_empty = |c: Option<usize>| c.is_some_and(|c| regions[c].kind != CellKind::Empty);
    let any_arc = arcs
        .iter()
        .any(|a| end_sizes(a.size, length(&a.line)).is_some());
    if !any_arc && !regions.iter().any(has_size) {
        return Err("no cell sizes are set: set a cell size on at least one region or arc".into());
    }
    let quad_arc = |a: &IArc| {
        a.cells
            .iter()
            .flatten()
            .any(|&c| regions[c].kind == CellKind::Quad)
    };
    let lens: Vec<f64> = arcs.iter().map(|a| length(&a.line)).collect();
    // Quad region rows follow the arc rows: (primary, secondary) per quad.
    let mut quad_row = vec![usize::MAX; regions.len()];
    let mut n_rows = 2 * n_arcs;
    for (ci, r) in regions.iter().enumerate() {
        if r.kind == CellKind::Quad && r.sides.is_some() {
            quad_row[ci] = n_rows;
            n_rows += 2;
        }
    }
    // Row of a half-edge: the arc end at its tail node.
    let row = |(a, o): (usize, usize)| 2 * a + o;
    let flip = |(a, o): (usize, usize)| (a, 1 - o);
    let tail = |(a, o): (usize, usize)| if o == 0 { arcs[a].from } else { arcs[a].to };
    let side_len = |s: &[(usize, usize)]| s.iter().map(|&(a, _)| lens[a]).sum::<f64>();
    let mut leaving: Vec<Vec<(usize, usize)>> = vec![Vec::new(); nodes.len()];
    for (a, arc) in arcs.iter().enumerate() {
        leaving[arc.from].push((a, 0));
        leaving[arc.to].push((a, 1));
    }
    let bearing = |(a, o): (usize, usize)| {
        let l = &arcs[a].line;
        let (p, q) = if o == 0 {
            (l[0], l[1])
        } else {
            (l[l.len() - 1], l[l.len() - 2])
        };
        (q[1] - p[1]).atan2(q[0] - p[0])
    };
    for hes in &mut leaving {
        hes.sort_by(|&x, &y| bearing(x).total_cmp(&bearing(y)));
    }

    let build = |pass: Pass, size: &[ArcSize]| -> Result<Vec<f64>, String> {
        let mut rows = Rows {
            adj: vec![Vec::new(); n_rows],
            consts: vec![Vec::new(); n_rows],
            known: vec![None; n_rows],
        };
        for (i, a) in arcs.iter().enumerate() {
            let read = if quad_arc(a) {
                pass.read_quad
            } else {
                pass.read_nonquad
            };
            if read && let Some((s, e)) = end_sizes(size[i], lens[i]) {
                rows.known[2 * i] = Some(s);
                rows.known[2 * i + 1] = Some(e);
            }
            rows.sym(2 * i, 2 * i + 1, 0.2 / lens[i]);
        }
        for (ci, r) in regions.iter().enumerate() {
            if let (CellKind::Quad, Some(sides)) = (r.kind, &r.sides) {
                let q0 = quad_row[ci];
                if pass.read_quad {
                    for (k, v) in [r.size, r.secondary].into_iter().enumerate() {
                        if v.is_finite() {
                            rows.known[q0 + k] = Some(v as f64);
                        }
                    }
                }
                for j in 0..4 {
                    let side = &sides[j];
                    for k in 0..side.len().saturating_sub(1) {
                        let (a, b) = (flip(side[k]), side[k + 1]);
                        rows.sym(row(a), row(b), 0.2 / (lens[a.0] + lens[b.0]));
                    }
                    let rr = q0 + j % 2;
                    let w = 1.0 / side_len(side);
                    for &he in side {
                        rows.sym(row(he), rr, w);
                        rows.sym(row(flip(he)), rr, w);
                    }
                }
                for m in 0..4 {
                    let (Some(&last), Some(&first)) = (sides[m].last(), sides[(m + 2) % 4].first())
                    else {
                        continue;
                    };
                    let w = 1.0 / side_len(&sides[(m + 1) % 4]);
                    rows.sym(row(flip(last)), row(first), w);
                }
                // Neighboring quad regions (each pair once, from the later one).
                for n in 0..4 {
                    let mut prev = usize::MAX;
                    for &he in &sides[n] {
                        let Some(nb) = arcs[he.0].cells[1 - he.1] else {
                            continue;
                        };
                        if nb > ci || nb == prev || regions[nb].kind != CellKind::Quad {
                            continue;
                        }
                        let Some(ns) = &regions[nb].sides else {
                            continue;
                        };
                        let Some(m) = (0..4).find(|&k| ns[k].iter().any(|h| h.0 == he.0)) else {
                            continue;
                        };
                        prev = nb;
                        let pick = |s: &[(usize, usize)], first: bool| {
                            if first {
                                s.first().copied()
                            } else {
                                s.last().copied().map(flip)
                            }
                        };
                        let (Some(k5), Some(k6), Some(k7), Some(k8)) = (
                            pick(&sides[(n + 3) % 4], false),
                            pick(&sides[(n + 1) % 4], true),
                            pick(&ns[(m + 3) % 4], false),
                            pick(&ns[(m + 1) % 4], true),
                        ) else {
                            continue;
                        };
                        let d9 = lens[k5.0] + lens[k8.0];
                        let d10 = lens[k6.0] + lens[k7.0];
                        rows.sym(row(k5), row(k8), 1.0 / d10);
                        rows.sym(row(k6), row(k7), 1.0 / d9);
                        for p in 0..2 {
                            let a = side_len(&sides[p]) + side_len(&sides[2 + p]);
                            let b = side_len(&ns[p]) + side_len(&ns[2 + p]);
                            rows.sym(quad_row[ci] + p, quad_row[nb] + p, 40.0 / (a + b));
                        }
                    }
                }
            } else if pass.read_nonquad
                && matches!(r.kind, CellKind::Triangle | CellKind::Cartesian)
                && has_size(r)
            {
                let w = 0.1 / r.area.abs().sqrt();
                for &(a, _) in &r.ring {
                    rows.consts[2 * a].push((r.size as f64, w));
                    rows.consts[2 * a + 1].push((r.size as f64, w));
                }
            }
            for &f in &r.inner {
                let mut best = f64::MAX;
                let mut key = None;
                for &he in &r.ring {
                    let d = line_dist(&arcs[f].line, nodes[tail(he)]);
                    if d < best {
                        best = d;
                        key = Some(he);
                    }
                }
                let Some(key) = key else { continue };
                let d = best + 0.5 * lens[f];
                rows.add(2 * f, row(key), 0.1 / d);
                rows.add(row(key), 2 * f, 0.001 / d);
            }
        }
        for hes in &leaving {
            if hes.len() < 2 {
                continue;
            }
            for k in 0..hes.len() {
                let (h0, h1) = (hes[k], hes[(k + 1) % hes.len()]);
                let l = lens[h0.0] + lens[h1.0];
                let w = if non_empty(arcs[h0.0].cells[h0.1]) {
                    0.05
                } else {
                    0.005
                };
                rows.sym(row(h0), row(h1), w / l);
            }
        }
        solve(&rows)
    };
    let read_in = |pass: Pass, size: &[ArcSize]| -> Vec<bool> {
        let mut v = vec![false; n_rows];
        for (i, a) in arcs.iter().enumerate() {
            let read = if quad_arc(a) {
                pass.read_quad
            } else {
                pass.read_nonquad
            };
            if read && end_sizes(size[i], lens[i]).is_some() {
                v[2 * i] = true;
                v[2 * i + 1] = true;
            }
        }
        for (ci, r) in regions.iter().enumerate() {
            if quad_row[ci] != usize::MAX && pass.read_quad {
                v[quad_row[ci]] = r.size.is_finite();
                v[quad_row[ci] + 1] = r.secondary.is_finite();
            }
        }
        v
    };

    // Pass 1: quad elements.
    let size0: Vec<ArcSize> = arcs.iter().map(|a| a.size).collect();
    let qp = Pass {
        read_quad: true,
        read_nonquad: false,
    };
    let has_quads = quad_row.iter().any(|&r| r != usize::MAX);
    let (xq, kq) = if has_quads {
        (build(qp, &size0)?, read_in(qp, &size0))
    } else {
        (vec![f64::NAN; n_rows], vec![false; n_rows])
    };
    // Blank outer-boundary arcs of sized triangular/Cartesian regions take
    // the region size (RAS2025 "PushRegionsToArcs", before the second pass).
    let mut size = size0.clone();
    for r in regions {
        if !has_size(r) || !matches!(r.kind, CellKind::Triangle | CellKind::Cartesian) {
            continue;
        }
        for &(a, o) in &r.ring {
            if arcs[a].cells[1 - o].is_none() && size[a] == ArcSize::Unset {
                size[a] = ArcSize::Constant {
                    h: r.size as f64,
                    bias: 1.0,
                };
            }
        }
    }
    // Pass 2: the other elements.
    let np = Pass {
        read_quad: false,
        read_nonquad: true,
    };
    let xn = build(np, &size)?;
    let kn = read_in(np, &size);
    // Largest size the quad pass knows (0 without quads).
    let max_q = (0..n_rows)
        .filter(|&j| has_quads && xq[j].is_finite() && xq[j] > 0.0)
        .map(|j| xq[j])
        .fold(0.0f64, f64::max);
    let ok = |v: f64| v.is_finite() && v > 0.0;
    let mut out = Inferred {
        arcs: vec![None; n_arcs],
        regions: vec![None; regions.len()],
        secondary: vec![None; regions.len()],
    };
    for (i, a) in arcs.iter().enumerate() {
        if size[i] != a.size {
            out.arcs[i] = Some(size[i]);
            continue;
        }
        // Rows computed (not read) by both passes.
        if kq[2 * i] || kn[2 * i] || !(non_empty(a.cells[0]) || non_empty(a.cells[1])) {
            continue;
        }
        let is_quad = quad_arc(a);
        if !is_quad && a.cells[0] == a.cells[1] {
            continue;
        }
        let pick = |j: usize| {
            if is_quad {
                if ok(xq[j]) { xq[j] } else { xn[j] }
            } else if ok(xn[j]) {
                xn[j]
            } else {
                max_q
            }
        };
        let (s0, s1) = (pick(2 * i), pick(2 * i + 1));
        if ok(s0) && ok(s1) {
            out.arcs[i] = Some(set_sizes(s0, s1, lens[i]));
        }
    }
    for (ci, r) in regions.iter().enumerate() {
        let q0 = quad_row[ci];
        if q0 != usize::MAX {
            if !kq[q0] {
                let v = if ok(xq[q0]) { xq[q0] } else { xn[q0] };
                if ok(v) {
                    out.regions[ci] = Some(v as f32);
                }
            }
            if !kq[q0 + 1] {
                let v = if ok(xq[q0 + 1]) {
                    xq[q0 + 1]
                } else {
                    xn[q0 + 1]
                };
                if ok(v) {
                    out.secondary[ci] = Some(v as f32);
                }
            }
            continue;
        }
        if has_size(r) || matches!(r.kind, CellKind::Quad | CellKind::Empty) {
            continue;
        }
        let m = r
            .ring
            .iter()
            .map(|&he| {
                let v = xn[row(he)];
                if ok(v) { v } else { max_q }
            })
            .filter(|&v| ok(v))
            .fold(0.0f64, f64::max);
        if m > 0.0 {
            out.regions[ci] = Some(m as f32);
        }
    }
    Ok(out)
}

/// Solve the row system: known rows are fixed; unknown rows are weighted
/// means. Unknowns no known value or constant reaches stay NaN.
fn solve(rows: &Rows) -> Result<Vec<f64>, String> {
    let n = rows.known.len();
    let mut x: Vec<f64> = rows.known.iter().map(|k| k.unwrap_or(f64::NAN)).collect();
    // Reachability from known rows and constants.
    let mut reach = vec![false; n];
    let mut stack: Vec<usize> = (0..n)
        .filter(|&i| rows.known[i].is_some() || !rows.consts[i].is_empty())
        .collect();
    for &i in &stack {
        reach[i] = true;
    }
    // Unknown row i depends on its neighbors: an unknown next to a reached
    // row is reached.
    let mut rev: Vec<Vec<usize>> = vec![Vec::new(); n];
    for (i, adj) in rows.adj.iter().enumerate() {
        for &(j, _) in adj {
            rev[j].push(i);
        }
    }
    while let Some(j) = stack.pop() {
        for &i in &rev[j] {
            if !reach[i] && rows.known[i].is_none() {
                reach[i] = true;
                stack.push(i);
            }
        }
    }
    let free: Vec<usize> = (0..n)
        .filter(|&i| rows.known[i].is_none() && reach[i])
        .collect();
    if free.is_empty() {
        return Ok(x);
    }
    let mut index = vec![usize::MAX; n];
    for (k, &i) in free.iter().enumerate() {
        index[i] = k;
    }
    let m = free.len();
    // A x = b over the free unknowns.
    let mut a_rows: Vec<Vec<(usize, f64)>> = vec![Vec::new(); m];
    let mut b = vec![0.0; m];
    for (k, &i) in free.iter().enumerate() {
        let w: f64 = rows.adj[i].iter().map(|e| e.1).sum::<f64>()
            + rows.consts[i].iter().map(|c| c.1).sum::<f64>();
        if !(w > 0.0) {
            return Err("size interpolation: an arc end has no neighbors".into());
        }
        a_rows[k].push((k, 1.0));
        for &(s, c) in &rows.consts[i] {
            b[k] += c * s / w;
        }
        for &(j, wj) in &rows.adj[i] {
            if let Some(v) = rows.known[j] {
                b[k] += wj * v / w;
            } else if index[j] != usize::MAX {
                a_rows[k].push((index[j], -wj / w));
            }
        }
    }
    let sol = if m <= 1500 {
        dense_solve(&a_rows, &b)?
    } else {
        gauss_seidel(&a_rows, &b)?
    };
    for (k, &i) in free.iter().enumerate() {
        x[i] = sol[k];
    }
    Ok(x)
}

fn dense_solve(a_rows: &[Vec<(usize, f64)>], b: &[f64]) -> Result<Vec<f64>, String> {
    let m = b.len();
    let mut a = vec![0.0; m * m];
    for (k, r) in a_rows.iter().enumerate() {
        for &(j, v) in r {
            a[k * m + j] += v;
        }
    }
    let mut rhs = b.to_vec();
    for c in 0..m {
        let p = (c..m)
            .max_by(|&i, &j| a[i * m + c].abs().total_cmp(&a[j * m + c].abs()))
            .unwrap_or(c);
        if a[p * m + c].abs() < 1e-300 {
            return Err("size interpolation: singular system".into());
        }
        if p != c {
            for j in 0..m {
                a.swap(c * m + j, p * m + j);
            }
            rhs.swap(c, p);
        }
        let d = a[c * m + c];
        for i in c + 1..m {
            let f = a[i * m + c] / d;
            if f == 0.0 {
                continue;
            }
            for j in c..m {
                a[i * m + j] -= f * a[c * m + j];
            }
            rhs[i] -= f * rhs[c];
        }
    }
    let mut x = vec![0.0; m];
    for c in (0..m).rev() {
        let mut s = rhs[c];
        for j in c + 1..m {
            s -= a[c * m + j] * x[j];
        }
        x[c] = s / a[c * m + c];
    }
    Ok(x)
}

fn gauss_seidel(a_rows: &[Vec<(usize, f64)>], b: &[f64]) -> Result<Vec<f64>, String> {
    let m = b.len();
    let mut x = vec![0.0; m];
    for _ in 0..200_000 {
        let mut change = 0.0f64;
        let mut scale = 0.0f64;
        for k in 0..m {
            let mut s = b[k];
            let mut diag = 0.0;
            for &(j, v) in &a_rows[k] {
                if j == k {
                    diag += v;
                } else {
                    s -= v * x[j];
                }
            }
            let nx = s / diag;
            change = change.max((nx - x[k]).abs());
            scale = scale.max(nx.abs());
            x[k] = nx;
        }
        if change <= 1e-13 * scale.max(1e-300) {
            return Ok(x);
        }
    }
    Err("size interpolation did not converge".into())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A sized square region split by one blank arc into two halves, one at 20
    /// and one without a size: the outer arcs of the sized half take its size,
    /// the shared arc a solved size, and the blank half the largest end size
    /// of its ring.
    #[test]
    fn infers_shared_arc_and_blank_region() {
        let nodes = vec![
            [0.0, 0.0],
            [100.0, 0.0],
            [100.0, 100.0],
            [0.0, 100.0],
            [50.0, 0.0],
            [50.0, 100.0],
        ];
        let line = |a: usize, b: usize| vec![nodes[a], nodes[b]];
        // Left half (region 0) sized 20, right half (region 1) blank, sized arc 10.
        let arcs = vec![
            IArc {
                from: 0,
                to: 4,
                line: line(0, 4),
                cells: [Some(0), None],
                size: ArcSize::Unset,
            },
            IArc {
                from: 4,
                to: 1,
                line: line(4, 1),
                cells: [Some(1), None],
                size: ArcSize::Constant { h: 10.0, bias: 1.0 },
            },
            IArc {
                from: 1,
                to: 2,
                line: line(1, 2),
                cells: [Some(1), None],
                size: ArcSize::Unset,
            },
            IArc {
                from: 2,
                to: 5,
                line: line(2, 5),
                cells: [Some(1), None],
                size: ArcSize::Unset,
            },
            IArc {
                from: 5,
                to: 3,
                line: line(5, 3),
                cells: [Some(0), None],
                size: ArcSize::Unset,
            },
            IArc {
                from: 3,
                to: 0,
                line: line(3, 0),
                cells: [Some(0), None],
                size: ArcSize::Unset,
            },
            IArc {
                from: 4,
                to: 5,
                line: line(4, 5),
                cells: [Some(1), Some(0)],
                size: ArcSize::Unset,
            },
        ];
        let regions = vec![
            IRegion {
                kind: CellKind::Triangle,
                size: 20.0,
                ring: vec![(0, 0), (6, 0), (4, 0), (5, 0)],
                inner: vec![],
                area: 5000.0,
                secondary: f32::NAN,
                sides: None,
            },
            IRegion {
                kind: CellKind::Triangle,
                size: f32::NAN,
                ring: vec![(1, 0), (2, 0), (3, 0), (6, 1)],
                inner: vec![],
                area: 5000.0,
                secondary: f32::NAN,
                sides: None,
            },
        ];
        let r = infer(&nodes, &arcs, &regions).unwrap();
        assert_eq!(r.arcs[0], Some(ArcSize::Constant { h: 20.0, bias: 1.0 }));
        let ArcSize::Constant { h, .. } = r.arcs[6].unwrap() else {
            panic!()
        };
        assert!(h > 10.0 && h < 20.0, "{h}");
        let s = r.regions[1].unwrap();
        assert!((10.0..=20.0).contains(&s), "{s}");
        assert!(r.regions[0].is_none());
        assert!(infer(&nodes, &arcs[..1], &[]).is_err());
    }

    /// A lone quad region sized 20 with four blank sides: the quad pass sizes
    /// every side arc at the region size, and the region keeps its size.
    #[test]
    fn quad_pass_sizes_blank_sides() {
        let nodes = vec![[0.0, 0.0], [200.0, 0.0], [200.0, 50.0], [0.0, 50.0]];
        let arc = |f: usize, t: usize| IArc {
            from: f,
            to: t,
            line: vec![nodes[f], nodes[t]],
            cells: [Some(0), None],
            size: ArcSize::Unset,
        };
        let arcs = vec![arc(0, 1), arc(1, 2), arc(2, 3), arc(3, 0)];
        let ring = vec![(0, 0), (1, 0), (2, 0), (3, 0)];
        let regions = vec![IRegion {
            kind: CellKind::Quad,
            size: 20.0,
            ring: ring.clone(),
            inner: vec![],
            area: 10_000.0,
            secondary: 20.0,
            sides: Some([vec![ring[0]], vec![ring[1]], vec![ring[2]], vec![ring[3]]]),
        }];
        let r = infer(&nodes, &arcs, &regions).unwrap();
        for a in 0..4 {
            let Some(ArcSize::Constant { h, bias }) = r.arcs[a] else {
                panic!("arc {a}: {:?}", r.arcs[a]);
            };
            assert!(
                (h - 20.0).abs() < 1e-9 && bias == 1.0,
                "arc {a}: {h} {bias}"
            );
        }
        assert!(r.regions[0].is_none());
        // Without the region size, nothing reaches the blank sides.
        let mut blank = regions.clone();
        blank[0].size = f32::NAN;
        blank[0].secondary = f32::NAN;
        assert!(infer(&nodes, &arcs, &blank).is_err());
    }

    #[test]
    fn set_sizes_matches_ras2025() {
        assert_eq!(
            set_sizes(10.0, 10.005, 100.0),
            ArcSize::Constant { h: 10.0, bias: 1.0 }
        );
        assert_eq!(
            set_sizes(99.5, 10.0, 100.0),
            ArcSize::Constant {
                h: 100.0,
                bias: 1.0
            }
        );
        let ArcSize::Constant { h, bias } = set_sizes(10.0, 20.0, 300.0) else {
            panic!()
        };
        assert_eq!(bias, 2.0);
        // The size line of the result starts at about 10 and ends at about 20.
        let (s, e) = end_sizes(ArcSize::Constant { h, bias }, 300.0).unwrap();
        assert!((s - 10.0).abs() < 0.5 && (e - 20.0).abs() < 1.0, "{s} {e}");
    }
}
