//! Arc discretization: arc polyline + controls -> facepoints along the arc.
//!
//! Each arc is discretized once and shared by the regions on both sides, so the
//! faces along an arc are identical from either side (the face-centric
//! property). Facepoints lie on the arc polyline. With `follow_exactly` (the
//! RAS2025 default "Follow arc exactly") the polyline vertices between two
//! consecutive facepoints become that face's intermediate points, so the face
//! follows the arc as a polyline (a multipoint face, written to HEC-RAS 7.x
//! `Faces Perimeter Values`); otherwise faces are the chords.

use super::FcError;
use super::arrangement::ArcGeom;
use crate::geom::{self, Point};

pub const DEFAULT_CORNER_ANGLE_DEG: f64 = 15.0;

#[derive(Debug, Clone, PartialEq)]
pub struct ArcControls {
    pub spacing: f64,
    /// Exact face count; corners are then snapped, never inserted.
    pub count: Option<u32>,
    pub bias: f64,
    pub corner_angle_deg: f64,
    /// Keep the arc vertices between facepoints as face intermediate points.
    pub follow_exactly: bool,
    /// RAS2025 per-arc options (straight-line distance, magnetism, area weight).
    pub line: LineOpts,
    /// RAS2025 rules: no corner retention (`corner_angle_deg` ignored).
    pub ras_rules: bool,
}

/// Facepoints along one arc, and per face (between facepoints `k` and `k + 1`)
/// the arc vertices strictly between them, in arc order.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Discretization {
    pub points: Vec<Point>,
    pub interior: Vec<Vec<Point>>,
}

/// Number of faces implied by spacing (before corner insertion).
pub fn base_count(length: f64, c: &ArcControls, closed: bool) -> usize {
    let n = match c.count {
        Some(n) => n as usize,
        None => {
            let raw = length / c.spacing;
            if raw.is_finite() {
                raw.round().max(1.0).min(usize::MAX as f64 / 4.0) as usize
            } else {
                usize::MAX / 4
            }
        }
    };
    if closed { n.max(3) } else { n.max(1) }
}

pub(crate) fn cumulative(points: &[Point]) -> Vec<f64> {
    let mut s = Vec::with_capacity(points.len());
    s.push(0.0);
    for w in points.windows(2) {
        let last = *s.last().unwrap_or(&0.0);
        s.push(last + ras_dist(w[0], w[1]));
    }
    s
}

fn turning_deg(a: Point, b: Point, c: Point) -> f64 {
    let (ux, uy) = (b[0] - a[0], b[1] - a[1]);
    let (vx, vy) = (c[0] - b[0], c[1] - b[1]);
    let cross = ux * vy - uy * vx;
    let dot = ux * vx + uy * vy;
    cross.abs().atan2(dot).to_degrees()
}

/// Discretize one arc. `limit` bounds the number of faces produced.
///
/// Arcs without retained corners use RAS2025's own arithmetic (v4, bit-exact
/// on every constant and count arc of the reference set): a constant-size arc
/// is marched from its start node ([`march`]), a count arc places facepoint
/// `k` at arc length `f_k * L` ([`count_fractions`], [`point_at_distance`]).
pub fn discretize(arc: &ArcGeom, c: &ArcControls, limit: usize) -> Result<Discretization, FcError> {
    let pts = &arc.points;
    let s = cumulative(pts);
    let total = *s.last().unwrap_or(&0.0);
    if !(total.is_finite() && total > 0.0) {
        return Err(FcError::DegenerateArc {
            arc: arc.id,
            detail: "zero or non-finite length".into(),
        });
    }
    let n = base_count(total, c, arc.is_closed());
    if n > limit {
        return Err(FcError::Budget {
            what: "arc faces",
            limit,
        });
    }
    let has_corners = !c.ras_rules
        && (1..pts.len() - 1)
            .any(|i| turning_deg(pts[i - 1], pts[i], pts[i + 1]) > c.corner_angle_deg);
    if !has_corners {
        let (start, r) = start_rate(
            total,
            c.count.is_none().then_some(c.spacing),
            c.count.map(|n| n as usize),
            c.bias,
        );
        let (mut points, pos) = if let Some(count) = c.count {
            let faces = (count as usize).max(if arc.is_closed() { 3 } else { 1 });
            let fr = count_fractions(faces, c.bias);
            let points: Vec<Point> = fr
                .iter()
                .enumerate()
                .map(|(k, &f)| match k {
                    0 => pts[0],
                    _ if k == faces => pts[pts.len() - 1],
                    _ => point_at_distance(pts, &s, f * total),
                })
                .collect();
            (points, fr.iter().map(|f| f * total).collect::<Vec<f64>>())
        } else {
            // RAS2025: a biased constant arc grows linearly from its start.
            let h = |x: f64| start + (r - 1.0) * x;
            ras_line(pts, &h, c.line, arc.is_closed(), c.bias, limit)?
        };
        if c.line.area_weight > 0.0 {
            optimize_boundary(
                pts,
                &mut points,
                &|_, x| start + (r - 1.0) * x,
                c.line.area_weight,
            );
            return with_points_moved(arc, &s, points, c.follow_exactly);
        }
        return with_points(arc, &s, points, pos, c.follow_exactly);
    }
    // Geometric progression: last/first = bias.
    let r = if n > 1 {
        c.bias.powf(1.0 / (n as f64 - 1.0))
    } else {
        1.0
    };
    let mut w = Vec::with_capacity(n);
    let mut acc = 1.0;
    for _ in 0..n {
        w.push(acc);
        acc *= r;
    }
    let wsum: f64 = w.iter().sum();
    let mut pos = Vec::with_capacity(n + 1);
    let mut run = 0.0;
    pos.push(0.0);
    for wk in &w[..n - 1] {
        run += wk;
        pos.push(total * run / wsum);
    }
    pos.push(total);
    // Positions that must coincide with a polyline vertex.
    let mut pinned: Vec<Option<usize>> = vec![None; pos.len()];
    pinned[0] = Some(0);
    pinned[n] = Some(pts.len() - 1);

    // Corner retention.
    let corners: Vec<usize> = (1..pts.len() - 1)
        .filter(|&i| turning_deg(pts[i - 1], pts[i], pts[i + 1]) > c.corner_angle_deg)
        .collect();
    for vi in corners {
        let sc = s[vi];
        // Nearest free position.
        let mut best: Option<usize> = None;
        for k in 1..pos.len() - 1 {
            if pinned[k].is_none() && best.is_none_or(|b| (pos[k] - sc).abs() < (pos[b] - sc).abs())
            {
                best = Some(k);
            }
        }
        let step = |k: usize| (pos[k + 1] - pos[k - 1]) * 0.25;
        let snap = best.filter(|&k| (pos[k] - sc).abs() <= step(k) || c.count.is_some());
        match snap {
            Some(k) if pos[k - 1] < sc && sc < pos[k + 1] => {
                pos[k] = sc;
                pinned[k] = Some(vi);
            }
            _ if c.count.is_none() => {
                let k = pos.partition_point(|&p| p < sc);
                if pos.get(k) != Some(&sc) {
                    pos.insert(k, sc);
                    pinned.insert(k, Some(vi));
                }
            }
            _ => {}
        }
    }
    if pos.len() - 1 > limit {
        return Err(FcError::Budget {
            what: "arc faces",
            limit,
        });
    }
    finish(arc, &s, &pos, &pinned, c.follow_exactly, None)
}

/// Euclidean distance evaluated as RAS2025 does, `sqrt(dx * dx + dy * dy)`
/// (not `hypot`, which rounds differently in the last place).
pub fn ras_dist(a: Point, b: Point) -> f64 {
    let dx = a[0] - b[0];
    let dy = a[1] - b[1];
    (dx * dx + dy * dy).sqrt()
}

/// Arc-length fractions of the facepoints of a count arc (RAS2025 rule):
/// `k / n` without bias, else a geometric progression with
/// `r = bias^(1 / (n - 1))` and `f_k = c (1 - r^k) / (1 - r)`,
/// `c = (1 - r) / (1 - r^n)`, so last / first face = bias.
pub fn count_fractions(n: usize, bias: f64) -> Vec<f64> {
    let nf = n as f64;
    let mut out = Vec::with_capacity(n + 1);
    out.push(0.0);
    if bias == 1.0 || n == 1 {
        out.extend((1..n).map(|k| k as f64 / nf));
    } else {
        let r = bias.powf(1.0 / (nf - 1.0));
        let c = (1.0 - r) / (1.0 - r.powf(nf));
        out.extend((1..n).map(|k| c * (1.0 - r.powf(k as f64)) / (1.0 - r)));
    }
    out.push(1.0);
    out
}

/// Point at arc length `dist` along `pts` (`s` = cumulative vertex lengths),
/// with RAS2025's arithmetic: the segment containing `dist`, then
/// `a + t (b - a)` with `t = (dist - s_a) / len`.
pub fn point_at_distance(pts: &[Point], s: &[f64], dist: f64) -> Point {
    let mut acc = 0.0;
    for (k, w) in pts.windows(2).enumerate() {
        let len = ras_dist(w[0], w[1]);
        if dist == acc {
            return w[0];
        }
        if dist < acc + len {
            let t = (dist - acc) / len;
            return [
                w[0][0] + t * (w[1][0] - w[0][0]),
                w[0][1] + t * (w[1][1] - w[0][1]),
            ];
        }
        acc += len;
        debug_assert!(k + 1 < s.len());
    }
    pts[pts.len() - 1]
}

/// RAS2025's arc march with its default-off options (v4 rule): see
/// [`ras_line`] with `straight: false` and no magnetism.
pub fn march(
    pts: &[Point],
    h: impl Fn(f64) -> f64,
    closed: bool,
    max_faces: usize,
) -> Result<(Vec<Point>, Vec<f64>), FcError> {
    ras_line(pts, &h, LineOpts::default(), closed, 1.0, max_faces)
}

/// RAS2025 per-arc discretization options ("Distance Straight Line",
/// "Discretize Magnetism", "Area Weight").
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct LineOpts {
    pub straight: bool,
    pub magnetism: f64,
    pub area_weight: f64,
}

/// RAS2025's arc march (exact arithmetic; spec from v5). From the start node,
/// at each facepoint `o` the distance already covered is recomputed as
/// `along = S_{i-1} - |o - P_i|` (`P_i` the next polyline vertex, `S_{i-1}`
/// the cumulative length at its end), the remaining length `rem = L - along`
/// is split into `n = round_half_even(rem / h(along))` parts and one step
/// `d = rem / n` is taken; the march ends when `n <= 1`.
///
/// - Arc-length steps (`straight: false`): the next facepoint is at arc
///   length `along + d`, `P_{j-1} (1 - t) + P_j t` on its segment.
/// - Straight-line steps (`straight: true`): vertices closer to `o` than `d`
///   are passed; if none is passed, `t` advances by `d / |P_i - P_{i-1}|`
///   from the current fraction, else `t = (d - |P_{i-1} - o|) / (|P_i - o| -
///   |P_{i-1} - o|)`; the march ends when the last vertex is passed.
/// - Magnetism `m > 0`: with `x = |ln(|o - p| / d)|` for the new point `p`,
///   the candidate is the best of the passed vertex `P_{i-1}` and `P_i` (when
///   a vertex was passed) or the point that splits the rest of the segment
///   into whole steps (when none was), with cost `c = |ln(len / d)|`; `p`
///   snaps to it when `2 c^2 < 2 x^2 + m`.
///
/// Fewer than two facepoints (four on a closed arc) become a count
/// discretization with `bias`. Returns the points and their arc lengths.
pub fn ras_line(
    pts: &[Point],
    h: &dyn Fn(f64) -> f64,
    opts: LineOpts,
    closed: bool,
    bias: f64,
    max_faces: usize,
) -> Result<(Vec<Point>, Vec<f64>), FcError> {
    let n_pts = pts.len();
    let nseg = n_pts - 1;
    // Cumulative length at the end of each segment.
    let mut seg = Vec::with_capacity(nseg);
    let mut acc = 0.0;
    for w in pts.windows(2) {
        acc += ras_dist(w[0], w[1]);
        seg.push(acc);
    }
    let total = acc;
    let lerp =
        |a: Point, b: Point, t: f64| [a[0] * (1.0 - t) + b[0] * t, a[1] * (1.0 - t) + b[1] * t];
    let mut out = vec![pts[0]];
    // Fractional vertex index of each facepoint.
    let mut idx = vec![0.0f64];
    // Arc length of a facepoint when the march computed it directly.
    let mut given = vec![0.0f64];
    let mut i = 1usize;
    loop {
        let o = out[out.len() - 1];
        let last = idx[idx.len() - 1];
        let along = seg[i - 1] - ras_dist(o, pts[i]);
        let rem = total - along;
        let n = (rem / h(along)).round_ties_even();
        if n.is_nan() || n <= 1.0 {
            out.push(pts[nseg]);
            idx.push(nseg as f64);
            given.push(total);
            break;
        }
        let d = rem / n;
        let t;
        let mut arc_pos = f64::NAN;
        if opts.straight {
            let mut stayed = true;
            while i < n_pts && ras_dist(o, pts[i]) < d {
                i += 1;
                stayed = false;
            }
            if i == n_pts {
                out.push(pts[nseg]);
                idx.push(nseg as f64);
                given.push(total);
                break;
            }
            t = if stayed {
                last % 1.0 + d / ras_dist(pts[i], pts[i - 1])
            } else {
                let d0 = ras_dist(pts[i - 1], o);
                let d1 = ras_dist(pts[i], o);
                (d - d0) / (d1 - d0)
            };
        } else {
            let target = along + d;
            while i < nseg && seg[i - 1] < target {
                i += 1;
            }
            t = if i == 1 {
                target / seg[0]
            } else {
                (target - seg[i - 2]) / (seg[i - 1] - seg[i - 2])
            };
            arc_pos = target;
        }
        let mut p = lerp(pts[i - 1], pts[i], t);
        let mut pi = (i - 1) as f64 + t;
        if opts.magnetism > 0.0 {
            let x = (ras_dist(o, p) / d).ln().abs();
            let mut best = f64::MAX;
            let mut cand = [0.0, 0.0];
            let mut cand_i = -1.0;
            let to_next = ras_dist(o, pts[i]);
            if last < (i - 1) as f64 {
                let c0 = (ras_dist(o, pts[i - 1]) / d).ln().abs();
                if c0 < best {
                    best = c0;
                    cand = pts[i - 1];
                    cand_i = (i - 1) as f64;
                }
                let c1 = (to_next / d).ln().abs();
                if c1 < best {
                    best = c1;
                    cand = pts[i];
                    cand_i = i as f64;
                }
            } else {
                let m = (to_next / d).round_ties_even().max(1.0);
                let step = to_next / m;
                let c = (step / d).ln().abs();
                if c < best {
                    best = c;
                    if m == 1.0 {
                        cand = pts[i];
                        cand_i = i as f64;
                    } else {
                        let mut sl = seg[i - 1];
                        if i > 1 {
                            sl -= seg[i - 2];
                        }
                        let tt = last % 1.0 + step / sl;
                        cand = [
                            (1.0 - tt) * pts[i - 1][0] + tt * pts[i][0],
                            (1.0 - tt) * pts[i - 1][1] + tt * pts[i][1],
                        ];
                        cand_i = (i - 1) as f64 + tt;
                    }
                }
            }
            if 2.0 * best.powi(2) < 2.0 * x.powi(2) + opts.magnetism {
                p = cand;
                pi = cand_i;
                i = 1 + cand_i as usize;
                arc_pos = f64::NAN;
            }
        }
        out.push(p);
        idx.push(pi);
        given.push(arc_pos);
        if out.len() > max_faces + 1 {
            return Err(FcError::Budget {
                what: "arc faces",
                limit: max_faces,
            });
        }
        if pi >= nseg as f64 {
            break;
        }
    }
    let min_pts = if closed { 4 } else { 2 };
    if out.len() < min_pts {
        let s = cumulative(pts);
        let faces = min_pts - 1;
        let fr = count_fractions(faces, bias);
        let points = fr
            .iter()
            .enumerate()
            .map(|(k, &f)| match k {
                0 => pts[0],
                _ if k == faces => pts[nseg],
                _ => point_at_distance(pts, &s, f * total),
            })
            .collect();
        return Ok((points, fr.iter().map(|f| f * total).collect()));
    }
    // Arc length of each facepoint from its fractional vertex index.
    let pos = idx
        .iter()
        .zip(&given)
        .map(|(&x, &g)| {
            if !g.is_nan() {
                return g;
            }
            let k = (x.floor() as usize).min(nseg);
            let base = if k == 0 { 0.0 } else { seg[k - 1] };
            if k == nseg {
                total
            } else {
                base + (x - k as f64) * (seg[k] - base)
            }
        })
        .collect();
    Ok((out, pos))
}

/// A point on a polyline: segment index, fraction and coordinates.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Pop {
    seg: usize,
    t: f64,
    p: Point,
}

/// RAS2025 "PointAtDistanceFast": `cum` holds the cumulative length at the
/// end of each segment.
fn pop_at(pts: &[Point], cum: &[f64], dist: f64) -> Option<Pop> {
    if dist.is_nan() || dist < 0.0 {
        return None;
    }
    let nseg = cum.len();
    match cum.binary_search_by(|v| v.total_cmp(&dist)) {
        Ok(k) => Some(if k + 1 < nseg {
            Pop {
                seg: k + 1,
                t: 0.0,
                p: pts[k + 1],
            }
        } else {
            Pop {
                seg: nseg - 1,
                t: 1.0,
                p: pts[nseg],
            }
        }),
        Err(k) => {
            if dist == 0.0 {
                return Some(Pop {
                    seg: 0,
                    t: 0.0,
                    p: pts[0],
                });
            }
            if k >= nseg {
                return None;
            }
            let hi = cum[k];
            let lo = if k == 0 { 0.0 } else { cum[k - 1] };
            let t = (dist - lo) / (hi - lo);
            let (a, b) = (pts[k], pts[k + 1]);
            Some(Pop {
                seg: k,
                t,
                p: [a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])],
            })
        }
    }
}

/// RAS2025 "nearest point on the polyline" (first segment with the smallest squared
/// distance, then the clamped projection).
fn nearest_pop(pts: &[Point], q: Point) -> Pop {
    let mut best = f64::MAX;
    let mut si = 0usize;
    for (k, w) in pts.windows(2).enumerate() {
        let (a, b) = (w[0], w[1]);
        let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
        let l2 = dx * dx + dy * dy;
        let (px, py) = (q[0] - a[0], q[1] - a[1]);
        let d2 = if l2 == 0.0 {
            px * px + py * py
        } else {
            let dot = dx * px + dy * py;
            let u = dot / l2;
            if u <= 0.0 {
                px * px + py * py
            } else if u >= 1.0 {
                let (ex, ey) = (b[0] - q[0], b[1] - q[1]);
                ex * ex + ey * ey
            } else {
                (px * px + py * py - u * dot).max(0.0)
            }
        };
        if d2 < best {
            best = d2;
            si = k;
        }
    }
    let (a, b) = (pts[si], pts[si + 1]);
    let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
    let l2 = dx * dx + dy * dy;
    if l2 == 0.0 {
        return Pop {
            seg: si,
            t: 0.0,
            p: a,
        };
    }
    let t = (dx * (q[0] - a[0]) + dy * (q[1] - a[1])) / l2;
    if t <= 0.0 {
        Pop {
            seg: si,
            t: 0.0,
            p: a,
        }
    } else if t >= 1.0 {
        Pop {
            seg: si,
            t: 1.0,
            p: b,
        }
    } else {
        Pop {
            seg: si,
            t,
            p: [a[0] + t * dx, a[1] + t * dy],
        }
    }
}

fn pop_along(pts: &[Point], cum: &[f64], q: &Pop) -> f64 {
    let base = if q.seg > 0 { cum[q.seg - 1] } else { 0.0 };
    base + ras_dist(pts[q.seg], pts[q.seg + 1]) * q.t
}

/// Absolute area enclosed by the polyline between two points and its chord.
fn subsection_area(pts: &[Point], a: &Pop, b: &Pop) -> f64 {
    let mut ring: Vec<Point> = Vec::new();
    if a.t < 1.0 {
        ring.push(a.p);
    }
    for v in pts.iter().take(b.seg + 1).skip(a.seg + 1) {
        ring.push(*v);
    }
    if b.t > 0.0 {
        ring.push(b.p);
    }
    let n = ring.len();
    let mut s = 0.0;
    for k in 0..n {
        let (p, q) = (ring[k], ring[(k + 1) % n]);
        s += (p[1] + q[1]) * (q[0] - p[0]);
    }
    (s * 0.5).abs()
}

/// RAS2025's bracketing golden-section minimizer,
/// with an absolute x tolerance. Returns `(x_opt, f_opt, moved)`.
fn minimize_1d(
    loss: &mut dyn FnMut(f64) -> f64,
    x0: f64,
    lo: f64,
    hi: f64,
    abs_tol: f64,
) -> (f64, f64, bool) {
    let f_tol = 1e-10;
    let mut x_tol = hi - lo;
    if abs_tol > 0.0 {
        x_tol = x_tol.min(abs_tol);
    }
    let mut step = 0.01 * (hi - lo);
    let f0 = loss(x0);
    let (mut xc, mut fc) = (x0, f0);
    let (mut xl, mut xh) = (xc, xc);
    let (mut fl, mut fh) = (fc, fc);
    let mut moved_low = false;
    if xl != lo {
        loop {
            xl = lo.max(xc - step);
            fl = loss(xl);
            if fl >= fc {
                break;
            }
            xh = xc;
            fh = fc;
            moved_low = true;
            xc = xl;
            fc = fl;
            if xl == lo {
                break;
            }
            step *= 2.0;
        }
    }
    if xh < x0 && f0 - fh <= f_tol {
        xh = x0;
        fh = f0;
    }
    if !moved_low && xh != hi {
        loop {
            xh = hi.min(xc + step);
            fh = loss(xh);
            if fh >= fc {
                break;
            }
            xl = xc;
            fl = fc;
            xc = xh;
            fc = fh;
            if xh == hi {
                break;
            }
            step *= 2.0;
        }
        if xl > x0 && f0 - fl <= f_tol {
            xl = x0;
            fl = f0;
        }
    }
    let mut w = xh - xl;
    let mut fmin = fl.min(fh);
    let (mut x1, mut x2, mut f1, mut f2);
    if w > x_tol {
        let g = (5.0f64.sqrt() - 1.0) / 2.0;
        let gc = (3.0 - 5.0f64.sqrt()) / 2.0;
        let iters = ((x_tol / w).ln() / g.ln()).ceil() as i64;
        x1 = xl + gc * w;
        x2 = xl + g * w;
        f1 = loss(x1);
        f2 = loss(x2);
        let mut x_stop = true;
        for _ in 0..(iters - 1).max(0) {
            let fmax = fl.max(f1).max(f2.max(fh));
            fmin = fl.min(f1).min(f2.min(fh));
            if fmax - fmin <= f_tol {
                x_stop = false;
                break;
            }
            let mut dir = f1 - f2;
            if f0 - f1.min(f2) <= f_tol {
                if x0 < x1 {
                    dir = -1.0;
                } else if x0 > x2 {
                    dir = 1.0;
                }
            }
            if dir < 0.0 {
                xh = x2;
                fh = f2;
                x2 = x1;
                f2 = f1;
                w *= g;
                x1 = xl + gc * w;
                f1 = loss(x1);
            } else {
                xl = x1;
                x1 = x2;
                fl = f1;
                f1 = f2;
                w *= g;
                x2 = xl + g * w;
                f2 = loss(x2);
            }
        }
        if x_stop && f0 - fmin > f_tol {
            let dd = f1 - f2;
            if dd < -f_tol {
                xh = x2;
                fh = f2;
            } else if dd > f_tol {
                xl = x1;
                fl = f1;
            }
        }
    } else {
        x1 = xl;
        f1 = fl;
        x2 = xh;
        f2 = fh;
    }
    let (x, f) = if f0 - fmin < f_tol {
        (x0, f0)
    } else if xl == lo {
        (xl, fl)
    } else if xh == hi {
        (xh, fh)
    } else if f1 < f2 {
        (x1, f1)
    } else {
        (x2, f2)
    };
    (x, f, x != x0)
}

/// RAS2025 "OptimizeBoundary" for arcs with an area weight: up to 25
/// Gauss-Seidel passes slide each interior facepoint along the arc, between
/// 10% of the way to its neighbors, minimizing
/// `(|ln(a / h)| + |ln(b / h)|)^2 + w ((A_a + A_b) / (a + b)^2)^2` (`a`, `b`
/// the distances to the neighbors, `A` the areas between the face chords and
/// the arc, `h` the local size `h(point, arc length)`), then snapping to a
/// segment end when that is strictly better.
pub fn optimize_boundary(
    pts: &[Point],
    points: &mut [Point],
    h: &dyn Fn(Point, f64) -> f64,
    area_weight: f64,
) {
    if pts.len() <= 2 || points.len() < 3 {
        return;
    }
    let mut cum = Vec::with_capacity(pts.len() - 1);
    let mut acc = 0.0;
    for w in pts.windows(2) {
        acc += ras_dist(w[0], w[1]);
        cum.push(acc);
    }
    let n = points.len();
    let mut pops: Vec<Pop> = points.iter().map(|&p| nearest_pop(pts, p)).collect();
    if pts[0] == pts[pts.len() - 1] {
        pops[n - 1] = Pop {
            seg: pts.len() - 2,
            t: 1.0,
            p: pts[pts.len() - 1],
        };
    }
    let slide_buffer = 0.1;
    for pass in 0..25 {
        let mut changed = 0;
        for j in 1..n - 1 {
            let d0 = pop_along(pts, &cum, &pops[j]);
            let size = h(pops[j].p, d0);
            let lo = slide_buffer * d0 + (1.0 - slide_buffer) * pop_along(pts, &cum, &pops[j - 1]);
            let hi = slide_buffer * d0 + (1.0 - slide_buffer) * pop_along(pts, &cum, &pops[j + 1]);
            let (prev, next) = (pops[j - 1], pops[j + 1]);
            let mut loss = |dist: f64| -> f64 {
                let Some(q) = pop_at(pts, &cum, dist) else {
                    return f64::NAN;
                };
                let a = ras_dist(prev.p, q.p);
                let b = ras_dist(next.p, q.p);
                let x = (a / size).ln().abs() + (b / size).ln().abs();
                let mut t = 0.0;
                if area_weight > 0.0 {
                    let s = a + b;
                    t = (subsection_area(pts, &prev, &q) + subsection_area(pts, &q, &next))
                        / (s * s);
                    t = t.powi(2);
                }
                x.powi(2) + area_weight * t
            };
            let (x_opt, f_opt, moved) = minimize_1d(&mut loss, d0, lo, hi, 0.01 * size);
            if !moved && pass != 0 {
                continue;
            }
            let Some(mut v) = pop_at(pts, &cum, x_opt) else {
                continue;
            };
            let s_end = cum[v.seg];
            let s_start = s_end - ras_dist(pts[v.seg], pts[v.seg + 1]);
            let l_start = if s_start >= lo {
                loss(s_start)
            } else {
                f_opt + 1e6
            };
            let l_end = if s_end <= hi {
                loss(s_end)
            } else {
                f_opt + 1e6
            };
            if l_start < l_end {
                if l_start < f_opt
                    && let Some(q) = pop_at(pts, &cum, s_start)
                {
                    v = q;
                }
            } else if l_end < f_opt
                && let Some(q) = pop_at(pts, &cum, s_end)
            {
                v = q;
            }
            if pops[j].p != v.p {
                pops[j] = v;
                changed += 1;
            }
        }
        if changed == 0 {
            break;
        }
    }
    for (p, q) in points.iter_mut().zip(&pops) {
        *p = q.p;
    }
}

/// `(start size, r)` of a constant-size or count arc (RAS2025
/// "StartEndSize"): sizes grow linearly with arc length, `h(s) = start +
/// (r - 1) s`; `points` is the fractional point count (`1 + L / h` for a
/// constant arc, faces + 1 for a count arc).
pub fn start_rate(length: f64, h: Option<f64>, count: Option<usize>, bias: f64) -> (f64, f64) {
    let npts = match (h, count) {
        (Some(h), _) => {
            if bias == 1.0 {
                return (h, 1.0);
            }
            1.0 + length / h
        }
        (None, Some(n)) => {
            if bias == 1.0 {
                return (length / n as f64, 1.0);
            }
            (n + 1) as f64
        }
        (None, None) => return (f64::NAN, 1.0),
    };
    if npts <= 2.05 {
        return (length, 1.0);
    }
    let r = bias.powf(1.0 / (npts - 2.0));
    let start = length * (1.0 - r) / (1.0 - r.powf(npts - 1.0));
    (start, r)
}

/// A discretization from computed facepoints and their arc-length positions.
pub fn with_points(
    arc: &ArcGeom,
    s: &[f64],
    points: Vec<Point>,
    pos: Vec<f64>,
    follow_exactly: bool,
) -> Result<Discretization, FcError> {
    let n = pos.len();
    let mut pinned: Vec<Option<usize>> = vec![None; n];
    pinned[0] = Some(0);
    pinned[n - 1] = Some(arc.points.len() - 1);
    finish(arc, s, &pos, &pinned, follow_exactly, Some(points))
}

/// A discretization from facepoints on the arc whose arc-length positions
/// are recomputed by projection (after [`optimize_boundary`]).
pub fn with_points_moved(
    arc: &ArcGeom,
    s: &[f64],
    points: Vec<Point>,
    follow_exactly: bool,
) -> Result<Discretization, FcError> {
    let pts = &arc.points;
    let cum: Vec<f64> = s[1..].to_vec();
    let n = points.len();
    let pos: Vec<f64> = points
        .iter()
        .enumerate()
        .map(|(k, &p)| {
            if k == 0 {
                0.0
            } else if k == n - 1 {
                s[s.len() - 1]
            } else {
                pop_along(pts, &cum, &nearest_pop(pts, p))
            }
        })
        .collect();
    with_points(arc, s, points, pos, follow_exactly)
}

/// Facepoint fractions (0..=1) of an arc of `length` marched from its start
/// with the size function `h(s)` (observed RAS2025 rule for arcs whose size is
/// inherited, reproduced exactly on the reference set): at each facepoint the
/// remaining length `r` is split into `n = round_half_even(r / h(s))` (at least
/// one) equal parts and one step `r / n` is taken; the march ends when `n` is 1.
/// `min_faces` raises the result to that many equal faces when the march gives
/// fewer.
pub fn march_fractions(
    length: f64,
    h: impl Fn(f64) -> f64,
    min_faces: usize,
    max_faces: usize,
) -> Result<Vec<f64>, FcError> {
    let mut out = vec![0.0];
    let mut s = 0.0;
    loop {
        let rem = length - s;
        let hv = h(s).max(1e-12 * length);
        let n = (rem / hv).round_ties_even().max(1.0);
        if n <= 1.0 || rem <= 1e-12 * length {
            break;
        }
        s += rem / n;
        out.push(s / length);
        if out.len() > max_faces {
            return Err(FcError::Budget {
                what: "arc faces",
                limit: max_faces,
            });
        }
    }
    out.push(1.0);
    if out.len() - 1 < min_faces {
        out = (0..=min_faces)
            .map(|k| k as f64 / min_faces as f64)
            .collect();
    }
    Ok(out)
}

/// Point at arc length `s` along `points`.
pub fn point_at(points: &[Point], s: f64) -> Point {
    let mut acc = 0.0;
    for w in points.windows(2) {
        let l = geom::distance(w[0], w[1]);
        if acc + l >= s && l > 0.0 {
            let t = ((s - acc) / l).clamp(0.0, 1.0);
            return [
                w[0][0] + t * (w[1][0] - w[0][0]),
                w[0][1] + t * (w[1][1] - w[0][1]),
            ];
        }
        acc += l;
    }
    points[points.len() - 1]
}

/// Discretize an arc at given arc-length fractions (strictly increasing, from
/// 0 to 1); used where a quad region places the facepoints of its bank arcs.
pub fn discretize_at(
    arc: &ArcGeom,
    fractions: &[f64],
    follow_exactly: bool,
) -> Result<Discretization, FcError> {
    let pts = &arc.points;
    let s = cumulative(pts);
    let total = *s.last().unwrap_or(&0.0);
    let n = fractions.len();
    if n < 2 || !(total.is_finite() && total > 0.0) || fractions.windows(2).any(|w| w[1] <= w[0]) {
        return Err(FcError::DegenerateArc {
            arc: arc.id,
            detail: "invalid facepoint positions".into(),
        });
    }
    let mut pos: Vec<f64> = fractions.iter().map(|f| f * total).collect();
    pos[0] = 0.0;
    pos[n - 1] = total;
    let mut pinned: Vec<Option<usize>> = vec![None; n];
    pinned[0] = Some(0);
    pinned[n - 1] = Some(pts.len() - 1);
    finish(arc, &s, &pos, &pinned, follow_exactly, None)
}

/// Map arc-length positions to facepoints and collect face intermediate points.
fn finish(
    arc: &ArcGeom,
    s: &[f64],
    pos: &[f64],
    pinned: &[Option<usize>],
    follow_exactly: bool,
    given: Option<Vec<Point>>,
) -> Result<Discretization, FcError> {
    let pts = &arc.points;
    // Map arc-length positions to points.
    let mut out = Vec::with_capacity(pos.len());
    let mut seg = 0usize;
    for (k, &p) in pos.iter().enumerate() {
        if let Some(g) = &given {
            out.push(g[k]);
            continue;
        }
        if let Some(vi) = pinned[k] {
            out.push(pts[vi]);
            continue;
        }
        while seg + 1 < s.len() - 1 && s[seg + 1] < p {
            seg += 1;
        }
        let len = s[seg + 1] - s[seg];
        let t = if len > 0.0 { (p - s[seg]) / len } else { 0.0 };
        let (a, b) = (pts[seg], pts[seg + 1]);
        out.push([a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])]);
    }
    for (k, wnd) in out.windows(2).enumerate() {
        if wnd[0] == wnd[1] {
            return Err(FcError::DegenerateArc {
                arc: arc.id,
                detail: format!("discretized facepoints {k} and {} coincide", k + 1),
            });
        }
    }
    let mut interior: Vec<Vec<Point>> = vec![Vec::new(); out.len() - 1];
    if follow_exactly {
        let mut is_pinned = vec![false; pts.len()];
        for vi in pinned.iter().flatten() {
            is_pinned[*vi] = true;
        }
        let mut k = 0usize;
        for vi in 1..pts.len() - 1 {
            if is_pinned[vi] {
                continue;
            }
            while k + 1 < pos.len() - 1 && pos[k + 1] <= s[vi] {
                k += 1;
            }
            if pos[k] < s[vi] && s[vi] < pos[k + 1] && pts[vi] != out[k] && pts[vi] != out[k + 1] {
                interior[k].push(pts[vi]);
            }
        }
    }
    Ok(Discretization {
        points: out,
        interior,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ctl(spacing: f64) -> ArcControls {
        ArcControls {
            spacing,
            count: None,
            bias: 1.0,
            corner_angle_deg: DEFAULT_CORNER_ANGLE_DEG,
            follow_exactly: true,
            line: LineOpts::default(),
            ras_rules: false,
        }
    }

    fn line(len: f64) -> ArcGeom {
        ArcGeom {
            id: 1,
            from: 0,
            to: 1,
            points: vec![[0.0, 0.0], [len, 0.0]],
        }
    }

    #[test]
    fn spacing_and_count() {
        let p = discretize(&line(10.0), &ctl(2.0), 100).unwrap().points;
        assert_eq!(p.len(), 6);
        assert_eq!(p[0], [0.0, 0.0]);
        assert_eq!(p[5], [10.0, 0.0]);
        assert!((p[1][0] - 2.0).abs() < 1e-12);
        let p = discretize(
            &line(10.0),
            &ArcControls {
                count: Some(4),
                ..ctl(1.0)
            },
            100,
        )
        .unwrap()
        .points;
        assert_eq!(p.len(), 5);
        assert!(discretize(&line(10.0), &ctl(0.001), 100).is_err());
    }

    #[test]
    fn bias_is_last_over_first() {
        let c = ArcControls {
            count: Some(5),
            bias: 4.0,
            ..ctl(1.0)
        };
        let p = discretize(&line(10.0), &c, 100).unwrap().points;
        let first = p[1][0] - p[0][0];
        let last = p[5][0] - p[4][0];
        assert!((last / first - 4.0).abs() < 1e-9);
        assert!((p[5][0] - 10.0).abs() == 0.0);
    }

    #[test]
    fn corners_are_kept() {
        let arc = ArcGeom {
            id: 1,
            from: 0,
            to: 1,
            points: vec![[0.0, 0.0], [3.3, 0.0], [3.3, 3.3]],
        };
        let p = discretize(&arc, &ctl(1.0), 100).unwrap().points;
        assert!(p.contains(&[3.3, 0.0]));
        // With corners disabled the chord cuts the corner.
        let p2 = discretize(
            &arc,
            &ArcControls {
                corner_angle_deg: 180.0,
                ..ctl(1.0)
            },
            100,
        )
        .unwrap();
        assert!(!p2.points.contains(&[3.3, 0.0]));
        assert_eq!(p2.points.len(), 8); // 6.6 / 1 -> 7 faces
        // Follow exactly: the corner becomes the intermediate point of the face across it.
        let k = p2.interior.iter().position(|v| !v.is_empty()).unwrap();
        assert_eq!(p2.interior[k], vec![[3.3, 0.0]]);
        assert_eq!(p2.interior.iter().map(Vec::len).sum::<usize>(), 1);
        assert!(p2.points[k][0] < 3.3 && p2.points[k + 1][1] > 0.0);
    }

    /// RAS2025 0.1.0.5048 reference `u_base` (600 ft arcs next to a 10 ft arc,
    /// stretch 0.2, region size 50): facepoint spacings from the fine end and
    /// from the coarse end.
    #[test]
    fn march_matches_ras2025_unset_arcs() {
        let up = march_fractions(600.0, |s| (10.0 + 0.2 * s).min(50.0), 1, 1000).unwrap();
        let d: Vec<f64> = up.windows(2).map(|w| (w[1] - w[0]) * 600.0).collect();
        let want = [
            10.0, 12.0408, 14.449, 17.0761, 21.0167, 25.0199, 29.4352, 36.2279, 43.4735,
        ];
        assert_eq!(d.len(), 17);
        for (a, b) in d.iter().zip(want) {
            assert!((a - b).abs() < 1e-4, "{d:?}");
        }
        assert!(d[9..].iter().all(|x| (x - 48.9076).abs() < 1e-4));
        let down =
            march_fractions(600.0, |s| (10.0 + 0.2 * (600.0 - s)).min(50.0), 1, 1000).unwrap();
        let d: Vec<f64> = down.windows(2).map(|w| (w[1] - w[0]) * 600.0).collect();
        let want = [
            50.0, 50.0, 50.0, 50.0, 50.0, 50.0, 50.0, 50.0, 50.0, 37.5, 37.5, 25.0, 25.0, 12.5,
            12.5,
        ];
        assert_eq!(d.len(), want.len());
        for (a, b) in d.iter().zip(want) {
            assert!((a - b).abs() < 1e-9, "{d:?}");
        }
        // Closed arcs get at least three faces; the budget is enforced.
        assert_eq!(march_fractions(10.0, |_| 100.0, 3, 10).unwrap().len(), 4);
        assert!(march_fractions(1000.0, |_| 1.0, 1, 10).is_err());
    }

    /// Facepoints of RAS2025 0.1.0.5048 references, bit for bit: `t_sq50`
    /// (the naive `k / n` lerp gives 150.00000000000003) and the 30-degree
    /// side of `t_rot30`.
    #[test]
    fn march_is_bit_exact_against_ras2025() {
        let (p, _) = march(&[[0.0, 0.0], [1000.0, 0.0]], |_| 50.0, false, 100).unwrap();
        assert_eq!(p.len(), 21);
        assert_eq!(p[3], [150.0, 0.0]);
        let (p, pos) = march(&[[0.0, 0.0], [866.025403784, 500.0]], |_| 50.0, false, 100).unwrap();
        assert_eq!(p[1], [43.3012701892, 24.999999999999996]);
        assert_eq!(p[3], [129.90381056760012, 75.00000000000007]);
        assert_eq!(p[5], [216.5063509460002, 125.00000000000011]);
        assert_eq!(p.last(), Some(&[866.025403784, 500.0]));
        assert!(pos.windows(2).all(|w| w[1] > w[0]));
        // Closed arcs get at least three faces.
        let ring = [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 0.0]];
        assert_eq!(march(&ring, |_| 100.0, true, 100).unwrap().0.len(), 4);
        assert!(march(&[[0.0, 0.0], [1000.0, 0.0]], |_| 1.0, false, 10).is_err());
    }

    #[test]
    fn count_arcs_use_ras2025_fractions() {
        let f = count_fractions(4, 1.0);
        assert_eq!(f, vec![0.0, 0.25, 0.5, 0.75, 1.0]);
        let f = count_fractions(5, 4.0);
        let d: Vec<f64> = f.windows(2).map(|w| w[1] - w[0]).collect();
        assert!((d[4] / d[0] - 4.0).abs() < 1e-12);
        let s = [0.0, 3.0, 7.0];
        let pts = [[0.0, 0.0], [3.0, 0.0], [3.0, 4.0]];
        assert_eq!(point_at_distance(&pts, &s, 3.0), [3.0, 0.0]);
        assert_eq!(point_at_distance(&pts, &s, 5.0), [3.0, 2.0]);
        assert_eq!(ras_dist([0.0, 0.0], [3.0, 4.0]), 5.0);
    }

    #[test]
    fn follow_exactly_off_gives_chords() {
        let arc = ArcGeom {
            id: 1,
            from: 0,
            to: 1,
            points: vec![[0.0, 0.0], [1.0, 0.1], [2.0, 0.0], [3.0, 0.1], [4.0, 0.0]],
        };
        let on = discretize(&arc, &ctl(2.0), 100).unwrap();
        assert_eq!(on.points.len(), 3);
        assert_eq!(on.interior, vec![vec![[1.0, 0.1]], vec![[3.0, 0.1]]]);
        let off = discretize(
            &arc,
            &ArcControls {
                follow_exactly: false,
                ..ctl(2.0)
            },
            100,
        )
        .unwrap();
        assert!(off.interior.iter().all(Vec::is_empty));
    }
}
