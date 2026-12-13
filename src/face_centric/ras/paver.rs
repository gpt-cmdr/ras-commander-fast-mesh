//! RAS2025's triangle paver (v4): Rebay-style frontal Delaunay insertion.
//!
//! Independent implementation of the behavior of RAS2025 0.1.0.5048's
//! triangular-region mesher. The region's boundary facepoints are
//! triangulated ([`super::tin`]); triangles next to the boundary are "active"
//! and wait in a priority queue ordered by their constrained circumradius
//! (largest first, ties in heap order). The front triangle's base edge (a
//! constrained edge if it has one, else its shortest accepted/exterior edge)
//! gets a new point on its inward normal at the distance that makes an
//! equilateral-ish triangle of the local target size; triangles whose
//! constrained circumradius is under 1.3 x the target radius are accepted,
//! and acceptance cascades to neighbors. The target radius is the global
//! size function ([`super::sizefn`]) limited by the sizes of the triangle's
//! vertices and the region stretch rate.

use super::heap::Heap;
use super::sizefn::SizeQuery;
use super::tin::{Tin, circumcenter, cross, dist};
use crate::geom::Point;

const DELTA_ACCEPT: f64 = 1.3;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum St {
    None,
    External,
    Active,
    Waiting,
    Accepted,
}

/// .NET `Math.Max` (NaN propagates, -0 < +0).
/// Debug trace (`FAST_MESH_PAVER_TRACE=1`, stderr): queue pushes and
/// selections, acceptance tests with their margin, and every insertion with
/// the inputs of its placement. Used to find the first divergence from
/// RAS2025 (docs/face-centric.md, `raw_arc_bias_curve`).
fn trace_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("FAST_MESH_PAVER_TRACE").is_some())
}

fn nmax(a: f64, b: f64) -> f64 {
    if a != b {
        if a.is_nan() {
            a
        } else if b < a {
            a
        } else {
            b
        }
    } else if b.is_sign_negative() {
        a
    } else {
        b
    }
}

/// .NET `Math.Min`.
fn nmin(a: f64, b: f64) -> f64 {
    if a != b {
        if a.is_nan() {
            a
        } else if a < b {
            a
        } else {
            b
        }
    } else if a.is_sign_negative() {
        a
    } else {
        b
    }
}

/// Signed distance of `p` from the line `a -> b` (positive on the left).
fn perp_signed_distance(a: Point, b: Point, p: Point) -> f64 {
    let l = dist(a, b);
    if l == 0.0 {
        return dist(a, p);
    }
    let nx = p[0] - a[0];
    let ny = p[1] - a[1];
    ((0.0 - nx) * (b[1] - a[1]) + ny * (b[0] - a[0])) / l
}

/// RAS2025 segment intersection with its 1e-6 slack.
fn intersects(a: Point, b: Point, c: Point, d: Point) -> bool {
    const EPS: f64 = 1e-6;
    let (xlo, xhi) = if b[0] < a[0] {
        (b[0], a[0])
    } else {
        (a[0], b[0])
    };
    let (ylo, yhi) = if b[1] < a[1] {
        (b[1], a[1])
    } else {
        (a[1], b[1])
    };
    let (x3, x4) = if d[0] < c[0] {
        (d[0], c[0])
    } else {
        (c[0], d[0])
    };
    let (y3, y4) = if d[1] < c[1] {
        (d[1], c[1])
    } else {
        (c[1], d[1])
    };
    if xhi + EPS < x3 || xlo - EPS > x4 || ylo - EPS > y4 || yhi + EPS < y3 {
        return false;
    }
    let dx = b[0] - a[0];
    let dy = b[1] - a[1];
    let dx2 = d[0] - c[0];
    let dy2 = d[1] - c[1];
    let den = dy2 * dx - dx2 * dy;
    if den.abs() < EPS {
        return false;
    }
    let ry = a[1] - c[1];
    let rx = a[0] - c[0];
    let t1 = (dx2 * ry - dy2 * rx) / den;
    let t2 = (dx * ry - dy * rx) / den;
    if (0.0..=1.0).contains(&t1) && (0.0..=1.0).contains(&t2) {
        return true;
    }
    -EPS < t1 && t1 < 1.0 + EPS && -EPS < t2 && t2 < 1.0 + EPS
}

pub struct Paver<'a> {
    pub tin: Tin,
    sf: &'a dyn SizeQuery,
    stretch_bias: f64,
    state: Vec<St>,
    queue: Heap<([usize; 3], usize)>,
    /// Number of TIN points before paving (octagon + boundary).
    pub boundary_points: usize,
    pub inserted: usize,
}

impl<'a> Paver<'a> {
    /// Pave a region given its rings (outer ring clockwise, then islands
    /// counter-clockwise: RAS2025 keeps the side on the right of each ring),
    /// breaklines (facepoint strings), the region stretch rate (`0` when the
    /// region has no size) and the global size function.
    pub fn new(
        rings: &[Vec<Point>],
        breaklines: &[Vec<Point>],
        stretch: f32,
        sf: &'a dyn SizeQuery,
    ) -> Result<Self, String> {
        Self::with_mbr(rings, breaklines, stretch, sf, None)
    }

    /// [`Paver::new`] with an enforced TIN extent `[min_x, min_y, max_x,
    /// max_y]` (RAS2025 `expandMBR`; the quad-region Laplace TIN uses 5x the
    /// ring extent).
    pub fn with_mbr(
        rings: &[Vec<Point>],
        breaklines: &[Vec<Point>],
        stretch: f32,
        sf: &'a dyn SizeQuery,
        mbr: Option<[f64; 4]>,
    ) -> Result<Self, String> {
        let mut tin = Tin::compute_with(rings, &[], breaklines, &[], mbr)?;
        // Boundary point sizes: mean length of the incident constrained edges.
        let mut acc = vec![(0u32, 0.0f64); tin.pts.len()];
        let edges: Vec<(usize, usize)> = tin.constrained_edges().copied().collect();
        for (a, b) in edges {
            let len = dist(tin.pts[a], tin.pts[b]);
            for v in [a, b] {
                acc[v].0 += 1;
                acc[v].1 += len;
            }
        }
        for (v, (n, s)) in acc.iter().enumerate() {
            if *n > 0 {
                tin.z[v] = s / *n as f64;
            }
        }
        let stretch_bias = if (stretch as f64) > 0.0 {
            nmax(0.1, 1.1 * stretch as f64)
        } else {
            0.0
        };
        let boundary_points = tin.pts.len();
        Ok(Paver {
            tin,
            sf,
            stretch_bias,
            state: Vec::new(),
            queue: Heap::new(),
            boundary_points,
            inserted: 0,
        })
    }

    fn st(&self, t: isize) -> St {
        if t < 0 {
            return St::None;
        }
        self.state.get(t as usize).copied().unwrap_or(St::None)
    }

    fn set_st(&mut self, t: usize, s: St) {
        if self.state.len() <= t {
            self.state.resize(t + 1, St::None);
        }
        self.state[t] = s;
    }

    fn target_radius(&self, p: Point, t: usize) -> Result<f64, String> {
        let mut s = self.sf.query(p);
        if s.is_nan() {
            return Err("size function has an invalid value".into());
        }
        let mut lo = 0.0;
        let mut hi = f64::MAX;
        for &v in &self.tin.tris[t].p {
            let z = self.tin.z[v];
            if z.is_finite() {
                let k = 1.0 / (1.0 + self.stretch_bias);
                let dd = dist(p, self.tin.pts[v]) * (1.0 - k);
                lo = nmax(lo, z - dd);
                hi = nmin(hi, z + dd);
            }
        }
        if !(s >= lo) || !(s <= hi) {
            if lo > hi {
                s = (lo * hi).sqrt();
            } else {
                s = nmin(s, hi);
                s = nmax(s, lo);
            }
        }
        Ok(s / 3f64.sqrt())
    }

    fn acceptable(&self, t: usize) -> Result<bool, String> {
        let cr = self.tin.constrained_radius(t)?;
        let target = self.target_radius(self.tin.centroid(t), t)?;
        if trace_on() {
            eprintln!(
                "ACC ins={} t={t} cr={cr:?} target={target:?} margin={:?}",
                self.inserted,
                cr / (DELTA_ACCEPT * target) - 1.0
            );
        }
        Ok(cr < DELTA_ACCEPT * target)
    }

    fn mark_active(&mut self, t: usize) -> Result<(), String> {
        self.set_st(t, St::Active);
        let cr = self.tin.constrained_radius(t)?;
        self.queue.push((self.tin.tris[t].p, t), 0.0 - cr);
        if trace_on() {
            let [q0, q1, q2] = self.tin.tri_pts(t);
            eprintln!(
                "PUSH ins={} t={t} cr={cr:?} pts={q0:?} {q1:?} {q2:?}",
                self.inserted
            );
        }
        Ok(())
    }

    /// Accept `t` and cascade (pre-order depth first) to waiting neighbors.
    fn mark_accepted(&mut self, t: usize) -> Result<(), String> {
        self.set_st(t, St::Accepted);
        let mut stack: Vec<([isize; 3], usize)> = vec![(self.tin.tris[t].at, 0)];
        while let Some(top) = stack.last_mut() {
            if top.1 == 3 {
                stack.pop();
                continue;
            }
            let n = top.0[top.1];
            top.1 += 1;
            if n < 0 {
                continue;
            }
            let s = self.st(n);
            if !matches!(s, St::Active | St::Accepted | St::External) {
                let n = n as usize;
                if self.acceptable(n)? {
                    self.set_st(n, St::Accepted);
                    stack.push((self.tin.tris[n].at, 0));
                } else {
                    self.mark_active(n)?;
                }
            }
        }
        Ok(())
    }

    fn select(&mut self) -> Option<usize> {
        while let Some(&((p, idx), _)) = self.queue.peek() {
            if self.st(idx as isize) == St::Active && self.tin.tris[idx].p == p {
                return Some(idx);
            }
            self.queue.pop();
        }
        None
    }

    /// Run the paver to completion.
    pub fn run(&mut self) -> Result<(), String> {
        // Initial labels.
        let n = self.tin.tris.len();
        self.state = vec![St::None; n];
        for i in 0..n {
            let r = self.tin.tris[i];
            if r.deleted {
                self.state[i] = St::External;
            } else if r
                .at
                .iter()
                .any(|&a| a >= 0 && self.tin.tris[a as usize].deleted)
            {
                self.mark_active(i)?;
            } else {
                self.state[i] = St::Waiting;
            }
        }
        let limit = 64 * (self.tin.pts.len() + 1000) * 64;
        for _ in 0..limit {
            let Some(t0) = self.select() else {
                return Ok(());
            };
            if trace_on() {
                let [q0, q1, q2] = self.tin.tri_pts(t0);
                eprintln!(
                    "SEL ins={} t={} cr={:?} pts={:?} {:?} {:?}",
                    self.inserted,
                    t0,
                    self.tin.constrained_radius(t0).unwrap_or(f64::NAN),
                    q0,
                    q1,
                    q2
                );
            }
            if self.acceptable(t0)? {
                self.mark_accepted(t0)?;
                continue;
            }
            // Base edge.
            let r = self.tin.tris[t0];
            let mut seg: Option<(Point, Point)> = None;
            let mut best = f64::MAX;
            let mut seg_c = false;
            for i in 0..3 {
                let s = self.st(r.at[i]);
                if s == St::External || s == St::Accepted {
                    let (a, b) = (self.tin.pts[r.p[i]], self.tin.pts[r.p[(i + 1) % 3]]);
                    let c = self.tin.is_constrained(r.p[i], r.p[(i + 1) % 3]);
                    let len = dist(a, b);
                    if (c == seg_c && len < best) || c {
                        best = len;
                        seg = Some((a, b));
                        seg_c = c;
                    }
                }
            }
            let (sa, sb) = seg.unwrap_or(([f64::MAX, f64::MAX], [f64::MAX, f64::MAX]));
            let h = 0.5 * dist(sa, sb);
            let mid = [sa[0] + 0.5 * (sb[0] - sa[0]), sa[1] + 0.5 * (sb[1] - sa[1])];
            let mut rr = self.target_radius(mid, t0)?;
            let radius = rr;
            rr = nmax(rr, h);
            let [p0, p1, p2] = self.tin.tri_pts(t0);
            let cc = circumcenter(p0, p1, p2).ok_or("collinear triangle while paving")?;
            // Inward normal, normalized twice.
            let (vx, vy) = (sb[0] - sa[0], sb[1] - sa[1]);
            let (mut nx, mut ny) = (-vy, vx);
            let l = (nx * nx + ny * ny).sqrt();
            nx /= l;
            ny /= l;
            let l2 = (nx * nx + ny * ny).sqrt();
            let (nx, ny) = if l2 > 0.0 {
                (nx / l2, ny / l2)
            } else {
                (0.0, 0.0)
            };
            let dc = (cc[0] - mid[0]) * nx + (cc[1] - mid[1]) * ny;
            if dc <= 0.0 {
                self.mark_accepted(t0)?;
                continue;
            }
            let d = rr + (rr * rr - h * h).sqrt();
            let x = if d >= 1.33 * dc {
                if seg_c {
                    self.mark_accepted(t0)?;
                    continue;
                }
                cc
            } else {
                [mid[0] + nx * d, mid[1] + ny * d]
            };
            // Locate the new point.
            let t = match self.tin.locate(x, t0) {
                Some(t) if matches!(self.st(t as isize), St::Active | St::Waiting) => t,
                _ => {
                    self.mark_accepted(t0)?;
                    continue;
                }
            };
            // Clearance walk from t0 to t along mid -> x.
            let mut too_close = false;
            let mut cur = t0 as isize;
            let mut prev = t0 as isize;
            let mut budget = 100;
            while budget > 0 && cur >= 0 {
                let c = cur as usize;
                let rc = self.tin.tris[c];
                for j in 0..3 {
                    let (a, b) = (rc.p[j], rc.p[(j + 1) % 3]);
                    let blocked = self.tin.is_constrained(a, b) || {
                        let s = self.st(rc.at[j]);
                        s == St::External || s == St::Accepted
                    };
                    if blocked
                        && perp_signed_distance(self.tin.pts[a], self.tin.pts[b], x) < 0.1 * rr
                    {
                        too_close = true;
                        break;
                    }
                }
                if c == t {
                    break;
                }
                let mut moved = false;
                for k in 0..3 {
                    let nb = rc.at[k];
                    if nb != prev {
                        let (ea, eb) = (self.tin.pts[rc.p[k]], self.tin.pts[rc.p[(k + 1) % 3]]);
                        let (wx, wy) = (x[0] - mid[0], x[1] - mid[1]);
                        let (ex, ey) = (eb[0] - ea[0], eb[1] - ea[1]);
                        if wx * ey - wy * ex >= 0.0 && intersects(mid, x, ea, eb) {
                            prev = cur;
                            cur = nb;
                            moved = true;
                            break;
                        }
                    }
                }
                if !moved {
                    return Err("geometry invariant error in the paver (check cell sizes)".into());
                }
                budget -= 1;
            }
            if budget == 0 {
                return Err("paver could not traverse candidate triangles".into());
            }
            if too_close {
                self.mark_accepted(t0)?;
                continue;
            }
            if trace_on() {
                eprintln!(
                    "PAVE {} x={:?} via={} sa={:?} sb={:?} mid={:?} h={:?} sf={:?} rr={:?} n=({:?},{:?}) d={:?} dc={:?} cc={:?}",
                    self.inserted,
                    x,
                    if d >= 1.33 * dc { "cc" } else { "front" },
                    sa,
                    sb,
                    mid,
                    h,
                    self.sf.query(mid),
                    rr,
                    nx,
                    ny,
                    d,
                    dc,
                    cc
                );
            }
            self.insert_and_update(x, t, radius)?;
        }
        Err("paver did not finish".into())
    }

    fn insert_and_update(&mut self, x: Point, t: usize, radius: f64) -> Result<(), String> {
        let mut tt = t;
        let (p, ok) = self.tin.insert(x, &mut tt)?;
        self.tin.z[p] = radius * 3f64.sqrt();
        if !ok {
            return Err("paver insertion hit an existing point".into());
        }
        self.inserted += 1;
        let deleted = self.tin.dyn_deleted.clone();
        for d in deleted {
            self.set_st(d, St::None);
        }
        let created = self.tin.dyn_created.clone();
        for &c in &created {
            let rec = self.tin.tris[c];
            self.set_st(c, St::Waiting);
            for i in 0..3 {
                let n = rec.at[i];
                if n >= 0 && created.contains(&(n as usize)) {
                    continue;
                }
                let s = self.st(n);
                if s == St::External || s == St::Accepted {
                    self.mark_active(c)?;
                } else if s == St::Active {
                    let n = n as usize;
                    let mut demote = true;
                    for &m in &self.tin.tris[n].at {
                        if m >= 0 && !created.contains(&(m as usize)) {
                            let sm = self.st(m);
                            if sm == St::Accepted || sm == St::External {
                                demote = false;
                                break;
                            }
                        }
                    }
                    if demote {
                        self.set_st(n, St::Waiting);
                    }
                }
            }
        }
        for &c in &created {
            if self.st(c as isize) == St::Active && self.acceptable(c)? {
                self.mark_accepted(c)?;
            }
        }
        Ok(())
    }

    /// Points inserted by the paver, in insertion order.
    pub fn new_points(&self) -> &[Point] {
        &self.tin.pts[self.boundary_points..]
    }

    /// Non-deleted triangles (TIN vertex indexes).
    pub fn triangles(&self) -> Vec<[usize; 3]> {
        self.tin
            .tris
            .iter()
            .filter(|r| !r.deleted)
            .map(|r| r.p)
            .collect()
    }
}

#[allow(dead_code)]
fn ccw(a: Point, b: Point, c: Point) -> f64 {
    cross(a, b, c)
}
