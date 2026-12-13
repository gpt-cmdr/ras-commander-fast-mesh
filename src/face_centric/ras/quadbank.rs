//! RAS2025's quad-region bank march (v5).
//!
//! Independent implementation of the behavior of RAS2025 0.1.0.5048's
//! "Quad region discretization". Both banks of a quad region advance
//! together, one facepoint each per step: the remaining lengths give step
//! counts `r = D / s`, their harmonic mean (rounded half to even) is the
//! number of steps left, each bank advances by its share, and both new points
//! are moved to the harmonic contour through the mean of their harmonic
//! along-coordinates ([`super::quadmap::QuadMap`]), unless less than half a
//! step would remain. Arc breaks on either bank are first matched across the
//! channel. Also here: RAS2025's own discretization of a single arc
//! (constant size or count), used for the sides that are fixed before the
//! march and for the transform's size.

use super::quadmap::{QuadMap, length};
use super::tin::dist;
use crate::geom::Point;

/// How an arc is discretized on its own.
#[derive(Debug, Clone, Copy)]
pub enum Disc {
    /// Constant size (float32 widened) and bias.
    Constant { size: f64, bias: f64 },
    /// `nodes` points (the arc's face count plus one) and bias.
    Count { nodes: usize, bias: f64 },
}

/// A point on a polyline: point, segment and fraction.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Pop {
    pub p: Point,
    pub seg: usize,
    pub frac: f64,
}

fn cum(src: &[Point]) -> Vec<f64> {
    let mut c = Vec::with_capacity(src.len().saturating_sub(1));
    let mut s = 0.0;
    for w in src.windows(2) {
        s += dist(w[0], w[1]);
        c.push(s);
    }
    c
}

/// RAS2025 `PointAtDistance`; `None` beyond the end.
pub fn point_at_distance(src: &[Point], d: f64) -> Option<Pop> {
    let mut c = 0.0;
    let n = src.len() - 1;
    for s in 0..n {
        let (a, b) = (src[s], src[s + 1]);
        let l = dist(a, b);
        if d == c {
            return Some(Pop {
                p: a,
                seg: s,
                frac: 0.0,
            });
        }
        if d < c + l {
            let t = (d - c) / l;
            return Some(Pop {
                p: [a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])],
                seg: s,
                frac: t,
            });
        }
        c += l;
    }
    (d == c).then(|| Pop {
        p: src[n],
        seg: n - 1,
        frac: 1.0,
    })
}

/// RAS2025 nearest point on the polyline (first segment wins ties).
pub fn nearest(src: &[Point], p: Point) -> Pop {
    let mut best = f64::MAX;
    let mut seg = 0usize;
    for j in 0..src.len() - 1 {
        let (a, b) = (src[j], src[j + 1]);
        let l2 = (a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]);
        let d2 = |q: Point| (q[0] - p[0]) * (q[0] - p[0]) + (q[1] - p[1]) * (q[1] - p[1]);
        let d = if l2 == 0.0 {
            d2(a)
        } else {
            let (ax, ay) = (p[0] - a[0], p[1] - a[1]);
            let dot = (b[0] - a[0]) * ax + (b[1] - a[1]) * ay;
            let u = dot / l2;
            if u <= 0.0 {
                ax * ax + ay * ay
            } else if u >= 1.0 {
                d2(b)
            } else {
                (d2(a) - u * dot).max(0.0)
            }
        };
        if d < best {
            best = d;
            seg = j;
        }
    }
    let (a, b) = (src[seg], src[seg + 1]);
    let l2 = (a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]);
    if l2 == 0.0 {
        return Pop {
            p: a,
            seg,
            frac: 0.0,
        };
    }
    let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
    let t = (dx * (p[0] - a[0]) + dy * (p[1] - a[1])) / l2;
    if t <= 0.0 {
        Pop {
            p: a,
            seg,
            frac: 0.0,
        }
    } else if t >= 1.0 {
        Pop {
            p: b,
            seg,
            frac: 1.0,
        }
    } else {
        Pop {
            p: [a[0] + t * dx, a[1] + t * dy],
            seg,
            frac: t,
        }
    }
}

/// Start size and rate of a sized arc (RAS2025 `StartEndSize`).
fn start_end(total: f64, size: f64, bias: f64) -> (f64, f64) {
    if bias == 1.0 {
        return (size, 1.0);
    }
    let n = 1.0 + total / size;
    if n <= 2.05 {
        return (total, 1.0);
    }
    let r = bias.powf(1.0 / (n - 2.0));
    (total * (1.0 - r) / (1.0 - r.powf(n - 1.0)), r)
}

/// RAS2025's own discretization of one arc polyline (no magnetism, straight
/// distances).
pub fn discretize_line(src: &[Point], disc: Disc) -> Vec<Point> {
    match disc {
        Disc::Count { nodes, bias } => by_count(src, nodes, bias),
        Disc::Constant { size, bias } => {
            // Arc-length march (the references keep RAS2025's
            // straight-line distances off).
            let total = length(src);
            let (start, r) = start_end(total, size, bias);
            match crate::face_centric::discretize::march(
                src,
                |s| start + (r - 1.0) * s,
                false,
                usize::MAX - 1,
            ) {
                Ok((pts, _)) if pts.len() >= 2 => pts,
                _ => by_count(src, 2, bias),
            }
        }
    }
}

fn by_count(src: &[Point], count: usize, bias: f64) -> Vec<Point> {
    let len = length(src);
    let at = |f: f64| -> Point {
        if f <= 0.0 {
            src[0]
        } else if f >= 1.0 {
            src[src.len() - 1]
        } else {
            point_at_distance(src, f * len).map_or(src[src.len() - 1], |p| p.p)
        }
    };
    let mut out = vec![src[0]];
    if bias == 1.0 || count == 2 {
        for i in 1..count - 1 {
            out.push(at(i as f64 / (count as f64 - 1.0)));
        }
    } else {
        let r = bias.powf(1.0 / (count as f64 - 2.0));
        let c = (1.0 - r) / (1.0 - r.powf((count - 1) as f64));
        for j in 1..count - 1 {
            out.push(at(c * (1.0 - r.powf(j as f64)) / (1.0 - r)));
        }
    }
    out.push(src[src.len() - 1]);
    out
}

/// One arc of a quad side, oriented along the side.
#[derive(Debug, Clone)]
pub struct Piece {
    /// The arc's raw polyline in its own direction.
    pub line: Vec<Point>,
    /// Whether the side runs against the arc.
    pub reversed: bool,
    pub disc: Disc,
    /// Node string along the side when the arc is already discretized
    /// (fixed); `None` when the march places it.
    pub nodes: Option<Vec<Point>>,
}

impl Piece {
    fn smooth(&self) -> Vec<Point> {
        let mut v = self.line.clone();
        if self.reversed {
            v.reverse();
        }
        v
    }
    fn nseg(&self) -> usize {
        self.line.len() - 1
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum St {
    Free,
    Fixed,
}

#[derive(Debug, Clone, Copy)]
struct Node {
    unit: f64,
    perp: f64,
    pop: Pop,
    prec: St,
    state: St,
}

struct Side<'a> {
    pieces: Vec<Piece>,
    src: Vec<Point>,
    cum: Vec<f64>,
    map: &'a QuadMap,
    x_aligned: bool,
}

impl<'a> Side<'a> {
    fn new(pieces: Vec<Piece>, map: &'a QuadMap, x_aligned: bool) -> Self {
        let mut src: Vec<Point> = Vec::new();
        for p in &pieces {
            if !src.is_empty() {
                src.pop();
            }
            src.extend(p.smooth());
        }
        let cum = cum(&src);
        Side {
            pieces,
            src,
            cum,
            map,
            x_aligned,
        }
    }

    fn da(&self, p: &Pop) -> f64 {
        let base = if p.seg > 0 { self.cum[p.seg - 1] } else { 0.0 };
        0.0 + base + dist(self.src[p.seg], self.src[p.seg + 1]) * p.frac
    }

    fn unit_perp(&self, p: Point) -> Result<(f64, f64), String> {
        let u = self.map.t_inv(p)?;
        Ok(if self.x_aligned {
            (u[0], u[1])
        } else {
            (u[1], u[0])
        })
    }

    fn to_xy(&self, unit: f64, perp: f64) -> Result<Point, String> {
        self.map.t(if self.x_aligned {
            [unit, perp]
        } else {
            [perp, unit]
        })
    }

    /// RAS2025 `FindPiece`: the piece of `pop` and the local pop.
    fn locate_piece(&self, pop: &Pop, left_of: bool) -> (usize, usize, f64) {
        let mut k = pop.seg;
        let mut i = 0;
        let mut c = 0usize;
        let mut frac = pop.frac;
        while i + 1 < self.pieces.len() {
            c = self.pieces[i].nseg();
            if k < c {
                break;
            }
            k -= c;
            i += 1;
        }
        if left_of && pop.frac == 0.0 && k == 0 && i > 0 {
            i -= 1;
            frac = 1.0;
            k = self.pieces[i].nseg() - 1;
        } else if !left_of && pop.frac == 1.0 && k + 1 == c && i + 1 < self.pieces.len() {
            i += 1;
            frac = 0.0;
            k = 0;
        }
        (i, k, frac)
    }

    /// Target spacing and float32 growth rate following (or preceding) `pop`.
    fn scale(&self, pop: &Pop, following: bool) -> (f64, f32) {
        let (i, mut k, mut frac) = self.locate_piece(pop, !following);
        let pc = &self.pieces[i];
        let mut fwd = following;
        if pc.reversed {
            k = pc.nseg() - 1 - k;
            frac = 1.0 - frac;
            fwd = !fwd;
        }
        let l = length(&pc.line);
        let c = cum(&pc.line);
        let lpop = (if k > 0 { c[k - 1] } else { 0.0 }) + dist(pc.line[k], pc.line[k + 1]) * frac;
        let (r, bias) = match pc.disc {
            Disc::Constant { size, bias } => {
                if bias == 1.0 {
                    return (size, 1.0);
                }
                let (start, r) = start_end(l, size, bias);
                if r == 1.0 {
                    return (start, 1.0);
                }
                (r, bias)
            }
            Disc::Count { nodes, bias } => {
                if bias == 1.0 {
                    return (l / (nodes - 1) as f64, 1.0);
                }
                if nodes == 2 {
                    return (l, 1.0);
                }
                (bias.powf(1.0 / (nodes as f64 - 2.0)), bias)
            }
        };
        let s0 = l * (1.0 - r) / (1.0 - r * bias);
        let v = (r - 1.0) * lpop + s0;
        if fwd {
            (v, r as f32)
        } else {
            (v / r, (1.0 / r) as f32)
        }
    }

    fn following(&self, pop: &Pop) -> (f64, f32) {
        self.scale(pop, true)
    }
    fn preceding(&self, pop: &Pop) -> f64 {
        self.scale(pop, false).0
    }

    /// Input nodes (corner, fixed piece nodes, piece ends).
    fn inputs(&self) -> Result<Vec<Node>, String> {
        let (u, v) = self.unit_perp(self.src[0])?;
        let mut out = vec![Node {
            unit: u,
            perp: v,
            pop: Pop {
                p: self.src[0],
                seg: 0,
                frac: 0.0,
            },
            prec: St::Fixed,
            state: St::Fixed,
        }];
        for pc in &self.pieces {
            if let Some(nodes) = &pc.nodes {
                for &q in &nodes[1..nodes.len() - 1] {
                    let mut pop = nearest(&self.src, q);
                    pop.p = q;
                    let (u, v) = self.unit_perp(q)?;
                    out.push(Node {
                        unit: u,
                        perp: v,
                        pop,
                        prec: St::Fixed,
                        state: St::Fixed,
                    });
                }
            }
            let e = *pc.smooth().last().unwrap();
            let pop = nearest(&self.src, e);
            let (u, v) = self.unit_perp(pop.p)?;
            out.push(Node {
                unit: u,
                perp: v,
                pop,
                prec: if pc.nodes.is_some() {
                    St::Fixed
                } else {
                    St::Free
                },
                state: St::Fixed,
            });
        }
        Ok(out)
    }

    fn project(&self, unit: f64, perp: f64, like: &Node) -> Result<Node, String> {
        let pop = nearest(&self.src, self.to_xy(unit, perp)?);
        Ok(Node {
            unit,
            perp,
            pop,
            prec: like.prec,
            state: St::Free,
        })
    }
}

/// Match piece breaks across the channel (RAS2025 `MatchParallelNodes`).
fn match_nodes(
    s: &Side,
    n: &Side,
    sin: &[Node],
    nin: &[Node],
) -> Result<(Vec<Node>, Vec<Node>), String> {
    let mut so = vec![sin[0]];
    let mut no = vec![nin[0]];
    let (mut si, mut ni) = (1usize, 1usize);
    let s_perp = sin[0].perp;
    let n_perp = nin[0].perp;
    while si < sin.len() && ni < nin.len() {
        if si + 1 == sin.len() && ni + 1 == nin.len() {
            so.push(sin[si]);
            no.push(nin[ni]);
            break;
        }
        if si + 1 == sin.len() {
            no.push(nin[ni]);
            ni += 1;
            let u = no.last().unwrap().unit;
            so.push(s.project(u, s_perp, &sin[si])?);
            continue;
        }
        if ni + 1 == nin.len() {
            so.push(sin[si]);
            si += 1;
            let u = so.last().unwrap().unit;
            no.push(n.project(u, n_perp, &nin[ni])?);
            continue;
        }
        if sin[si].unit < nin[ni].unit {
            so.push(sin[si]);
            si += 1;
            let m = n.project(so.last().unwrap().unit, n_perp, &nin[ni])?;
            if sin[si].unit <= nin[ni].unit {
                no.push(m);
            } else if nin[ni].prec == St::Fixed
                || dist(nin[ni].pop.p, m.pop.p) < 0.33 * n.preceding(&nin[ni].pop)
            {
                no.push(nin[ni]);
                ni += 1;
            } else {
                no.push(m);
            }
        } else {
            no.push(nin[ni]);
            ni += 1;
            let m = s.project(no.last().unwrap().unit, s_perp, &sin[si])?;
            if nin[ni].unit <= sin[si].unit {
                so.push(m);
            } else if sin[si].prec == St::Fixed
                || dist(sin[si].pop.p, m.pop.p) < 0.33 * s.preceding(&sin[si].pop)
            {
                so.push(sin[si]);
                si += 1;
            } else {
                so.push(m);
            }
        }
    }
    Ok((so, no))
}

/// RAS2025 `SmoothNodes(0.3)` on the projected (free) nodes of one side.
fn smooth_nodes(side: &Side, nodes: &mut [Node], len: usize) -> Result<(), String> {
    for _ in 0..5 {
        let mut moved = false;
        for k in 1..len.saturating_sub(1) {
            if nodes[k].state != St::Free {
                continue;
            }
            let sp = side.preceding(&nodes[k].pop);
            let sf = side.following(&nodes[k].pop).0;
            let l0 = side.da(&nodes[k - 1].pop);
            let l1 = side.da(&nodes[k].pop);
            let l2 = side.da(&nodes[k + 1].pop);
            let (a, b) = (l1 - l0, l2 - l1);
            if !(a > sp * 0.3) || !(b > sf * 0.3) {
                let sh = if a + b > 0.3 * (sp + sf) {
                    if a / sp > b / sf {
                        -(sf * 0.3 - b)
                    } else {
                        sp * 0.3 - a
                    }
                } else {
                    b - (a + b) / 2.0
                };
                if !(sh.abs() < 1e-10) {
                    nodes[k].pop = point_at_distance(&side.src, l1 + sh)
                        .ok_or("quad bank node moved past the end")?;
                    nodes[k].unit = f64::NAN;
                    moved = true;
                }
            }
        }
        if !moved {
            break;
        }
    }
    for nd in nodes.iter_mut() {
        if nd.unit.is_nan() {
            (nd.unit, nd.perp) = side.unit_perp(nd.pop.p)?;
        }
    }
    Ok(())
}

fn clamp01(p: Point) -> Point {
    let c = |v: f64| if v.is_nan() { v } else { v.clamp(0.0, 1.0) };
    [c(p[0]), c(p[1])]
}

/// Fill between matched nodes (RAS2025 `FillViaContours`).
fn fill(s: &Side, n: &Side, sn: &[Node], nn: &[Node]) -> Result<(Vec<Pop>, Vec<Pop>), String> {
    let mut sd = vec![sn[0].pop];
    let mut nd = vec![nn[0].pop];
    let len = sn.len();
    let mut j = 1usize;
    let mut guard = 0usize;
    while j < len {
        guard += 1;
        if guard > 10_000_000 {
            return Err("quad bank march does not terminate".into());
        }
        if sn[j].pop.p == sn[j - 1].pop.p {
            nd.push(nn[j].pop);
            j += 1;
            continue;
        }
        if nn[j].pop.p == nn[j - 1].pop.p {
            sd.push(sn[j].pop);
            j += 1;
            continue;
        }
        let fixed = sn[j].prec == St::Fixed || nn[j].prec == St::Fixed;
        let state = |side: &Side, dst: &[Pop], next: &Pop| -> Result<(f64, f64, f64), String> {
            let prev = dst.last().unwrap();
            let d = side.da(next) - side.da(prev);
            let (st, rate) = side.following(prev);
            let r = if st.is_nan() {
                f64::NAN
            } else if rate == 1.0 {
                d / st
            } else {
                (1.0 - d * (1.0f32 - rate) as f64 / st).ln() / (rate as f64).ln()
            };
            if r.is_nan() && !st.is_nan() {
                return Err("quad bank: invalid remaining step count".into());
            }
            Ok((d, st, r))
        };
        let (ds, mut ss, mut rs) = state(s, &sd, &sn[j].pop)?;
        let (dn, mut sn_, mut rn) = state(n, &nd, &nn[j].pop)?;
        let nn_ = if rs.is_nan() {
            rs = rn;
            ss = ds / rn;
            rn
        } else if rn.is_nan() {
            rn = rs;
            sn_ = dn / rs;
            rs
        } else {
            (2.0 / (1.0 / rs + 1.0 / rn)).round_ties_even()
        };
        if nn_ <= 1.0 || fixed {
            sd.push(sn[j].pop);
            nd.push(nn[j].pop);
            j += 1;
            continue;
        }
        ss *= rs / nn_;
        sn_ *= rn / nn_;
        let ps = point_at_distance(&s.src, s.da(sd.last().unwrap()) + ss)
            .ok_or("quad bank march ran past the bank end")?;
        let pn = point_at_distance(&n.src, n.da(nd.last().unwrap()) + sn_)
            .ok_or("quad bank march ran past the bank end")?;
        sd.push(ps);
        nd.push(pn);
        let us = s.map.t_inv(ps.p)?;
        let un = n.map.t_inv(pn.p)?;
        let (cs, cn) = (clamp01(us), clamp01(un));
        let m = [(cs[0] + cn[0]) * 0.5, (cs[1] + cn[1]) * 0.5];
        for (side, dst, q, next, step) in [
            (s, &mut sd, us, &sn[j].pop, ss),
            (n, &mut nd, un, &nn[j].pop, sn_),
        ] {
            let mut q = q;
            if side.x_aligned {
                q[0] = m[0];
            } else {
                q[1] = m[1];
            }
            let p = nearest(&side.src, side.map.t(q)?);
            if !((side.da(next) - side.da(&p)) / step < 0.5) {
                *dst.last_mut().unwrap() = p;
            }
        }
        for (side, dst) in [(s, &sd), (n, &nd)] {
            let k = dst.len();
            if side.da(&dst[k - 2]) >= side.da(&dst[k - 1]) {
                return Err("quad region may be too skewed".into());
            }
        }
    }
    Ok((sd, nd))
}

/// Run the bank march of a quad region: `south` runs west to east, `north`
/// east to west (ring direction). Returns the node strings of both banks
/// along their sides.
pub fn march(
    map: &QuadMap,
    south: Vec<Piece>,
    north: Vec<Piece>,
) -> Result<(Vec<Point>, Vec<Point>), String> {
    let s = Side::new(south, map, true);
    let mut nrev: Vec<Piece> = north
        .into_iter()
        .rev()
        .map(|mut p| {
            p.reversed = !p.reversed;
            if let Some(v) = p.nodes.as_mut() {
                v.reverse();
            }
            p
        })
        .collect();
    nrev.shrink_to_fit();
    let n = Side::new(nrev, map, true);
    let sin = s.inputs()?;
    let nin = n.inputs()?;
    let (mut so, mut no) = match_nodes(&s, &n, &sin, &nin)?;
    let len = so.len();
    smooth_nodes(&s, &mut so, len)?;
    smooth_nodes(&n, &mut no, len)?;
    let (sd, nd) = fill(&s, &n, &so, &no)?;
    let sp: Vec<Point> = sd.iter().map(|p| p.p).collect();
    let mut np: Vec<Point> = nd.iter().map(|p| p.p).collect();
    np.reverse();
    Ok((sp, np))
}
