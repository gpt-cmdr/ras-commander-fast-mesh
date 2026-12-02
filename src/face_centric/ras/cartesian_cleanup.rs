//! RAS2025's Cartesian perimeter cleanup (v5): two passes of "merge faces
//! and collapse short ones" around the band nodes with a skewness
//! optimizer between them.
//!
//! Independent implementation of the behavior of RAS2025 0.1.0.5048 (see
//! `docs/face-centric.md`, "Cartesian regions"):
//! - operations are half-edge collapses (the back node is removed, the
//!   forward node stays put) and face merges (two cells joined, at most 4
//!   sides), prioritized by `cost after - cost before` with
//!   `cost = 5 g(max skewness) + 30 smoothness ratio`,
//!   `g(s) = s + max(0, 100 (s - 1))`, in a .NET-ordered 4-ary heap whose
//!   costs are recomputed when popped; the first non-negative cost ends a
//!   pass;
//! - band nodes then minimize `sum skewness^3 + 0.1 * face length error`:
//!   arc nodes by a golden-section search along their arc (with a 0.01 snap
//!   to arc vertices), free nodes by cyclic coordinate search.

use super::cartesian::{CartStats, DMesh, FIXED, FREE, MISSING, dist, ring_area, segs_meet};
use super::heap::Heap;
use super::sizefn::SizeFunction;
use crate::geom::Point;

const PI: f64 = std::f64::consts::PI;
const MAXD: f64 = f64::MAX;

type He = (usize, usize);

fn seg_bearing(a: Point, b: Point) -> f64 {
    let r = (b[1] - a[1]).atan2(b[0] - a[0]);
    if r < 0.0 { r + PI * 2.0 } else { r }
}

/// RAS2025 "BearingsToSkewness" (float32 result).
fn skew_of_bearings(br: &[f64]) -> f32 {
    let m = br.len();
    let mut mn = 2.0 * PI;
    let mut mx = 0.0f64;
    for i in 0..m {
        let mut d = br[(i + 1) % m] - br[i];
        if d < -PI {
            d += 2.0 * PI;
        }
        if d > PI {
            d -= 2.0 * PI;
        }
        let a = PI - d;
        mn = mn.min(a);
        mx = mx.max(a);
    }
    let ideal = PI - 2.0 * PI / m as f64;
    ((mx - ideal) / (PI - ideal)).max((ideal - mn) / ideal) as f32
}

fn poly_skew(p: &[Point]) -> f32 {
    let m = p.len();
    let br: Vec<f64> = (0..m).map(|i| seg_bearing(p[i], p[(i + 1) % m])).collect();
    skew_of_bearings(&br)
}

fn open_length(p: &[Point]) -> f64 {
    p.windows(2).map(|w| dist(w[0], w[1])).sum()
}

/// RAS2025 "Polygon.SelfIntersects".
fn self_intersects(p: &[Point]) -> bool {
    let m = p.len();
    if m < 4 {
        return false;
    }
    let inter = |a: Point, b: Point, c: Point, d: Point| -> bool {
        let eps = 1e-6;
        if a[0].max(b[0]) + eps < c[0].min(d[0])
            || c[0].max(d[0]) + eps < a[0].min(b[0])
            || a[1].max(b[1]) + eps < c[1].min(d[1])
            || c[1].max(d[1]) + eps < a[1].min(b[1])
        {
            return false;
        }
        let (dx1, dy1) = (b[0] - a[0], b[1] - a[1]);
        let (dx2, dy2) = (d[0] - c[0], d[1] - c[1]);
        let den = dy2 * dx1 - dx2 * dy1;
        if den.abs() < 1e-6 {
            return false;
        }
        let t1 = (dx2 * (a[1] - c[1]) - dy2 * (a[0] - c[0])) / den;
        let t2 = (dx1 * (a[1] - c[1]) - dy1 * (a[0] - c[0])) / den;
        ((0.0..=1.0).contains(&t1) && (0.0..=1.0).contains(&t2))
            || (t1 > -eps && t1 < 1.0 + eps && t2 > -eps && t2 < 1.0 + eps)
    };
    for i in 0..m - 1 {
        for j in i + 2..m - 1 {
            if inter(p[i], p[i + 1], p[j], p[j + 1]) {
                return true;
            }
        }
        if i != 0 && i != m - 2 && inter(p[i], p[i + 1], p[m - 1], p[0]) {
            return true;
        }
    }
    false
}

fn net_cost(max_skew: f64, smooth_ratio: f64) -> f64 {
    let g = max_skew + (100.0 * (max_skew - 1.0)).max(0.0);
    5.0 * g + 30.0 * smooth_ratio
}

/// .NET `List.Sort` of small lists by key (insertion sort for 4..16; the
/// fixed swap network for 2 and 3).
fn net_sort<T: Copy>(v: &mut [T], key: impl Fn(&T) -> f64) {
    let n = v.len();
    let gt = |a: &T, b: &T| key(a) > key(b);
    match n {
        0 | 1 => {}
        2 => {
            if gt(&v[0], &v[1]) {
                v.swap(0, 1);
            }
        }
        3 => {
            if gt(&v[0], &v[1]) {
                v.swap(0, 1);
            }
            if gt(&v[0], &v[2]) {
                v.swap(0, 2);
            }
            if gt(&v[1], &v[2]) {
                v.swap(1, 2);
            }
        }
        _ => {
            for i in 1..n {
                let x = v[i];
                let mut j = i;
                while j > 0 && gt(&v[j - 1], &x) {
                    v[j] = v[j - 1];
                    j -= 1;
                }
                v[j] = x;
            }
        }
    }
}

/// .NET `PriorityDictionary`: lazy invalidation by serial number.
struct PDict {
    dict: crate::fxhash::FxHashMap<(usize, usize), (f64, u64)>,
    heap: Heap<((usize, usize), u64)>,
    serial: u64,
}

impl PDict {
    fn new() -> Self {
        PDict {
            dict: crate::fxhash::FxHashMap::default(),
            heap: Heap::new(),
            serial: 0,
        }
    }

    fn add(&mut self, e: (usize, usize), p: f64) {
        let same = self
            .dict
            .get(&e)
            .is_some_and(|x| x.0 == p || (x.0.is_nan() && p.is_nan()));
        if !same {
            self.serial += 1;
            self.dict.insert(e, (p, self.serial));
            self.heap.push((e, self.serial), p);
        }
    }

    fn contains(&self, e: (usize, usize)) -> bool {
        self.dict.contains_key(&e)
    }

    fn dequeue(&mut self) -> Option<(usize, usize)> {
        while let Some(((e, s), _)) = self.heap.pop() {
            if self.dict.get(&e).is_some_and(|x| x.1 == s) {
                self.dict.remove(&e);
                return Some(e);
            }
        }
        None
    }
}

/// Collapse preflight result.
struct Preflight {
    spokes: Vec<He>,
    add_to: Option<He>,
    new_cells: Vec<Vec<Point>>,
    pline_ae: Option<Vec<Point>>,
}

/// Mesh queries on top of [`DMesh`].
impl DMesh {
    fn he_out(&self, n: usize) -> Vec<He> {
        let mut v = Vec::with_capacity(self.node_edges[n].len());
        for &f in &self.node_edges[n] {
            if self.fnodes[f][0] == n {
                v.push((f, 0));
            } else {
                v.push((f, 1));
            }
        }
        v
    }

    fn cell_of(&self, h: He) -> isize {
        self.fcells[h.0][h.1]
    }

    fn opp_cell(&self, h: He) -> isize {
        self.fcells[h.0][1 - h.1]
    }

    fn smooth_geom(&self, h: He) -> Vec<Point> {
        let mut v = match &self.fsmooth[h.0] {
            Some(l) => l.clone(),
            None => vec![self.pts[self.fnodes[h.0][0]], self.pts[self.fnodes[h.0][1]]],
        };
        if h.1 == 1 {
            v.reverse();
        }
        v
    }

    /// Bearing of the first segment of [`DMesh::smooth_geom`], without
    /// building the polyline.
    fn he_bearing(&self, h: He) -> f64 {
        let (p0, p1) = match &self.fsmooth[h.0] {
            Some(l) => {
                if h.1 == 1 {
                    (l[l.len() - 1], l[l.len() - 2])
                } else {
                    (l[0], l[1])
                }
            }
            None => {
                let (a, b) = (self.pts[self.fnodes[h.0][0]], self.pts[self.fnodes[h.0][1]]);
                if h.1 == 1 { (b, a) } else { (a, b) }
            }
        };
        seg_bearing(p0, p1)
    }

    /// The half-edge of face `f` leaving node `n` (as [`DMesh::he_out`]).
    fn he_from(&self, n: usize, f: usize) -> He {
        if self.fnodes[f][0] == n {
            (f, 0)
        } else {
            (f, 1)
        }
    }

    fn nodes_to_he(&self, a: usize, b: usize) -> Option<He> {
        for &f in &self.node_edges[a] {
            let [x, y] = self.fnodes[f];
            if x == a && y == b {
                return Some((f, 0));
            }
            if y == a && x == b {
                return Some((f, 1));
            }
        }
        None
    }

    fn he_next(&self, h: He) -> Option<He> {
        let c = self.cell_of(h);
        if c < 0 {
            return None;
        }
        let n = self.fwd(h);
        self.cfaces[c as usize]
            .iter()
            .copied()
            .find(|&q| self.back(q) == n)
    }

    fn sorted_spokes(&self, e: usize, h: He) -> Vec<He> {
        let mut v = self.he_out(e);
        let b0 = self.he_bearing(h);
        net_sort(&mut v, |&s| {
            let b = self.he_bearing(s);
            if b < b0 { b + 2.0 * PI } else { b }
        });
        v
    }

    fn cell_skew(&self, c: usize) -> f32 {
        let cf = &self.cfaces[c];
        let bearing = |q: &He| seg_bearing(self.pts[self.back(*q)], self.pts[self.fwd(*q)]);
        const STACK: usize = 16;
        if cf.len() <= STACK {
            let mut br = [0.0f64; STACK];
            for (i, q) in cf.iter().enumerate() {
                br[i] = bearing(q);
            }
            skew_of_bearings(&br[..cf.len()])
        } else {
            let br: Vec<f64> = cf.iter().map(bearing).collect();
            skew_of_bearings(&br)
        }
    }

    fn node_face_length_error(&self, n: usize) -> f32 {
        let mut acc = 0.0f32;
        let mut k = 0u32;
        for &f in &self.node_edges[n] {
            let h = self.he_from(n, f);
            let t = self.ftarget[h.0];
            if t.is_nan() || t <= 0.0 || t as f64 > 1e8 {
                continue;
            }
            let [a, b] = self.fnodes[h.0];
            let mut r = dist(self.pts[a], self.pts[b]) / t as f64;
            r = if r < 1.0 { 1.0 / r - 1.0 } else { r - 1.0 };
            acc += (r * r) as f32;
            k += 1;
        }
        if k > 0 { acc / k as f32 } else { 0.0 }
    }

    fn node_loss(&mut self, n: usize, p: Point) -> f64 {
        let saved = self.pts[n];
        self.pts[n] = p;
        let mut l = 0.0;
        // The cells of `node_cells(n)`, in the same order, without a list.
        for &f in &self.node_edges[n] {
            let c = self.cell_of(self.he_from(n, f));
            if c >= 0 {
                l += (self.cell_skew(c as usize) as f64).powf(3.0);
            }
        }
        let e = self.node_face_length_error(n);
        l += 0.1 * e as f64;
        self.pts[n] = saved;
        l
    }

    fn cost_before_collapse(&self, spokes: &[He]) -> f64 {
        let mut s = 0.0f64;
        for &h in spokes {
            let c = self.cell_of(h);
            if c < 0 {
                continue;
            }
            s = s.max(self.cell_skew(c as usize) as f64);
        }
        net_cost(s, 0.0)
    }

    fn preflight(&self, h: He, add_to: Option<He>) -> Option<Preflight> {
        let e = self.back(h);
        let b = self.fwd(h);
        if self.is_fixed(e) {
            return None;
        }
        if self.node_state[e] >= 0 && self.fcons[h.0] != self.node_state[e] {
            return None;
        }
        let spokes = self.sorted_spokes(e, h);
        let add_to = add_to.map(|a| if self.back(a) != e { (a.0, 1 - a.1) } else { a });
        let mut pline_ae = None;
        if let Some(a) = add_to {
            let mut p = self.smooth_geom((a.0, 1 - a.1));
            p.pop();
            p.extend(self.smooth_geom(spokes[0]));
            pline_ae = Some(p);
        }
        let mut new_cells = Vec::new();
        let mut degenerate = 0usize;
        let minus_last = |mut v: Vec<Point>| {
            v.pop();
            v
        };
        for &s in &spokes {
            let c = self.cell_of(s);
            if c < 0 {
                continue;
            }
            let mut pp: Vec<Point> = Vec::new();
            let mut qq: Vec<Point> = Vec::new();
            let (mut n_items, mut n_free) = (0, 0);
            for &q in &self.cfaces[c as usize] {
                if q.0 == h.0 {
                    continue;
                }
                let (x, y) = (self.back(q), self.fwd(q));
                if let (Some(a), Some(pl)) = (add_to, &pline_ae)
                    && q.0 == a.0
                {
                    if q.1 == a.1 {
                        pp.push(self.pts[b]);
                        let mut r = pl.clone();
                        r.reverse();
                        qq.extend(minus_last(r));
                    } else {
                        pp.push(self.pts[x]);
                        qq.extend(minus_last(pl.clone()));
                    }
                } else if x == e {
                    pp.push(self.pts[b]);
                    match self.nodes_to_he(b, y) {
                        Some(g) => qq.extend(minus_last(self.smooth_geom(g))),
                        None => qq.push(self.pts[b]),
                    }
                } else if y == e {
                    pp.push(self.pts[x]);
                    match self.nodes_to_he(x, b) {
                        Some(g) => qq.extend(minus_last(self.smooth_geom(g))),
                        None => qq.push(self.pts[x]),
                    }
                } else {
                    pp.push(self.pts[x]);
                    qq.extend(minus_last(self.smooth_geom(q)));
                }
                if self.fcons[q.0] == FREE {
                    n_free += 1;
                }
                n_items += 1;
            }
            if n_items < 3 {
                degenerate += 1;
                if n_free == 0 {
                    return None;
                }
                continue;
            }
            if self_intersects(&pp) || self_intersects(&qq) {
                return None;
            }
            if (-ring_area_neg(&pp)) / open_length(&pp).powf(2.0) <= 1e-6 {
                return None;
            }
            if -ring_area_neg(&qq) <= 0.0 {
                return None;
            }
            new_cells.push(pp);
        }
        if degenerate > new_cells.len() {
            return None;
        }
        Some(Preflight {
            spokes,
            add_to,
            new_cells,
            pline_ae,
        })
    }

    /// `(cost, preflight, merge face)` of operation `h` (orient 2 = merge).
    fn op_cost(&self, h: He) -> (f64, Option<Preflight>, Option<usize>) {
        if h.1 < 2 {
            let e = self.back(h);
            let before = self.cost_before_collapse(&self.sorted_spokes(e, h));
            if self.is_fixed(e) {
                return (MAXD - before, None, None);
            }
            let c = self.fcons[h.0];
            if self.node_state[e] >= 0 && c < 0 {
                return (MAXD - before, None, None);
            }
            let add_to = if c >= 0 {
                self.he_out(e)
                    .into_iter()
                    .find(|&s| s != h && self.fcons[s.0] == c)
            } else {
                None
            };
            let Some(pf) = self.preflight(h, add_to) else {
                return (MAXD - before, None, None);
            };
            let mut s = 0.0f64;
            for p in &pf.new_cells {
                s = s.max(poly_skew(p) as f64);
            }
            let sr = match &pf.pline_ae {
                Some(pl) => ring_area_neg(pl).abs() / open_length(pl).powf(2.0),
                None => 0.0,
            };
            (net_cost(s, sr) - before, Some(pf), None)
        } else {
            let f = h.0;
            if self.fcons[f] >= 0 {
                return (MAXD, None, Some(f));
            }
            let [a, b] = self.fcells[f];
            let mut before = 0.0f64;
            for c in [a, b] {
                if c >= 0 {
                    before = before.max(self.cell_skew(c as usize) as f64);
                }
            }
            let before = net_cost(before, 0.0);
            if a < 0 || b < 0 {
                return (MAXD - before, None, Some(f));
            }
            let (a, b) = (a as usize, b as usize);
            if self.cfaces[a].len() + self.cfaces[b].len() - 2 > 4 {
                return (MAXD - before, None, Some(f));
            }
            let mut poly = Vec::new();
            for c in [b, a] {
                let l = &self.cfaces[c];
                let mut k = l.iter().position(|q| q.0 == f).unwrap_or(0);
                for _ in 0..l.len() - 1 {
                    poly.push(self.pts[self.fwd(l[k])]);
                    k = (k + 1) % l.len();
                }
            }
            (
                net_cost(poly_skew(&poly) as f64, 0.0) - before,
                None,
                Some(f),
            )
        }
    }

    fn set_face_node(&mut self, f: usize, o: usize, n: usize) {
        let old = self.fnodes[f][o];
        if let Some(k) = self.node_edges[old].iter().position(|&g| g == f) {
            self.node_edges[old].remove(k);
        }
        self.fnodes[f][o] = n;
        self.node_edges[n].push(f);
    }

    fn cell_remove_face(&mut self, c: usize, f: usize) {
        if let Some(k) = self.cfaces[c].iter().position(|q| q.0 == f) {
            let q = self.cfaces[c].remove(k);
            if self.fcells[f][q.1] == c as isize {
                self.fcells[f][q.1] = MISSING;
            }
        }
    }

    fn merge_cells(&mut self, f: usize) -> Option<usize> {
        let [a, b] = self.fcells[f];
        if a < 0 || b < 0 {
            return None;
        }
        let (a, b) = (a as usize, b as usize);
        let start = self.he_next((f, 0))?;
        let mut he = start;
        let mut list = Vec::new();
        for _ in 0..64 {
            list.push(he);
            he = self.he_next(he)?;
            if he.0 == f {
                he = self.he_next((he.0, 1 - he.1))?;
            }
            if he == start {
                break;
            }
        }
        self.cfaces[a] = list.clone();
        self.cdel[b] = true;
        for &(g, o) in &self.cfaces[b].clone() {
            if self.fcells[g][o] == b as isize {
                self.fcells[g][o] = MISSING;
            }
        }
        for &(g, o) in &list {
            self.fcells[g][o] = a as isize;
        }
        self.fcells[f][0] = MISSING;
        self.fcells[f][1] = MISSING;
        self.delete_face(f);
        Some(a)
    }

    fn do_collapse(&mut self, pf: &Preflight) {
        let h0 = pf.spokes[0];
        let e = self.back(h0);
        let b = self.fwd(h0);
        let side = self.fcells[h0.0];
        for &s in &pf.spokes {
            if self.fwd(s) == b {
                let c = self.cell_of(s);
                if c >= 0 {
                    self.cell_remove_face(c as usize, s.0);
                }
                let c = self.opp_cell(s);
                if c >= 0 {
                    self.cell_remove_face(c as usize, s.0);
                }
                continue;
            }
            self.set_face_node(s.0, s.1, b);
            if Some(s) == pf.add_to {
                let mut pl = pf.pline_ae.clone().unwrap_or_default();
                if s.1 == 0 {
                    pl.reverse();
                }
                self.fsmooth[s.0] = Some(pl);
            } else {
                self.fsmooth[s.0] = None;
            }
        }
        for j in 0..2 {
            let c = side[(h0.1 + j) % 2];
            if c < 0 || self.cdel[c as usize] || self.cfaces[c as usize].len() > 2 {
                continue;
            }
            let faces = self.cfaces[c as usize].clone();
            for q in faces {
                if self.fcons[q.0] == FREE && self.opp_cell(q) >= 0 {
                    self.merge_cells(q.0);
                    break;
                }
            }
        }
        self.delete_face(h0.0);
        self.node_del[e] = true;
    }

    // --- sliding (RAS2025 "SlideNodeBounds", "CheckValidMove") ---

    fn slide_bounds(&self, n: usize, buf: f64) -> Option<(f64, f64)> {
        let s = self.node_state[n];
        if s < 0 {
            return None;
        }
        let c = &self.constraints[s as usize];
        let (_, seg, fr) = self.node_on[n];
        let t0 = c.along(seg, fr);
        let (mut lo, mut hi) = (-1.0f64, -1.0f64);
        for &f in &self.node_edges[n] {
            if self.fcons[f] != s {
                continue;
            }
            let [a, b] = self.fnodes[f];
            let m = if a == n { b } else { a };
            let pm = if self.node_state[m] == s {
                self.node_on[m]
            } else {
                c.nearest(self.pts[m])
            };
            let tm = c.along(pm.1, pm.2);
            if tm < t0 {
                lo = tm;
            } else if tm > t0 {
                hi = tm;
            } else {
                return None;
            }
        }
        let has_lo = lo >= 0.0;
        if !has_lo {
            lo = 0.0;
        }
        let has_hi = hi >= 0.0;
        if !has_hi {
            hi = c.length();
        }
        if has_lo {
            lo = t0.min(((1.0 - buf) * lo + buf * hi.min(t0)).max(lo));
        }
        if has_hi {
            hi = t0.max(((1.0 - buf) * hi + buf * lo.max(t0)).min(hi));
        }
        Some((lo, hi))
    }

    fn valid_move(&self, n: usize, p: Point) -> bool {
        let mut s = self.he_out(n);
        s.sort_by(|a, b| self.he_bearing(*a).total_cmp(&self.he_bearing(*b)));
        let k = s.len();
        for i in 0..k {
            let c = self.cell_of(s[i]);
            if c < 0 {
                continue;
            }
            let j = (i + 1) % k;
            let (a, b) = (self.fwd(s[i]), self.fwd(s[j]));
            let cr = |p: Point, q: Point, r: Point| {
                (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])
            };
            if !(cr(p, self.pts[a], self.pts[b]) > 0.0) {
                return false;
            }
            if self.cfaces[c as usize].len() > 3 {
                let Some(nx) = self.he_next(s[i]) else {
                    return false;
                };
                let a3 = self.fwd(nx);
                if !(cr(p, self.pts[a], self.pts[a3]) > 0.0) {
                    return false;
                }
                let flip = (s[j].0, 1 - s[j].1);
                let c2 = self.cell_of(flip);
                if c2 >= 0
                    && let Some(b4) = self.cfaces[c2 as usize]
                        .iter()
                        .copied()
                        .find(|&h| self.fwd(h) == self.back(flip))
                        .map(|h| self.back(h))
                    && !(cr(p, self.pts[b4], self.pts[b]) > 0.0)
                {
                    return false;
                }
            }
        }
        true
    }

    /// Constrained faces at `n` follow their constraint between their nodes.
    fn update_smooth(&mut self, n: usize) {
        for f in self.node_edges[n].clone() {
            let s = self.fcons[f];
            if s < 0 {
                continue;
            }
            self.fsmooth[f] = None;
        }
    }

    fn slide_node(&mut self, n: usize, pop: (Point, usize, f64)) -> bool {
        if pop.0 == self.pts[n] {
            return false;
        }
        if !self.valid_move(n, pop.0) {
            return false;
        }
        let Some((lo, hi)) = self.slide_bounds(n, 0.0) else {
            return false;
        };
        let c = &self.constraints[self.node_state[n] as usize];
        let t = c.along(pop.1, pop.2);
        if t < lo || t > hi {
            return false;
        }
        self.node_on[n] = pop;
        self.pts[n] = pop.0;
        self.update_smooth(n);
        true
    }
}

/// RAS2025 "Polygon.ComputeArea" (negative for counter-clockwise).
fn ring_area_neg(r: &[Point]) -> f64 {
    ring_area(r)
}

/// RAS2025 "univariate minimizer": `(xOpt, fOpt, x tolerance stop,
/// low, high)`.
fn minimize(
    loss: &mut dyn FnMut(f64) -> f64,
    x0: f64,
    l: f64,
    u: f64,
    abs_xtol: f64,
) -> (f64, f64, bool, f64, f64) {
    let ftol = 1e-10;
    let mut xtol = 0.001 * (u - l);
    if abs_xtol > 0.0 {
        xtol = xtol.min(abs_xtol);
    }
    let mut h = 0.01 * (u - l);
    let f0 = loss(x0);
    let (mut b, mut fb) = (x0, f0);
    let (mut lo, mut hi, mut flo, mut fhi) = (b, b, fb, fb);
    let mut moved = false;
    if lo != l {
        loop {
            lo = l.max(b - h);
            flo = loss(lo);
            if !(flo < fb) {
                break;
            }
            hi = b;
            fhi = fb;
            moved = true;
            b = lo;
            fb = flo;
            if lo == l {
                break;
            }
            h *= 2.0;
        }
    }
    if hi < x0 && f0 - fhi <= ftol {
        hi = x0;
        fhi = f0;
    }
    if !moved {
        if hi == u {
        } else {
            loop {
                hi = u.min(b + h);
                fhi = loss(hi);
                if !(fhi < fb) {
                    break;
                }
                lo = b;
                flo = fb;
                b = hi;
                fb = fhi;
                if hi == u {
                    break;
                }
                h *= 2.0;
            }
            if lo > x0 && f0 - flo <= ftol {
                lo = x0;
                flo = f0;
            }
        }
    }
    let mut w = hi - lo;
    let mut xstop = true;
    let mut fmin = flo.min(fhi);
    let (mut x1, mut x2, mut f1, mut f2);
    if w > xtol {
        let r = (5f64.sqrt() - 1.0) / 2.0;
        let c = (3.0 - 5f64.sqrt()) / 2.0;
        let n = ((xtol / w).ln() / r.ln()).ceil() as i64;
        x1 = lo + c * w;
        x2 = lo + r * w;
        f1 = loss(x1);
        f2 = loss(x2);
        for _ in 0..(n - 1).max(0) {
            let fmax = flo.max(f1).max(f2.max(fhi));
            fmin = flo.min(f1).min(f2.min(fhi));
            if fmax - fmin <= ftol {
                xstop = false;
                break;
            }
            let mut d = f1 - f2;
            if f0 - f1.min(f2) <= ftol {
                if x0 < x1 {
                    d = -1.0;
                } else if x0 > x2 {
                    d = 1.0;
                }
            }
            if d < 0.0 {
                hi = x2;
                fhi = f2;
                x2 = x1;
                f2 = f1;
                w *= r;
                x1 = lo + c * w;
                f1 = loss(x1);
            } else {
                lo = x1;
                flo = f1;
                x1 = x2;
                f1 = f2;
                w *= r;
                x2 = lo + r * w;
                f2 = loss(x2);
            }
        }
        if xstop {
            if f0 - fmin > ftol {
                let d = f1 - f2;
                if d < -ftol {
                    hi = x2;
                    fhi = f2;
                } else if d > ftol {
                    lo = x1;
                    flo = f1;
                } else {
                    xstop = false;
                }
            } else {
                xstop = false;
            }
        }
    } else {
        x1 = lo;
        f1 = flo;
        x2 = hi;
        f2 = fhi;
    }
    let (xo, fo) = if f0 - fmin < ftol {
        (x0, f0)
    } else if lo == l {
        (lo, flo)
    } else if hi == u {
        (hi, fhi)
    } else if f1 < f2 {
        (x1, f1)
    } else {
        (x2, f2)
    };
    (xo, fo, xstop, lo, hi)
}

fn optimize_sliding(m: &mut DMesh, n: usize) -> bool {
    let k = m.node_state[n] as usize;
    let Some((lo, hi)) = m.slide_bounds(n, 0.1) else {
        return false;
    };
    if lo == hi {
        return false;
    }
    let c = m.constraints[k].clone();
    let (_, seg, fr) = m.node_on[n];
    let t0 = c.along(seg, fr);
    let mut loss = |s: f64| {
        let p = c.at(s).0;
        m.node_loss(n, p)
    };
    let (mut xo, fo, xstop, xl, xh) = minimize(&mut loss, t0, lo, hi, -1.0);
    if xstop {
        let pop = c.at(xo);
        let g = dist(c.line[pop.1], c.line[pop.1 + 1]);
        let a = xo - pop.2 * g;
        let b = xo + (1.0 - pop.2) * g;
        let mut best = fo;
        if a >= xl {
            let fa = loss(a);
            if fa <= best + 0.01 {
                best = fa;
                xo = a;
            }
        }
        if b <= xh {
            let fb = loss(b);
            if fb <= best + 0.01 {
                xo = b;
            }
        }
    }
    if xo != t0 {
        let pop = c.at(xo);
        m.slide_node(n, pop);
        return true;
    }
    false
}

fn optimize_free(m: &mut DMesh, n: usize) -> bool {
    let p0 = m.pts[n];
    let mut bx = [p0[0], p0[1], p0[0], p0[1]];
    for h in m.he_out(n) {
        let q = m.pts[m.fwd(h)];
        bx[0] = bx[0].min(q[0]);
        bx[1] = bx[1].min(q[1]);
        bx[2] = bx[2].max(q[0]);
        bx[3] = bx[3].max(q[1]);
    }
    let xtol = 0.001 * (bx[2] - bx[0]).min(bx[3] - bx[1]);
    let mut x = p0;
    let along = |m: &mut DMesh, v: [f64; 2], x: &mut Point| -> bool {
        let foot = *x;
        let (mut tmax, mut tmin) = (MAXD, -MAXD);
        if v[0] > 0.0 {
            tmax = tmax.min((bx[2] - x[0]) / v[0]);
            tmin = tmin.max((bx[0] - x[0]) / v[0]);
        }
        if v[1] > 0.0 {
            tmax = tmax.min((bx[3] - x[1]) / v[1]);
            tmin = tmin.max((bx[1] - x[1]) / v[1]);
        }
        let mut loss = |t: f64| m.node_loss(n, [foot[0] + t * v[0], foot[1] + t * v[1]]);
        let (s, _, _, _, _) = minimize(&mut loss, 0.0, tmin, tmax, xtol);
        if s != 0.0 {
            *x = [foot[0] + s * v[0], foot[1] + s * v[1]];
            true
        } else {
            false
        }
    };
    let mut iters = 0;
    while iters < 100 && (along(m, [1.0, 0.0], &mut x) || along(m, [0.0, 1.0], &mut x)) {
        iters += 1;
    }
    if x != p0 {
        if m.valid_move(n, x) {
            m.pts[n] = x;
            m.update_smooth(n);
        }
        return true;
    }
    false
}

fn update_moves(
    m: &DMesh,
    pq: &mut PDict,
    node_set: &crate::fxhash::FxHashSet<usize>,
    n: usize,
    update: bool,
) {
    for he in m.he_out(n) {
        let valid = |h: He| {
            if h.1 == 2 {
                node_set.contains(&m.fnodes[h.0][0]) || node_set.contains(&m.fnodes[h.0][1])
            } else {
                node_set.contains(&m.back(h)) || node_set.contains(&m.fwd(h))
            }
        };
        if valid(he) && (update || !pq.contains(he)) {
            pq.add(he, m.op_cost(he).0);
        }
        let g = (he.0, 1 - he.1);
        if valid(g) && (update || !pq.contains(g)) {
            pq.add(g, m.op_cost(g).0);
        }
        let u = (he.0, 2);
        if valid(u) && (update || !pq.contains(u)) {
            pq.add(u, m.op_cost(u).0);
        }
    }
}

fn optimize_adaptive(m: &mut DMesh, nodes: &[usize], max_ops: usize, stats: &mut CartStats) {
    if max_ops == 0 {
        return;
    }
    let mut budget = 20 * max_ops;
    let node_set: crate::fxhash::FxHashSet<usize> = nodes.iter().copied().collect();
    let mut pq = PDict::new();
    for &n in nodes {
        if !m.node_del[n] {
            update_moves(m, &mut pq, &node_set, n, false);
        }
    }
    while budget > 0 {
        let Some(h) = pq.dequeue() else { break };
        let valid = if h.1 == 2 {
            node_set.contains(&m.fnodes[h.0][0]) || node_set.contains(&m.fnodes[h.0][1])
        } else {
            node_set.contains(&m.back(h)) || node_set.contains(&m.fwd(h))
        };
        if !m.fdel[h.0] && valid {
            let (cost, pf, mf) = m.op_cost(h);
            if cost >= 0.0 {
                break;
            }
            let mut touched: Vec<usize> = Vec::new();
            if let Some(pf) = pf {
                let e = m.back(pf.spokes[0]);
                let mut cells = Vec::new();
                for &s in &pf.spokes {
                    let c = m.cell_of(s);
                    if c < 0 {
                        continue;
                    }
                    cells.push(c as usize);
                    if m.cfaces[c as usize].len() == 3
                        && let Some(nx) = m.he_next(s)
                    {
                        let c2 = m.opp_cell(nx);
                        if c2 >= 0 {
                            cells.push(c2 as usize);
                        }
                    }
                }
                for c in cells {
                    for &q in &m.cfaces[c] {
                        let v = m.fwd(q);
                        if v != e && !touched.contains(&v) {
                            touched.push(v);
                        }
                    }
                }
                m.do_collapse(&pf);
                stats.collapsed_faces += 1;
            } else if let Some(f) = mf
                && let Some(k) = m.merge_cells(f)
            {
                touched = m.ring(k);
                stats.merged_faces += 1;
            }
            for v in touched {
                if !m.node_del[v] {
                    update_moves(m, &mut pq, &node_set, v, true);
                }
            }
        }
        budget -= 1;
    }
}

/// RAS2025 "CleanPerimeterCombined" on the band nodes added after node
/// `node_count`.
pub fn clean_perimeter(
    m: &mut DMesh,
    node_count: usize,
    sf: &SizeFunction,
    stats: &mut CartStats,
) -> Result<(), String> {
    let _ = sf;
    let mut s1: Vec<usize> = Vec::new();
    let mut seen: crate::fxhash::FxHashSet<usize> = crate::fxhash::FxHashSet::default();
    for f in 0..m.fnodes.len() {
        if m.fdel[f] {
            continue;
        }
        let [a, b] = m.fnodes[f];
        if a >= node_count && b >= node_count && (m.fcells[f][0] < 0 || m.fcells[f][1] < 0) {
            for v in [a, b] {
                if seen.insert(v) {
                    s1.push(v);
                }
            }
        }
    }
    optimize_adaptive(m, &s1, 4 * s1.len(), stats);
    let s2: Vec<usize> = (node_count..m.pts.len())
        .filter(|&i| !m.node_del[i] && !m.is_fixed(i))
        .collect();
    for _ in 0..10 {
        let mut moved = 0;
        for &n in &s2 {
            if m.node_del[n] {
                continue;
            }
            let st = m.node_state[n];
            if st >= 0 {
                if optimize_sliding(m, n) {
                    moved += 1;
                }
            } else if st == FREE && optimize_free(m, n) {
                moved += 1;
            }
            let _ = FIXED;
        }
        if moved == 0 {
            break;
        }
    }
    optimize_adaptive(m, &s2, 5 * s2.len(), stats);
    let _ = segs_meet;
    Ok(())
}
