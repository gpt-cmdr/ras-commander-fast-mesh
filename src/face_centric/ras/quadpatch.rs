//! RAS2025's quad-region interior (v5): row counts, the Coons map in
//! harmonic space, structured blocks and their stitching.
//!
//! Independent implementation of the behavior of RAS2025 0.1.0.5048's quad
//! patch. The four sides are mapped into harmonic space
//! ([`super::quadmap::QuadMap`]) and a Coons (transfinite) patch over them,
//! indexed by the side nodes, gives every unit coordinate a harmonic point;
//! the composite map `T(Coons(u, v))` places the nodes. The number of nodes
//! along and across can change through the patch: it follows a size function
//! diffused from the side node spacings, sampled on iso-lines of the map and
//! relaxed with the region's size tolerance. Each band of constant counts is
//! a Cartesian block in unit space; neighbouring blocks are stitched by
//! triangles, and stitched triangle pairs are merged back into quads.

use super::quadbank::nearest;
use super::quadmap::{QuadMap, length};
use super::tin::{SUPER, Tin, cross, dist};
use crate::geom::Point;
use std::collections::HashMap;

/// One side of the patch, in ring direction (S west to east, E south to
/// north, N east to west, W north to south).
#[derive(Debug, Clone)]
pub struct PatchSide {
    /// Raw polyline (the side's arcs joined).
    pub smooth: Vec<Point>,
    /// Node string (the side's facepoints).
    pub nodes: Vec<Point>,
}

/// Node strings of the ring arcs, for the size functions.
#[derive(Debug, Clone)]
pub struct RingArc {
    /// Node string in the ring direction.
    pub nodes: Vec<Point>,
    /// Whether the arc is reversed relative to the ring.
    pub reversed: bool,
    /// Side index (0 S, 1 E, 2 N, 3 W).
    pub side: usize,
}

#[derive(Debug, Clone, Copy)]
struct DivCount {
    fraction: f64,
    count: usize,
    fractional: f64,
}

impl DivCount {
    fn new(fraction: f64, count: usize, fractional: f64) -> Self {
        DivCount {
            fraction,
            count,
            fractional: if fractional > 0.0 {
                fractional
            } else {
                count as f64
            },
        }
    }
}

/// A side polyline in harmonic space with its node stations.
struct CoonsLine {
    poly: Vec<Point>,
    d: Vec<f64>,
    /// Sequential arc length at each vertex, and segment lengths.
    c: Vec<f64>,
    len: Vec<f64>,
}

fn distance_along(poly: &[Point], seg: usize, frac: f64) -> f64 {
    let mut s = 0.0;
    for k in 0..seg {
        s += dist(poly[k], poly[k + 1]);
    }
    s + dist(poly[seg], poly[seg + 1]) * frac
}

impl CoonsLine {
    fn new(poly: Vec<Point>, nodes: &[Point], rev: bool) -> Self {
        let mut nodes = nodes.to_vec();
        if rev {
            nodes.reverse();
        }
        let n = nodes.len();
        let mut d = vec![0.0; n];
        d[n - 1] = length(&poly);
        for k in 1..n.saturating_sub(1) {
            let p = nearest(&poly, nodes[k]);
            d[k] = distance_along(&poly, p.seg, p.frac);
        }
        let len: Vec<f64> = poly.windows(2).map(|w| dist(w[0], w[1])).collect();
        let mut c = Vec::with_capacity(poly.len());
        let mut acc = 0.0;
        c.push(acc);
        for &l in &len {
            acc += l;
            c.push(acc);
        }
        CoonsLine { poly, d, c, len }
    }

    /// [`point_at_distance`] with the cumulative lengths precomputed (the
    /// same sequential sums, so the same result).
    fn point_at(&self, d: f64) -> Point {
        let ns = self.len.len();
        // First segment whose end lies beyond d.
        let s = self.c[1..].partition_point(|&e| e <= d);
        if s >= ns {
            return self.poly[ns];
        }
        let (a, b) = (self.poly[s], self.poly[s + 1]);
        if d == self.c[s] {
            return a;
        }
        let t = (d - self.c[s]) / self.len[s];
        [a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])]
    }

    fn at(&self, s: f64) -> Point {
        let n = self.d.len();
        if n == 1 {
            return self.poly[0];
        }
        let k = (n - 1) as f64 * s;
        let i = (k as usize).min(n - 2);
        let f = k - i as f64;
        let d = (1.0 - f) * self.d[i] + f * self.d[i + 1];
        self.point_at(d)
    }
}

/// The interior map: Coons patch in harmonic space, then the harmonic map.
pub struct PatchMap<'a> {
    pub map: &'a QuadMap,
    c0: CoonsLine,
    c1: CoonsLine,
    d0: CoonsLine,
    d1: CoonsLine,
}

fn sc(p: Point, s: f64) -> Point {
    [p[0] * s, p[1] * s]
}
fn ad(p: Point, q: Point) -> Point {
    [p[0] + q[0], p[1] + q[1]]
}

impl<'a> PatchMap<'a> {
    pub fn new(map: &'a QuadMap, sides: &[PatchSide; 4]) -> Result<Self, String> {
        let batch = |pts: &[Point]| -> Result<Vec<Point>, String> {
            let mut st = 0usize;
            pts.iter().map(|&p| map.reverse(p, &mut st)).collect()
        };
        let mut hs: Vec<Vec<Point>> = Vec::new();
        let mut hn: Vec<Vec<Point>> = Vec::new();
        for i in 0..4 {
            let mut s = batch(&sides[i].smooth)?;
            let mut n = batch(&sides[i].nodes)?;
            if i > 0 {
                s[0] = *hs[i - 1].last().unwrap();
                n[0] = *hn[i - 1].last().unwrap();
            }
            hs.push(s);
            hn.push(n);
        }
        hs[0][0] = *hs[3].last().unwrap();
        hn[0][0] = *hn[3].last().unwrap();
        let rev = |v: &Vec<Point>| {
            let mut w = v.clone();
            w.reverse();
            w
        };
        Ok(PatchMap {
            map,
            c0: CoonsLine::new(hs[0].clone(), &hn[0], false),
            d1: CoonsLine::new(hs[1].clone(), &hn[1], false),
            c1: CoonsLine::new(rev(&hs[2]), &hn[2], true),
            d0: CoonsLine::new(rev(&hs[3]), &hn[3], true),
        })
    }

    /// The Coons point (harmonic space) of unit `(x, y)`.
    pub fn coons(&self, x: f64, y: f64) -> Point {
        let p1 = ad(sc(self.c0.at(x), 1.0 - y), sc(self.c1.at(x), y));
        let p2 = ad(sc(self.d0.at(y), 1.0 - x), sc(self.d1.at(y), x));
        let c0f = self.c0.poly[0];
        let c0l = *self.c0.poly.last().unwrap();
        let c1f = self.c1.poly[0];
        let c1l = *self.c1.poly.last().unwrap();
        let p3 = ad(
            ad(
                ad(sc(c0f, (1.0 - x) * (1.0 - y)), sc(c0l, x * (1.0 - y))),
                sc(c1f, (1.0 - x) * y),
            ),
            sc(c1l, x * y),
        );
        ad(ad(p1, p2), sc(p3, -1.0))
    }

    /// One point of `T(Coons(uv))` with a fresh walk hint.
    pub fn full(&self, uv: Point) -> Result<Point, String> {
        self.map.t(self.coons(uv[0], uv[1]))
    }

    /// A batch of `T(Coons(uv))` (the walk hint carried along).
    pub fn full_batch(&self, uv: &[Point]) -> Result<Vec<Point>, String> {
        let h: Vec<Point> = uv.iter().map(|p| self.coons(p[0], p[1])).collect();
        let mut t = 0isize;
        h.iter().map(|&q| self.map.forward(q, &mut t)).collect()
    }
}

// ---------------------------------------------------------------------------
// Size functions and counts.

/// RAS2025 `TinSizeFunction` from node sizes on a ring (linear queries).
struct SizeTin {
    tin: Tin,
    hint: std::cell::Cell<usize>,
}

impl SizeTin {
    fn build(ring: &[Point], z: &[f64]) -> Result<SizeTin, String> {
        // Clockwise ring (meshed side on the right).
        let mut r: Vec<Point> = ring.to_vec();
        let mut zr: Vec<(f64, f64)> = z.iter().map(|&v| (v, f64::NAN)).collect();
        r.reverse();
        zr.reverse();
        let mut tin = Tin::compute_with(&[r], &[zr], &[], &[], None)?;
        super::sizefn::interior_fill(&mut tin, &|_| super::sizefn::Params {
            target: f64::NAN,
            stretch: 0.7,
        })?;
        let mut vals = tin.z.clone();
        vals.resize(tin.pts.len(), f64::NAN);
        for v in vals.iter_mut().take(SUPER) {
            *v = f64::NAN;
        }
        super::quadmap::solve_laplacian(&tin, &mut vals)?;
        for v in vals.iter_mut() {
            if v.is_nan() {
                *v = 1e8;
            }
        }
        tin.z = vals;
        Ok(SizeTin {
            tin,
            hint: std::cell::Cell::new(0),
        })
    }

    fn query(&self, p: Point) -> f64 {
        let Some(t) = self.tin.locate(p, self.hint.get()) else {
            return -9999.0;
        };
        self.hint.set(t);
        let w = self.tin.weights(t, p);
        let r = self.tin.tris[t].p;
        self.tin.z[r[0]] * w[0] + self.tin.z[r[1]] * w[1] + self.tin.z[r[2]] * w[2]
    }
}

/// RAS2025 `FractionalCountBySizeFunction` (straight distances).
fn fractional_count(poly: &[Point], sf: &SizeTin) -> Result<f64, String> {
    let n = poly.len();
    let mut cum = Vec::with_capacity(n);
    let mut acc = 0.0;
    cum.push(0.0);
    for w in poly.windows(2) {
        acc += dist(w[0], w[1]);
        cum.push(acc);
    }
    let total = acc;
    let d2 = |a: Point, b: Point| (a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]);
    let mut i = 1usize;
    let mut pt = poly[0];
    let mut pos = 0.0f64;
    let mut count = 1.0;
    for _ in 0..1_000_000 {
        let along = cum[i] - dist(pt, poly[i]);
        let remain = total - along;
        let h = sf.query(pt);
        let r = remain / h;
        if r <= 1.0 {
            return Ok(count + r);
        }
        let f = if d2(pt, poly[i]) > h * h {
            (pos % 1.0) + h / dist(poly[i], poly[i - 1])
        } else {
            while i < n && d2(pt, poly[i]) < h * h {
                i += 1;
                if i == n {
                    return Ok(count + d2(pt, poly[n - 1]).sqrt() / h);
                }
            }
            let d0 = dist(poly[i - 1], pt);
            let d1 = dist(poly[i], pt);
            (h - d0) / (d1 - d0)
        };
        pos = (i - 1) as f64 + f;
        pt = ad(sc(poly[i - 1], 1.0 - f), sc(poly[i], f));
        count += 1.0;
    }
    Err("fractional count did not terminate".into())
}

fn filter_transitions(list: &mut [DivCount], filter: f64) {
    let n = list.len();
    if n < 4 {
        return;
    }
    let mut a: Vec<f64> = (0..n)
        .map(|k| {
            if (1..n - 2).contains(&k) {
                list[k].fractional
            } else {
                list[k].count as f64
            }
        })
        .collect();
    let mut b = a.clone();
    for _ in 0..1001 {
        for j in 1..=n - 3 {
            let avg = 0.5 * (a[j - 1] + a[j + 1]);
            let e_keep = (list[j].fractional / a[j] - 1.0).abs();
            let e_avg = (list[j].fractional / avg - 1.0).abs();
            b[j] = if e_avg < e_keep || e_avg < filter {
                avg
            } else {
                a[j]
            };
        }
        std::mem::swap(&mut a, &mut b);
    }
    for k in 1..=n - 3 {
        list[k].count = (a[k].round_ties_even() as usize).max(2);
    }
}

#[allow(clippy::too_many_arguments)]
fn counts_by_scale(
    pm: &PatchMap,
    fa: usize,
    fb: usize,
    sf: &SizeTin,
    nom: usize,
    x_aligned: bool,
    filter: f64,
) -> Result<Vec<DivCount>, String> {
    let m = fa.max(fb);
    let mut l: Vec<DivCount> = Vec::with_capacity(nom + 1);
    for i in 0..nom {
        let s = i as f64 / (nom - 1) as f64;
        let mut poly = Vec::with_capacity(m);
        for j in 0..m {
            let t = j as f64 / (m - 1) as f64;
            poly.push(pm.full(if x_aligned { [t, s] } else { [s, t] })?);
        }
        let fc = fractional_count(&poly, sf)?;
        l.push(DivCount::new(
            s,
            (fc.round_ties_even() as i64).max(2) as usize,
            fc.max(1.51),
        ));
    }
    l[0].count = fa;
    l[nom - 1] = DivCount::new(0.9999, fb, 0.0);
    l.push(DivCount::new(1.01, fb, 0.0));
    if filter > 0.0 {
        filter_transitions(&mut l, filter);
    }
    let mut out = Vec::new();
    for k in 0..l.len() {
        if k == 0 || k + 1 >= l.len() || l[k].count != l[k - 1].count {
            out.push(l[k]);
        }
    }
    Ok(out)
}

/// The two size functions from the side node spacings: `ns` from E and W,
/// `ew` from S and N (RAS2025 quad size-function inference).
fn size_functions(ring: &[RingArc]) -> Result<(SizeTin, SizeTin), String> {
    let mut pts: Vec<Point> = Vec::new();
    let mut zns: Vec<f64> = Vec::new();
    let mut zew: Vec<f64> = Vec::new();
    let nanmin = |a: f64, b: f64| {
        if a.is_nan() {
            b
        } else if b.is_nan() {
            a
        } else {
            a.min(b)
        }
    };
    let nra = ring.len();
    for (r, arc) in ring.iter().enumerate() {
        // Spacing per node on the arc's own string, then oriented.
        let mut own = arc.nodes.clone();
        if arc.reversed {
            own.reverse();
        }
        let n = own.len();
        let mut z: Vec<f64> = (0..n)
            .map(|k| {
                if k == 0 {
                    dist(own[0], own[1]) as f32 as f64
                } else if k == n - 1 {
                    dist(own[n - 2], own[n - 1]) as f32 as f64
                } else {
                    (0.5f32 * (dist(own[k - 1], own[k + 1]) as f32)) as f64
                }
            })
            .collect();
        if arc.reversed {
            z.reverse();
        }
        for k in 0..n {
            let node = if k == n - 1 && r + 1 == nra {
                0
            } else if k > 0 || pts.is_empty() {
                pts.push(arc.nodes[k]);
                zns.push(f64::NAN);
                zew.push(f64::NAN);
                pts.len() - 1
            } else {
                pts.len() - 1
            };
            let zk = z[k] as f32 as f64;
            if zk.is_finite() {
                if arc.side % 2 == 1 {
                    zns[node] = nanmin(zns[node], zk);
                } else {
                    zew[node] = nanmin(zew[node], zk);
                }
            }
        }
    }
    Ok((SizeTin::build(&pts, &zns)?, SizeTin::build(&pts, &zew)?))
}

// ---------------------------------------------------------------------------
// The patch mesh.

#[derive(Debug, Clone, Copy)]
pub struct Face {
    pub a: usize,
    pub b: usize,
    /// Cell on the left of `a -> b`, then on the right (-1 none).
    pub cells: [isize; 2],
    pub deleted: bool,
}

#[derive(Debug, Clone, Default)]
pub struct CellRec {
    /// Half-edges `(face, orient)`; orient 0 runs `a -> b`.
    pub he: Vec<(usize, u8)>,
    pub deleted: bool,
}

/// The quad patch mesh in RAS2025's creation order.
#[derive(Debug, Clone, Default)]
pub struct QuadMesh {
    pub pts: Vec<Point>,
    pub unit: Vec<Point>,
    pub faces: Vec<Face>,
    pub cells: Vec<CellRec>,
    lookup: HashMap<(usize, usize), usize>,
}

/// A block's node ids, `nx` by `ny`, x-major.
#[derive(Debug, Clone)]
struct Grid {
    nx: usize,
    ny: usize,
    ids: Vec<usize>,
}

impl Grid {
    fn at(&self, p: usize, q: usize) -> usize {
        self.ids[p * self.ny + q]
    }
}

impl QuadMesh {
    fn add_node(&mut self, u: Point) -> usize {
        self.pts.push(u);
        self.unit.push(u);
        self.pts.len() - 1
    }

    fn add_face(&mut self, a: usize, b: usize) -> usize {
        self.faces.push(Face {
            a,
            b,
            cells: [-1, -1],
            deleted: false,
        });
        let f = self.faces.len() - 1;
        self.lookup.insert((a.min(b), a.max(b)), f);
        f
    }

    fn face(&self, a: usize, b: usize) -> Option<usize> {
        self.lookup.get(&(a.min(b), a.max(b))).copied()
    }

    fn add_cell(&mut self, he: Vec<(usize, u8)>) -> usize {
        let c = self.cells.len();
        for &(f, o) in &he {
            self.faces[f].cells[o as usize] = c as isize;
        }
        self.cells.push(CellRec { he, deleted: false });
        c
    }

    /// A cell through existing faces between consecutive nodes.
    fn cell_nodes(&mut self, nodes: &[usize]) -> Result<usize, String> {
        let n = nodes.len();
        let mut he = Vec::with_capacity(n);
        for k in 0..n {
            let (a, b) = (nodes[k], nodes[(k + 1) % n]);
            let f = self.face(a, b).ok_or("quad stitch: missing face")?;
            he.push((f, if self.faces[f].a == a { 0 } else { 1 }));
        }
        Ok(self.add_cell(he))
    }

    fn back(&self, h: (usize, u8)) -> usize {
        let f = self.faces[h.0];
        if h.1 == 0 { f.a } else { f.b }
    }
    fn fwd(&self, h: (usize, u8)) -> usize {
        let f = self.faces[h.0];
        if h.1 == 0 { f.b } else { f.a }
    }

    /// Cell rings as node indexes (back node of each half-edge).
    pub fn rings(&self) -> Vec<Vec<usize>> {
        self.cells
            .iter()
            .filter(|c| !c.deleted)
            .map(|c| c.he.iter().map(|&h| self.back(h)).collect())
            .collect()
    }

    fn add_cartesian(&mut self, nx: usize, ny: usize, ll: Point, ur: Point) -> Grid {
        let mut ids = Vec::with_capacity(nx * ny);
        for p in 0..nx {
            let s = p as f64 / (nx.saturating_sub(1)).max(1) as f64;
            let x = ll[0] * (1.0 - s) + ur[0] * s;
            for q in 0..ny {
                let t = q as f64 / (ny.saturating_sub(1)).max(1) as f64;
                let y = ll[1] * (1.0 - t) + ur[1] * t;
                ids.push(self.add_node([x, y]));
            }
        }
        let g = Grid { nx, ny, ids };
        // Faces: k over 0..2nx-1 outer, l over 0..2ny-1 inner.
        let mut xf = HashMap::new();
        let mut yf = HashMap::new();
        for k in 0..2 * nx - 1 {
            for l in 0..2 * ny - 1 {
                if k % 2 == 1 && l % 2 == 0 {
                    let f = self.add_face(g.at(k / 2, l / 2), g.at(k / 2 + 1, l / 2));
                    xf.insert((k, l), f);
                } else if k % 2 == 0 && l % 2 == 1 {
                    let f = self.add_face(g.at(k / 2, l / 2), g.at(k / 2, l / 2 + 1));
                    yf.insert((k, l), f);
                }
            }
        }
        for m in (1..2 * nx - 1).step_by(2) {
            for n in (1..2 * ny - 1).step_by(2) {
                let he = vec![
                    (yf[&(m - 1, n)], 1),
                    (xf[&(m, n - 1)], 0),
                    (yf[&(m + 1, n)], 0),
                    (xf[&(m, n + 1)], 1),
                ];
                self.add_cell(he);
            }
        }
        g
    }

    /// RAS2025 `StitchNodeStringsTriangles` (rung faces appended to `rungs`).
    fn stitch(&mut self, l: &[usize], r: &[usize], rungs: &mut Vec<usize>) -> Result<(), String> {
        let (mut i, mut j, mut pi, mut pj) = (0usize, 0usize, 0usize, 0usize);
        loop {
            if l[i] != r[j] {
                if self.face(l[i], r[j]).is_some() {
                    if j + 1 < r.len() && l[i] == r[j + 1] {
                        self.cell_nodes(&[l[i], r[pj], r[j]])?;
                    } else {
                        self.cell_nodes(&[l[i], l[pi], r[j]])?;
                    }
                } else {
                    let f = self.add_face(l[i], r[j]);
                    rungs.push(f);
                    let mut ring = vec![r[j], l[i]];
                    if pi != i {
                        ring.push(l[pi]);
                    }
                    if pj != j && r[pj] != l[pi] {
                        ring.push(r[pj]);
                    }
                    if ring.len() > 2 {
                        self.cell_nodes(&ring)?;
                    }
                }
            }
            if i + 1 == l.len() && j + 1 == r.len() {
                return Ok(());
            }
            pi = i;
            pj = j;
            if i + 1 == l.len() {
                j += 1;
                continue;
            }
            if j + 1 == r.len() {
                i += 1;
                continue;
            }
            if l[i] == r[j] {
                i += 1;
                j += 1;
                continue;
            }
            if l[i + 1] == r[j + 1] {
                self.cell_nodes(&[l[i], r[j], l[i + 1]])?;
                i += 1;
                j += 1;
                continue;
            }
            if l[i] == r[j + 1] {
                j += 1;
                continue;
            }
            if l[i + 1] == r[j] {
                i += 1;
                continue;
            }
            let (a, b, c, d) = (
                self.pts[l[i]],
                self.pts[l[i + 1]],
                self.pts[r[j]],
                self.pts[r[j + 1]],
            );
            let ok_l = cross(a, c, b) > 0.0;
            let ok_r = cross(a, c, d) > 0.0;
            if !ok_l && !ok_r {
                return Err("error in quad generation (stitch)".into());
            }
            if !ok_r {
                i += 1;
            } else if !ok_l {
                j += 1;
            } else if in_circle_native(a, c, d, b)? {
                i += 1;
            } else {
                j += 1;
            }
        }
    }

    fn merge_info(&self, c: usize) -> Result<(f64, Point), String> {
        let he = &self.cells[c].he;
        let (a, b, cc) = (
            self.pts[self.back(he[0])],
            self.pts[self.fwd(he[0])],
            self.pts[self.fwd(he[1])],
        );
        Ok((cross(a, b, cc).abs() * 0.5, compute_center(a, b, cc)?))
    }

    fn is_tri(&self, c: isize) -> bool {
        c >= 0 && !self.cells[c as usize].deleted && self.cells[c as usize].he.len() == 3
    }

    fn next_by_cell(&self, f: usize, o: u8) -> Option<(usize, u8)> {
        let c = self.faces[f].cells[o as usize];
        if c < 0 {
            return None;
        }
        let he = &self.cells[c as usize].he;
        let k = he.iter().position(|&h| h == (f, o))?;
        Some(he[(k + 1) % he.len()])
    }

    /// RAS2025 `MergeTriangles` over the rung faces.
    fn merge_triangles(&mut self, rungs: &[usize]) -> Result<(), String> {
        let mut keyed: Vec<(f64, usize)> = Vec::with_capacity(rungs.len());
        let mut info: HashMap<usize, (f64, Point)> = HashMap::new();
        for &f in rungs {
            let fc = self.faces[f];
            let key = if fc.deleted || !self.is_tri(fc.cells[0]) || !self.is_tri(fc.cells[1]) {
                f64::MAX
            } else {
                let (ca, cb) = (fc.cells[0] as usize, fc.cells[1] as usize);
                for c in [ca, cb] {
                    if let std::collections::hash_map::Entry::Vacant(e) = info.entry(c) {
                        e.insert(self.merge_info(c)?);
                    }
                }
                let ((aa, cca), (ab, ccb)) = (info[&ca], info[&cb]);
                let (pa, pb) = (self.pts[fc.a], self.pts[fc.b]);
                let u = unit([pb[0] - pa[0], pb[1] - pa[1]]);
                let n = unit([u[1], -u[0]]);
                ((ccb[0] - cca[0]) * n[0] + (ccb[1] - cca[1]) * n[1]) / (aa + ab).sqrt()
            };
            keyed.push((key, f));
        }
        net_sort(&mut keyed);
        for &(key, f) in &keyed {
            if key >= f64::MAX {
                break;
            }
            let fc = self.faces[f];
            if !self.is_tri(fc.cells[0]) || !self.is_tri(fc.cells[1]) {
                continue;
            }
            let apex_a = self.fwd(self.next_by_cell(f, 0).ok_or("merge: no cell")?);
            let apex_b = self.fwd(self.next_by_cell(f, 1).ok_or("merge: no cell")?);
            let (pa, pb) = (self.pts[fc.a], self.pts[fc.b]);
            let (qa, qb) = (self.pts[apex_a], self.pts[apex_b]);
            if sin_turn(qa, pa, qb) <= 0.087 || sin_turn(qb, pb, qa) <= 0.087 {
                continue;
            }
            self.merge_cells(f);
        }
        Ok(())
    }

    fn merge_cells(&mut self, f: usize) {
        let [ca, cb] = self.faces[f].cells;
        let (ca, cb) = (ca as usize, cb as usize);
        let rot = |he: &[(usize, u8)], h: (usize, u8)| -> Vec<(usize, u8)> {
            let k = he.iter().position(|&x| x == h).unwrap_or(0);
            (1..he.len()).map(|i| he[(k + i) % he.len()]).collect()
        };
        let mut list = rot(&self.cells[ca].he, (f, 0));
        list.extend(rot(&self.cells[cb].he, (f, 1)));
        for &(g, o) in &list {
            self.faces[g].cells[o as usize] = ca as isize;
        }
        self.cells[ca].he = list;
        self.cells[cb].deleted = true;
        self.cells[cb].he.clear();
        self.faces[f].deleted = true;
        self.faces[f].cells = [-1, -1];
        self.lookup.remove(&(
            self.faces[f].a.min(self.faces[f].b),
            self.faces[f].a.max(self.faces[f].b),
        ));
    }
}

fn unit(v: Point) -> Point {
    let l = (v[0] * v[0] + v[1] * v[1]).sqrt();
    [v[0] / l, v[1] / l]
}

fn sin_turn(p0: Point, p1: Point, p2: Point) -> f64 {
    let a = unit([p1[0] - p0[0], p1[1] - p0[1]]);
    let b = unit([p2[0] - p0[0], p2[1] - p0[1]]);
    a[0] * b[1] - a[1] * b[0]
}

/// RAS2025 circumcentre computation.
pub fn compute_center(a: Point, b: Point, c: Point) -> Result<Point, String> {
    let (bx, by) = (b[0] - a[0], b[1] - a[1]);
    let b2 = bx * bx + by * by;
    let (cx, cy) = (c[0] - a[0], c[1] - a[1]);
    let c2 = cx * cx + cy * cy;
    let d = 2.0 * (bx * cy - by * cx);
    if d == 0.0 {
        return Err("colinear triangle".into());
    }
    Ok([
        a[0] + (cy * b2 - by * c2) / d,
        a[1] + (bx * c2 - cx * b2) / d,
    ])
}

fn in_circle_native(p0: Point, p1: Point, p2: Point, q: Point) -> Result<bool, String> {
    let cc = compute_center(p0, p1, p2)?;
    Ok(dist(q, cc) <= dist(p0, cc))
}

/// .NET `Array.Sort(double[], int[])` (introsort) on `(key, item)` pairs.
fn net_sort(v: &mut [(f64, usize)]) {
    fn cmp(a: f64, b: f64) -> std::cmp::Ordering {
        a.partial_cmp(&b).unwrap_or(std::cmp::Ordering::Equal)
    }
    fn swap_if(v: &mut [(f64, usize)], i: usize, j: usize) {
        if i != j && cmp(v[i].0, v[j].0) == std::cmp::Ordering::Greater {
            v.swap(i, j);
        }
    }
    fn insertion(v: &mut [(f64, usize)], lo: usize, hi: usize) {
        for i in lo..hi {
            let t = v[i + 1];
            let mut j = i as isize;
            while j >= lo as isize && cmp(t.0, v[j as usize].0) == std::cmp::Ordering::Less {
                v[j as usize + 1] = v[j as usize];
                j -= 1;
            }
            v[(j + 1) as usize] = t;
        }
    }
    fn down_heap(v: &mut [(f64, usize)], i: usize, n: usize, lo: usize) {
        let d = v[lo + i - 1];
        let mut i = i;
        while i <= n / 2 {
            let mut child = 2 * i;
            if child < n && cmp(v[lo + child - 1].0, v[lo + child].0) == std::cmp::Ordering::Less {
                child += 1;
            }
            if cmp(d.0, v[lo + child - 1].0) != std::cmp::Ordering::Less {
                break;
            }
            v[lo + i - 1] = v[lo + child - 1];
            i = child;
        }
        v[lo + i - 1] = d;
    }
    fn heapsort(v: &mut [(f64, usize)], lo: usize, hi: usize) {
        let n = hi - lo + 1;
        for i in (1..=n / 2).rev() {
            down_heap(v, i, n, lo);
        }
        for i in (2..=n).rev() {
            v.swap(lo, lo + i - 1);
            down_heap(v, 1, i - 1, lo);
        }
    }
    fn pick_pivot(v: &mut [(f64, usize)], lo: usize, hi: usize) -> usize {
        let mid = lo + (hi - lo) / 2;
        swap_if(v, lo, mid);
        swap_if(v, lo, hi);
        swap_if(v, mid, hi);
        let pivot = v[mid];
        v.swap(mid, hi - 1);
        let (mut left, mut right) = (lo, hi - 1);
        while left < right {
            loop {
                left += 1;
                if cmp(v[left].0, pivot.0) != std::cmp::Ordering::Less {
                    break;
                }
            }
            loop {
                right -= 1;
                if cmp(pivot.0, v[right].0) != std::cmp::Ordering::Less {
                    break;
                }
            }
            if left >= right {
                break;
            }
            v.swap(left, right);
        }
        if left != hi - 1 {
            v.swap(left, hi - 1);
        }
        left
    }
    fn intro(v: &mut [(f64, usize)], lo: usize, mut hi: usize, mut depth: i32) {
        while hi > lo {
            let size = hi - lo + 1;
            if size <= 16 {
                match size {
                    1 => {}
                    2 => swap_if(v, lo, hi),
                    3 => {
                        swap_if(v, lo, hi - 1);
                        swap_if(v, lo, hi);
                        swap_if(v, hi - 1, hi);
                    }
                    _ => insertion(v, lo, hi),
                }
                return;
            }
            if depth == 0 {
                heapsort(v, lo, hi);
                return;
            }
            depth -= 1;
            let p = pick_pivot(v, lo, hi);
            intro(v, p + 1, hi, depth);
            hi = p - 1;
        }
    }
    let n = v.len();
    if n < 2 {
        return;
    }
    let depth = 2 * ((usize::BITS - n.leading_zeros()) as i32);
    intro(v, 0, n - 1, depth);
}

/// Result of the patch generation.
pub struct Patch {
    pub mesh: QuadMesh,
    /// Per node: side and side-node index it snapped to (`None` inside).
    pub boundary: Vec<Option<(usize, usize)>>,
    pub rows_per_u: Vec<(f64, usize)>,
    pub cols_per_v: Vec<(f64, usize)>,
}

/// Generate the interior of a quad region (raw, before any recipe).
pub fn generate(
    map: &QuadMap,
    sides: &[PatchSide; 4],
    ring: &[RingArc],
    size_tolerance: f32,
) -> Result<Patch, String> {
    let pm = PatchMap::new(map, sides)?;
    let mut tol = size_tolerance as f64;
    if tol.is_nan() {
        tol = 0.5;
    } else if tol < 0.0 {
        tol = 0.0;
    }
    let cnt = |k: usize| sides[k].nodes.len();
    let (cols, rows) = if tol < 1.0 {
        let (sns, sew) = size_functions(ring)?;
        let nom_v = (cnt(3) + cnt(1)) / 2;
        let cols = counts_by_scale(&pm, cnt(0), cnt(2), &sew, nom_v, true, tol)?;
        let nom_u = (cnt(0) + cnt(2)) / 2;
        let rows = counts_by_scale(&pm, cnt(3), cnt(1), &sns, nom_u, false, tol)?;
        (cols, rows)
    } else {
        (div_counts(cnt(0), cnt(2)), div_counts(cnt(3), cnt(1)))
    };
    let mut mesh = QuadMesh::default();
    let mut rungs: Vec<usize> = Vec::new();
    let mut strips: Vec<Grid> = Vec::new();
    let mut prev_strip: Option<Vec<Option<Grid>>> = None;
    for i in 0..rows.len() - 1 {
        let (fu0, fu1) = (rows[i].fraction, rows[i + 1].fraction);
        let nc = rows[i].count - 1;
        let mut strip: Vec<Option<Grid>> = Vec::new();
        let mut idx = 0usize;
        for j in 0..cols.len() - 1 {
            let fv0 = cols[idx].fraction;
            let fv1 = cols[j + 1].fraction;
            let na = cols[j].count - 1;
            let a0 = (fu0 * na as f64).ceil() as i64;
            let b0 = (fv0 * nc as f64).ceil() as i64;
            let a1 = if fu1 >= 1.0 {
                na as i64
            } else {
                (fu1 * na as f64).ceil() as i64 - 1
            };
            let b1 = if fv1 >= 1.0 {
                nc as i64
            } else {
                (fv1 * nc as f64).ceil() as i64 - 1
            };
            if b1 - b0 + 1 < 1 {
                strip.push(None);
                continue;
            }
            idx = j + 1;
            if a1 - a0 + 1 < 1 {
                let copy = prev_strip
                    .as_ref()
                    .and_then(|ps| ps.get(j).cloned().flatten())
                    .map(|g| {
                        let ids = (0..g.ny).map(|q| g.at(g.nx - 1, q)).collect();
                        Grid {
                            nx: 1,
                            ny: g.ny,
                            ids,
                        }
                    });
                strip.push(copy);
                continue;
            }
            let (lly, ury) = if nc == 0 {
                (0.5, 0.5)
            } else {
                (b0 as f64 / nc as f64, b1 as f64 / nc as f64)
            };
            let (llx, urx) = if na == 0 {
                (0.5, 0.5)
            } else {
                (a0 as f64 / na as f64, a1 as f64 / na as f64)
            };
            let first = mesh.pts.len();
            let g = mesh.add_cartesian(
                (a1 - a0 + 1) as usize,
                (b1 - b0 + 1) as usize,
                [llx, lly],
                [urx, ury],
            );
            let uv: Vec<Point> = mesh.unit[first..].to_vec();
            let xy = pm.full_batch(&uv)?;
            mesh.pts[first..].copy_from_slice(&xy);
            strip.push(Some(g));
        }
        // Stitch the bands of this strip (south to north).
        let present: Vec<&Grid> = strip.iter().flatten().collect();
        if present.is_empty() {
            return Err("quad patch strip without blocks".into());
        }
        for w in present.windows(2) {
            let (p, c) = (w[0], w[1]);
            let pr: Vec<usize> = (0..p.nx).map(|x| p.at(x, p.ny - 1)).collect();
            let cr: Vec<usize> = (0..c.nx).map(|x| c.at(x, 0)).collect();
            mesh.stitch(&cr, &pr, &mut rungs)?;
            mesh.merge_triangles(&rungs)?;
        }
        let left: Vec<usize> = present
            .iter()
            .flat_map(|g| (0..g.ny).map(|q| g.at(0, q)))
            .collect();
        let right: Vec<usize> = present
            .iter()
            .flat_map(|g| (0..g.ny).map(|q| g.at(g.nx - 1, q)))
            .collect();
        let ny = left.len();
        let mut ids = left;
        ids.extend(right);
        strips.push(Grid { nx: 2, ny, ids });
        prev_strip = Some(strip);
    }
    for w in 0..strips.len().saturating_sub(1) {
        let (p, c) = (&strips[w], &strips[w + 1]);
        let pr: Vec<usize> = (0..p.ny).map(|q| p.at(1, q)).collect();
        let cl: Vec<usize> = (0..c.ny).map(|q| c.at(0, q)).collect();
        mesh.stitch(&pr, &cl, &mut rungs)?;
        mesh.merge_triangles(&rungs)?;
    }
    // Boundary nodes snap to the side nodes.
    let eps = 1e-10;
    let side_node = |k: usize, s: f64| -> Result<(usize, usize), String> {
        let n = sides[k].nodes.len();
        let x = s * (n - 1) as f64;
        let i = (0.5 + x) as usize;
        if (x - i as f64).abs() > 0.001 {
            return Err("error setting constrained faces of the quad patch".into());
        }
        Ok((k, i.min(n - 1)))
    };
    let mut boundary = vec![None; mesh.pts.len()];
    for n in 0..mesh.pts.len() {
        let [u, v] = mesh.unit[n];
        let p = if u < eps {
            Some(side_node(3, 1.0 - v)?)
        } else if u > 1.0 - eps {
            Some(side_node(1, v)?)
        } else if v < eps {
            Some(side_node(0, u)?)
        } else if v > 1.0 - eps {
            Some(side_node(2, 1.0 - u)?)
        } else {
            None
        };
        if let Some((k, i)) = p {
            mesh.pts[n] = sides[k].nodes[i];
            boundary[n] = Some((k, i));
        }
    }
    Ok(Patch {
        mesh,
        boundary,
        rows_per_u: rows.iter().map(|d| (d.fraction, d.count)).collect(),
        cols_per_v: cols.iter().map(|d| (d.fraction, d.count)).collect(),
    })
}

fn div_counts(a: usize, b: usize) -> Vec<DivCount> {
    let mut l = vec![DivCount::new(0.0, a, 0.0)];
    let (d, s) = if b >= a {
        (b - a, 1i64)
    } else {
        (a - b, -1i64)
    };
    for i in 1..=d {
        l.push(DivCount::new(
            i as f64 / (d as f64 + 1.0),
            (a as i64 + s * i as i64) as usize,
            0.0,
        ));
    }
    if l[0].count == 1 {
        let e = DivCount::new(1e-6, 2, 0.0);
        if l.len() > 1 && l[1].count == 2 {
            l[1] = e;
        } else {
            l.insert(1, e);
        }
    } else if l.last().unwrap().count == 1 {
        let k = l.len() - 1;
        l[k] = DivCount::new(1.0 - 1e-6, 1, 0.0);
    }
    l.push(DivCount::new(1.01, b, 0.0));
    l
}

// ---------------------------------------------------------------------------
// The quad region's default recipe.

fn simple_area(pts: &[Point]) -> f64 {
    let n = pts.len();
    let mut s = 0.0;
    for i in 0..n {
        let (p, q) = (pts[i], pts[(i + 1) % n]);
        s += (p[1] + q[1]) * (q[0] - p[0]);
    }
    -1.0 * (s * 0.5)
}

fn bearing(v: Point) -> f64 {
    let b = v[1].atan2(v[0]);
    if b < 0.0 {
        b + std::f64::consts::TAU
    } else {
        b
    }
}

type He = (usize, u8);

impl QuadMesh {
    fn cell_pts(&self, c: usize) -> Vec<Point> {
        self.cells[c]
            .he
            .iter()
            .map(|&h| self.pts[self.back(h)])
            .collect()
    }

    fn cell_area(&self, c: isize) -> f64 {
        if c < 0 {
            return 0.0;
        }
        simple_area(&self.cell_pts(c as usize))
    }

    /// Faces at each node, ascending face index (live faces only).
    fn node_faces(&self) -> Vec<Vec<usize>> {
        let mut out = vec![Vec::new(); self.pts.len()];
        for (f, fc) in self.faces.iter().enumerate() {
            if !fc.deleted {
                out[fc.a].push(f);
                out[fc.b].push(f);
            }
        }
        out
    }

    /// Half-edge of face `f` leaving node `n`.
    fn out_he(&self, f: usize, n: usize) -> He {
        (f, if self.faces[f].a == n { 0 } else { 1 })
    }

    fn left_cell(&self, h: He) -> isize {
        self.faces[h.0].cells[h.1 as usize]
    }

    fn step_he(&self, h: He, by: usize) -> Option<He> {
        let c = self.left_cell(h);
        if c < 0 {
            return None;
        }
        let he = &self.cells[c as usize].he;
        let k = he.iter().position(|&x| x == h)?;
        Some(he[(k + by) % he.len()])
    }

    /// RAS2025 `CheckValidMove`: every cell around `n` stays strictly convex
    /// at the moved node.
    fn valid_move(&self, n: usize, p: Point, faces: &[usize]) -> bool {
        let pn = self.pts[n];
        let mut s: Vec<(f64, He)> = faces
            .iter()
            .map(|&f| {
                let h = self.out_he(f, n);
                let q = self.pts[self.fwd(h)];
                (bearing([q[0] - pn[0], q[1] - pn[1]]), h)
            })
            .collect();
        s.sort_by(|a, b| a.0.total_cmp(&b.0));
        let k = s.len();
        for i in 0..k {
            let (hi, hj) = (s[i].1, s[(i + 1) % k].1);
            let c = self.left_cell(hi);
            if c < 0 {
                continue;
            }
            let (a, b) = (self.fwd(hi), self.fwd(hj));
            if !(cross(p, self.pts[a], self.pts[b]) > 0.0) {
                return false;
            }
            let nh = self.cells[c as usize].he.len();
            if nh > 3 {
                let Some(nx) = self.step_he(hi, 1) else {
                    return false;
                };
                if !(cross(p, self.pts[a], self.pts[self.fwd(nx)]) > 0.0) {
                    return false;
                }
                let flip = (hj.0, 1 - hj.1);
                let Some(pv) = self
                    .left_cell(flip)
                    .ge(&0)
                    .then(|| {
                        self.step_he(flip, self.cells[self.left_cell(flip) as usize].he.len() - 1)
                    })
                    .flatten()
                else {
                    return false;
                };
                if !(cross(p, self.pts[self.back(pv)], self.pts[b]) > 0.0) {
                    return false;
                }
            }
        }
        true
    }

    /// RAS2025 `MeshScaledSmoother` (area weights, scaled moves,
    /// Gauss-Seidel in node order) on the nodes off the region boundary.
    fn smooth(&mut self, target: &[f32], sweeps: usize) -> usize {
        let nf = self.node_faces();
        let internal: Vec<usize> = (0..self.pts.len())
            .filter(|&n| {
                !nf[n].is_empty()
                    && nf[n]
                        .iter()
                        .all(|&f| self.faces[f].cells.iter().all(|&c| c >= 0))
            })
            .collect();
        let mut moves = 0;
        for _ in 0..sweeps {
            let mut moved = 0;
            for &n in &internal {
                let p = self.pts[n];
                let mut tbar = 0.0f32;
                let mut k = 0u32;
                for &f in &nf[n] {
                    let t = target[f];
                    if t > 0.0 {
                        tbar += t;
                        k += 1;
                    }
                }
                if k == 0 {
                    continue;
                }
                tbar /= k as f32;
                let (mut sx, mut sy, mut w_sum) = (0.0f64, 0.0f64, 0.0f64);
                for &f in &nf[n] {
                    let h = self.out_he(f, n);
                    let q = self.pts[self.fwd(h)];
                    let mut t = target[f];
                    if t < 0.0 {
                        t = tbar;
                    }
                    let [ca, cb] = self.faces[f].cells;
                    if ca < 0 && cb < 0 {
                        continue;
                    }
                    let d = [q[0] - p[0], q[1] - p[1]];
                    let len = (d[0] * d[0] + d[1] * d[1]).sqrt();
                    let d = [d[0] / t as f64, d[1] / t as f64];
                    let mut w = 0.0;
                    w = if ca < 0 {
                        w + self.cell_area(cb)
                    } else {
                        w + self.cell_area(ca)
                    };
                    w = if cb < 0 {
                        w + self.cell_area(ca)
                    } else {
                        w + self.cell_area(cb)
                    };
                    w /= len;
                    w = w.max(0.01 * t as f64);
                    w_sum += w;
                    sx += d[0] * w;
                    sy += d[1] * w;
                }
                let x = p[0] + sx * 0.25 * tbar as f64 / w_sum;
                let y = p[1] + sy * 0.25 * tbar as f64 / w_sum;
                if !(x.is_finite() && y.is_finite()) || dist(p, [x, y]) < 1e-4 * tbar as f64 {
                    continue;
                }
                if self.valid_move(n, [x, y], &nf[n]) {
                    self.pts[n] = [x, y];
                    moved += 1;
                }
            }
            moves += moved;
            if moved == 0 {
                break;
            }
        }
        moves
    }

    /// RAS2025 `PostSplitQuads(threshold)`: non-orthogonal quads split on
    /// the diagonal with the larger circumcenter separation.
    fn split_quads(&mut self, threshold: f64) -> Result<usize, String> {
        let mut count = 0;
        let mut c = 0;
        while c < self.cells.len() {
            if !self.cells[c].deleted && self.cells[c].he.len() == 4 {
                let v: Vec<usize> = self.cells[c].he.iter().map(|&h| self.back(h)).collect();
                let p: Vec<Point> = v.iter().map(|&i| self.pts[i]).collect();
                let mut cc = [[0.0; 2]; 4];
                for k in 0..4 {
                    cc[k] = compute_center(p[k], p[(k + 1) % 4], p[(k + 2) % 4])?;
                }
                let perp = |a: Point, b: Point| -> Point {
                    let d = [b[0] - a[0], b[1] - a[1]];
                    let l = (d[0] * d[0] + d[1] * d[1]).sqrt();
                    let u = if l > 0.0 {
                        [d[0] / l, d[1] / l]
                    } else {
                        [0.0, 0.0]
                    };
                    let n = [-u[1], u[0]];
                    let ln = (n[0] * n[0] + n[1] * n[1]).sqrt();
                    [n[0] / ln, n[1] / ln]
                };
                let n02 = perp(p[0], p[2]);
                let n13 = perp(p[1], p[3]);
                let s02 = (cc[2][0] - cc[0][0]) * n02[0] + (cc[2][1] - cc[0][1]) * n02[1];
                let s13 = (cc[3][0] - cc[1][0]) * n13[0] + (cc[3][1] - cc[1][1]) * n13[1];
                let s = simple_area(&p).sqrt();
                let diag = if s02 > s13 {
                    (s02 > threshold * s).then_some((v[0], v[2]))
                } else {
                    (s13 > threshold * s).then_some((v[1], v[3]))
                };
                if let Some((na, nb)) = diag
                    && self.split_cell(c, na, nb)
                {
                    count += 1;
                }
            }
            c += 1;
        }
        Ok(count)
    }

    fn split_cell(&mut self, c: usize, na: usize, nb: usize) -> bool {
        let he = self.cells[c].he.clone();
        let k = he.len();
        for i in 0..k {
            let m = self.fwd(he[i]);
            let vec = if m == na {
                [
                    self.pts[nb][0] - self.pts[na][0],
                    self.pts[nb][1] - self.pts[na][1],
                ]
            } else if m == nb {
                [
                    self.pts[na][0] - self.pts[nb][0],
                    self.pts[na][1] - self.pts[nb][1],
                ]
            } else {
                continue;
            };
            let pm = self.pts[m];
            let bk = self.pts[self.back(he[i])];
            let fw = self.pts[self.fwd(he[(i + 1) % k])];
            let vin = [bk[0] - pm[0], bk[1] - pm[1]];
            let vout = [fw[0] - pm[0], fw[1] - pm[1]];
            let ang = |u: Point| {
                let a = (vout[0] * u[1] - u[0] * vout[1]).atan2(vout[0] * u[0] + vout[1] * u[1]);
                if a < 0.0 {
                    a + std::f64::consts::TAU
                } else {
                    a
                }
            };
            if ang(vin) <= ang(vec) {
                return false;
            }
        }
        if self.face(na, nb).is_some() {
            return false;
        }
        let Some(i0) = (0..k).find(|&i| self.back(he[i]) == na) else {
            return false;
        };
        let mut l2 = Vec::new();
        let mut i = i0;
        loop {
            l2.push(he[i]);
            if self.fwd(he[i]) == nb {
                break;
            }
            i = (i + 1) % k;
        }
        let mut l1 = Vec::new();
        loop {
            i = (i + 1) % k;
            l1.push(he[i]);
            if self.fwd(he[i]) == na {
                break;
            }
        }
        let f = self.add_face(na, nb);
        l1.push((f, 0));
        for &(g, o) in &l1 {
            self.faces[g].cells[o as usize] = c as isize;
        }
        self.cells[c].he = l1;
        l2.push((f, 1));
        self.add_cell(l2);
        true
    }
}

/// Target face lengths from the unit coordinates (RAS2025
/// `SetTargetLengths`), float32.
fn target_lengths(
    pm: &PatchMap,
    mesh: &QuadMesh,
    sides: &[PatchSide; 4],
) -> Result<Vec<f32>, String> {
    let cnt = |k: usize| sides[k].nodes.len();
    let half = |a: usize, b: usize| (0.5 * (a + b) as f64) as usize;
    let nx = half(cnt(0), cnt(2));
    let ny = half(cnt(1), cnt(3));
    let contour = |c: f64, along_y: bool| -> Result<f64, String> {
        let m = if along_y {
            half(cnt(1), cnt(3)).max(2)
        } else {
            half(cnt(0), cnt(2)).max(2)
        };
        let pts: Vec<Point> = (0..m)
            .map(|k| {
                let t = k as f64 / (m as f64 - 1.0);
                if along_y { [c, t] } else { [t, c] }
            })
            .collect();
        let xy = pm.full_batch(&pts)?;
        let mut s = 0.0;
        for w in xy.windows(2) {
            s += dist(w[0], w[1]);
        }
        Ok(s)
    };
    let xl: Vec<f64> = (0..nx)
        .map(|a| contour(a as f64 / (nx as f64 - 1.0), true))
        .collect::<Result<_, _>>()?;
    let yl: Vec<f64> = (0..ny)
        .map(|b| contour(b as f64 / (ny as f64 - 1.0), false))
        .collect::<Result<_, _>>()?;
    let lookup = |c: f64, arr: &[f64]| {
        let t = c * (arr.len() as f64 - 1.0);
        let i0 = t as usize;
        let i1 = (i0 + 1).min(arr.len() - 1);
        let f = t - i0 as f64;
        (1.0 - f) * arr[i0] + f * arr[i1]
    };
    Ok(mesh
        .faces
        .iter()
        .map(|f| {
            let (a, b) = (mesh.unit[f.a], mesh.unit[f.b]);
            let m = [(a[0] + b[0]) * 0.5, (a[1] + b[1]) * 0.5];
            let lx = lookup(m[1], &yl) * (a[0] - b[0]).abs();
            let ly = lookup(m[0], &xl) * (a[1] - b[1]).abs();
            (lx * lx + ly * ly).sqrt() as f32
        })
        .collect())
}

// ---------------------------------------------------------------------------
// Interior face lines.

/// RAS2025 univariate minimizer: bracket from `x0`, then golden
/// section; returns `(moved, x)`.
fn univariate(l: &dyn Fn(f64) -> f64, x0: f64, lo: f64, hi: f64, tol: f64) -> (bool, f64) {
    const FTOL: f64 = 1e-10;
    let mut step = 0.01 * (hi - lo);
    let f0 = l(x0);
    let (mut best, mut fb) = (x0, f0);
    let (mut lo_b, mut hi_b) = (best, best);
    let (mut flo, mut fhi) = (fb, fb);
    let mut improved = false;
    if lo_b != lo {
        loop {
            let probe = lo.max(best - step);
            let fp = l(probe);
            if !(fp < fb) {
                lo_b = probe;
                flo = fp;
                break;
            }
            hi_b = best;
            fhi = fb;
            improved = true;
            best = probe;
            fb = fp;
            if probe == lo {
                lo_b = probe;
                flo = fp;
                break;
            }
            step *= 2.0;
        }
    }
    if hi_b < x0 && f0 - fhi <= FTOL {
        hi_b = x0;
        fhi = f0;
    }
    if !improved && hi_b != hi {
        loop {
            let probe = hi.min(best + step);
            let fp = l(probe);
            if !(fp < fb) {
                hi_b = probe;
                fhi = fp;
                break;
            }
            lo_b = best;
            flo = fb;
            best = probe;
            fb = fp;
            if probe == hi {
                hi_b = probe;
                fhi = fp;
                break;
            }
            step *= 2.0;
        }
        if lo_b > x0 && f0 - flo <= FTOL {
            lo_b = x0;
            flo = f0;
        }
    }
    let mut w = hi_b - lo_b;
    let mut fmin = flo.min(fhi);
    let (mut x1, mut x2, mut f1, mut f2);
    if w > tol {
        let g = (5.0f64.sqrt() - 1.0) / 2.0;
        let h = (3.0 - 5.0f64.sqrt()) / 2.0;
        let n = ((tol / w).ln() / g.ln()).ceil() as i64;
        x1 = lo_b + h * w;
        x2 = lo_b + g * w;
        f1 = l(x1);
        f2 = l(x2);
        let mut xtol_stop = true;
        for _ in 0..(n - 1).max(0) {
            let fmax = flo.max(f1).max(f2.max(fhi));
            fmin = flo.min(f1).min(f2.min(fhi));
            if fmax - fmin <= FTOL {
                xtol_stop = false;
                break;
            }
            let mut dlt = f1 - f2;
            if f0 - f1.min(f2) <= FTOL {
                if x0 < x1 {
                    dlt = -1.0;
                } else if x0 > x2 {
                    dlt = 1.0;
                }
            }
            if dlt < 0.0 {
                hi_b = x2;
                fhi = f2;
                x2 = x1;
                f2 = f1;
                w *= g;
                x1 = lo_b + h * w;
                f1 = l(x1);
            } else {
                lo_b = x1;
                x1 = x2;
                flo = f1;
                f1 = f2;
                w *= g;
                x2 = lo_b + g * w;
                f2 = l(x2);
            }
        }
        if xtol_stop && f0 - fmin > FTOL {
            if f1 - f2 < -FTOL {
                hi_b = x2;
            } else if f1 - f2 > FTOL {
                lo_b = x1;
            }
        }
    } else {
        x1 = lo_b;
        f1 = flo;
        x2 = hi_b;
        f2 = fhi;
    }
    let x = if f0 - fmin < FTOL {
        x0
    } else if lo_b == lo {
        lo_b
    } else if hi_b == hi {
        hi_b
    } else if f1 < f2 {
        x1
    } else {
        x2
    };
    (x != x0, x)
}

impl<'a> PatchMap<'a> {
    /// Unit coordinates of harmonic point `p` (RAS2025's Coons-patch inverse).
    fn coons_reverse(&self, p: Point) -> Point {
        let lines = [&self.c0, &self.c1, &self.d0, &self.d1];
        let mut best = f64::INFINITY;
        let mut k = 0usize;
        let mut pop = nearest(&lines[0].poly, p);
        for (i, ln) in lines.iter().enumerate() {
            let q = nearest(&ln.poly, p);
            let d = dist(q.p, p);
            if d < best {
                best = d;
                k = i;
                pop = q;
            }
        }
        let ln = lines[k];
        let a = distance_along(&ln.poly, pop.seg, pop.frac);
        let n = ln.d.len();
        let mut s = 1.0;
        for i in 0..n - 1 {
            if a < ln.d[i + 1] {
                s = (i as f64 + (a - ln.d[i]) / (ln.d[i + 1] - ln.d[i])) / (n - 1) as f64;
                break;
            }
        }
        let mut x = if k >= 2 {
            [(k - 2) as f64, s]
        } else {
            [s, k as f64]
        };
        let loss = |q: Point| dist(self.coons(q[0], q[1]), p);
        for _ in 0..100 {
            let mut moved = false;
            for axis in 0..2 {
                let (lo, hi) = (0.0 - x[axis], 1.0 - x[axis]);
                let tol = (0.001 * (hi - lo)).min(1e-6);
                let xc = x;
                let l = |s: f64| {
                    let mut q = xc;
                    q[axis] += s;
                    loss(q)
                };
                let (m, s) = univariate(&l, 0.0, lo, hi, tol);
                if m {
                    x[axis] += s;
                    moved = true;
                    break;
                }
            }
            if !moved {
                break;
            }
        }
        x
    }

    /// RAS2025's 10-point line of an interior face: the end nodes and 8
    /// points at `t = i / 9` on the unit-space segment between them.
    pub fn face_line(&self, a: Point, b: Point) -> Result<Vec<Point>, String> {
        let mut st = 0usize;
        let ha = self.map.reverse(a, &mut st)?;
        let hb = self.map.reverse(b, &mut st)?;
        let (ua, ub) = (self.coons_reverse(ha), self.coons_reverse(hb));
        let mut out = Vec::with_capacity(8);
        for i in 1..=8 {
            let t = i as f64 / 9.0;
            out.push(self.full([(1.0 - t) * ua[0] + t * ub[0], (1.0 - t) * ua[1] + t * ub[1]])?);
        }
        Ok(out)
    }
}

/// Face intermediate points keyed by the face's end nodes.
pub type FaceLines = Vec<((usize, usize), Vec<Point>)>;

/// Intermediate points of every interior face (faces with cells on both
/// sides), keyed by their end nodes `(a, b)` in face direction.
pub fn interior_face_lines(
    map: &QuadMap,
    sides: &[PatchSide; 4],
    patch: &Patch,
) -> Result<FaceLines, String> {
    let pm = PatchMap::new(map, sides)?;
    let m = &patch.mesh;
    let mut out = Vec::new();
    for f in &m.faces {
        if f.deleted || f.cells[0] < 0 || f.cells[1] < 0 {
            continue;
        }
        out.push(((f.a, f.b), pm.face_line(m.pts[f.a], m.pts[f.b])?));
    }
    Ok(out)
}

/// RAS2025's default recipe for a quad region: `Smooth(10)` of the interior
/// nodes with the patch's target lengths, then `Split(0.25)`.
pub fn default_recipe(
    map: &QuadMap,
    sides: &[PatchSide; 4],
    patch: &mut Patch,
) -> Result<(), String> {
    let pm = PatchMap::new(map, sides)?;
    let target = target_lengths(&pm, &patch.mesh, sides)?;
    patch.mesh.smooth(&target, 10);
    patch.mesh.split_quads(1.0 - 0.25)?;
    Ok(())
}
