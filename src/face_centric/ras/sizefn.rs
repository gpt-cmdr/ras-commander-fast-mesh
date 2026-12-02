//! RAS2025's global size function (v4): a TIN over the arcs' size
//! polylines, filled with interior points and "telescoped" so sizes grow
//! from the fixed arcs at each region's stretch rate, then queried by
//! barycentric interpolation.
//!
//! Independent implementation of the behavior of RAS2025 0.1.0.5048 for
//! triangular (paver) regions: the paver's insertion radius and its
//! acceptance test read this function, so its triangulation, fill points,
//! values and even its walk cursor are reproduced.

use super::heap::Heap;
use super::tin::{SUPER, Tin, dist};
use crate::geom::Point;
use std::cell::Cell;
use std::collections::HashSet;

/// Region kind as RAS2025 sees it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CellKind {
    Triangle,
    Cartesian,
    Quad,
    Empty,
}

#[derive(Debug, Clone)]
pub struct SfRegion {
    pub kind: CellKind,
    /// User cell size (float32 in RAS2025; NaN when unset).
    pub size: f32,
    pub secondary: f32,
    /// Stretch rate after RAS2025's defaulting (0.3 for triangles when unset).
    pub stretch: f32,
    /// Quad regions: the nominal cell size RAS2025 infers from the region's
    /// discretized sides (v5), the target of its size parameters. NaN
    /// otherwise.
    pub nominal: f64,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ArcSize {
    /// Constant cell size (`lengthScale`) with bias.
    Constant {
        h: f64,
        bias: f64,
    },
    /// Face count with bias.
    Count {
        faces: usize,
        bias: f64,
    },
    Unset,
}

#[derive(Debug, Clone)]
pub struct SfArc {
    pub from: usize,
    pub to: usize,
    /// Arc polyline (start node, vertices, end node).
    pub line: Vec<Point>,
    /// Region on the left (`[0]`, start -> end) and on the right.
    pub cells: [Option<usize>; 2],
    pub size: ArcSize,
    /// Discretized before the size function (user size, Constrained).
    pub constrained: bool,
}

#[derive(Debug, Clone, Copy)]
pub(crate) struct Params {
    pub(crate) target: f64,
    pub(crate) stretch: f64,
}

/// A size source the paver queries (the global size function, or a constant).
pub trait SizeQuery {
    fn query(&self, p: Point) -> f64;
}

/// A constant size everywhere.
pub struct ConstantSize(pub f64);

impl SizeQuery for ConstantSize {
    fn query(&self, _p: Point) -> f64 {
        self.0
    }
}

impl SizeQuery for SizeFunction {
    fn query(&self, p: Point) -> f64 {
        SizeFunction::query(self, p)
    }
}

/// The global size function.
#[derive(Debug, Clone)]
pub struct SizeFunction {
    pub tin: Tin,
    cursor: Cell<usize>,
    /// A fork records its first query (see [`SizeFunction::fork`]).
    recording: bool,
    /// On a fork: the first query's point and the triangle its walk found.
    first: Cell<Option<(Point, Option<usize>)>>,
    /// The cursor a fork started from.
    start: usize,
}

fn cum(line: &[Point]) -> Vec<f64> {
    let mut c = Vec::with_capacity(line.len().saturating_sub(1));
    let mut s = 0.0;
    for w in line.windows(2) {
        s += dist(w[0], w[1]);
        c.push(s);
    }
    c
}

/// `(start size, r)` of a size line (RAS2025 "StartEndSize").
fn start_rate(size: ArcSize, length: f64) -> Option<(f64, f64)> {
    let (n, bias) = match size {
        ArcSize::Constant { h, bias } => {
            if bias == 1.0 {
                return Some((h, 1.0));
            }
            (1.0 + length / h, bias)
        }
        ArcSize::Count { faces, bias } => {
            if bias == 1.0 {
                return Some((length / faces as f64, 1.0));
            }
            ((faces + 1) as f64, bias)
        }
        ArcSize::Unset => return None,
    };
    if n <= 2.05 {
        return Some((length, 1.0));
    }
    let r = bias.powf(1.0 / (n - 2.0));
    let start = length * (1.0 - r) / (1.0 - r.powf(n - 1.0));
    Some((start, r))
}

fn valid(size: ArcSize) -> bool {
    match size {
        ArcSize::Constant { h, bias } => bias.is_finite() && bias > 0.0 && h.is_finite() && h > 0.0,
        ArcSize::Count { faces, bias } => bias.is_finite() && bias > 0.0 && faces >= 1,
        ArcSize::Unset => false,
    }
}

/// Upsample segment `a -> b` with sizes `sa`, `sb` into `out` (RAS2025
/// "UpsampleSegment"); `b` is always appended.
fn upsample(a: Point, b: Point, sa: f64, sb: f64, out: &mut Vec<(Point, f64)>) {
    let len = dist(a, b);
    let m = 0.5 * (sa + sb);
    let q = len / m;
    let n = if q.is_nan() {
        0
    } else {
        q.round_ties_even().clamp(i32::MIN as f64, i32::MAX as f64) as i64
    };
    if n > 1 {
        if (sa - sb).abs() < 0.0001 {
            for k in 1..n {
                let t = k as f64 / n as f64;
                out.push((
                    [a[0] * (1.0 - t) + b[0] * t, a[1] * (1.0 - t) + b[1] * t],
                    sa,
                ));
            }
        } else {
            let x = 1.0 + (sb - sa) / len;
            let c = 1.0 / (1.0 - x.powf(n as f64));
            for k in 1..n {
                let t = c * (1.0 - x.powf(k as f64));
                out.push((
                    [a[0] * (1.0 - t) + b[0] * t, a[1] * (1.0 - t) + b[1] * t],
                    (1.0 - t) * sa + t * sb,
                ));
            }
        }
    }
    out.push((b, sb));
}

impl SizeFunction {
    /// Build from the conceptual mesh: `nodes`, `arcs` (in RAS2025 face
    /// order) and `regions`.
    /// `next_in_cell` maps a half-edge `(arc, orient)` with a cell on its
    /// left to the next half-edge of that cell's ring.
    pub fn build(
        nodes: &[Point],
        arcs: &[SfArc],
        regions: &[SfRegion],
        next_in_cell: &std::collections::HashMap<(usize, usize), (usize, usize)>,
    ) -> Result<Self, String> {
        let kind = |c: Option<usize>| c.map_or(CellKind::Empty, |c| regions[c].kind);
        let non_empty = |c: Option<usize>| c.filter(|&c| regions[c].kind != CellKind::Empty);
        // Region sizes pushed onto blank outer arcs (RAS2025 "PushRegionsToArcs").
        let mut size: Vec<ArcSize> = arcs.iter().map(|a| a.size).collect();
        for (ci, r) in regions.iter().enumerate() {
            if r.size.is_nan() || !matches!(r.kind, CellKind::Triangle | CellKind::Cartesian) {
                continue;
            }
            for (a, arc) in arcs.iter().enumerate() {
                let side = if arc.cells[0] == Some(ci) {
                    1
                } else if arc.cells[1] == Some(ci) {
                    0
                } else {
                    continue;
                };
                if arc.cells[side].is_none() && size[a] == ArcSize::Unset {
                    size[a] = ArcSize::Constant {
                        h: r.size as f64,
                        bias: 1.0,
                    };
                }
            }
        }
        // Per-arc size polylines (z, m).
        let mut sections: Vec<Vec<(Point, f64, f64)>> = Vec::with_capacity(arcs.len());
        for (a, arc) in arcs.iter().enumerate() {
            let pl = &arc.line;
            let c = cum(pl);
            let length = c.last().copied().unwrap_or(0.0);
            let mut s = size[a];
            if !valid(s) {
                let mut m = f64::MAX;
                for cell in arc.cells.into_iter().flatten() {
                    let r = &regions[cell];
                    if r.kind == CellKind::Triangle && r.size.is_finite() {
                        m = m.min(r.size as f64);
                    } else if r.kind == CellKind::Cartesian && r.size.is_finite() {
                        m = m.min(((r.size * r.secondary) as f64).sqrt());
                    }
                }
                if m != f64::MAX {
                    s = ArcSize::Constant { h: m, bias: 1.0 };
                }
            }
            let sr = if valid(s) {
                start_rate(s, length)
            } else {
                None
            };
            let z: Vec<f64> = (0..pl.len())
                .map(|i| match sr {
                    None => f64::NAN,
                    Some((start, r)) => {
                        let si = (if i > 0 { c[i - 1] } else { 0.0 }) - 0.5 * start;
                        (start + (r - 1.0) * si) as f32 as f64
                    }
                })
                .collect();
            let mut up: Vec<(Point, f64)> = vec![(pl[0], z[0])];
            for j in 1..pl.len() {
                upsample(pl[j - 1], pl[j], z[j - 1], z[j], &mut up);
            }
            let (ka, kb) = (kind(arc.cells[0]), kind(arc.cells[1]));
            let empty_both = matches!(ka, CellKind::Empty) && matches!(kb, CellKind::Empty);
            let m = if empty_both {
                0.0
            } else if arc.constrained || ka == CellKind::Quad || kb == CellKind::Quad {
                1.0
            } else {
                0.0
            };
            sections.push(
                up.into_iter()
                    .map(|(p, z)| (p, if empty_both { f64::NAN } else { z }, m))
                    .collect(),
            );
        }
        // Node values: weighted averages over the node's half-edges (faces in
        // index order, start before end).
        let mut node_zm = vec![(f64::NAN, f64::NAN); nodes.len()];
        for (n, zm) in node_zm.iter_mut().enumerate() {
            let (mut w, mut wz, mut wm) = (0.0, 0.0, 0.0);
            for (a, arc) in arcs.iter().enumerate() {
                for (end, is) in [(0usize, arc.from == n), (1, arc.to == n)] {
                    if !is {
                        continue;
                    }
                    let sec = &sections[a];
                    let (_, z, m) = if end == 0 { sec[0] } else { sec[sec.len() - 1] };
                    if z.is_nan() {
                        continue;
                    }
                    let tri_side =
                        |c: Option<usize>| !matches!(kind(c), CellKind::Quad | CellKind::Empty);
                    let real = tri_side(arc.cells[0]) || tri_side(arc.cells[1]);
                    let wt = if !real {
                        1e-6
                    } else if arc.constrained {
                        1e6
                    } else {
                        1.0
                    };
                    w += wt;
                    wz += wt * z;
                    wm += wt * m;
                }
            }
            if w != 0.0 {
                *zm = (wz / w, if wm / w > 0.5 { 1.0 } else { 0.0 });
            }
        }
        let oriented = |a: usize, reverse: bool| -> Vec<(Point, f64, f64)> {
            let mut s = sections[a].clone();
            let last = s.len() - 1;
            let (z0, m0) = node_zm[arcs[a].from];
            let (z1, m1) = node_zm[arcs[a].to];
            s[0].1 = z0;
            s[0].2 = m0;
            s[last].1 = z1;
            s[last].2 = m1;
            if reverse {
                s.reverse();
            }
            s
        };
        // Rings along boundary half-edges (region on the right), breaklines
        // between two regions.
        let boundary = |a: usize, o: usize| non_empty(arcs[a].cells[o]).is_none();
        let bearing = |a: usize, o: usize| -> f64 {
            let l = &arcs[a].line;
            let (p, q) = if o == 0 {
                (l[0], l[1])
            } else {
                (l[l.len() - 1], l[l.len() - 2])
            };
            let b = (q[1] - p[1]).atan2(q[0] - p[0]);
            if b < 0.0 {
                b + 2.0 * std::f64::consts::PI
            } else {
                b
            }
        };
        let head = |a: usize, o: usize| if o == 0 { arcs[a].to } else { arcs[a].from };
        let tail = |a: usize, o: usize| if o == 0 { arcs[a].from } else { arcs[a].to };
        let next_by_node = |a: usize, o: usize| -> (usize, usize) {
            let n = head(a, o);
            let refb = bearing(a, 1 - o);
            let mut best = f64::INFINITY;
            let mut pick = (a, 1 - o);
            let leaving: Vec<(usize, usize)> = arcs
                .iter()
                .enumerate()
                .flat_map(|(b, arc)| {
                    let mut v = Vec::new();
                    if arc.from == n {
                        v.push((b, 0));
                    }
                    if arc.to == n {
                        v.push((b, 1));
                    }
                    v
                })
                .collect();
            if leaving.len() == 1 {
                return pick;
            }
            for (b, ob) in leaving {
                if b == a && ob == 1 - o {
                    continue;
                }
                let mut d = refb - bearing(b, ob);
                if d < 0.0 {
                    d += 2.0 * std::f64::consts::PI;
                }
                if d < best {
                    best = d;
                    pick = (b, ob);
                }
            }
            pick
        };
        let mut visited: HashSet<usize> = HashSet::new();
        let mut rings: Vec<Vec<Point>> = Vec::new();
        let mut rings_zm: Vec<Vec<(f64, f64)>> = Vec::new();
        let mut lines: Vec<Vec<Point>> = Vec::new();
        let mut lines_zm: Vec<Vec<(f64, f64)>> = Vec::new();
        for f in 0..arcs.len() {
            if visited.contains(&f) {
                continue;
            }
            let mut he = (f, 0usize);
            if !boundary(f, 0) {
                he.1 = 1;
            } else if boundary(f, 1) {
                visited.insert(f);
                continue;
            }
            if !boundary(he.0, he.1) {
                visited.insert(f);
                let s = oriented(f, true);
                lines.push(s.iter().map(|x| x.0).collect());
                lines_zm.push(s.iter().map(|x| (x.1, x.2)).collect());
                continue;
            }
            let start = he;
            let mut poly: Vec<(Point, f64, f64)> = Vec::new();
            for _ in 0..2 * arcs.len() {
                let flip = (he.0, 1 - he.1);
                if boundary(flip.0, flip.1) {
                    visited.insert(he.0);
                    he = if arcs[flip.0].cells[flip.1].is_some() {
                        *next_in_cell
                            .get(&flip)
                            .ok_or("size function: broken cell ring")?
                    } else {
                        next_by_node(flip.0, flip.1)
                    };
                    if he == start {
                        break;
                    }
                    continue;
                }
                let mut s = oriented(he.0, he.1 == 1);
                s.pop();
                poly.extend(s);
                if !visited.insert(he.0) {
                    return Err("size function: ring visited an arc twice".into());
                }
                // A half-edge with a cell (an Empty region) continues in that
                // cell's ring; one without continues around its head node.
                he = if arcs[he.0].cells[he.1].is_some() {
                    *next_in_cell
                        .get(&he)
                        .ok_or("size function: broken cell ring")?
                } else {
                    next_by_node(he.0, he.1)
                };
                if he == start {
                    break;
                }
            }
            let _ = tail;
            rings.push(poly.iter().map(|x| x.0).collect());
            rings_zm.push(poly.iter().map(|x| (x.1, x.2)).collect());
        }
        // Enforced extent: 5 x the arcs' extent around its center.
        let mut e = [f64::MAX, f64::MAX, -f64::MAX, -f64::MAX];
        for a in arcs {
            for p in &a.line {
                e = [
                    e[0].min(p[0]),
                    e[1].min(p[1]),
                    e[2].max(p[0]),
                    e[3].max(p[1]),
                ];
            }
        }
        let (cx, cy) = ((e[2] + e[0]) * 0.5, (e[3] + e[1]) * 0.5);
        let (w, h) = ((e[2] - e[0]) * 5.0, (e[3] - e[1]) * 5.0);
        let mbr = [cx - w * 0.5, cy - h * 0.5, cx + w * 0.5, cy + h * 0.5];
        let mut tin = Tin::compute_with(&rings, &rings_zm, &lines, &lines_zm, Some(mbr))?;

        // Labels: region of each triangle by flood fill from the arc sides
        // (constrained edges block).
        let labels = label_triangles(&tin, arcs, &sections, &non_empty);
        let params: Vec<Params> = regions
            .iter()
            .map(|r| match r.kind {
                CellKind::Triangle => Params {
                    target: r.size as f64,
                    stretch: r.stretch as f64,
                },
                CellKind::Cartesian => Params {
                    target: ((r.size * r.secondary) as f64).sqrt(),
                    stretch: r.stretch as f64,
                },
                CellKind::Quad => Params {
                    target: if r.nominal.is_nan() { 1e10 } else { r.nominal },
                    stretch: r.stretch as f64,
                },
                CellKind::Empty => Params {
                    target: 1e10,
                    stretch: -1.0,
                },
            })
            .collect();
        let label_tin = tin.clone();
        let cursor = Cell::new(0usize);
        let ptsp = |p: Point| -> Params {
            let t = label_tin.locate(p, cursor.get());
            if let Some(t) = t {
                cursor.set(t);
                if let Some(c) = labels[t] {
                    return params[c];
                }
            }
            Params {
                target: 1e10,
                stretch: f64::NAN,
            }
        };
        let state: Vec<bool> = (0..tin.pts.len())
            .map(|i| i >= SUPER && tin.m[i] == 1.0)
            .collect(); // true = FIXED
        interior_fill(&mut tin, &ptsp)?;
        fill_sizes(&mut tin, &state, &ptsp)?;
        Ok(SizeFunction {
            tin,
            cursor: Cell::new(0),
            recording: false,
            first: Cell::new(None),
            start: 0,
        })
    }

    /// The size function of a Cartesian boundary gap (v5; RAS2025's region
    /// size function of a paver region with stretch rate 0): the TIN of the
    /// gap `rings` (outer clockwise, then islands), ring points at the mean
    /// length of their constrained edges, interior fill points at `1e10`,
    /// then sizes telescoped from the ring points at rate 0.1 (bounded by
    /// the fill values).
    pub fn gap(rings: &[Vec<Point>]) -> Result<SizeFunction, String> {
        let mut tin = Tin::compute(rings, &[])?;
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
        let n_ring = tin.pts.len();
        let state: Vec<bool> = (0..n_ring).map(|k| k >= SUPER && acc[k].0 > 0).collect();
        let fill = |_: Point| Params {
            target: 1e10,
            stretch: 0.25,
        };
        interior_fill(&mut tin, &fill)?;
        for k in n_ring..tin.pts.len() {
            tin.z[k] = 1e10;
        }
        for k in 0..SUPER.min(tin.z.len()) {
            if tin.z[k].is_nan() {
                tin.z[k] = 1e10;
            }
        }
        let tele = |_: Point| Params {
            target: 1e10,
            stretch: 0.1,
        };
        let (z, _) = telescope(&tin, &state, 1.0, true, &tele);
        tin.z = z;
        Ok(SizeFunction {
            tin,
            cursor: Cell::new(0),
            recording: false,
            first: Cell::new(None),
            start: 0,
        })
    }

    /// A copy that starts from the same walk cursor and records its first
    /// query, so that [`SizeFunction::adopt`] can tell whether the fork's run
    /// is the run this function would make from its cursor at that time.
    pub fn fork(&self) -> SizeFunction {
        SizeFunction {
            tin: self.tin.clone(),
            cursor: Cell::new(self.cursor.get()),
            recording: true,
            first: Cell::new(None),
            start: self.cursor.get(),
        }
    }

    /// Whether `fork`'s queries are the ones this function would answer
    /// now, from its current cursor; if so, the cursor is advanced to where
    /// that run leaves it.
    ///
    /// A query's answer depends only on its point and the start cursor, and
    /// each query starts from the triangle the previous one found (an
    /// unlocated query leaves the cursor as it was). So the two runs are
    /// identical query for query when:
    /// - the fork made no query (its result does not involve this function,
    ///   and the cursor stays where it is);
    /// - it started from this cursor;
    /// - or its first query found a triangle, and the walk from this cursor
    ///   (the real sequential walk, `Tin::locate`) finds the same triangle:
    ///   both runs then hold the same cursor after query one, and every later
    ///   query repeats exactly.
    ///
    /// Otherwise this returns false and the caller runs the work again on
    /// this function.
    pub fn adopt(&self, fork: &SizeFunction) -> bool {
        if !fork.recording {
            return false; // not a fork: nothing tells whether its run matches
        }
        let Some((q1, t1)) = fork.first.get() else {
            return true;
        };
        let now = self.cursor.get();
        let same = fork.start == now || (t1.is_some() && self.tin.locate(q1, now) == t1);
        if same {
            self.cursor.set(fork.cursor.get());
        }
        same
    }

    /// The walk cursor (the triangle of the last located query).
    pub fn cursor(&self) -> usize {
        self.cursor.get()
    }

    /// Set the walk cursor (to the state a sequential run would have left).
    pub fn set_cursor(&self, t: usize) {
        self.cursor.set(t);
    }

    fn locate_cursor(&self, p: Point) -> Option<usize> {
        let t = self.tin.locate(p, self.cursor.get());
        if self.recording && self.first.get().is_none() {
            self.first.set(Some((p, t)));
        }
        t
    }

    /// RAS2025 "QueryRange" (v5): the interpolated size, `-9999` outside
    /// the TIN or (with `check_inside`) in an exterior triangle, NaN when the
    /// point is outside the located triangle.
    pub fn query_range(&self, p: Point, check_inside: bool) -> f64 {
        let Some(t) = self.locate_cursor(p) else {
            return -9999.0;
        };
        self.cursor.set(t);
        if check_inside && self.tin.tris[t].deleted {
            return -9999.0;
        }
        let w = self.tin.weights(t, p);
        let r = self.tin.tris[t].p;
        if w.iter().any(|&l| !(-1e-6..=1.0 + 1e-6).contains(&l)) {
            return f64::NAN;
        }
        self.tin.z[r[0]] * w[0] + self.tin.z[r[1]] * w[1] + self.tin.z[r[2]] * w[2]
    }

    /// Interpolated size at `p` (RAS2025 "Query"; -9999 outside the TIN).
    pub fn query(&self, p: Point) -> f64 {
        let Some(t) = self.locate_cursor(p) else {
            return -9999.0;
        };
        self.cursor.set(t);
        let w = self.tin.weights(t, p);
        let r = self.tin.tris[t].p;
        if w.iter().any(|&l| !(-1e-6..=1.0 + 1e-6).contains(&l)) {
            return f64::NAN;
        }
        self.tin.z[r[0]] * w[0] + self.tin.z[r[1]] * w[1] + self.tin.z[r[2]] * w[2]
    }
}

fn label_triangles(
    tin: &Tin,
    arcs: &[SfArc],
    sections: &[Vec<(Point, f64, f64)>],
    non_empty: &dyn Fn(Option<usize>) -> Option<usize>,
) -> Vec<Option<usize>> {
    let mut labels: Vec<Option<usize>> = vec![None; tin.tris.len()];
    let mut done: HashSet<usize> = HashSet::new();
    let mut t0 = 0usize;
    let mut directed = std::collections::HashMap::new();
    for (t, r) in tin.tris.iter().enumerate() {
        for i in 0..3 {
            directed.insert((r.p[i], r.p[(i + 1) % 3]), t);
        }
    }
    let nearest = |q: Point, t: &mut usize| -> Option<usize> {
        let tt = tin.locate(q, *t)?;
        *t = tt;
        let p = tin.tris[tt].p;
        let d: Vec<f64> = p.iter().map(|&i| dist(q, tin.pts[i])).collect();
        Some(if d[0] < d[1] {
            if d[0] < d[2] { p[0] } else { p[2] }
        } else if d[1] < d[2] {
            p[1]
        } else {
            p[2]
        })
    };
    for (a, arc) in arcs.iter().enumerate() {
        let cells = [non_empty(arc.cells[0]), non_empty(arc.cells[1])];
        let sec = &sections[a];
        if sec.len() < 2 {
            continue;
        }
        for side in 0..2 {
            let Some(c) = cells[side] else { continue };
            if done.contains(&c) {
                continue;
            }
            let (Some(pa), Some(pb)) = (nearest(sec[0].0, &mut t0), nearest(sec[1].0, &mut t0))
            else {
                continue;
            };
            // Left of pa -> pb is the triangle with directed edge pa -> pb.
            let seed = if side == 0 {
                directed.get(&(pa, pb))
            } else {
                directed.get(&(pb, pa))
            };
            let Some(&seed) = seed else { continue };
            let mut stack = vec![seed];
            while let Some(x) = stack.pop() {
                if labels[x].is_some() {
                    continue;
                }
                labels[x] = Some(c);
                let r = tin.tris[x];
                for i in 0..3 {
                    let n = r.at[i];
                    if n >= 0
                        && !tin.is_constrained(r.p[i], r.p[(i + 1) % 3])
                        && labels[n as usize].is_none()
                    {
                        stack.push(n as usize);
                    }
                }
            }
            done.insert(c);
        }
    }
    labels
}

pub(crate) fn interior_fill(tin: &mut Tin, ptsp: &dyn Fn(Point) -> Params) -> Result<(), String> {
    tin.m = tin.z.clone();
    for m in tin.m.iter_mut() {
        if m.is_nan() {
            *m = f64::MAX;
        }
    }
    let mut queue: Heap<([usize; 3], usize)> = Heap::new();
    let enqueue =
        |tin: &Tin, queue: &mut Heap<([usize; 3], usize)>, k: usize| -> Result<(), String> {
            let r = tin.tris[k];
            if r.deleted {
                return Ok(());
            }
            let cr = tin.constrained_radius(k)?;
            let mm = tin.m[r.p[0]].min(tin.m[r.p[1]]).min(tin.m[r.p[2]]);
            queue.push((r.p, k), (0.0 - cr) / mm);
            Ok(())
        };
    for k in 0..tin.tris.len() {
        if !tin.tris[k].deleted {
            let sp = ptsp(tin.centroid(k));
            if !sp.stretch.is_nan() && sp.stretch != 0.0 {
                enqueue(tin, &mut queue, k)?;
            }
        }
    }
    let n_start = tin.pts.len();
    for _ in 0..n_start {
        let mut tri = None;
        let mut prio = 0.0;
        while let Some(((p, idx), pr)) = queue.pop() {
            prio = pr;
            if tin.tris[idx].p == p {
                tri = Some(idx);
                break;
            }
        }
        let Some(mut t) = tri else { break };
        let sp = ptsp(tin.centroid(t));
        if 0.0 - prio < 1.0 + sp.stretch {
            break;
        }
        let [a, b, c] = tin.tri_pts(t);
        let pt = super::tin::circumcenter(a, b, c).ok_or("collinear triangle in the size TIN")?;
        if !find_constrained_insertion(tin, pt, &mut t)? {
            continue;
        }
        let (p, _) = tin.insert(pt, &mut t)?;
        let mut best = f64::MAX;
        for (q, both) in tin.points_around(p, t) {
            if !both {
                best = best.min(tin.m[q] + dist(tin.pts[q], pt) * sp.stretch);
            }
        }
        tin.m[p] = best;
        let created = tin.dyn_created.clone();
        for k in created {
            enqueue(tin, &mut queue, k)?;
        }
    }
    Ok(())
}

fn find_constrained_insertion(tin: &Tin, pt: Point, tri: &mut usize) -> Result<bool, String> {
    for _ in 0..tin.tris.len() {
        let w = tin.weights(*tri, pt);
        let mut next: isize = -1;
        for (j, &wj) in w.iter().enumerate() {
            let at = (j + 1) % 3;
            if wj > 0.01 {
                continue;
            }
            let r = tin.tris[*tri];
            if tin.is_constrained(r.p[at], r.p[(at + 1) % 3]) {
                return Ok(false);
            }
            if wj < 0.0 {
                next = r.at[at];
                if next >= 0 {
                    break;
                }
                return Ok(false);
            }
        }
        if next >= 0 {
            *tri = next as usize;
            continue;
        }
        return Ok(true);
    }
    Err("size function: insertion walk failed".into())
}

/// Shortest-path "telescoping" of sizes from the fixed nodes (`sign` +1:
/// smallest z + rate d; -1: largest z - rate d). Returns values and path
/// distances.
fn telescope(
    tin: &Tin,
    state: &[bool],
    sign: f64,
    bound_by_free: bool,
    ptsp: &dyn Fn(Point) -> Params,
) -> (Vec<f64>, Vec<f64>) {
    let n = tin.pts.len();
    let fixed = |k: usize| k < state.len() && state[k];
    let mut z = tin.z.clone();
    let mut d = vec![0.0; n];
    if !bound_by_free {
        for (k, zk) in z.iter_mut().enumerate() {
            if !fixed(k) {
                *zk = f64::NAN;
            }
        }
    }
    let mut visited = vec![false; n];
    let mut pq: Heap<usize> = Heap::new();
    let mut tri = 0usize;
    let mut visit = |u: usize,
                     z: &mut Vec<f64>,
                     d: &mut Vec<f64>,
                     visited: &Vec<bool>,
                     pq: &mut Heap<usize>| {
        if u < SUPER {
            return;
        }
        let Some(t) = tin.locate(tin.pts[u], tri) else {
            return;
        };
        tri = t;
        for (q, both) in tin.points_around(u, t) {
            if visited[q] || fixed(q) || (q >= SUPER && both) {
                continue;
            }
            let mut rate = f64::MAX;
            let (l, r) = tin.edge_sides(u, q, t);
            if let Some(l) = l {
                let sp = ptsp(tin.centroid(l));
                if sp.stretch.is_finite() {
                    rate = sp.stretch;
                }
            }
            if let Some(r) = r {
                let sp = ptsp(tin.centroid(r));
                if sp.stretch.is_finite() {
                    rate = rate.min(sp.stretch);
                }
            }
            if rate == f64::MAX {
                rate = 0.1;
            }
            let dq = dist(tin.pts[q], tin.pts[u]);
            let cand = z[u] + (sign * rate) * dq;
            if z[q].is_nan() || sign * cand < sign * z[q] {
                z[q] = cand;
                d[q] = d[u] + dq;
                pq.push(q, sign * z[q]);
            }
        }
    };
    for k in 0..n {
        if fixed(k) {
            visited[k] = true;
            visit(k, &mut z, &mut d, &visited, &mut pq);
        } else if z[k].is_finite() {
            pq.push(k, sign * z[k]);
        }
    }
    while let Some((k, pr)) = pq.pop() {
        if !(pr > sign * z[k]) {
            visited[k] = true;
            visit(k, &mut z, &mut d, &visited, &mut pq);
        }
    }
    for zk in z.iter_mut() {
        if zk.is_nan() {
            *zk = if sign > 0.0 { 1e8 } else { 0.0 };
        }
    }
    (z, d)
}

fn fill_sizes(tin: &mut Tin, state: &[bool], ptsp: &dyn Fn(Point) -> Params) -> Result<(), String> {
    let (mut up, pdu) = telescope(tin, state, 1.0, false, ptsp);
    let (mut lo, pdl) = telescope(tin, state, -1.0, false, ptsp);
    for k in 0..tin.pts.len() {
        let z = tin.z[k];
        if z.is_finite() {
            if z < lo[k] {
                tin.z[k] = lo[k];
            } else if z > up[k] {
                tin.z[k] = up[k];
            }
        }
    }
    let (up2, _) = telescope(tin, state, 1.0, true, ptsp);
    let (lo2, _) = telescope(tin, state, -1.0, true, ptsp);
    let len = state.len();
    for k in 0..tin.pts.len() {
        if up[k] < lo[k] {
            if k >= len || !state[k] {
                let s = pdu[k] + pdl[k];
                let w = if s == 0.0 { 0.5 } else { pdl[k] / s };
                let v = w * up[k] + (1.0 - w) * lo[k];
                up[k] = v;
                lo[k] = v;
                tin.z[k] = v;
            }
        } else {
            let a = up[k].min(up2[k].max(lo[k]));
            let b = up[k].min(lo2[k].max(lo[k]));
            if a < b {
                tin.z[k] = 0.5 * (a + b);
            } else {
                let t = ptsp(tin.pts[k]).target;
                tin.z[k] = if t.is_finite() {
                    if t > a {
                        a
                    } else if t < b {
                        b
                    } else {
                        t
                    }
                } else {
                    0.5 * (a + b)
                };
            }
        }
        tin.m[k] = tin.z[k];
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn square() -> SizeFunction {
        // Outer ring clockwise (the `gap` convention).
        let ring = vec![[0.0, 0.0], [0.0, 100.0], [100.0, 100.0], [100.0, 0.0]];
        SizeFunction::gap(&[ring]).expect("gap size function")
    }

    /// A fork that made no query is adopted and leaves the cursor where the
    /// previous region put it (PR #102 review, blocker 2: it used to rewind
    /// the cursor to the fork's start).
    #[test]
    fn adopt_keeps_the_cursor_for_an_unqueried_fork() {
        let sf = square();
        let start = sf.cursor();
        let (f1, f2) = (sf.fork(), sf.fork());
        let p = [70.0, 20.0];
        f1.query(p);
        let after = {
            let s = square();
            s.query(p);
            s.cursor()
        };
        assert_ne!(
            after, start,
            "the query must move the cursor for this test to bite"
        );
        assert!(sf.adopt(&f1));
        assert_eq!(sf.cursor(), after);
        assert!(sf.adopt(&f2));
        assert_eq!(sf.cursor(), after, "an unqueried fork rewound the cursor");
    }

    /// A first query that finds no triangle (outside the TIN) leaves each
    /// run's cursor where it was, so a fork that started elsewhere is not
    /// adopted even when the sequential walk also finds nothing; a function
    /// that is not a fork is never adopted.
    #[test]
    fn adopt_refuses_an_unlocated_first_query_from_another_cursor() {
        let sf = square();
        let fork = sf.fork();
        let far = [1.0e7, -1.0e7];
        assert_eq!(fork.query(far).to_bits(), (-9999.0f64).to_bits());
        sf.query([70.0, 20.0]);
        let now = sf.cursor();
        assert_ne!(now, fork.start, "the shared cursor must have moved");
        assert_eq!(sf.tin.locate(far, now), None);
        assert!(!sf.adopt(&fork));
        assert_eq!(sf.cursor(), now, "a refused fork must not move the cursor");
        assert!(!sf.adopt(&square()), "a non-fork is not adopted");
    }

    /// A fork forked at another cursor is adopted exactly when the real
    /// walk from the current cursor finds the triangle its first query found.
    #[test]
    fn adopt_replays_the_first_query_from_the_current_cursor() {
        for (a, b) in [
            ([70.0, 20.0], [20.0, 80.0]),
            ([20.0, 80.0], [70.0, 20.0]),
            ([50.0, 50.0], [10.0, 10.0]),
        ] {
            let sf = square();
            let fork = sf.fork();
            let v = fork.query(b);
            sf.query(a);
            let now = sf.cursor();
            let t1 = fork.first.get().and_then(|f| f.1);
            let expect = fork.start == now || (t1.is_some() && sf.tin.locate(b, now) == t1);
            let adopted = sf.adopt(&fork);
            assert_eq!(adopted, expect);
            if adopted {
                // The adopted run's answer is the sequential one.
                let s = square();
                s.query(a);
                assert_eq!(s.query(b).to_bits(), v.to_bits());
            }
        }
    }
}
