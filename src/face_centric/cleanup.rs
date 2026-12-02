//! Post-processing recipes on the final cells (`options.recipe`).
//!
//! RAS2025 applies a per-region recipe after meshing (default `SwapEdges,
//! Smooth, Merge(0), Smooth, Split(0.1)`). Its operations were probed on
//! RAS2025 0.1.0.5048 one at a time (see docs/face-centric.md): `SwapEdges`,
//! `Merge(t)` and `Split(t)` changed nothing on Delaunay-paved regions,
//! `Smooth` and `SmoothAngles` move interior facepoints only, `MergeFaces`
//! removes interior facepoints whose shortest face is short for the local size
//! (the neighbor stays in place), and `RemoveFaces` joins triangle pairs.
//!
//! This module implements those operations on the cell rings, restricted to
//! movable vertices (paved interior points; never arc facepoints or structured
//! grid nodes), plus two operations of our own: `Orthogonalize(n)` and
//! `LimitGrowth(r)`. Every change keeps all cells strictly convex and
//! counter-clockwise. The operations are deterministic. They reproduce the
//! RAS2025 effects qualitatively, not its exact facepoint positions.

use super::FcError;
use super::cells::{CellKind, Cells};
use super::predicates::orient;
use crate::geom::{self, Point};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

/// One recipe operation.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Op {
    /// Delaunay edge flips between triangle pairs (unconstrained edges only).
    SwapEdges,
    /// Damped umbrella (neighbor-average) smoothing, `n` passes.
    Smooth(u32),
    /// Angle-bisector smoothing (each incident angle pulled toward an even
    /// split), `n` passes.
    SmoothAngles(u32),
    /// Simultaneous (Jacobi) passes moving every movable vertex to the
    /// area-weighted centroid of its cells, `n` passes. On RAS2025 0.1.0.5048
    /// raw pavings this leaves exactly the points RAS2025's `Smooth()` (two
    /// passes) and `Default()` (three passes) leave, and lands within a median
    /// 0.4 ft of RAS2025's positions on a 50 ft square (not exact).
    CentroidSmooth(u32),
    /// Remove a movable vertex whose shortest face is below `ratio` times the
    /// local size by merging it into that neighbor (short-face removal).
    MergeFaces(f64),
    /// Remove the face between two triangles whose circumcenters nearly
    /// coincide (circumcenter separation over face length below `t`: the
    /// dual length of the face is about zero), joining them into a convex
    /// quadrilateral; smallest separation first.
    RemoveFaces(f64),
    /// Local search on movable vertices minimizing the squared face
    /// orthogonality deviation (degrees) around each vertex, `n` passes.
    Orthogonalize(u32),
    /// Local search on movable vertices reducing adjacent-cell area ratios
    /// above `r` (growth limiting), 8 passes.
    LimitGrowth(f64),
}

/// Jacobi centroid passes of `Default()`: RAS2025 0.1.0.5048's default recipe
/// leaves the same points as three passes.
pub const DEFAULT_SMOOTH_PASSES: u32 = 3;

/// Parse a recipe such as `"SwapEdges(), Smooth(4), MergeFaces(0.6)"`.
/// An empty string is the empty recipe (no post-processing: the RAS2025 raw
/// paving). `Default()` approximates RAS2025's default post-processing as
/// `SwapEdges(), CentroidSmooth(3)`.
pub fn parse_recipe(s: &str) -> Result<Vec<Op>, String> {
    let mut ops = Vec::new();
    let mut rest = s.trim();
    while !rest.is_empty() {
        let open = rest
            .find('(')
            .ok_or_else(|| format!("recipe: expected '(' after {rest:?}"))?;
        let close = rest[open..]
            .find(')')
            .map(|k| open + k)
            .ok_or_else(|| format!("recipe: missing ')' in {rest:?}"))?;
        let name = rest[..open].trim();
        let arg = rest[open + 1..close].trim();
        let num = |dflt: f64| -> Result<f64, String> {
            if arg.is_empty() {
                return Ok(dflt);
            }
            let v: f64 = arg
                .parse()
                .map_err(|_| format!("recipe: {name}({arg}) needs a number"))?;
            if v.is_finite() && v >= 0.0 {
                Ok(v)
            } else {
                Err(format!("recipe: {name}({arg}) must be finite and >= 0"))
            }
        };
        let count = |dflt: f64| -> Result<u32, String> {
            let v = num(dflt)?;
            if v.fract() != 0.0 || v > 1000.0 {
                return Err(format!("recipe: {name}({arg}) needs an integer 0..=1000"));
            }
            Ok(v as u32)
        };
        match name {
            // RAS2025's default post-processing, approximated (see `Op::CentroidSmooth`).
            "Default" if arg.is_empty() => {
                ops.push(Op::SwapEdges);
                ops.push(Op::CentroidSmooth(DEFAULT_SMOOTH_PASSES));
            }
            "CentroidSmooth" => ops.push(Op::CentroidSmooth(count(2.0)?)),
            "SwapEdges" => ops.push(Op::SwapEdges),
            "Smooth" => ops.push(Op::Smooth(count(4.0)?)),
            "SmoothAngles" => ops.push(Op::SmoothAngles(count(4.0)?)),
            "MergeFaces" => ops.push(Op::MergeFaces(num(0.6)?.min(1.0))),
            "RemoveFaces" => ops.push(Op::RemoveFaces(num(0.05)?.min(2.0))),
            "Orthogonalize" => ops.push(Op::Orthogonalize(count(4.0)?)),
            "LimitGrowth" => {
                let r = num(2.0)?;
                if r < 1.0 {
                    return Err(format!("recipe: LimitGrowth({arg}) needs a ratio >= 1"));
                }
                ops.push(Op::LimitGrowth(r));
            }
            other => return Err(format!("recipe: unknown operation {other:?}")),
        }
        rest = rest[close + 1..].trim_start();
        rest = rest.strip_prefix(',').unwrap_or(rest).trim_start();
    }
    Ok(ops)
}

#[derive(Debug, Clone, Default, PartialEq, serde::Serialize)]
pub struct CleanupStats {
    pub swapped_edges: usize,
    pub smoothed_moves: usize,
    pub merged_faces: usize,
    pub removed_faces: usize,
    pub orthogonality_moves: usize,
    pub growth_moves: usize,
}

/// Cells plus the data the operations need.
pub struct Ctx<'a> {
    pub cells: &'a mut Cells,
    pub points: &'a mut [Point],
    /// Vertex may move or be removed.
    pub movable: &'a [bool],
    /// Undirected edges that must be kept (arcs, structured edges).
    pub constrained: &'a HashSet<(usize, usize)>,
    /// Local target size at a point in a planar face.
    pub size: &'a dyn Fn(usize, Point) -> f64,
}

fn ukey(a: usize, b: usize) -> (usize, usize) {
    if a < b { (a, b) } else { (b, a) }
}

/// Cells around each vertex.
fn stars(cells: &Cells) -> BTreeMap<usize, Vec<usize>> {
    let mut s: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for (c, r) in cells.rings.iter().enumerate() {
        for &v in r {
            s.entry(v).or_default().push(c);
        }
    }
    s
}

fn ring_pts(points: &[Point], r: &[usize]) -> Vec<Point> {
    r.iter().map(|&i| points[i]).collect()
}

/// Strictly convex counter-clockwise ring with every angle above `min_deg`.
fn convex_ok(p: &[Point], min_deg: f64) -> bool {
    let n = p.len();
    if n < 3 {
        return false;
    }
    let s = (min_deg.to_radians()).sin();
    (0..n).all(|k| {
        let (a, b, c) = (p[(k + n - 1) % n], p[k], p[(k + 1) % n]);
        let o = orient(a, b, c);
        let la = geom::distance(a, b);
        let lc = geom::distance(b, c);
        o > 0.0 && o >= s * la * lc
    })
}

/// Minimum angle allowed by moves (degrees).
const MIN_ANGLE: f64 = 5.0;
/// Smoothing keeps a star's minimum angle at least min(previous, this) (degrees).
const KEEP_ANGLE: f64 = 30.0;
/// Minimum angle of cells created by `MergeFaces` and `RemoveFaces` (degrees).
const MERGE_MIN_ANGLE: f64 = 25.0;

/// Smallest interior angle (degrees) over the cells of a star.
fn star_min_angle(ctx: &Ctx, star: &[usize]) -> f64 {
    let mut m = 180.0f64;
    for &c in star {
        let p = ring_pts(ctx.points, &ctx.cells.rings[c]);
        let n = p.len();
        for k in 0..n {
            let (a, b, d) = (p[(k + n - 1) % n], p[k], p[(k + 1) % n]);
            let (ux, uy) = (a[0] - b[0], a[1] - b[1]);
            let (vx, vy) = (d[0] - b[0], d[1] - b[1]);
            m = m.min((ux * vy - uy * vx).atan2(ux * vx + uy * vy).to_degrees());
        }
    }
    m
}

/// Area centroid of a straight-sided ring.
fn centroid(p: &[Point]) -> Point {
    let (mut a, mut cx, mut cy) = (0.0, 0.0, 0.0);
    let n = p.len();
    for k in 0..n {
        let (q, r) = (p[k], p[(k + 1) % n]);
        let w = q[0] * r[1] - r[0] * q[1];
        a += w;
        cx += (q[0] + r[0]) * w;
        cy += (q[1] + r[1]) * w;
    }
    if a.abs() < 1e-300 {
        let m = p.iter().fold([0.0, 0.0], |s, q| [s[0] + q[0], s[1] + q[1]]);
        return [m[0] / n as f64, m[1] / n as f64];
    }
    [cx / (3.0 * a), cy / (3.0 * a)]
}

/// Apply `ops` in order.
pub fn apply(ctx: &mut Ctx, ops: &[Op]) -> Result<CleanupStats, FcError> {
    let mut st = CleanupStats::default();
    for op in ops {
        match *op {
            Op::SwapEdges => st.swapped_edges += swap_edges(ctx),
            Op::Smooth(n) => st.smoothed_moves += smooth(ctx, n, false),
            Op::SmoothAngles(n) => st.smoothed_moves += smooth(ctx, n, true),
            Op::CentroidSmooth(n) => st.smoothed_moves += centroid_smooth(ctx, n),
            Op::MergeFaces(r) => st.merged_faces += merge_faces(ctx, r),
            Op::RemoveFaces(a) => st.removed_faces += remove_faces(ctx, a),
            Op::Orthogonalize(n) => {
                st.orthogonality_moves += optimize(ctx, n, Objective::Orthogonality)
            }
            Op::LimitGrowth(r) => st.growth_moves += optimize(ctx, 8, Objective::Growth(r)),
        }
    }
    Ok(st)
}

/// Edges shared by two triangle cells of one planar face.
fn triangle_pairs(cells: &Cells) -> BTreeMap<(usize, usize), Vec<usize>> {
    let mut m: BTreeMap<(usize, usize), Vec<usize>> = BTreeMap::new();
    for (c, r) in cells.rings.iter().enumerate() {
        if cells.kind[c] != CellKind::Triangle {
            continue;
        }
        for k in 0..3 {
            m.entry(ukey(r[k], r[(k + 1) % 3])).or_default().push(c);
        }
    }
    m
}

fn third(r: &[usize], a: usize, b: usize) -> usize {
    r.iter().copied().find(|&v| v != a && v != b).unwrap_or(a)
}

fn in_circle(a: Point, b: Point, c: Point, d: Point) -> f64 {
    let (adx, ady) = (a[0] - d[0], a[1] - d[1]);
    let (bdx, bdy) = (b[0] - d[0], b[1] - d[1]);
    let (cdx, cdy) = (c[0] - d[0], c[1] - d[1]);
    let ad = adx * adx + ady * ady;
    let bd = bdx * bdx + bdy * bdy;
    let cd = cdx * cdx + cdy * cdy;
    adx * (bdy * cd - bd * cdy) - ady * (bdx * cd - bd * cdx) + ad * (bdx * cdy - bdy * cdx)
}

fn swap_edges(ctx: &mut Ctx) -> usize {
    let mut flips = 0;
    for _ in 0..32 {
        let mut changed = false;
        let pairs = triangle_pairs(ctx.cells);
        let mut touched: HashSet<usize> = HashSet::new();
        for (&(a, b), ts) in &pairs {
            let [t0, t1] = ts[..] else { continue };
            if ctx.cells.face[t0] != ctx.cells.face[t1]
                || ctx.constrained.contains(&(a, b))
                || touched.contains(&t0)
                || touched.contains(&t1)
            {
                continue;
            }
            let r0 = ctx.cells.rings[t0].clone();
            let (c, d) = (third(&r0, a, b), third(&ctx.cells.rings[t1], a, b));
            // Orient t0 as (p, q, c) CCW with edge p->q = the shared edge.
            let k = r0.iter().position(|&v| v == c).unwrap_or(0);
            let (p, q) = (r0[(k + 1) % 3], r0[(k + 2) % 3]);
            let pt = |i: usize| ctx.points[i];
            if in_circle(pt(p), pt(q), pt(c), pt(d)) <= 1e-9 * geom::distance(pt(p), pt(q)).powi(4)
            {
                continue;
            }
            let (n0, n1) = (vec![c, p, d], vec![d, q, c]);
            if !convex_ok(&ring_pts(ctx.points, &n0), 0.0)
                || !convex_ok(&ring_pts(ctx.points, &n1), 0.0)
            {
                continue;
            }
            ctx.cells.rings[t0] = n0;
            ctx.cells.rings[t1] = n1;
            touched.insert(t0);
            touched.insert(t1);
            flips += 1;
            changed = true;
        }
        if !changed {
            break;
        }
    }
    flips
}

/// Neighbors of `v` over its cells' edges.
fn neighbors(cells: &Cells, star: &[usize], v: usize) -> BTreeSet<usize> {
    let mut out = BTreeSet::new();
    for &c in star {
        let r = &cells.rings[c];
        let n = r.len();
        if let Some(k) = r.iter().position(|&x| x == v) {
            out.insert(r[(k + 1) % n]);
            out.insert(r[(k + n - 1) % n]);
        }
    }
    out
}

fn star_valid(ctx: &Ctx, star: &[usize]) -> bool {
    star.iter()
        .all(|&c| convex_ok(&ring_pts(ctx.points, &ctx.cells.rings[c]), MIN_ANGLE))
}

fn smooth(ctx: &mut Ctx, passes: u32, angles: bool) -> usize {
    const OMEGA: f64 = 0.6;
    let mut moves = 0;
    for _ in 0..passes {
        let stars = stars(ctx.cells);
        let mut any = false;
        for (&v, star) in &stars {
            if !ctx.movable[v] {
                continue;
            }
            let p = ctx.points[v];
            let target = if angles {
                angle_target(ctx, star, v)
            } else {
                let nb = neighbors(ctx.cells, star, v);
                let n = nb.len().max(1) as f64;
                let s = nb.iter().fold([0.0, 0.0], |s, &w| {
                    [s[0] + ctx.points[w][0], s[1] + ctx.points[w][1]]
                });
                [s[0] / n, s[1] / n]
            };
            let q = [
                p[0] + OMEGA * (target[0] - p[0]),
                p[1] + OMEGA * (target[1] - p[1]),
            ];
            if q == p || !(q[0].is_finite() && q[1].is_finite()) {
                continue;
            }
            ctx.points[v] = q;
            if star_valid(ctx, star) {
                moves += 1;
                any = true;
            } else {
                ctx.points[v] = p;
            }
        }
        if !any {
            break;
        }
    }
    moves
}

/// Jacobi passes toward the area-weighted centroid of each vertex's cells.
/// All targets of a pass come from the positions before it; a vertex whose
/// move leaves a cell of its star invalid, or lowers the star's minimum angle
/// below the smaller of its previous value and 30 degrees, is put back
/// (repeated until every kept star passes).
fn centroid_smooth(ctx: &mut Ctx, passes: u32) -> usize {
    let mut moves = 0;
    for _ in 0..passes {
        let stars = stars(ctx.cells);
        let mut targets: Vec<(usize, Point)> = Vec::new();
        for (&v, star) in &stars {
            if !ctx.movable[v] {
                continue;
            }
            let (mut sa, mut sx, mut sy) = (0.0, 0.0, 0.0);
            for &c in star {
                let p = ring_pts(ctx.points, &ctx.cells.rings[c]);
                let a = ring_area(&p);
                let m = centroid(&p);
                sa += a;
                sx += a * m[0];
                sy += a * m[1];
            }
            if sa.is_nan() || sa <= 0.0 {
                continue;
            }
            let q = [sx / sa, sy / sa];
            if q != ctx.points[v] && q[0].is_finite() && q[1].is_finite() {
                targets.push((v, q));
            }
        }
        let original: HashMap<usize, Point> =
            targets.iter().map(|&(v, _)| (v, ctx.points[v])).collect();
        // A move may not lower its star's minimum angle below min(before, 30).
        let floor: HashMap<usize, f64> = targets
            .iter()
            .map(|&(v, _)| (v, star_min_angle(ctx, &stars[&v]).min(KEEP_ANGLE)))
            .collect();
        for &(v, q) in &targets {
            ctx.points[v] = q;
        }
        // Put back moves that leave an invalid cell, until stable.
        let mut active: BTreeSet<usize> = targets.iter().map(|t| t.0).collect();
        loop {
            let bad: Vec<usize> = active
                .iter()
                .copied()
                .filter(|v| {
                    !stars.get(v).is_some_and(|s| {
                        star_valid(ctx, s) && star_min_angle(ctx, s) >= floor[v] - 1e-9
                    })
                })
                .collect();
            if bad.is_empty() {
                break;
            }
            // Every cell with a moved vertex is in that vertex's star, so
            // re-checking the kept vertices covers cells a put-back touches.
            for v in bad {
                ctx.points[v] = original[&v];
                active.remove(&v);
            }
        }
        if active.is_empty() {
            break;
        }
        moves += active.len();
    }
    moves
}

fn ring_area(p: &[Point]) -> f64 {
    let n = p.len();
    0.5 * (0..n)
        .map(|k| p[k][0] * p[(k + 1) % n][1] - p[(k + 1) % n][0] * p[k][1])
        .sum::<f64>()
}

/// Angle-based target (Zhou and Shimada): each neighbor `w` proposes the
/// point that bisects the angle between its two ring neighbors around `v`,
/// at the current distance; the target is their mean.
fn angle_target(ctx: &Ctx, star: &[usize], v: usize) -> Point {
    let p = ctx.points[v];
    let mut acc = [0.0, 0.0];
    let mut n = 0.0;
    for &c in star {
        let r = &ctx.cells.rings[c];
        let m = r.len();
        let Some(k) = r.iter().position(|&x| x == v) else {
            continue;
        };
        // Edge v -> next: rotate it to bisect the angle at `next` between v and next-next.
        let w = ctx.points[r[(k + 1) % m]];
        let ww = ctx.points[r[(k + 2) % m]];
        let (ux, uy) = (p[0] - w[0], p[1] - w[1]);
        let (vx, vy) = (ww[0] - w[0], ww[1] - w[1]);
        let ang = (ux * vy - uy * vx).atan2(ux * vx + uy * vy);
        // Rotate (p - w) by half the excess so v sits on the bisector of a
        // symmetric split of the angle at w.
        let rot = 0.5 * (ang - ang.signum() * 0.5 * ang.abs());
        let (s, co) = rot.sin_cos();
        acc[0] += w[0] + co * ux - s * uy;
        acc[1] += w[1] + s * ux + co * uy;
        n += 1.0;
    }
    if n == 0.0 {
        return p;
    }
    [acc[0] / n, acc[1] / n]
}

fn merge_faces(ctx: &mut Ctx, ratio: f64) -> usize {
    let mut merged = 0;
    for _ in 0..16 {
        let stars = stars(ctx.cells);
        // Candidates: movable vertices whose cells are all triangles.
        let mut cands: Vec<(f64, usize, usize)> = Vec::new();
        for (&v, star) in &stars {
            if !ctx.movable[v]
                || star
                    .iter()
                    .any(|&c| ctx.cells.kind[c] != CellKind::Triangle)
            {
                continue;
            }
            let f = ctx.cells.face[star[0]];
            let h = (ctx.size)(f, ctx.points[v]);
            let best = neighbors(ctx.cells, star, v)
                .into_iter()
                .map(|w| (geom::distance(ctx.points[v], ctx.points[w]), w))
                .min_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
            if let Some((l, w)) = best
                && h > 0.0
                && l < ratio * h
            {
                cands.push((l / h, v, w));
            }
        }
        cands.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        let mut locked: HashSet<usize> = HashSet::new();
        let mut dead: BTreeSet<usize> = BTreeSet::new();
        let mut any = false;
        for (_, v, w) in cands {
            if locked.contains(&v) || locked.contains(&w) {
                continue;
            }
            let star = &stars[&v];
            if star.iter().any(|c| dead.contains(c)) {
                continue;
            }
            let mut new_rings: Vec<(usize, Vec<usize>)> = Vec::new();
            let mut removed: Vec<usize> = Vec::new();
            for &c in star {
                let r = &ctx.cells.rings[c];
                if r.contains(&w) {
                    removed.push(c);
                } else {
                    new_rings.push((c, r.iter().map(|&x| if x == v { w } else { x }).collect()));
                }
            }
            // An edge (v, w) bounds exactly two triangles inside a region.
            if removed.len() != 2
                || !new_rings
                    .iter()
                    .all(|(_, r)| convex_ok(&ring_pts(ctx.points, r), MERGE_MIN_ANGLE))
            {
                continue;
            }
            for (c, r) in new_rings {
                ctx.cells.rings[c] = r;
            }
            dead.extend(removed);
            for x in neighbors(ctx.cells, star, w) {
                locked.insert(x);
            }
            locked.insert(v);
            locked.insert(w);
            merged += 1;
            any = true;
        }
        if !dead.is_empty() {
            let keep: Vec<usize> = (0..ctx.cells.rings.len())
                .filter(|c| !dead.contains(c))
                .collect();
            ctx.cells.rings = keep.iter().map(|&c| ctx.cells.rings[c].clone()).collect();
            ctx.cells.face = keep.iter().map(|&c| ctx.cells.face[c]).collect();
            ctx.cells.kind = keep.iter().map(|&c| ctx.cells.kind[c]).collect();
        }
        if !any {
            break;
        }
    }
    merged
}

/// (separation, shared edge, triangle, triangle, joined ring).
type PairCandidate = (f64, (usize, usize), usize, usize, Vec<usize>);

fn remove_faces(ctx: &mut Ctx, threshold: f64) -> usize {
    let pairs = triangle_pairs(ctx.cells);
    let mut cands: Vec<PairCandidate> = Vec::new();
    for (&(a, b), ts) in &pairs {
        let [t0, t1] = ts[..] else { continue };
        if ctx.cells.face[t0] != ctx.cells.face[t1] || ctx.constrained.contains(&(a, b)) {
            continue;
        }
        let r0 = &ctx.cells.rings[t0];
        let (c, d) = (third(r0, a, b), third(&ctx.cells.rings[t1], a, b));
        let k = r0.iter().position(|&x| x == c).unwrap_or(0);
        let (p, q) = (r0[(k + 1) % 3], r0[(k + 2) % 3]);
        let ring = vec![c, p, d, q];
        if !convex_ok(&ring_pts(ctx.points, &ring), MERGE_MIN_ANGLE) {
            continue;
        }
        let tri = |r: &[usize]| [ctx.points[r[0]], ctx.points[r[1]], ctx.points[r[2]]];
        let Some(sep) = super::cells::separation(
            tri(&ctx.cells.rings[t0]),
            tri(&ctx.cells.rings[t1]),
            ctx.points[a],
            ctx.points[b],
        ) else {
            continue;
        };
        if sep.abs() < threshold {
            cands.push((sep.abs(), (a, b), t0, t1, ring));
        }
    }
    cands.sort_by(|x, y| x.0.total_cmp(&y.0).then(x.1.cmp(&y.1)));
    let mut used: HashSet<usize> = HashSet::new();
    let mut dead: BTreeSet<usize> = BTreeSet::new();
    let mut n = 0;
    for (_, _, t0, t1, ring) in cands {
        if used.contains(&t0) || used.contains(&t1) {
            continue;
        }
        used.insert(t0);
        used.insert(t1);
        ctx.cells.rings[t0] = ring;
        ctx.cells.kind[t0] = CellKind::Merged;
        dead.insert(t1);
        n += 1;
    }
    let keep: Vec<usize> = (0..ctx.cells.rings.len())
        .filter(|c| !dead.contains(c))
        .collect();
    ctx.cells.rings = keep.iter().map(|&c| ctx.cells.rings[c].clone()).collect();
    ctx.cells.face = keep.iter().map(|&c| ctx.cells.face[c]).collect();
    ctx.cells.kind = keep.iter().map(|&c| ctx.cells.kind[c]).collect();
    ctx.cells.merged_pairs += n;
    n
}

#[derive(Debug, Clone, Copy)]
enum Objective {
    Orthogonality,
    Growth(f64),
}

/// Objective over the faces of the cells around one vertex.
fn local_cost(ctx: &Ctx, star: &[usize], obj: Objective) -> f64 {
    let cells_set: BTreeSet<usize> = star.iter().copied().collect();
    // Edge -> cells (only among the star; edges with one star cell look
    // across to the neighboring cell by searching its ring).
    let mut edges: BTreeMap<(usize, usize), Vec<usize>> = BTreeMap::new();
    for &c in star {
        let r = &ctx.cells.rings[c];
        let n = r.len();
        for k in 0..n {
            edges.entry(ukey(r[k], r[(k + 1) % n])).or_default().push(c);
        }
    }
    let mut cost = 0.0;
    for ((a, b), cs) in edges {
        let [c0, c1] = cs[..] else { continue };
        let _ = &cells_set;
        let (p0, p1) = (
            ring_pts(ctx.points, &ctx.cells.rings[c0]),
            ring_pts(ctx.points, &ctx.cells.rings[c1]),
        );
        match obj {
            Objective::Orthogonality => cost += orth_dev2(ctx, a, b, &p0, &p1),
            Objective::Growth(r) => {
                let (a0, a1) = (geom::signed_area(&p0).abs(), geom::signed_area(&p1).abs());
                let g = a0.max(a1) / a0.min(a1).max(1e-300);
                if g > r {
                    // One unit of excess ratio weighs like a 10-degree deviation.
                    cost += 100.0 * (g - r) * (g - r);
                }
                cost += orth_dev2(ctx, a, b, &p0, &p1);
            }
        }
    }
    cost
}

/// Squared orthogonality deviation (degrees) of face (a, b) between two cells
/// with centroid centers.
fn orth_dev2(ctx: &Ctx, a: usize, b: usize, p0: &[Point], p1: &[Point]) -> f64 {
    let (x0, x1) = (centroid(p0), centroid(p1));
    let (pa, pb) = (ctx.points[a], ctx.points[b]);
    let t = [pb[0] - pa[0], pb[1] - pa[1]];
    let d = [x1[0] - x0[0], x1[1] - x0[1]];
    let lt = t[0].hypot(t[1]);
    let ld = d[0].hypot(d[1]);
    if lt > 0.0 && ld > 0.0 {
        // Deviation from perpendicular: asin(|t . d| / (|t||d|)).
        let s = ((t[0] * d[0] + t[1] * d[1]).abs() / (lt * ld)).min(1.0);
        let dev = s.asin().to_degrees();
        dev * dev
    } else {
        0.0
    }
}

fn optimize(ctx: &mut Ctx, passes: u32, obj: Objective) -> usize {
    let mut moves = 0;
    for _ in 0..passes {
        let stars = stars(ctx.cells);
        let mut any = false;
        for (&v, star) in &stars {
            if !ctx.movable[v] {
                continue;
            }
            let p = ctx.points[v];
            let f = ctx.cells.face[star[0]];
            let h = (ctx.size)(f, p).max(1e-9);
            let mut best = (local_cost(ctx, star, obj), p);
            if best.0 <= 1e-12 {
                continue;
            }
            // A move may not push the star's smallest angle below its current
            // value or 30 degrees, whichever is smaller.
            let floor = star_min_angle(ctx, star).min(KEEP_ANGLE);
            for step in [0.08, 0.03, 0.01] {
                for k in 0..8 {
                    let a = k as f64 * std::f64::consts::FRAC_PI_4;
                    let q = [
                        best.1[0] + step * h * a.cos(),
                        best.1[1] + step * h * a.sin(),
                    ];
                    ctx.points[v] = q;
                    if star_valid(ctx, star) && star_min_angle(ctx, star) >= floor {
                        let c = local_cost(ctx, star, obj);
                        if c < best.0 * (1.0 - 1e-9) {
                            best = (c, q);
                        }
                    }
                    ctx.points[v] = p;
                }
            }
            if best.1 != p {
                ctx.points[v] = best.1;
                moves += 1;
                any = true;
            }
        }
        if !any {
            break;
        }
    }
    moves
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_recipes() {
        assert_eq!(parse_recipe("").unwrap(), vec![]);
        assert_eq!(
            parse_recipe("Default()").unwrap(),
            vec![Op::SwapEdges, Op::CentroidSmooth(DEFAULT_SMOOTH_PASSES)]
        );
        assert_eq!(
            parse_recipe("CentroidSmooth()").unwrap(),
            vec![Op::CentroidSmooth(2)]
        );
        assert_eq!(
            parse_recipe("SwapEdges(), Smooth(3),MergeFaces(0.5), RemoveFaces(), LimitGrowth(1.5)")
                .unwrap(),
            vec![
                Op::SwapEdges,
                Op::Smooth(3),
                Op::MergeFaces(0.5),
                Op::RemoveFaces(0.05),
                Op::LimitGrowth(1.5)
            ]
        );
        assert!(parse_recipe("Smooth(1.5)").is_err());
        assert!(parse_recipe("Smooth(").is_err());
        assert!(parse_recipe("Frobnicate()").is_err());
        assert!(parse_recipe("LimitGrowth(0.5)").is_err());
        assert!(parse_recipe("MergeFaces(-1)").is_err());
    }

    /// A fan of 6 triangles around a movable center plus a near-duplicate
    /// point next to it: MergeFaces removes the short face, Smooth recenters.
    fn fan() -> (Cells, Vec<Point>, Vec<bool>) {
        let mut pts: Vec<Point> = (0..6)
            .map(|k| {
                let a = k as f64 * std::f64::consts::PI / 3.0;
                [10.0 * a.cos(), 10.0 * a.sin()]
            })
            .collect();
        pts.push([1.5, 0.5]); // 6: center (off-center)
        let rings: Vec<Vec<usize>> = (0..6).map(|k| vec![6, k, (k + 1) % 6]).collect();
        let n = rings.len();
        let cells = Cells {
            rings,
            face: vec![0; n],
            kind: vec![CellKind::Triangle; n],
            merged_pairs: 0,
        };
        let mut movable = vec![false; 7];
        movable[6] = true;
        (cells, pts, movable)
    }

    #[test]
    fn smooth_recenters_and_keeps_convexity() {
        let (mut cells, mut pts, movable) = fan();
        let cons = HashSet::new();
        let size = |_: usize, _: Point| 10.0;
        let mut ctx = Ctx {
            cells: &mut cells,
            points: &mut pts,
            movable: &movable,
            constrained: &cons,
            size: &size,
        };
        let st = apply(&mut ctx, &[Op::Smooth(30), Op::Orthogonalize(2)]).unwrap();
        assert!(st.smoothed_moves > 0);
        assert!(pts[6][0].hypot(pts[6][1]) < 1e-3, "{:?}", pts[6]);
        assert!(
            cells
                .rings
                .iter()
                .all(|r| convex_ok(&ring_pts(&pts, r), 0.0))
        );
    }

    #[test]
    fn centroid_smooth_is_simultaneous_and_fixes_regular_points() {
        // A regular hexagon fan is a fixed point; an off-center hub converges.
        let (mut cells, mut pts, movable) = fan();
        let cons = HashSet::new();
        let size = |_: usize, _: Point| 10.0;
        let mut ctx = Ctx {
            cells: &mut cells,
            points: &mut pts,
            movable: &movable,
            constrained: &cons,
            size: &size,
        };
        let st = apply(&mut ctx, &[Op::CentroidSmooth(40)]).unwrap();
        assert!(st.smoothed_moves > 0);
        assert!(pts[6][0].hypot(pts[6][1]) < 1e-6, "{:?}", pts[6]);
        let before = pts.clone();
        let mut ctx = Ctx {
            cells: &mut cells,
            points: &mut pts,
            movable: &movable,
            constrained: &cons,
            size: &size,
        };
        apply(&mut ctx, &[Op::CentroidSmooth(3)]).unwrap();
        for (a, b) in before.iter().zip(&pts) {
            assert!((a[0] - b[0]).abs() < 1e-9 && (a[1] - b[1]).abs() < 1e-9);
        }
    }

    #[test]
    fn merge_faces_removes_short_face() {
        // Two fans sharing a short edge: square split around two close interior points.
        let pts: Vec<Point> = vec![
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 10.0],
            [0.0, 10.0],
            [4.8, 5.0], // 4 movable
            [5.2, 5.0], // 5 movable
        ];
        let rings = vec![
            vec![0, 1, 5],
            vec![0, 5, 4],
            vec![1, 2, 5],
            vec![2, 4, 5],
            vec![2, 3, 4],
            vec![3, 0, 4],
        ];
        let n = rings.len();
        let mut cells = Cells {
            rings,
            face: vec![0; n],
            kind: vec![CellKind::Triangle; n],
            merged_pairs: 0,
        };
        let mut pts = pts;
        let movable = vec![false, false, false, false, true, true];
        let cons = HashSet::new();
        let size = |_: usize, _: Point| 7.0;
        let mut ctx = Ctx {
            cells: &mut cells,
            points: &mut pts,
            movable: &movable,
            constrained: &cons,
            size: &size,
        };
        let st = apply(&mut ctx, &[Op::MergeFaces(0.5)]).unwrap();
        assert_eq!(st.merged_faces, 1);
        assert_eq!(cells.rings.len(), 4);
        let used: BTreeSet<usize> = cells.rings.iter().flatten().copied().collect();
        assert_eq!(used.len(), 5);
        assert!(
            cells
                .rings
                .iter()
                .all(|r| convex_ok(&ring_pts(&pts, r), 0.0))
        );
    }

    #[test]
    fn remove_faces_joins_rectangle_halves() {
        // A rectangle split by its diagonal: both circumcenters sit at its
        // center (separation 0), so the diagonal is removed.
        let mut pts: Vec<Point> = vec![[0.0, 0.0], [8.0, 0.0], [8.0, 5.0], [0.0, 5.0]];
        let mut cells = Cells {
            rings: vec![vec![0, 1, 2], vec![0, 2, 3]],
            face: vec![0, 0],
            kind: vec![CellKind::Triangle; 2],
            merged_pairs: 0,
        };
        let movable = vec![false; 4];
        let cons = HashSet::new();
        let size = |_: usize, _: Point| 5.0;
        let mut ctx = Ctx {
            cells: &mut cells,
            points: &mut pts,
            movable: &movable,
            constrained: &cons,
            size: &size,
        };
        assert_eq!(
            apply(&mut ctx, &[Op::RemoveFaces(0.05)])
                .unwrap()
                .removed_faces,
            1
        );
        assert_eq!(cells.rings.len(), 1);
        assert_eq!(cells.kind[0], CellKind::Merged);
        assert!(convex_ok(&ring_pts(&pts, &cells.rings[0]), 0.0));
    }

    #[test]
    fn swap_edges_restores_delaunay() {
        // Quad with the long diagonal: flipping gives the short one.
        let mut pts: Vec<Point> = vec![[0.0, 0.0], [10.0, -1.0], [20.0, 0.0], [10.0, 1.0]];
        let mut cells = Cells {
            rings: vec![vec![0, 1, 2], vec![0, 2, 3]],
            face: vec![0, 0],
            kind: vec![CellKind::Triangle; 2],
            merged_pairs: 0,
        };
        let movable = vec![false; 4];
        let cons = HashSet::new();
        let size = |_: usize, _: Point| 10.0;
        let mut ctx = Ctx {
            cells: &mut cells,
            points: &mut pts,
            movable: &movable,
            constrained: &cons,
            size: &size,
        };
        assert_eq!(apply(&mut ctx, &[Op::SwapEdges]).unwrap().swapped_edges, 1);
        assert!(cells.rings.iter().all(|r| r.contains(&1) && r.contains(&3)));
        // A constrained diagonal is never flipped.
        let mut cells2 = Cells {
            rings: vec![vec![0, 1, 2], vec![0, 2, 3]],
            face: vec![0, 0],
            kind: vec![CellKind::Triangle; 2],
            merged_pairs: 0,
        };
        let cons: HashSet<(usize, usize)> = [(0, 2)].into_iter().collect();
        let mut ctx = Ctx {
            cells: &mut cells2,
            points: &mut pts,
            movable: &movable,
            constrained: &cons,
            size: &size,
        };
        assert_eq!(apply(&mut ctx, &[Op::SwapEdges]).unwrap().swapped_edges, 0);
    }
}
