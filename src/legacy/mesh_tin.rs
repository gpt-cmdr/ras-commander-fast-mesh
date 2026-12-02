//! Emulation of the triangle bookkeeping of HEC-RAS 7.0.1's mesh TIN.
//!
//! HEC-RAS builds each cell's face list by walking the triangles around the
//! cell's seed, starting from the lowest-index triangle of its own Delaunay
//! TIN, and numbers faces in the order cells are first met while scanning
//! triangles by index. Those orders decide which facepoint of a cell is
//! created (and later magnetized) first, the trial order of the perimeter
//! split, and the selection order of conflicting short faces. Geometry does
//! not depend on them; only the order does.
//!
//! Each rule was checked against meshes HEC-RAS 7.0.1 wrote (see
//! `docs/legacy-mesher.md`).
//!
//! The TIN is an incremental Bowyer-Watson triangulation:
//!
//! - **Frame.** The point extent, widened to a minimum size of 10 x the filter
//!   tolerance and a minimum aspect ratio of 1/8, joined with the perimeter
//!   extent. For fewer than 100, 1000 or 10000 seeds the perimeter extent is
//!   first scaled about its center by 3, 2 or 1.1. Coordinates are translated
//!   so the frame's lower-left corner is the origin.
//! - **Super points.** Eight points (indices 0-7) on an octagon around the
//!   frame, offset by 5% of its larger side, clockwise from the top middle;
//!   six triangles fill it. The fan depends on whether the frame is wider than
//!   tall.
//! - **Insertion** of the seeds in index order. Point location walks from the
//!   triangle found last, stepping across the edge with the most negative
//!   orientation and stopping when the step would return to the previous
//!   triangle. The cavity is grown depth first with a stack from the located
//!   triangle into neighbours whose circumcircle contains the point
//!   (inclusive, in plain `f64`; centers from the triangle's first vertex),
//!   excluding a few axis-collinear configurations. The cavity's boundary
//!   edges are listed by visiting the deleted triangles from the most recently
//!   deleted, edges 0, 1, 2 of each. New triangles `(edge start, edge end,
//!   point)` reuse deleted slots last-in first-out, then append.
//!
//! ## Exact acceleration
//!
//! The implementation preserves bit-identical `TinTris`, `init_rank`, `fans`,
//! and `offset` for both [`TinArithmetic::Double`] and
//! [`TinArithmetic::X87Extended`]:
//!
//! 1. **64-byte inline `Tri`.** Each triangle stores vertices, neighbours,
//!    flags, lazy cached double circumcircle `(cc_x, cc_y, cc_r2)`, and
//!    axis-alignment classification in a single 64-byte cache line.
//! 2. **Two-stage exact-sign predicate filter.** Exact `.NET Math.Pow`
//!    ([`super::netpow`]) and x87 ([`super::x87`]) evaluations are skipped only
//!    when proven sign-invariant (see proofs on [`in_circle_fast_filter`] and
//!    [`FastTin::in_cavity_cc_first`]).
//! 3. **Exact point location.** General insertions (`insert_v6`) run the
//!    identical triangle walk from `self.walk` as the reference (preserving
//!    floating-point two-cycle termination identically), while steady-state
//!    frontier-comb steps (`insert_v7`) verify `self.walk` lies in the comb
//!    fan where every walk cross product is `±dx*dy` with >10^6x margin.
//! 4. **O(1) frontier-compressing replay (`v7`).** On steady-state regular
//!    lattice runs, consecutive row-major insertions delete and rebuild an
//!    ephemeral `W`-triangle frontier comb to the bottom super-vertex. A
//!    closed-form LIFO slot permutation advances `W -> W`, `W -> W - 1`, and
//!    `W -> W + 1` steps in O(1) while materializing the comb identically
//!    whenever any regular-stencil guard fails.
//! 5. **Flat CSR [`Fans`].** Per-cell neighbour fans are stored in one
//!    contiguous `Vec<u32>` with an offset array instead of one `Vec` per cell.

use super::netpow::{self, NetHost, NetHost::X86};
use super::tin_geometry::Arith;
use super::x87::Ext;
use crate::geom::Point;
use std::sync::Arc;

#[cfg(test)]
#[path = "mesh_tin_ref.rs"]
mod reference;

/// Floating-point arithmetic of the process that builds HEC's TIN.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum TinArithmetic {
    /// IEEE double precision (64-bit RAS Mapper, or the 64-bit helper process
    /// `Ras.exe` uses for meshes above 5500 cells).
    #[default]
    Double,
    /// x87 extended precision: 32-bit `Ras.exe` building a mesh of up to 5500
    /// cells in process ([`super::x87`]).
    X87Extended,
}

/// Largest cell count `Ras.exe` 7.0.1 meshes in its own (32-bit) process.
pub const RAS_EXE_IN_PROCESS_MAX_CELLS: usize = 5500;

const SUPER: usize = 8;

/// Safe step-size exponent window `[1e-55, 1e55]` for the `v7` frontier comb.
/// Combined with `0.4 * dy <= dx <= 2.4 * dy`, `W <= 128`, and
/// `coord_max <= 1e6 * dx` (`<= 1e61`), every intermediate in `in_circle_double`
/// and `in_circle_x87` on omitted `F[1..W]` and `top_nb[0..W]` triangles
/// (differences, `d = 2*dx*dy`, squared lengths, and cubic circumcenter
/// numerators `<= 1.8e4 * dx^3`) stays strictly in `(1e-166, 2e169)` — over
/// 138 orders of magnitude from both `f64::MIN_POSITIVE` and `f64::MAX`.
const COMB_MIN_STEP: f64 = 1e-55;
const COMB_MAX_STEP: f64 = 1e55;

const FLAG_DELETED: u32 = 1;
const FLAG_CC_VALID: u32 = 2;
const FLAG_AXIS_NONE: u32 = 4;
const FLAG_AXIS_Y_ONLY: u32 = 8;
const FLAG_AXIS_X_ONLY: u32 = 16;

/// Single 64-byte cache-line triangle storing topology, flags, lazily cached
/// double-precision circumcircle `(cc_x, cc_y, cc_r2)`, and axis-alignment
/// metadata so cache-hit cavity checks touch one cache line and avoid loading
/// vertex coordinates for non-ambiguous tests.
#[repr(C, align(64))]
#[derive(Clone, Copy, Debug)]
struct Tri {
    p: [u32; 3],
    /// Neighbour across edge `p[i] -> p[i + 1]`, or -1.
    at: [i32; 3],
    flags: u32,
    _pad: u32,
    cc_x: f64,
    cc_y: f64,
    cc_r2: f64,
    axis_val: f64,
}

const _: () = assert!(std::mem::size_of::<Tri>() == 64);

impl Tri {
    #[inline(always)]
    fn new(p: [u32; 3], at: [i32; 3]) -> Self {
        Self {
            p,
            at,
            flags: 0,
            _pad: 0,
            cc_x: 0.0,
            cc_y: 0.0,
            cc_r2: 0.0,
            axis_val: 0.0,
        }
    }

    #[inline(always)]
    fn is_deleted(&self) -> bool {
        (self.flags & FLAG_DELETED) != 0
    }

    #[inline(always)]
    fn set_deleted(&mut self) {
        self.flags |= FLAG_DELETED;
    }
}

/// Flat compressed-sparse-row (CSR) storage for per-cell TIN neighbour fans.
///
/// Cell `c`'s counter-clockwise neighbour seeds (super points omitted) occupy
/// `data[offsets[c] as usize..offsets[c + 1] as usize]`.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Fans {
    /// Length `n_cells + 1` (or empty when zero cells).
    pub offsets: Vec<u32>,
    /// Flat neighbour seed indices across all cells.
    pub data: Vec<u32>,
}

impl Fans {
    /// Number of cells stored.
    #[inline]
    pub fn len(&self) -> usize {
        self.offsets.len().saturating_sub(1)
    }

    /// Whether there are no cells.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Neighbour fan slice for `cell`, if in bounds.
    #[inline]
    pub fn get(&self, cell: usize) -> Option<&[u32]> {
        let lo = *self.offsets.get(cell)? as usize;
        let hi = *self.offsets.get(cell + 1)? as usize;
        self.data.get(lo..hi)
    }

    /// Iterate over each cell's neighbour slice in cell-index order.
    #[inline]
    pub fn iter(&self) -> FansIter<'_> {
        FansIter {
            fans: self,
            lo: 0,
            hi: self.len(),
        }
    }

    /// Build CSR storage from per-cell neighbour vectors.
    pub fn from_vecs(vecs: &[Vec<u32>]) -> Self {
        let total: usize = vecs.iter().map(Vec::len).sum();
        let mut offsets = Vec::with_capacity(vecs.len() + 1);
        let mut data = Vec::with_capacity(total);
        offsets.push(0);
        for v in vecs {
            data.extend_from_slice(v);
            offsets.push(u32::try_from(data.len()).expect("CSR fan data exceeds u32::MAX"));
        }
        Self { offsets, data }
    }
}

impl std::ops::Index<usize> for Fans {
    type Output = [u32];

    #[inline]
    fn index(&self, cell: usize) -> &Self::Output {
        let lo = self.offsets[cell] as usize;
        let hi = self.offsets[cell + 1] as usize;
        &self.data[lo..hi]
    }
}

/// Iterator over cell fans in [`Fans`].
pub struct FansIter<'a> {
    fans: &'a Fans,
    lo: usize,
    hi: usize,
}

impl<'a> Iterator for FansIter<'a> {
    type Item = &'a [u32];

    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        if self.lo >= self.hi {
            return None;
        }
        let idx = self.lo;
        self.lo += 1;
        Some(&self.fans[idx])
    }

    #[inline]
    fn size_hint(&self) -> (usize, Option<usize>) {
        let rem = self.hi - self.lo;
        (rem, Some(rem))
    }
}

impl DoubleEndedIterator for FansIter<'_> {
    #[inline]
    fn next_back(&mut self) -> Option<Self::Item> {
        if self.lo >= self.hi {
            return None;
        }
        self.hi -= 1;
        Some(&self.fans[self.hi])
    }
}

impl ExactSizeIterator for FansIter<'_> {}

/// HEC-RAS's construction orders for the cells of one area.
#[derive(Debug, Clone)]
pub struct TinOrder {
    /// Rank of each cell in initialization order (first triangle met).
    pub init_rank: Vec<u32>,
    /// Neighbour seeds of each cell in face-list order: counter-clockwise from
    /// the edge that leaves the cell's lowest-index triangle on its clockwise
    /// side. Super points are omitted. Stored flat in CSR layout.
    pub fans: Fans,
    /// Translation HEC applies to the points (minus the frame's lower-left
    /// corner). HEC's cell centres are the seeds translated by it and back.
    pub offset: Point,
    /// The final TIN, for [`super::cell_faces`].
    pub tin: TinTris,
}

/// HEC's final TIN: translated points (super points first), triangles and, per
/// cell, the triangle its fan starts at.
#[derive(Debug, Clone, Default)]
pub struct TinTris {
    pub pts: Vec<Point>,
    /// Vertices (counter-clockwise) and the neighbour across `p[i] -> p[i + 1]`.
    pub tris: Vec<([u32; 3], [i32; 3])>,
    pub start: Vec<u32>,
}

impl TinTris {
    /// Number of super points before the seeds.
    pub const SUPER: usize = SUPER;

    /// the triangle-edge walk: the fan of `v` from triangle `t` as
    /// `(triangle clockwise of the edge, neighbour vertex, triangle
    /// counter-clockwise of it)`, counter-clockwise.
    pub fn tri_edge_tri(&self, v: u32, t: u32) -> Vec<(u32, u32, u32)> {
        let mut out = Vec::with_capacity(8);
        let mut cur = t as i32;
        loop {
            let (p, at) = self.tris[cur as usize];
            let Some(k) = p.iter().position(|&x| x == v) else {
                break;
            };
            let q = p[(k + 1) % 3];
            // The triangle across edge v -> q lies clockwise of it.
            let before = at[k];
            let next = match k {
                0 => at[2],
                1 => at[0],
                _ => at[1],
            };
            out.push((before.max(0) as u32, q, cur as u32));
            if next == t as i32 || next == -1 || out.len() > self.tris.len() {
                break;
            }
            cur = next;
        }
        out
    }
}

impl TinOrder {
    /// HEC-RAS's computational centre of a cell with seed `s`.
    pub fn center(&self, s: Point) -> Point {
        [
            (s[0] + self.offset[0]) - self.offset[0],
            (s[1] + self.offset[1]) - self.offset[1],
        ]
    }

    /// Neighbour seeds of cell `c` in face-list order (excluding super points).
    #[inline]
    pub fn fan(&self, c: usize) -> &[u32] {
        &self.fans[c]
    }

    /// HEC's global index order key of the face between cells `c` and `d`:
    /// faces are created by the cell initialized first, in its fan order.
    pub fn face_key(&self, c: u32, d: u32) -> (u32, u32) {
        let (first, other) = if self.init_rank[c as usize] <= self.init_rank[d as usize] {
            (c, d)
        } else {
            (d, c)
        };
        let pos = self.fans[first as usize]
            .iter()
            .position(|&q| q == other)
            .map_or(u32::MAX, |p| p as u32);
        (self.init_rank[first as usize], pos)
    }
}

/// Errors that make HEC's TIN differ from a plain Delaunay triangulation.
#[derive(Debug, Clone, PartialEq)]
pub enum MeshTinError {
    /// Point location failed (would abort in HEC-RAS).
    Locate { seed: usize },
    /// A seed within the filter tolerance of an earlier point.
    Duplicate { seed: usize },
    /// A triangle with collinear vertices.
    Degenerate,
}

#[inline(always)]
pub(super) fn cross(a: Point, b: Point, c: Point) -> f64 {
    (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
}

/// [`cross`] as x87 code evaluates the TIN cross product: every
/// intermediate keeps 64 significand bits; the result is rounded once, when
/// the walk stores it in its `double[]`.
#[inline(always)]
fn cross_x87(a: Point, b: Point, c: Point) -> f64 {
    let e = Ext::from_f64;
    let l = e(b[0]).minus(e(a[0])).times(e(c[1]).minus(e(a[1])));
    let r = e(b[1]).minus(e(a[1])).times(e(c[0]).minus(e(a[0])));
    l.minus(r).to_f64()
}

#[inline(always)]
pub(super) fn min3_index(d0: f64, d1: f64, d2: f64) -> usize {
    if d0 < d1 {
        if d0 < d2 { 0 } else { 2 }
    } else if d1 < d2 {
        1
    } else {
        2
    }
}

/// HEC computes squares with `Math.Pow(x, 2)`, which on .NET Framework is not
/// always the correctly rounded `x * x` (about 0.2% of arguments differ by one
/// ulp); [`super::netpow`] returns .NET's value for the given host.
#[inline(always)]
fn sq(host: NetHost, x: f64) -> f64 {
    netpow::square(host, x)
}

/// Within `dist` of `q` (per-axis, then Euclidean, inclusive).
#[inline(always)]
pub(super) fn close_to(host: NetHost, p: Point, q: Point, dist: f64) -> bool {
    let dx = (p[0] - q[0]).abs();
    if dx > dist {
        return false;
    }
    let dy = (p[1] - q[1]).abs();
    if dy > dist {
        return false;
    }
    (sq(host, dx) + sq(host, dy)).sqrt() <= dist
}

/// Axis-collinear exclusions: an edge on a vertical (horizontal) line through
/// the point, with the point beyond both ends.
#[inline(always)]
fn axis_excluded(a: Point, b: Point, c: Point, q: Point) -> bool {
    let excl = |u: Point, v: Point| -> bool {
        let xcol = u[0] == v[0] && v[0] == q[0];
        let ycol = u[1] == v[1] && v[1] == q[1];
        (xcol && ((q[1] > u[1] && q[1] > v[1]) || (q[1] < u[1] && q[1] < v[1])))
            || (ycol && ((q[0] > u[0] && q[0] > v[0]) || (q[0] < u[0] && q[0] < v[0])))
    };
    excl(a, b) || excl(a, c) || excl(b, c)
}

/// The in-circle test of triangle `a, b, c` for `q` as a 32-bit .NET process
/// evaluates it at x87 extended precision (the circumcircle computation, then
/// the point closeness test). Values are rounded to double where they are stored: the
/// circle's centre and radius (struct fields), `Math.Pow`'s base (an
/// argument), and the circumcentre computation's first squared length, which the JIT spills
/// to its stack slot. The other locals keep 64 significand bits. Squares are
/// x86 .NET `Math.Pow(x, 2)` (see [`sq`]).
///
/// Validated decision for decision against a 32-bit .NET Framework evaluation
/// with the precision control at 64 bits, split into the same computation steps:
/// all of Weise_2D's 38,854 evaluations agree. Of the 1024 local-storage
/// variants tried, exactly those that store that one value and keep two later
/// intermediates extended agree.
fn in_circle_x87(a: Point, b: Point, c: Point, q: Point) -> Result<bool, MeshTinError> {
    let e = Ext::from_f64;
    let (ax, ay) = (e(a[0]), e(a[1]));
    let abx = e(b[0]).minus(ax);
    let aby = e(b[1]).minus(ay);
    // the circumcentre computation's first squared length is spilled to its stack slot;
    // its other locals stay on the x87 stack.
    let ab_sq = e(abx.times(abx).plus(aby.times(aby)).to_f64());
    let acx = e(c[0]).minus(ax);
    let acy = e(c[1]).minus(ay);
    let ac_sq = acx.times(acx).plus(acy.times(acy));
    let det2 = e(2.0).times(abx.times(acy).minus(aby.times(acx)));
    if det2.to_f64() == 0.0 {
        return Err(MeshTinError::Degenerate);
    }
    let x = ax
        .plus(acy.times(ab_sq).minus(aby.times(ac_sq)).over(det2))
        .to_f64();
    let y = ay
        .plus(abx.times(ac_sq).minus(acx.times(ab_sq)).over(det2))
        .to_f64();
    let dx = ax.minus(e(x)).to_f64();
    let dy = ay.minus(e(y)).to_f64();
    let r = e(sq(X86, dx)).plus(e(sq(X86, dy))).sqrt().to_f64();
    let re = e(r);
    let u = e(q[0]).minus(e(x)).abs();
    if u.gt(re) {
        return Ok(false);
    }
    let v = e(q[1]).minus(e(y)).abs();
    if v.gt(re) {
        return Ok(false);
    }
    let d = e(sq(X86, u.to_f64())).plus(e(sq(X86, v.to_f64()))).sqrt();
    Ok(!d.gt(re))
}

/// HEC's insertion-hole test in double arithmetic: `q` within the circumcircle
/// of `a, b, c` (the in-circle test, inclusive), minus the axis-collinear
/// exclusions. Shared with [`super::clearing_tin`].
pub(super) fn in_circle_double(
    a: Point,
    b: Point,
    c: Point,
    q: Point,
) -> Result<bool, MeshTinError> {
    let (bx, by) = (b[0] - a[0], b[1] - a[1]);
    let b_sq = bx * bx + by * by;
    let (cx, cy) = (c[0] - a[0], c[1] - a[1]);
    let c_sq = cx * cx + cy * cy;
    let d = 2.0 * (bx * cy - by * cx);
    if d == 0.0 {
        return Err(MeshTinError::Degenerate);
    }
    let x = a[0] + (cy * b_sq - by * c_sq) / d;
    let y = a[1] + (bx * c_sq - cx * b_sq) / d;
    let r = (sq(NetHost::X64, a[0] - x) + sq(NetHost::X64, a[1] - y)).sqrt();
    let hit = close_to(NetHost::X64, q, [x, y], r);
    if !hit {
        return Ok(false);
    }
    Ok(!axis_excluded(a, b, c, q))
}

/// Stage-1 division-free, `sqrt`-free, `netpow`-free exact-sign filter for
/// HEC's in-circle predicate under **both** [`TinArithmetic::Double`] and
/// [`TinArithmetic::X87Extended`].
///
/// Returns `Some(result)` only when `result` is provably identical to both
/// `in_circle_double(a, b, c, q)` and `in_circle_x87(a, b, c, q) &&
/// !axis_excluded(a, b, c, q)`. Returns `None` whenever the test is near a
/// circumcircle boundary, near-degenerate, or outside the normal exponent
/// range, forcing exact evaluation.
///
/// # Soundness proof
///
/// Let $\hat{u} = b - a$, $\hat{v} = c - a$, $\hat{w} = q - a$ in exact real
/// arithmetic, with exact area determinant $\hat{D} = \hat{u}_x \hat{v}_y -
/// \hat{u}_y \hat{v}_x$ and exact relative circumcentre
/// $\hat{o} = (\hat{o}_x, \hat{o}_y) = (\frac{\hat{v}_y|\hat{u}|^2 -
/// \hat{u}_y|\hat{v}|^2}{2\hat{D}},\, \frac{\hat{u}_x|\hat{v}|^2 -
/// \hat{v}_x|\hat{u}|^2}{2\hat{D}})$.
/// Then for $\hat{D} > 0$:
///
/// $$|\hat{w} - \hat{o}|^2 - |\hat{o}|^2
///   = |\hat{w}|^2 - 2(\hat{w} \cdot \hat{o})
///   = \frac{\hat{\Delta}_3}{\hat{D}}, \quad
///   \hat{\Delta}_3 = \hat{D}|\hat{w}|^2 - (\hat{w}_x \hat{n}_x + \hat{w}_y \hat{n}_y).$$
///
/// Let $u = 2^{-53} \approx 1.11 \times 10^{-16}$ be the IEEE-754 double unit
/// roundoff (x87 extended has $u_{87} = 2^{-64} \ll u$, with one spilled
/// double `n3`, so every bound below in $u$ dominates both hosts).
///
/// 1. **Exponent guard & explicit additive underflow bound:** Requiring
///    `1e-130 < bc_sum < 1e130`, `q2 < 1e130`, and `a_max < 1e65` keeps every
///    triangle intermediate strictly normal and overflow-free (`det2 > 1e-134`,
///    `d > 2e-134`, `b2.max(c2) > 5e-131`, circumradius squared
///    `R^2 >= max(b2, c2)/4 > 1e-131`, `|nx|, |ny| <= 2e195`, `R^2 <= 1e138`).
///    Small query coordinates (e.g. `q = (1e-160, -1e-160)`) or a small
///    component of `b, c, rx, ry, dx, dy` can still produce subnormal or
///    zero-underflowed products. Each IEEE-754 double operation has absolute
///    underflow error at most $\eta = \text{MIN\_POSITIVE}/2 < 1.2\times 10^{-308}$
///    (and `.NET Math.Pow` at most $2\eta$ under the empirical runtime premise
///    below). Across `det3`, `S_r`, and `S_d`, total additive underflow error
///    scaled by $\hat{D} \le \text{bc\_sum}$ is at most
///    $6\eta\,\text{bc\_sum} + 3\eta < 10^{-170}\text{bc\_sum}^2 + 4\times 10^{-308}$,
///    which is $< 10^{-38} \cdot (10^{-9}\text{bc\_sum}^2)$ since
///    $\text{bc\_sum}^2 > 10^{-260}$, so `bc_sum * bc_sum` absorbs it completely.
/// 2. **Aspect guard (`det2 > 1e-4 * bc_sum`):** Since
///    $|b_x c_y| + |b_y c_x| \le \frac{1}{2}(b_2 + c_2) < 5000\,\text{det2}$,
///    the relative error in `det2` (and HEC's `d = 2*det2` / x87 `n7`) is at
///    most $2 \times 10^4 u \approx 2.2 \times 10^{-12}$. Thus $\hat{D} > 0$,
///    `d != 0`, and `n7.to_f64() != 0` unconditionally (`Degenerate` cannot
///    occur). Moreover $\hat{D} |\hat{o}|^2 = (\hat{n}_x^2 + \hat{n}_y^2) /
///    (4\hat{D}) \le 2501\,(b_2 + c_2)^2$.
/// 3. **Evaluation error of `det3`:** Subtraction of two `f64` operands has
///    relative error $\le u$. Combining rounding in `det2` ($\le 10^4 u\cdot\text{det2}$),
///    `nx, ny` ($\le 6u \cdot \text{mag\_n}$), and products gives
///    $|\text{det3} - \hat{\Delta}_3| \le (10^4 u + 12u)\,\text{perm} + 2\eta\,\text{bc\_sum} + 3\eta
///    < 1.2 \times 10^{-12}\,\text{perm} + 10^{-38}(10^{-9}\text{bc\_sum}^2)$.
/// 4. **HEC centre shift $\delta = C_{\text{HEC}} - (a + \hat{o})$ (Double and x87):**
///    In `in_circle_x87`, `n1, n2, n4, n5, n6, n7` keep 64-bit significands
///    ($u_{87} = 2^{-64} \ll u$), while `n3` is spilled once to `f64` (same
///    $\le u$ bound as Double `b2`) and `x, y` are stored to `f64`. Dividing
///    `nx, ny` by `2*det2` and adding `a` yields in both hosts
///    $|\delta_x| \le u|a_x| + 1.2\times 10^4 u\,\text{mag\_nx}/\text{det2}$
///    (and symmetrically for $y$). Algebraically,
///    $|\hat{w} - (\hat{o}+\delta)|^2 - |\hat{o}+\delta|^2 =
///    (|\hat{w}-\hat{o}|^2 - |\hat{o}|^2) - 2\hat{w}\cdot\delta$ (the
///    $|\delta|^2$ term cancels identically). Multiplying by $\hat{D}$ bounds
///    the shift error by $4u\,a_{\max}\,\text{det2}\,q_{\max} +
///    2.4\times 10^4 u\,\text{perm}$.
/// 5. **Distance/radius rounding & `.NET Math.Pow` runtime premise:**
///    The filter assumes `netpow::square(host, z)` differs from `fl(z * z)` by
///    at most 1 ulp ($\le 2u\cdot\text{fl}(z^2)$ on normal squares and $\le 2\eta$
///    on subnormal squares). This runtime premise is empirical: verified across
///    4 million arguments on `[1e-4, 1e8]` in [`super::netpow`] plus 58,200 X64
///    (`ucrtbase_clr0400.dll`) and 18,200 X86 (`netpow32 --pc64`) samples
///    spanning binary exponents `-540..512` (subnormal squares through
///    near-overflow, max error 1 ulp on both hosts). Under this premise,
///    `sq(rx) + sq(ry)` and `sq(dx) + sq(dy)` (plus `sqrt`, x87 `to_f64`
///    rounding of `r`, and x87 `to_f64` rounding of `u, v` before `sq`)
///    perturb $D^2 - R^2$ by at most
///    $12u\,(|\hat{o}+\delta|^2 + |\hat{w}-\hat{o}-\delta|^2) + 4\eta
///    \le 12u\,(4|\hat{o}|^2 + 4|\delta|^2 + 2|\hat{w}|^2) + 4\eta$.
///    Because `det2 > 0` requires at least one non-zero difference on each
///    axis, IEEE-754 spacing enforces $b_2 + c_2 \ge \frac{1}{4} u^2 a_{\max}^2$,
///    so $48u\hat{D}|\delta|^2 \le 4\times 10^{-13}(b_2+c_2)^2$. Multiplying
///    the remaining terms by $\hat{D}$ gives at most
///    $1.4\times 10^{-11}(b_2+c_2)^2 + 3\times 10^{-15}\text{perm} + 4\eta\,\text{bc\_sum}$.
/// 6. **Box-check consistency (Double and x87):** When `det3 < -err`,
///    $S_d < S_r$ strictly with relative margin $> 10^{-10}$, so in Double
///    $dx^2 \le S_d < S_r \implies dx < r$ and $dy < r$, and in x87
///    `u.to_f64() < (1 - 1e-11) * r` implies the 64-bit difference
///    `u <= (1 + u) * u.to_f64() < re` (and symmetrically `v < re`), so both
///    axis box checks pass in both hosts and the circle test returns `true`
///    (leaving only `!axis_excluded`). When `det3 > err`, $S_d > S_r$ strictly
///    and `d > r` / `d.gt(re)`, so both hosts return `false` whether or not an
///    axis box check rejects earlier.
///
/// Summing every error contribution gives total worst-case perturbation
/// $< 2\times 10^{-11}(\text{perm} + a_{\max}(\text{det2}\,q_{\max} +
/// \text{mag\_nx} + \text{mag\_ny}) + (b_2+c_2)^2)$. Using factor `1e-9`
/// provides a ~50x safety margin over the analytical worst case.
#[inline(always)]
fn in_circle_fast_filter(a: Point, b: Point, c: Point, q: Point) -> Option<bool> {
    let bx = b[0] - a[0];
    let by = b[1] - a[1];
    let cx = c[0] - a[0];
    let cy = c[1] - a[1];
    let qx = q[0] - a[0];
    let qy = q[1] - a[1];

    let det2 = bx * cy - by * cx;
    let b2 = bx * bx + by * by;
    let c2 = cx * cx + cy * cy;
    let bc_sum = b2 + c2;
    let q2 = qx * qx + qy * qy;
    let a_max = a[0].abs().max(a[1].abs());

    // Guards (1) & (2): normal exponent range and non-degenerate aspect ratio.
    // Negated comparisons reject NaN automatically.
    if !(bc_sum > 1e-130 && bc_sum < 1e130 && q2 < 1e130 && a_max < 1e65) {
        return None;
    }
    if !det2.is_finite() || det2 <= 1e-4 * bc_sum {
        return None;
    }

    let nx = cy * b2 - by * c2;
    let ny = bx * c2 - cx * b2;
    let det3 = det2 * q2 - (qx * nx + qy * ny);

    let mag_nx = cy.abs() * b2 + by.abs() * c2;
    let mag_ny = bx.abs() * c2 + cx.abs() * b2;
    let perm = det2 * q2 + qx.abs() * mag_nx + qy.abs() * mag_ny;
    let q_max = qx.abs().max(qy.abs());
    let err = 1e-9 * (perm + a_max * (det2 * q_max + mag_nx + mag_ny) + bc_sum * bc_sum);
    if !(err.is_finite() && err > 0.0) {
        return None;
    }
    if det3 > err {
        return Some(false);
    }
    if det3 < -err {
        return Some(!axis_excluded(a, b, c, q));
    }
    None
}

/// Stage-2 exact-sign filter for [`TinArithmetic::Double`]: computes `(x, y)`
/// with the exact IEEE-754 operation sequence of [`in_circle_double`], then
/// compares plain `f64` squared distances `d2` and `r2` against a relative
/// `1e-14` band before invoking `.NET Math.Pow` ([`sq`]).
///
/// # Soundness proof
///
/// Let $u = 2^{-53} \approx 1.11 \times 10^{-16}$ and
/// $\eta = \text{MIN\_POSITIVE}/2 < 1.2 \times 10^{-308}$. Require
/// $r_2 \in (10^{-250}, 10^{250})$ and $d_2 < 10^{250}$. Under the empirical
/// `.NET Math.Pow` 1-ulp runtime premise (see [`in_circle_fast_filter`]), each
/// `netpow::square(X64, z)` differs from `fl(z * z)` by at most
/// $\max(2u\cdot\text{fl}(z^2), 2\eta)$ — covering individual subnormal or
/// zero-underflowed component squares (`rx^2, ry^2, dx^2, dy^2`). Adding two
/// non-negative squares adds at most one rounding ($\le u$), so:
/// - $|S_r - r_2| \le 4.1u\,r_2 + 4\eta$, and
/// - $|S_d - d_2| \le 4.1u\,d_2 + 4\eta$.
///
/// Since $r_2 > 10^{-250}$, the tolerance $\delta r_2 = 10^{-14} r_2 > 10^{-264}$
/// exceeds the additive underflow budget $8\eta < 10^{-307}$ by over 43 orders
/// of magnitude, and $\delta \approx 90u$:
/// - If $d_2 > (1 + \delta)r_2$, then $S_d > (1 + 80u) S_r$, so
///   $\text{fl}(\sqrt{S_d}) > \text{fl}(\sqrt{S_r}) = r$ strictly and
///   `close_to` returns `false`.
/// - If $d_2 < (1 - \delta)r_2$, then $\max(dx^2, dy^2) \le d_2/(1-u) + 2\eta
///   < (1 - 80u) S_r$ (so both axis box checks `dx <= r`, `dy <= r` pass) and
///   $\text{fl}(\sqrt{S_d}) < r$ strictly, so `close_to` returns `true` and
///   the predicate reduces to `!axis_excluded(a, b, c, q)`.
#[inline(always)]
fn in_circle_double_filtered(a: Point, b: Point, c: Point, q: Point) -> Result<bool, MeshTinError> {
    let (bx, by) = (b[0] - a[0], b[1] - a[1]);
    let b_sq = bx * bx + by * by;
    let (cx, cy) = (c[0] - a[0], c[1] - a[1]);
    let c_sq = cx * cx + cy * cy;
    let d = 2.0 * (bx * cy - by * cx);
    if d == 0.0 {
        return Err(MeshTinError::Degenerate);
    }
    let x = a[0] + (cy * b_sq - by * c_sq) / d;
    let y = a[1] + (bx * c_sq - cx * b_sq) / d;
    let rx = a[0] - x;
    let ry = a[1] - y;
    let r2 = rx * rx + ry * ry;
    let dx = (q[0] - x).abs();
    let dy = (q[1] - y).abs();
    let d2 = dx * dx + dy * dy;
    if r2 > 1e-250 && r2 < 1e250 && d2 < 1e250 {
        let tol = r2 * 1e-14;
        if d2 > r2 + tol {
            return Ok(false);
        }
        if d2 < r2 - tol {
            return Ok(!axis_excluded(a, b, c, q));
        }
    }
    let r = (sq(NetHost::X64, rx) + sq(NetHost::X64, ry)).sqrt();
    if dx > r || dy > r {
        return Ok(false);
    }
    let hit = (sq(NetHost::X64, dx) + sq(NetHost::X64, dy)).sqrt() <= r;
    if !hit {
        return Ok(false);
    }
    Ok(!axis_excluded(a, b, c, q))
}

/// Combined two-stage exact-sign filter for uncached triangle predicates
/// (used by [`TinArithmetic::X87Extended`] and `v7` boundary checks).
#[inline(always)]
fn in_circle_two_stage(
    arith: TinArithmetic,
    a: Point,
    b: Point,
    c: Point,
    q: Point,
) -> Result<bool, MeshTinError> {
    if let Some(res) = in_circle_fast_filter(a, b, c, q) {
        return Ok(res);
    }
    match arith {
        TinArithmetic::Double => in_circle_double_filtered(a, b, c, q),
        TinArithmetic::X87Extended => {
            if in_circle_x87(a, b, c, q)? {
                Ok(!axis_excluded(a, b, c, q))
            } else {
                Ok(false)
            }
        }
    }
}

/// Deferred state of an active steady-state regular-grid frontier comb (`v7`).
///
/// While active, the `W` ephemeral comb triangles `F[0..W]` (`[u[k+1], u[k], p]`)
/// and right super-triangle `T_right = [s_bot, u[W], p]` are held symbolically
/// in fixed-size power-of-two ring buffers rather than torn down and rewritten
/// in `tris` on every step. Calling `flush_comb()` materializes every deferred
/// triangle and neighbour back-pointer into `tris` identically to full replay.
#[derive(Clone)]
struct CombState {
    active: bool,
    w: usize,
    s_bot: u32,
    p_prev: u32,
    p: u32,
    u_m1: u32,
    s_bot_tri: i32,
    s_perm_b: i32,
    s_right: i32,
    s_rnext: i32,
    dx: f64,
    dy: f64,
    /// Slot indices of `F[0..w]` in a 256-slot ring buffer.
    f_buf: [i32; 256],
    f_head: usize,
    /// Upper-row vertices `u[0..=w]` in a 256-slot ring buffer.
    u_buf: [u32; 256],
    u_head: usize,
    /// Row-(r-1) permanent neighbours `top_nb[0..w]` across `u[k] -> u[k+1]`.
    top_buf: [i32; 256],
    top_head: usize,
    #[cfg(test)]
    ff_steps: u64,
}

impl Default for CombState {
    fn default() -> Self {
        Self {
            active: false,
            w: 0,
            s_bot: 0,
            p_prev: 0,
            p: 0,
            u_m1: 0,
            s_bot_tri: -1,
            s_perm_b: -1,
            s_right: -1,
            s_rnext: -1,
            dx: 0.0,
            dy: 0.0,
            f_buf: [0; 256],
            f_head: 0,
            u_buf: [0; 256],
            u_head: 0,
            top_buf: [0; 256],
            top_head: 0,
            #[cfg(test)]
            ff_steps: 0,
        }
    }
}

struct FastTin {
    arith: TinArithmetic,
    offset: Point,
    pts: Vec<Point>,
    tris: Vec<Tri>,
    free: Vec<i32>,
    walk: usize,
    tol: f64,
    // Reused per-insertion scratch buffers (O(1) cavity stitching).
    stack: Vec<i32>,
    edges: Vec<(u32, u32, i32, i32)>,
    right_tri: Vec<i32>,
    left_tri: Vec<i32>,
    // O(1) frontier-compressing replay state (`v7`).
    comb: CombState,
}

impl FastTin {
    fn new(
        e: [f64; 4],
        off: Point,
        sup: [Point; SUPER],
        expected_seeds: usize,
        tol: f64,
        arith: TinArithmetic,
    ) -> Self {
        let cap = 2 * expected_seeds + 16;
        let mut pts = Vec::with_capacity(expected_seeds + SUPER);
        pts.extend_from_slice(&sup);

        let mut tin = Self {
            arith,
            offset: off,
            pts,
            tris: Vec::with_capacity(cap),
            free: Vec::with_capacity(64),
            walk: 0,
            tol,
            stack: Vec::with_capacity(64),
            edges: Vec::with_capacity(64),
            right_tri: Vec::with_capacity(expected_seeds + SUPER),
            left_tri: Vec::with_capacity(expected_seeds + SUPER),
            comb: CombState::default(),
        };
        tin.right_tri.resize(SUPER, -1);
        tin.left_tri.resize(SUPER, -1);

        let fan: [([u32; 3], [i32; 3]); 6] = if e[2] - e[0] > e[3] - e[1] {
            [
                ([0, 7, 6], [-1, -1, 4]),
                ([6, 5, 4], [-1, -1, 4]),
                ([4, 3, 2], [-1, -1, 5]),
                ([2, 1, 0], [-1, -1, 5]),
                ([0, 6, 4], [0, 1, 5]),
                ([0, 4, 2], [4, 2, 3]),
            ]
        } else {
            [
                ([0, 7, 6], [-1, -1, 4]),
                ([6, 5, 4], [-1, -1, 5]),
                ([4, 3, 2], [-1, -1, 5]),
                ([2, 1, 0], [-1, -1, 4]),
                ([0, 6, 2], [0, 5, 3]),
                ([6, 4, 2], [1, 2, 4]),
            ]
        };
        for (p, at) in fan {
            tin.add_tri(p, at);
        }
        tin
    }

    #[inline(always)]
    fn translate(&self, s: Point) -> Point {
        // point translation, one rounding through the host's registers.
        match self.arith {
            TinArithmetic::Double => [s[0] + self.offset[0], s[1] + self.offset[1]],
            TinArithmetic::X87Extended => [
                Ext::v(s[0]).add(Ext::v(self.offset[0])).st(),
                Ext::v(s[1]).add(Ext::v(self.offset[1])).st(),
            ],
        }
    }

    #[inline(always)]
    fn add_tri(&mut self, p: [u32; 3], at: [i32; 3]) -> i32 {
        let t = Tri::new(p, at);
        if let Some(i) = self.free.pop() {
            self.tris[i as usize] = t;
            i
        } else {
            let i = self.tris.len() as i32;
            self.tris.push(t);
            i
        }
    }

    /// Exact triangle walk from `self.walk`, matching HEC-RAS's reference walk
    /// step-for-step (including floating-point two-cycle termination on
    /// `prev == next`).
    #[inline(always)]
    fn locate_exact(&mut self, q: Point) -> i32 {
        let tris = &self.tris;
        let pts = &self.pts;
        let mut cur = if self.walk > tris.len().saturating_sub(1) {
            0
        } else {
            self.walk
        };
        let mut prev: i32 = -1;
        let mut count = 0usize;
        match self.arith {
            TinArithmetic::Double => loop {
                let t = tris[cur];
                let a = pts[t.p[0] as usize];
                let b = pts[t.p[1] as usize];
                let c = pts[t.p[2] as usize];
                let c0 = cross(a, b, q);
                let c1 = cross(b, c, q);
                let c2 = cross(c, a, q);
                let (k, ck) = if c0 < c1 {
                    if c0 < c2 { (0, c0) } else { (2, c2) }
                } else if c1 < c2 {
                    (1, c1)
                } else {
                    (2, c2)
                };
                if ck >= 0.0 {
                    self.walk = cur;
                    return cur as i32;
                }
                let next = t.at[k];
                if prev == next {
                    self.walk = cur;
                    return cur as i32;
                }
                prev = cur as i32;
                count += 1;
                if next == -1 || count == tris.len() {
                    return -1;
                }
                cur = next as usize;
            },
            TinArithmetic::X87Extended => loop {
                let t = tris[cur];
                let a = pts[t.p[0] as usize];
                let b = pts[t.p[1] as usize];
                let c = pts[t.p[2] as usize];
                let c0 = cross_x87(a, b, q);
                let c1 = cross_x87(b, c, q);
                let c2 = cross_x87(c, a, q);
                let k = min3_index(c0, c1, c2);
                let ck = [c0, c1, c2][k];
                if ck >= 0.0 {
                    self.walk = cur;
                    return cur as i32;
                }
                let next = t.at[k];
                if prev == next {
                    self.walk = cur;
                    return cur as i32;
                }
                prev = cur as i32;
                count += 1;
                if next == -1 || count == tris.len() {
                    return -1;
                }
                cur = next as usize;
            },
        }
    }

    /// Cache-first cavity membership test using the 64-byte inline `Tri`.
    ///
    /// On cache hits for [`TinArithmetic::Double`]: loads only the single
    /// 64-byte triangle cache line (zero vertex loads for outside points and
    /// for axis-safe interior points). Exact `netpow` is called only inside
    /// the `±1e-14 * r2` band (see soundness proof on
    /// [`in_circle_double_filtered`]).
    ///
    /// For [`TinArithmetic::X87Extended`]: runs [`in_circle_two_stage`],
    /// skipping x87 software arithmetic only where [`in_circle_fast_filter`]
    /// proves sign invariance.
    #[inline(always)]
    fn in_cavity_cc_first(&mut self, a: i32, q: Point) -> Result<bool, MeshTinError> {
        if a == -1 {
            return Ok(false);
        }
        let au = a as usize;
        let mut tr = self.tris[au];
        if tr.is_deleted() {
            return Ok(false);
        }
        if self.arith != TinArithmetic::Double {
            let pa = self.pts[tr.p[0] as usize];
            let pb = self.pts[tr.p[1] as usize];
            let pc = self.pts[tr.p[2] as usize];
            return in_circle_two_stage(self.arith, pa, pb, pc, q);
        }
        if (tr.flags & FLAG_CC_VALID) == 0 {
            let pa = self.pts[tr.p[0] as usize];
            let pb = self.pts[tr.p[1] as usize];
            let pc = self.pts[tr.p[2] as usize];
            let (bx, by) = (pb[0] - pa[0], pb[1] - pa[1]);
            let b_sq = bx * bx + by * by;
            let (cx, cy) = (pc[0] - pa[0], pc[1] - pa[1]);
            let c_sq = cx * cx + cy * cy;
            let d = 2.0 * (bx * cy - by * cx);
            if d == 0.0 {
                return Err(MeshTinError::Degenerate);
            }
            let x = pa[0] + (cy * b_sq - by * c_sq) / d;
            let y = pa[1] + (bx * c_sq - cx * b_sq) / d;
            let rx = pa[0] - x;
            let ry = pa[1] - y;
            let r2 = rx * rx + ry * ry;
            // A non-degenerate triangle (`d != 0`) has at most one vertical
            // edge and at most one horizontal edge. Recording that edge's
            // shared coordinate lets us skip vertex loads in `axis_excluded`
            // whenever `q` does not lie on that line.
            let hx = if pa[0] == pb[0] {
                Some(pa[0])
            } else if pb[0] == pc[0] {
                Some(pb[0])
            } else if pc[0] == pa[0] {
                Some(pc[0])
            } else {
                None
            };
            let hy = if pa[1] == pb[1] {
                Some(pa[1])
            } else if pb[1] == pc[1] {
                Some(pb[1])
            } else if pc[1] == pa[1] {
                Some(pc[1])
            } else {
                None
            };
            let (af, av) = match (hx, hy) {
                (None, None) => (FLAG_AXIS_NONE, 0.0),
                (None, Some(yv)) => (FLAG_AXIS_Y_ONLY, yv),
                (Some(xv), None) => (FLAG_AXIS_X_ONLY, xv),
                (Some(_), Some(_)) => (0, 0.0),
            };
            tr.cc_x = x;
            tr.cc_y = y;
            tr.cc_r2 = r2;
            tr.axis_val = av;
            tr.flags = (tr.flags & FLAG_DELETED) | FLAG_CC_VALID | af;
            self.tris[au] = tr;
        }
        let dx = (q[0] - tr.cc_x).abs();
        let dy = (q[1] - tr.cc_y).abs();
        let d2 = dx * dx + dy * dy;
        let r2 = tr.cc_r2;
        if r2 > 1e-250 && r2 < 1e250 && d2 < 1e250 {
            let tol = r2 * 1e-14;
            if d2 > r2 + tol {
                return Ok(false);
            }
            if d2 < r2 - tol {
                let f = tr.flags;
                if (f & FLAG_AXIS_NONE) != 0
                    || ((f & FLAG_AXIS_Y_ONLY) != 0 && q[1] != tr.axis_val)
                    || ((f & FLAG_AXIS_X_ONLY) != 0 && q[0] != tr.axis_val)
                {
                    return Ok(true);
                }
                let pa = self.pts[tr.p[0] as usize];
                let pb = self.pts[tr.p[1] as usize];
                let pc = self.pts[tr.p[2] as usize];
                return Ok(!axis_excluded(pa, pb, pc, q));
            }
        }
        let pa = self.pts[tr.p[0] as usize];
        let pb = self.pts[tr.p[1] as usize];
        let pc = self.pts[tr.p[2] as usize];
        let rx = pa[0] - tr.cc_x;
        let ry = pa[1] - tr.cc_y;
        let r = (sq(NetHost::X64, rx) + sq(NetHost::X64, ry)).sqrt();
        if dx > r || dy > r {
            return Ok(false);
        }
        let hit = (sq(NetHost::X64, dx) + sq(NetHost::X64, dy)).sqrt() <= r;
        if !hit {
            return Ok(false);
        }
        Ok(!axis_excluded(pa, pb, pc, q))
    }

    #[inline(always)]
    fn refill(&mut self, p: u32) {
        self.edges.clear();
        for &t in self.free.iter().rev() {
            let tr = self.tris[t as usize];
            let a0 = tr.at[0];
            if a0 == -1 || !self.tris[a0 as usize].is_deleted() {
                self.edges.push((tr.p[0], tr.p[1], a0, -1));
            }
            let a1 = tr.at[1];
            if a1 == -1 || !self.tris[a1 as usize].is_deleted() {
                self.edges.push((tr.p[1], tr.p[2], a1, -1));
            }
            let a2 = tr.at[2];
            if a2 == -1 || !self.tris[a2 as usize].is_deleted() {
                self.edges.push((tr.p[2], tr.p[0], a2, -1));
            }
        }
        let n_edges = self.edges.len();
        for idx in 0..n_edges {
            let (e0, e1, e2, _) = self.edges[idx];
            let n = self.add_tri([e0, e1, p], [e2, -1, -1]);
            self.edges[idx].3 = n;
            self.right_tri[e0 as usize] = n;
            self.left_tri[e1 as usize] = n;
            if e2 >= 0 {
                let o = &mut self.tris[e2 as usize];
                if o.p[0] == e1 {
                    o.at[0] = n;
                } else if o.p[1] == e1 {
                    o.at[1] = n;
                } else if o.p[2] == e1 {
                    o.at[2] = n;
                }
            }
        }
        for idx in 0..n_edges {
            let (e0, e1, _, e3) = self.edges[idx];
            let r = self.right_tri[e1 as usize];
            let l = self.left_tri[e0 as usize];
            let t = &mut self.tris[e3 as usize];
            t.at[1] = r;
            t.at[2] = l;
        }
    }

    /// General exact insertion (`v6`): exact walk + inline 64-byte
    /// circumcircle cache + two-stage exact filter + O(1) cavity stitching.
    fn insert_v6(&mut self, s: Point, seed: usize) -> Result<(), MeshTinError> {
        let q = self.translate(s);
        let t0 = self.locate_exact(q);
        if t0 < 0 {
            return Err(MeshTinError::Locate { seed });
        }
        let t = self.tris[t0 as usize];
        let tol = self.tol;
        for &i in &t.p {
            let pt = self.pts[i as usize];
            let dx = (q[0] - pt[0]).abs();
            if dx <= tol {
                let dy = (q[1] - pt[1]).abs();
                if dy <= tol && close_to(self.arith.into(), q, pt, tol) {
                    return Err(MeshTinError::Duplicate { seed });
                }
            }
        }
        let p = self.pts.len() as u32;
        self.pts.push(q);
        self.right_tri.push(-1);
        self.left_tri.push(-1);

        self.stack.clear();
        self.stack.push(t0);
        while let Some(ti) = self.stack.pop() {
            self.free.push(ti);
            self.tris[ti as usize].set_deleted();
            let at = self.tris[ti as usize].at;
            if self.in_cavity_cc_first(at[0], q)? {
                self.stack.push(at[0]);
            }
            if self.in_cavity_cc_first(at[1], q)? {
                self.stack.push(at[1]);
            }
            if self.in_cavity_cc_first(at[2], q)? {
                self.stack.push(at[2]);
            }
        }
        self.refill(p);
        Ok(())
    }

    /// Verifies that `tri_idx` is a regular upper-row right triangle on base
    /// edge `u_l -> u_r` with apex at `(u_l.x, u_l.y + dy)` or
    /// `(u_r.x, u_l.y + dy)` inside the comb's safe exponent window
    /// `[COMB_MIN_STEP, COMB_MAX_STEP]`. For any such triangle with
    /// `0.4 * dy <= dx <= 2.4 * dy`, every intermediate in `in_circle_double`
    /// and `in_circle_x87` is strictly normal (no overflow or underflow), and
    /// its circumcentre lies at `y = q.y + 1.5 * dy` with radius
    /// `R = 0.5 * hypot(dx, dy) <= 1.3 * dy < 1.5 * dy`, so the next seed
    /// `q = (x_p + dx, y_p)` fails even the y-axis box check by `>= 0.2 * dy`.
    #[inline(always)]
    fn is_regular_top_tri(&self, tri_idx: i32, u_l: u32, u_r: u32, dx: f64, dy: f64) -> bool {
        if tri_idx < 0
            || !(COMB_MIN_STEP..=COMB_MAX_STEP).contains(&dx)
            || !(COMB_MIN_STEP..=COMB_MAX_STEP).contains(&dy)
        {
            return false;
        }
        let tr = self.tris[tri_idx as usize];
        let w = if tr.p[0] == u_l && tr.p[1] == u_r {
            tr.p[2]
        } else if tr.p[1] == u_l && tr.p[2] == u_r {
            tr.p[0]
        } else if tr.p[2] == u_l && tr.p[0] == u_r {
            tr.p[1]
        } else {
            return false;
        };
        if (w as usize) < SUPER {
            return false;
        }
        let pl = self.pts[u_l as usize];
        let pr = self.pts[u_r as usize];
        let pw = self.pts[w as usize];
        let eps_x = 1e-9 * dx;
        let eps_y = 1e-9 * dy;
        (pw[1] - (pl[1] + dy)).abs() <= eps_y
            && ((pw[0] - pl[0]).abs() <= eps_x || (pw[0] - pr[0]).abs() <= eps_x)
    }

    #[inline(always)]
    fn patch_neighbor_edge(&mut self, nb_tri: i32, edge_end_in_self: u32, new_slot: i32) {
        if nb_tri >= 0 {
            let o = &mut self.tris[nb_tri as usize];
            if o.p[0] == edge_end_in_self {
                o.at[0] = new_slot;
            } else if o.p[1] == edge_end_in_self {
                o.at[1] = new_slot;
            } else if o.p[2] == edge_end_in_self {
                o.at[2] = new_slot;
            }
        }
    }

    /// Materialize the deferred `v7` comb triangles back into `self.tris` so
    /// the TIN array and all neighbour links are bit-identical to full replay.
    fn flush_comb(&mut self) {
        if !self.comb.active {
            return;
        }
        self.comb.active = false;
        let w = self.comb.w;
        let s_bot = self.comb.s_bot;
        let p = self.comb.p;
        let s_bot_tri = self.comb.s_bot_tri;
        let s_perm_b = self.comb.s_perm_b;
        let s_right = self.comb.s_right;
        let s_rnext = self.comb.s_rnext;
        let f_head = self.comb.f_head;
        let u_head = self.comb.u_head;
        let top_head = self.comb.top_head;

        let f_buf = self.comb.f_buf;
        let u_buf = self.comb.u_buf;
        let top_buf = self.comb.top_buf;
        let f_at = |k: usize| f_buf[(f_head + k) & 255];
        let u_at = |k: usize| u_buf[(u_head + k) & 255];
        let top_at = |k: usize| top_buf[(top_head + k) & 255];

        let u_w = u_at(w);
        let f_last = f_at(w - 1);
        let f_first = f_at(0);

        self.tris[s_right as usize] = Tri::new([s_bot, u_w, p], [s_rnext, f_last, s_bot_tri]);
        self.patch_neighbor_edge(s_rnext, u_w, s_right);
        self.tris[s_bot_tri as usize].at[1] = s_right;
        self.tris[s_perm_b as usize].at[2] = f_first;

        for k in 0..w {
            let slot = f_at(k);
            let uk = u_at(k);
            let uk1 = u_at(k + 1);
            let top = top_at(k);
            let prev_nb = if k == 0 { s_perm_b } else { f_at(k - 1) };
            let next_nb = if k + 1 == w { s_right } else { f_at(k + 1) };
            self.tris[slot as usize] = Tri::new([uk1, uk, p], [top, prev_nb, next_nb]);
            self.patch_neighbor_edge(top, uk, slot);
        }
    }

    /// Try to capture a steady-state regular-grid frontier comb right after a
    /// general `insert_v6` of vertex `p`.
    fn try_capture_comb(&mut self, p: u32) {
        if !self.free.is_empty()
            || p < SUPER as u32 + 4
            || !(self.tol >= 0.0 && self.tol.is_finite())
        {
            return;
        }
        let p_prev = p - 1;
        let q = self.pts[p as usize];
        let qp = self.pts[p_prev as usize];
        let dx = q[0] - qp[0];
        if !(dx > self.tol * 4.0 && (COMB_MIN_STEP..=COMB_MAX_STEP).contains(&dx))
            || (q[1] - qp[1]).abs() > 1e-9 * dx
        {
            return;
        }
        // Find T_bot = [p_prev, s_bot, p] among the newly created triangles.
        let mut s_bot = u32::MAX;
        let mut s_bot_tri = -1i32;
        for &(e0, e1, _, e3) in &self.edges {
            if e0 == p_prev && (e1 as usize) < SUPER {
                s_bot = e1;
                s_bot_tri = e3;
                break;
            }
        }
        if s_bot == u32::MAX || s_bot_tri < 0 {
            return;
        }
        let s_right = self.tris[s_bot_tri as usize].at[1];
        if s_right < 0 {
            return;
        }
        let tr_right = self.tris[s_right as usize];
        if tr_right.p[0] != s_bot || tr_right.p[2] != p || (tr_right.p[1] as usize) < SUPER {
            return;
        }
        let s_rnext = tr_right.at[0];
        if s_rnext < 0 {
            return;
        }
        let u_w = tr_right.p[1];
        let dy = self.pts[u_w as usize][1] - q[1];
        if !(dy > self.tol * 4.0 && (COMB_MIN_STEP..=COMB_MAX_STEP).contains(&dy))
            || dx < 0.4 * dy
            || dx > 2.4 * dy
        {
            return;
        }
        // Walk `at[1]` from `T_right` through `F[w-1]..F[0]`, `Perm_B`, `Perm_A`
        // back to `T_bot`.
        let mut chain: [(i32, u32, u32, i32); 140] = [(0, 0, 0, 0); 140];
        let mut len = 0usize;
        let mut cur = tr_right.at[1];
        while cur != s_bot_tri {
            if cur < 0 || len >= 136 {
                return;
            }
            let tr = self.tris[cur as usize];
            if tr.p[2] != p {
                return;
            }
            chain[len] = (cur, tr.p[0], tr.p[1], tr.at[0]);
            len += 1;
            cur = tr.at[1];
        }
        // `chain` holds `[F[w-1], ..., F[0], Perm_B, Perm_A]`, so `len = w + 2`.
        // Require `w >= 3` (`len >= 5`) and `w <= 128` (`len <= 130`).
        if !(5..=130).contains(&len) {
            return;
        }
        let w = len - 2;
        let (s_perm_b, pb_u0, pb_um1, _) = chain[w];
        let (_, pa_um1, pa_pprev, _) = chain[w + 1];
        if pa_pprev != p_prev
            || pa_um1 != pb_um1
            || (pb_u0 as usize) < SUPER
            || (pb_um1 as usize) < SUPER
        {
            return;
        }
        if self.tris[s_perm_b as usize].at[2] != chain[w - 1].0 {
            return;
        }
        let eps_x = 1e-9 * dx;
        let eps_y = 1e-9 * dy;
        let y_row = q[1] + dy;
        let check_u = |u_idx: u32, k_rel: isize| -> bool {
            if (u_idx as usize) < SUPER {
                return false;
            }
            let pt = self.pts[u_idx as usize];
            (pt[0] - (q[0] + k_rel as f64 * dx)).abs() <= eps_x && (pt[1] - y_row).abs() <= eps_y
        };
        if !check_u(pb_um1, -1) || !check_u(pb_u0, 0) {
            return;
        }
        // Guard coordinate magnitude so the algebraic lemma (`-2*k*dx^2` on
        // `F[k]`) and top-row y-box rejection (`>= 0.2*dy`) dominate rounding
        // error by >10^4x even at `w = 128`, with every intermediate strictly
        // normal inside `[COMB_MIN_STEP, COMB_MAX_STEP]`.
        let puw = self.pts[u_w as usize];
        let pum1 = self.pts[pb_um1 as usize];
        let coord_max = q[0]
            .abs()
            .max(q[1].abs())
            .max(qp[0].abs())
            .max(qp[1].abs())
            .max(puw[0].abs())
            .max(puw[1].abs())
            .max(pum1[0].abs())
            .max(pum1[1].abs());
        if !coord_max.is_finite() || coord_max > 1e6 * dx {
            return;
        }
        self.comb.u_buf[0] = pb_u0;
        let mut walk_in_comb = self.walk == s_right as usize || self.walk == s_perm_b as usize;
        for k in 0..w {
            let (slot, uk1, uk, top) = chain[w - 1 - k];
            if uk != self.comb.u_buf[k] {
                return;
            }
            if !check_u(uk1, (k + 1) as isize) {
                return;
            }
            if !self.is_regular_top_tri(top, uk, uk1, dx, dy) {
                return;
            }
            if slot as usize == self.walk {
                walk_in_comb = true;
            }
            self.comb.f_buf[k] = slot;
            self.comb.u_buf[k + 1] = uk1;
            self.comb.top_buf[k] = top;
        }
        if self.comb.u_buf[w] != u_w || !walk_in_comb {
            return;
        }
        self.comb.active = true;
        self.comb.w = w;
        self.comb.s_bot = s_bot;
        self.comb.p_prev = p_prev;
        self.comb.p = p;
        self.comb.u_m1 = pb_um1;
        self.comb.s_bot_tri = s_bot_tri;
        self.comb.s_perm_b = s_perm_b;
        self.comb.s_right = s_right;
        self.comb.s_rnext = s_rnext;
        self.comb.dx = dx;
        self.comb.dy = dy;
        self.comb.f_head = 0;
        self.comb.u_head = 0;
        self.comb.top_head = 0;
    }

    /// Exact insertion with `v7` O(1) frontier-comb compression.
    ///
    /// On a captured regular lattice comb of width `W in 3..=128` with empty
    /// free list (`self.free.is_empty()`), step sizes `dx, dy in [COMB_MIN_STEP,
    /// COMB_MAX_STEP]` (`0.4*dy <= dx <= 2.4*dy`), coordinates `<= 1e6 * dx`,
    /// walk cursor inside `{s_right, s_perm_b, F[0..W]}`, ephemeral triangles
    /// `F[0..W]` (`[u[k+1], u[k], p]`), and right super-triangle `T_right =
    /// [s_bot, u[W], p]`, inserting `q = p + (dx, 0)` obeys:
    /// - **Exact walk equivalence:** From `self.walk` in `{s_perm_b, F[0..W],
    ///   s_right}`, every edge cross product along the monotone chain to
    ///   `T_right` is `±dx*dy` (margin >10^6x over rounding error, zero
    ///   two-cycle possible), landing strictly inside `T_right`; after refill
    ///   `self.walk = s_right` matches the reference cursor (`t0`) and lies in
    ///   `F'[W'-3..W']`.
    /// - **Interior comb lemma:** For `k >= 1`, `F[k]`'s circumcentre has
    ///   `x_c = x_p + (k + 0.5) * dx`, giving `|q - C_k|^2 - R_k^2 = -2*k*dx^2
    ///   < 0` unconditionally with all intermediates strictly normal (and no
    ///   edge of `F[k]` is collinear with `q`), so every `F[1..W]` enters the
    ///   cavity.
    /// - **Top-row lemma:** Every verified regular `top_nb[k]` has all
    ///   intermediates strictly normal (`(1e-166, 2e169)`), `y_c = q.y + 1.5 *
    ///   dy`, and `R <= 1.3 * dy`, so none enter the cavity.
    /// - **Explicit boundary predicates:** `T_bot` (out), `F[0]` (in — exact
    ///   cocircular quad tie-break), `Perm_B` (out), and `R_next` / `R_next2` /
    ///   `R_next3` are evaluated with [`in_circle_two_stage`].
    /// - **Exact LIFO slot permutation** (requiring `self.free.is_empty()`) at
    ///   `N = tris.len()`:
    ///   - `W -> W` (`R_next` in, `R_next2` out): `Perm_B' = f[1]`, `Perm_A' =
    ///     f[2]`, `T_bot' = N + 1`, `s_right' = s_rnext`, ring buffer pops 3
    ///     and pushes `[s_right, N, f[0]]`.
    ///   - `W -> W - 1` (`R_next` out, `W >= 4`): `Perm_B' = f[0]`, `Perm_A' =
    ///     f[1]`, `T_bot' = N + 1`, `s_right' = N`, ring buffer pops 2 and
    ///     pushes `[s_right]`.
    ///   - `W -> W + 1` (`R_next, R_next2` in, `R_next3` out): `Perm_B' = f[1]`,
    ///     `Perm_A' = f[2]`, `T_bot' = N + 1`, `s_right' = s_rnext2`, ring
    ///     buffer pops 3 and pushes `[s_right, N, f[0], s_rnext]`.
    ///
    /// Whenever any guard fails, the comb is flushed into `self.tris` and
    /// [`Self::insert_v6`] executes the general exact step.
    fn insert_v7(&mut self, s: Point, seed: usize) -> Result<(), MeshTinError> {
        if self.comb.active {
            if !self.free.is_empty() {
                self.flush_comb();
            } else {
                let q = self.translate(s);
                let c = &self.comb;
                let dx = c.dx;
                let dy = c.dy;
                let p = c.p;
                let qp = self.pts[p as usize];
                let eps_x = 1e-9 * dx;
                let eps_y = 1e-9 * dy;
                let mut ok = true;

                let w = c.w;
                let s_bot = c.s_bot;
                let p_prev = c.p_prev;
                let u_m1 = c.u_m1;
                let s_bot_tri = c.s_bot_tri;
                let s_perm_b = c.s_perm_b;
                let s_right = c.s_right;
                let s_rnext = c.s_rnext;
                let f_head = c.f_head;
                let u_head = c.u_head;
                let top_head = c.top_head;

                let u0 = c.u_buf[u_head & 255];
                let u1 = c.u_buf[(u_head + 1) & 255];
                let uw = c.u_buf[(u_head + w) & 255];

                // 1. Regular step `q == qp + (dx, 0)` within tolerance and coordinate cap.
                let q_max = q[0].abs().max(q[1].abs());
                if !q_max.is_finite()
                    || q_max > 1e6 * dx
                    || (q[0] - (qp[0] + dx)).abs() > eps_x
                    || (q[1] - qp[1]).abs() > eps_y
                {
                    ok = false;
                }
                // 2. Strict interior of `T_right = [s_bot, uw, p]` (exact locate).
                let ps = self.pts[s_bot as usize];
                let puw = self.pts[uw as usize];
                if ok {
                    let (c0, c1, c2) = match self.arith {
                        TinArithmetic::Double => {
                            (cross(ps, puw, q), cross(puw, qp, q), cross(qp, ps, q))
                        }
                        TinArithmetic::X87Extended => (
                            cross_x87(ps, puw, q),
                            cross_x87(puw, qp, q),
                            cross_x87(qp, ps, q),
                        ),
                    };
                    if !(c0 > 0.0 && c1 > 0.0 && c2 > 0.0) {
                        ok = false;
                    }
                }
                // 3. Duplicate guard (`dx > 4*tol` and `dy > 4*tol` already guard `p` and `uw`).
                if ok && (q[0] - ps[0]).abs() <= self.tol && (q[1] - ps[1]).abs() <= self.tol {
                    ok = false;
                }
                // 4. Exact boundary predicates and width-change classification.
                let mut w_delta: i32 = 0;
                let mut u_next = 0u32;
                let mut s_rnext2 = -1i32;
                let mut top_next = -1i32;
                let mut u_next2 = 0u32;
                let mut s_rnext3 = -1i32;
                let mut top_next2 = -1i32;
                if ok {
                    let p_pp = self.pts[p_prev as usize];
                    let pu0 = self.pts[u0 as usize];
                    let pu1 = self.pts[u1 as usize];
                    let pum1 = self.pts[u_m1 as usize];

                    if in_circle_two_stage(self.arith, p_pp, ps, qp, q)?
                        || !in_circle_two_stage(self.arith, pu1, pu0, qp, q)?
                        || in_circle_two_stage(self.arith, pu0, pum1, qp, q)?
                    {
                        ok = false;
                    } else {
                        let rnext_in = if s_rnext < 0 {
                            false
                        } else {
                            let rn = self.tris[s_rnext as usize];
                            let ra = self.pts[rn.p[0] as usize];
                            let rb = self.pts[rn.p[1] as usize];
                            let rc = self.pts[rn.p[2] as usize];
                            in_circle_two_stage(self.arith, ra, rb, rc, q)?
                        };
                        if !rnext_in {
                            if w >= 4 {
                                w_delta = -1;
                            } else {
                                ok = false;
                            }
                        } else {
                            let rn = self.tris[s_rnext as usize];
                            if rn.p[0] != uw || rn.p[1] != s_bot || (rn.p[2] as usize) < SUPER {
                                ok = false;
                            } else {
                                u_next = rn.p[2];
                                s_rnext2 = rn.at[1];
                                top_next = rn.at[2];
                                let pun = self.pts[u_next as usize];
                                let pun_max = pun[0].abs().max(pun[1].abs());
                                if (pun[0] - (puw[0] + dx)).abs() > eps_x
                                    || (pun[1] - puw[1]).abs() > eps_y
                                    || !pun_max.is_finite()
                                    || pun_max > 1e6 * dx
                                    || !self.is_regular_top_tri(top_next, uw, u_next, dx, dy)
                                {
                                    ok = false;
                                } else if s_rnext2 >= 0 {
                                    let rn2 = self.tris[s_rnext2 as usize];
                                    let a = self.pts[rn2.p[0] as usize];
                                    let b = self.pts[rn2.p[1] as usize];
                                    let c_pt = self.pts[rn2.p[2] as usize];
                                    if in_circle_two_stage(self.arith, a, b, c_pt, q)? {
                                        if w <= 124
                                            && rn2.p[0] == u_next
                                            && rn2.p[1] == s_bot
                                            && (rn2.p[2] as usize) >= SUPER
                                        {
                                            u_next2 = rn2.p[2];
                                            s_rnext3 = rn2.at[1];
                                            top_next2 = rn2.at[2];
                                            let pun2 = self.pts[u_next2 as usize];
                                            let pun2_max = pun2[0].abs().max(pun2[1].abs());
                                            let ok_geom = (pun2[0] - (pun[0] + dx)).abs() <= eps_x
                                                && (pun2[1] - pun[1]).abs() <= eps_y
                                                && pun2_max.is_finite()
                                                && pun2_max <= 1e6 * dx
                                                && self.is_regular_top_tri(
                                                    top_next2, u_next, u_next2, dx, dy,
                                                );
                                            let rn3_out = if ok_geom {
                                                if s_rnext3 < 0 {
                                                    true
                                                } else {
                                                    let rn3 = self.tris[s_rnext3 as usize];
                                                    let pa3 = self.pts[rn3.p[0] as usize];
                                                    let pb3 = self.pts[rn3.p[1] as usize];
                                                    let pc3 = self.pts[rn3.p[2] as usize];
                                                    !in_circle_two_stage(
                                                        self.arith, pa3, pb3, pc3, q,
                                                    )?
                                                }
                                            } else {
                                                false
                                            };
                                            if ok_geom && rn3_out {
                                                w_delta = 1;
                                            } else {
                                                ok = false;
                                            }
                                        } else {
                                            ok = false;
                                        }
                                    }
                                }
                            }
                        }
                    }
                }

                if ok {
                    let p_new = self.pts.len() as u32;
                    self.pts.push(q);
                    self.right_tri.push(-1);
                    self.left_tri.push(-1);

                    let first_new_tri = self.tris.len() as i32;
                    let t_bot_slot = first_new_tri + 1;
                    let f0 = self.comb.f_buf[f_head & 255];
                    let f1 = self.comb.f_buf[(f_head + 1) & 255];
                    let f2 = self.comb.f_buf[(f_head + 2) & 255];
                    let top0 = self.comb.top_buf[top_head & 255];

                    let (perm_b_slot, perm_a_slot, new_f0, new_s_right, new_s_rnext) =
                        if w_delta == -1 {
                            (f0, f1, f2, first_new_tri, s_rnext)
                        } else if w_delta == 0 {
                            let nf0 = if w > 3 {
                                self.comb.f_buf[(f_head + 3) & 255]
                            } else {
                                s_right
                            };
                            (f1, f2, nf0, s_rnext, s_rnext2)
                        } else {
                            let nf0 = if w > 3 {
                                self.comb.f_buf[(f_head + 3) & 255]
                            } else {
                                s_right
                            };
                            (f1, f2, nf0, s_rnext2, s_rnext3)
                        };

                    // Slot `first_new_tri` is held symbolically in the deferred comb and
                    // materialized on flush; `first_new_tri + 1` is the new bottom triangle.
                    self.tris.push(Tri::new([0, 0, 0], [-1, -1, -1]));
                    self.tris.push(Tri::new(
                        [p, s_bot, p_new],
                        [s_bot_tri, new_s_right, perm_a_slot],
                    ));

                    self.tris[perm_a_slot as usize] =
                        Tri::new([u0, p, p_new], [s_perm_b, t_bot_slot, perm_b_slot]);
                    self.tris[perm_b_slot as usize] =
                        Tri::new([u1, u0, p_new], [top0, perm_a_slot, new_f0]);
                    self.tris[s_perm_b as usize].at[2] = perm_a_slot;
                    self.tris[s_bot_tri as usize].at[1] = t_bot_slot;
                    self.patch_neighbor_edge(top0, u0, perm_b_slot);

                    if w_delta == -1 {
                        self.comb.f_buf[(f_head + w) & 255] = s_right;
                        self.comb.f_head = (f_head + 2) & 255;
                        self.comb.u_head = (u_head + 1) & 255;
                        self.comb.top_head = (top_head + 1) & 255;
                        self.comb.w = w - 1;
                    } else if w_delta == 0 {
                        self.comb.f_buf[(f_head + w) & 255] = s_right;
                        self.comb.f_buf[(f_head + w + 1) & 255] = first_new_tri;
                        self.comb.f_buf[(f_head + w + 2) & 255] = f0;
                        self.comb.f_head = (f_head + 3) & 255;
                        self.comb.u_buf[(u_head + w + 1) & 255] = u_next;
                        self.comb.u_head = (u_head + 1) & 255;
                        self.comb.top_buf[(top_head + w) & 255] = top_next;
                        self.comb.top_head = (top_head + 1) & 255;
                    } else {
                        self.comb.f_buf[(f_head + w) & 255] = s_right;
                        self.comb.f_buf[(f_head + w + 1) & 255] = first_new_tri;
                        self.comb.f_buf[(f_head + w + 2) & 255] = f0;
                        self.comb.f_buf[(f_head + w + 3) & 255] = s_rnext;
                        self.comb.f_head = (f_head + 3) & 255;
                        self.comb.u_buf[(u_head + w + 1) & 255] = u_next;
                        self.comb.u_buf[(u_head + w + 2) & 255] = u_next2;
                        self.comb.u_head = (u_head + 1) & 255;
                        self.comb.top_buf[(top_head + w) & 255] = top_next;
                        self.comb.top_buf[(top_head + w + 1) & 255] = top_next2;
                        self.comb.top_head = (top_head + 1) & 255;
                        self.comb.w = w + 1;
                    }

                    self.comb.u_m1 = u0;
                    self.comb.p_prev = p;
                    self.comb.p = p_new;
                    self.comb.s_perm_b = perm_b_slot;
                    self.comb.s_bot_tri = t_bot_slot;
                    self.comb.s_right = new_s_right;
                    self.comb.s_rnext = new_s_rnext;
                    #[cfg(test)]
                    {
                        self.comb.ff_steps += 1;
                    }
                    self.walk = s_right as usize;
                    return Ok(());
                } else {
                    self.flush_comb();
                }
            }
        }

        self.insert_v6(s, seed)?;
        let p_just = (self.pts.len() - 1) as u32;
        self.try_capture_comb(p_just);
        Ok(())
    }

    /// Extract [`TinOrder`] with flat CSR [`Fans`] (two cache-friendly passes,
    /// zero per-cell heap allocations).
    fn into_hec_order(mut self) -> Result<TinOrder, MeshTinError> {
        self.flush_comb();
        let n_cells = self.pts.len() - SUPER;
        let mut start = vec![u32::MAX; n_cells];
        let mut init_rank = vec![u32::MAX; n_cells];
        let mut next_rank = 0u32;

        // Pass 1: find each cell's lowest-index incident triangle and init rank.
        for (t, tr) in self.tris.iter().enumerate() {
            for &v in &tr.p {
                if v >= SUPER as u32 {
                    let c = (v as usize) - SUPER;
                    if init_rank[c] == u32::MAX {
                        init_rank[c] = next_rank;
                        start[c] = t as u32;
                        next_rank += 1;
                    }
                }
            }
        }
        if init_rank.contains(&u32::MAX) {
            return Err(MeshTinError::Degenerate);
        }

        // Pass 2: walk each cell's CCW fan directly into a flat CSR buffer.
        let mut fan_off = Vec::with_capacity(n_cells + 1);
        let mut fan_data = Vec::with_capacity(n_cells.saturating_mul(6));
        let max_steps = self.tris.len();
        for (c, &s0) in start.iter().enumerate() {
            fan_off.push(u32::try_from(fan_data.len()).map_err(|_| MeshTinError::Degenerate)?);
            let v = (c + SUPER) as u32;
            let t0 = s0 as i32;
            let mut cur = t0;
            let mut steps = 0usize;
            loop {
                let tr = &self.tris[cur as usize];
                let k = if tr.p[0] == v {
                    0
                } else if tr.p[1] == v {
                    1
                } else if tr.p[2] == v {
                    2
                } else {
                    break;
                };
                let q = tr.p[(k + 1) % 3] as usize;
                if q >= SUPER {
                    fan_data.push((q - SUPER) as u32);
                }
                cur = match k {
                    0 => tr.at[2],
                    1 => tr.at[0],
                    _ => tr.at[1],
                };
                steps += 1;
                if cur == t0 || cur == -1 || steps > max_steps {
                    break;
                }
            }
        }
        fan_off.push(u32::try_from(fan_data.len()).map_err(|_| MeshTinError::Degenerate)?);

        Ok(TinOrder {
            init_rank,
            fans: Fans {
                offsets: fan_off,
                data: fan_data,
            },
            offset: self.offset,
            tin: TinTris {
                pts: self.pts,
                tris: self.tris.iter().map(|t| (t.p, t.at)).collect(),
                start,
            },
        })
    }
}

/// The translated frame and HEC's eight super points around it
/// (`AddOctagonPointsAndTriangles`): `num = MaxDeltaXY * 0.05` is a register
/// local, passed to `Translate` as a stored argument; every new point is
/// stored.
fn octagon<A: Arith>(e: [f64; 4], off: [f64; 2]) -> ([f64; 4], [Point; 8]) {
    let add = |a: f64, b: f64| A::v(a).add(A::v(b)).st();
    let t = [
        add(e[0], off[0]),
        add(e[1], off[1]),
        add(e[2], off[0]),
        add(e[3], off[1]),
    ];
    let (dx, dy) = (A::v(t[2]).sub(A::v(t[0])), A::v(t[3]).sub(A::v(t[1])));
    let big = if dx.st() >= dy.st() { dx } else { dy };
    let n = big.mul(A::v(0.05)).st();
    let half = A::v(0.5);
    let mx = A::v(t[0]).add(A::v(t[2])).mul(half).st();
    let my = A::v(t[3]).add(A::v(t[1])).mul(half).st();
    let sup = [
        [mx, add(t[3], n * 2.0)],
        [add(t[2], n), add(t[3], n)],
        [add(t[2], n * 2.0), my],
        [add(t[2], n), add(t[1], -n)],
        [mx, add(t[1], -n * 2.0)],
        [add(t[0], -n), add(t[1], -n)],
        [add(t[0], -n * 2.0), my],
        [add(t[0], -n), add(t[3], n)],
    ];
    (t, sup)
}

/// HEC's TIN frame `[min x, min y, max x, max y]` from the seeds' and the
/// perimeter's extents (TIN construction with
/// the bounding-rectangle ratio), in the host's arithmetic. Under x87 a method's locals
/// and inlined property values stay in 64-bit registers, while fields and call
/// arguments are stored as doubles. the extent ratio's product `DeltaX * f` is such
/// a local; this is what places Weise_2D's 0-16 m cell centres.
fn frame<A: Arith>(seeds: [f64; 4], perimeter: [f64; 4], n: usize, tol: f64) -> [f64; 4] {
    let half = A::v(0.5);
    // the extent centre: a stored field.
    let centre = |lo: f64, hi: f64| A::v(hi).add(A::v(lo)).mul(half).st();
    let mut mbr = perimeter;
    let ratio = match n {
        n if n < 100 => Some(3.0),
        n if n < 1000 => Some(2.0),
        n if n < 10000 => Some(1.1),
        _ => None,
    };
    if let Some(f) = ratio {
        // the extent ratio.
        let (cx, cy) = (centre(mbr[0], mbr[2]), centre(mbr[1], mbr[3]));
        let w = A::v(mbr[2]).sub(A::v(mbr[0])).mul(A::v(f)).mul(half);
        let h = A::v(mbr[3]).sub(A::v(mbr[1])).mul(A::v(f)).mul(half);
        mbr = [
            A::v(cx).sub(w).st(),
            A::v(cy).sub(h).st(),
            A::v(cx).add(w).st(),
            A::v(cy).add(h).st(),
        ];
    }
    let mut e = seeds;
    // the minimum-dimension rule; the sizes arrive stored.
    let min_dim = |e: &mut [f64; 4], w: f64, h: f64| {
        if w > 0.0 && A::v(e[2]).sub(A::v(e[0])).st() < w {
            let c = centre(e[0], e[2]);
            let hw = A::v(w).div(A::v(2.0));
            e[2] = A::v(c).add(hw).st();
            e[0] = A::v(c).sub(hw).st();
        }
        if h > 0.0 && A::v(e[3]).sub(A::v(e[1])).st() < h {
            let c = centre(e[1], e[3]);
            let hh = A::v(h).div(A::v(2.0));
            e[3] = A::v(c).add(hh).st();
            e[1] = A::v(c).sub(hh).st();
        }
    };
    min_dim(&mut e, tol * 10.0, tol * 10.0);
    // the minimum dx/dy ratio rule (0.125).
    let (dx, dy) = (e[2] - e[0], e[3] - e[1]);
    if dx > dy {
        if dy < dx * 0.125 {
            min_dim(&mut e, 0.0, dx * 0.125);
        }
    } else if dx < dy * 0.125 {
        min_dim(&mut e, dy * 0.125, 0.0);
    }
    [
        e[0].min(mbr[0]),
        e[1].min(mbr[1]),
        e[2].max(mbr[2]),
        e[3].max(mbr[3]),
    ]
}

fn compute_frame(
    seeds: &[Point],
    perimeter: &[Point],
    tol: f64,
    arith: TinArithmetic,
) -> ([f64; 4], Point, [Point; SUPER]) {
    let bbox = |pts: &[Point]| {
        pts.iter().fold(
            [f64::INFINITY, f64::INFINITY, -f64::INFINITY, -f64::INFINITY],
            |b, p| {
                [
                    b[0].min(p[0]),
                    b[1].min(p[1]),
                    b[2].max(p[0]),
                    b[3].max(p[1]),
                ]
            },
        )
    };
    let e = match arith {
        TinArithmetic::Double => frame::<f64>(bbox(seeds), bbox(perimeter), seeds.len(), tol),
        TinArithmetic::X87Extended => frame::<Ext>(bbox(seeds), bbox(perimeter), seeds.len(), tol),
    };
    let off = [-e[0], -e[1]];
    let (_t, sup) = match arith {
        TinArithmetic::Double => octagon::<f64>(e, off),
        TinArithmetic::X87Extended => octagon::<Ext>(e, off),
    };
    (e, off, sup)
}

/// HEC-RAS 7.0.1's cell initialization and face orders for `seeds` (absolute
/// coordinates, in index order) in an area whose perimeter has the given
/// vertices. `tol` is the TIN filter tolerance.
pub fn hec_order(seeds: &[Point], perimeter: &[Point], tol: f64) -> Result<TinOrder, MeshTinError> {
    hec_order_with(seeds, perimeter, tol, TinArithmetic::Double)
}

/// [`hec_order`] with the arithmetic of the process that builds the TIN.
pub fn hec_order_with(
    seeds: &[Point],
    perimeter: &[Point],
    tol: f64,
    arith: TinArithmetic,
) -> Result<TinOrder, MeshTinError> {
    hec_order_inner(seeds, perimeter, tol, arith, None)
}

/// Every seed HEC's TIN rejects as a duplicate (within `tol` of a vertex of
/// the triangle it falls in), in index order. Each rejected seed is left out
/// and the insertion goes on, so a seed close to one already rejected is
/// tested against the TIN without it. This is the list RAS Mapper reports as
/// `DuplicatePoints` `BadIndexes`, which RAS Commander's `GeomMesh.generate`
/// removes (`DuplicatePoints:bad-index-removal`).
pub fn hec_duplicates(
    seeds: &[Point],
    perimeter: &[Point],
    tol: f64,
    arith: TinArithmetic,
) -> Result<Vec<usize>, MeshTinError> {
    let mut dups = Vec::new();
    match hec_order_inner(seeds, perimeter, tol, arith, Some(&mut dups)) {
        Ok(_) | Err(MeshTinError::Duplicate { .. }) => Ok(dups),
        Err(e) => Err(e),
    }
}

fn hec_order_inner(
    seeds: &[Point],
    perimeter: &[Point],
    tol: f64,
    arith: TinArithmetic,
    mut dups: Option<&mut Vec<usize>>,
) -> Result<TinOrder, MeshTinError> {
    let t_prof = crate::pipeline::prof::enabled().then(std::time::Instant::now);
    let (e, off, sup) = compute_frame(seeds, perimeter, tol, arith);
    let mut tin = FastTin::new(e, off, sup, seeds.len(), tol, arith);
    for (i, &s) in seeds.iter().enumerate() {
        match tin.insert_v7(s, i) {
            Err(MeshTinError::Duplicate { seed }) if dups.is_some() => {
                if let Some(d) = dups.as_deref_mut() {
                    d.push(seed);
                }
            }
            r => r?,
        }
    }
    if let Some(first) = dups.as_deref().and_then(|d| d.first().copied()) {
        // The order of a TIN that skipped seeds is not the mesh's.
        return Err(MeshTinError::Duplicate { seed: first });
    }
    let out = tin.into_hec_order()?;
    if let Some(t) = t_prof {
        eprintln!("[prof] mesh_tin: {:.1} ms", t.elapsed().as_secs_f64() * 1e3);
    }
    Ok(out)
}

/// Reuse counters for [`TinCache`] (diagnostics and tests).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct TinReuseStats {
    pub full_builds: usize,
    pub ratio_reuses: usize,
    pub add_only_continuations: usize,
    pub checkpoint_resumes: usize,
    pub guard_fallbacks: usize,
}

/// Compact, flushed snapshot of a [`FastTin`] at `seed_count` inserted seeds.
///
/// Stores only topology (`(p, at)` = 24 bytes/triangle instead of 64 bytes),
/// translated points, and the exact locate cursor `walk`. Capture requires
/// `self.flush_comb()` and `self.free.is_empty()` so no triangle carries
/// `FLAG_DELETED` and no deferred comb state remains. When restored via
/// [`FastTin::from_topology`], inline circumcircle caches start invalidated
/// (`flags = 0`) and recompute lazily, `locate_exact` walks identically from
/// `walk` with no auxiliary hint structures, and per-insertion scratch arrays
/// start fresh — certifying a bit-identical `FastTin` operational state.
#[derive(Clone)]
struct TinSnapshot {
    arith: TinArithmetic,
    frame: [f64; 4],
    offset: Point,
    tol: f64,
    walk: usize,
    seed_count: usize,
    pts: Vec<Point>,
    tris: Vec<([u32; 3], [i32; 3])>,
}

/// Multi-round exact HEC TIN cache for `--repair`.
///
/// Reuses exact Bowyer-Watson TIN work across repair rounds while guaranteeing
/// bit-identical [`TinOrder`] output to a from-scratch rebuild:
///
/// - **Ratio-bump full reuse:** when `seeds`, `frame`, `tol`, and `arith` match
///   bit-for-bit, returns the previous `Arc<TinOrder>` directly.
/// - **Add-only continuation:** when `seeds` extends the previous seed list at
///   the end (`MaxFaces:midpoints`) and `frame`, `tol`, and `arith` match
///   bit-for-bit, restores `FastTin` from the saved flushed state and inserts
///   only the appended tail.
/// - **Late-suffix checkpoint resume:** during a full build, saves compact
///   checkpoints (at ~75% and ~90% of `seeds`). When a seed removal only alters
///   indices at or after a checkpoint and `frame`, `tol`, and `arith` match
///   bit-for-bit, restores the latest valid checkpoint and replays only the
///   suffix.
/// - **Guard fallback:** any failed guard (changed `frame`, crossed extent-ratio
///   threshold `{100, 1000, 10000}`, changed `arith` or `tol`, or a change
///   before the earliest checkpoint) drops stale cache buffers before falling
///   back cleanly to a full rebuild.
#[derive(Clone, Default)]
pub struct TinCache {
    last_seeds: Vec<Point>,
    last_frame: [f64; 4],
    last_tol: f64,
    last_arith: TinArithmetic,
    last_walk: usize,
    last_free_empty: bool,
    last_order: Option<Arc<TinOrder>>,
    ckpt_seeds: Vec<Point>,
    checkpoints: Vec<TinSnapshot>,
    stats: TinReuseStats,
}

#[inline]
fn frame_bit_eq(a: [f64; 4], b: [f64; 4]) -> bool {
    a[0].to_bits() == b[0].to_bits()
        && a[1].to_bits() == b[1].to_bits()
        && a[2].to_bits() == b[2].to_bits()
        && a[3].to_bits() == b[3].to_bits()
}

#[inline]
fn point_bit_eq(a: Point, b: Point) -> bool {
    a[0].to_bits() == b[0].to_bits() && a[1].to_bits() == b[1].to_bits()
}

fn prefix_bit_eq(a: &[Point], b: &[Point], len: usize) -> bool {
    a.len() >= len
        && b.len() >= len
        && a[..len]
            .iter()
            .zip(&b[..len])
            .all(|(&x, &y)| point_bit_eq(x, y))
}

struct TopologyRef<'a> {
    pts: &'a [Point],
    tris: &'a [([u32; 3], [i32; 3])],
    walk: usize,
    offset: Point,
}

impl FastTin {
    /// Restore a flushed, free-list-empty TIN topology.
    ///
    /// Because [`Self::locate_exact`] has no spatial-grid hint state,
    /// `self.comb` starts inactive, `self.free` starts empty (matching the
    /// capture precondition), `Tri::new` clears circumcircle caches to lazy
    /// recomputation, and `stack`/`edges`/`right_tri`/`left_tri` are fresh
    /// per-insertion scratch buffers, every subsequent `insert_v7` executes the
    /// exact same operations as an uninterrupted build from seed 0.
    fn from_topology(
        src: TopologyRef<'_>,
        tol: f64,
        arith: TinArithmetic,
        expected_seeds: usize,
    ) -> Self {
        let cap = (2 * expected_seeds + 16).max(src.tris.len() + 16);
        let pts_cap = (expected_seeds + SUPER).max(src.pts.len());
        let mut pts = Vec::with_capacity(pts_cap);
        pts.extend_from_slice(src.pts);
        let mut tris = Vec::with_capacity(cap);
        tris.extend(src.tris.iter().map(|&(p, at)| Tri::new(p, at)));
        let mut right_tri = Vec::with_capacity(pts_cap);
        right_tri.resize(pts.len(), -1);
        let mut left_tri = Vec::with_capacity(pts_cap);
        left_tri.resize(pts.len(), -1);
        Self {
            arith,
            offset: src.offset,
            pts,
            tris,
            free: Vec::with_capacity(64),
            walk: src.walk,
            tol,
            stack: Vec::with_capacity(64),
            edges: Vec::with_capacity(64),
            right_tri,
            left_tri,
            comb: CombState::default(),
        }
    }

    fn snapshot(&mut self, frame: [f64; 4], seed_count: usize) -> Option<TinSnapshot> {
        self.flush_comb();
        // `self.free.is_empty()` certifies that no triangle slot carries
        // `FLAG_DELETED` and the free list matches `Vec::new()` on restore.
        if !self.free.is_empty() {
            return None;
        }
        Some(TinSnapshot {
            arith: self.arith,
            frame,
            offset: self.offset,
            tol: self.tol,
            walk: self.walk,
            seed_count,
            pts: self.pts.clone(),
            tris: self.tris.iter().map(|t| (t.p, t.at)).collect(),
        })
    }
}

impl TinCache {
    /// Empty cache (no saved TIN or checkpoints yet).
    pub fn new() -> Self {
        Self::default()
    }

    /// Reuse and fallback counters accumulated by this cache.
    pub fn stats(&self) -> TinReuseStats {
        self.stats
    }

    /// Build or reuse HEC's [`TinOrder`] for `(seeds, perimeter, tol, arith)`.
    ///
    /// Every reuse path is strictly guarded and produces a bit-identical
    /// `TinOrder` to [`hec_order_with`]; any failed guard releases stale cache
    /// buffers before falling back cleanly to a full rebuild.
    pub fn build_or_reuse(
        &mut self,
        seeds: &[Point],
        perimeter: &[Point],
        tol: f64,
        arith: TinArithmetic,
    ) -> Result<Arc<TinOrder>, MeshTinError> {
        let t_prof = crate::pipeline::prof::enabled().then(std::time::Instant::now);
        let (e, off, sup) = compute_frame(seeds, perimeter, tol, arith);

        // 1. Exact full reuse (e.g. Ratio:a->b escalation with unchanged seeds and frame).
        if let Some(order) = &self.last_order
            && self.last_arith == arith
            && self.last_tol.to_bits() == tol.to_bits()
            && frame_bit_eq(self.last_frame, e)
            && point_bit_eq(order.offset, off)
            && self.last_seeds.len() == seeds.len()
            && prefix_bit_eq(&self.last_seeds, seeds, seeds.len())
        {
            self.stats.ratio_reuses += 1;
            if let Some(t) = t_prof {
                eprintln!(
                    "[prof] mesh_tin: {:.1} ms (reused: full)",
                    t.elapsed().as_secs_f64() * 1e3
                );
            }
            return Ok(Arc::clone(order));
        }

        // 2. Add-only continuation (e.g. MaxFaces:midpoints appended at the end).
        if let Some(order) = &self.last_order
            && self.last_free_empty
            && self.last_arith == arith
            && self.last_tol.to_bits() == tol.to_bits()
            && frame_bit_eq(self.last_frame, e)
            && point_bit_eq(order.offset, off)
            && seeds.len() > self.last_seeds.len()
            && prefix_bit_eq(&self.last_seeds, seeds, self.last_seeds.len())
        {
            let prefix_len = self.last_seeds.len();
            let mut tin = FastTin::from_topology(
                TopologyRef {
                    pts: &order.tin.pts,
                    tris: &order.tin.tris,
                    walk: self.last_walk,
                    offset: off,
                },
                tol,
                arith,
                seeds.len(),
            );
            for (i, &s) in seeds.iter().enumerate().skip(prefix_len) {
                tin.insert_v7(s, i)?;
            }
            tin.flush_comb();
            let walk = tin.walk;
            let free_empty = tin.free.is_empty();
            // All tail insertions succeeded; release the previous TinOrder
            // before allocating the new one so they do not overlap in RSS.
            self.last_order = None;
            self.last_seeds = Vec::new();
            let new_order = Arc::new(tin.into_hec_order()?);
            self.last_seeds = seeds.to_vec();
            self.last_walk = walk;
            self.last_free_empty = free_empty;
            self.last_order = Some(Arc::clone(&new_order));
            self.stats.add_only_continuations += 1;
            if let Some(t) = t_prof {
                eprintln!(
                    "[prof] mesh_tin: {:.1} ms (reused: add-only +{})",
                    t.elapsed().as_secs_f64() * 1e3,
                    seeds.len() - prefix_len
                );
            }
            return Ok(new_order);
        }

        // 3. Late-suffix checkpoint resume (seed removal after a saved checkpoint).
        if let Some(ckpt_idx) = self.checkpoints.iter().rposition(|c| {
            c.arith == arith
                && c.tol.to_bits() == tol.to_bits()
                && frame_bit_eq(c.frame, e)
                && point_bit_eq(c.offset, off)
                && c.seed_count > 0
                && c.seed_count <= seeds.len()
                && prefix_bit_eq(&self.ckpt_seeds, seeds, c.seed_count)
        }) {
            // Release stale `last_order` (which already missed steps 1 & 2)
            // before allocating the restored `FastTin`, while keeping
            // `checkpoints`/`ckpt_seeds` intact across any suffix failure.
            self.last_order = None;
            self.last_seeds = Vec::new();
            let ckpt = &self.checkpoints[ckpt_idx];
            let resume_at = ckpt.seed_count;
            let mut tin = FastTin::from_topology(
                TopologyRef {
                    pts: &ckpt.pts,
                    tris: &ckpt.tris,
                    walk: ckpt.walk,
                    offset: off,
                },
                tol,
                arith,
                seeds.len(),
            );
            for (i, &s) in seeds.iter().enumerate().skip(resume_at) {
                tin.insert_v7(s, i)?;
            }
            tin.flush_comb();
            let walk = tin.walk;
            let free_empty = tin.free.is_empty();
            let new_order = Arc::new(tin.into_hec_order()?);
            self.last_seeds = seeds.to_vec();
            self.last_frame = e;
            self.last_tol = tol;
            self.last_arith = arith;
            self.last_walk = walk;
            self.last_free_empty = free_empty;
            self.last_order = Some(Arc::clone(&new_order));
            self.stats.checkpoint_resumes += 1;
            if let Some(t) = t_prof {
                eprintln!(
                    "[prof] mesh_tin: {:.1} ms (reused: checkpoint {resume_at}/{})",
                    t.elapsed().as_secs_f64() * 1e3,
                    seeds.len()
                );
            }
            return Ok(new_order);
        }

        // 4. Full rebuild (first round or reuse guard failed).
        if self.last_order.is_some() || !self.checkpoints.is_empty() {
            self.stats.guard_fallbacks += 1;
        }
        // Release all stale cached state (previous order + old checkpoints)
        // before allocating the new `FastTin` and fresh checkpoints so guard
        // fallbacks do not double peak working set.
        self.last_order = None;
        self.last_seeds = Vec::new();
        self.checkpoints = Vec::new();
        self.ckpt_seeds = Vec::new();
        self.stats.full_builds += 1;
        let mut ckpt_targets = Vec::with_capacity(2);
        if seeds.len() >= 16 {
            let c1 = (seeds.len() * 3) / 4;
            let c2 = (seeds.len() * 9) / 10;
            if c1 > 0 && c1 < seeds.len() {
                ckpt_targets.push(c1);
            }
            if c2 > c1 && c2 < seeds.len() {
                ckpt_targets.push(c2);
            }
        }

        let mut tin = FastTin::new(e, off, sup, seeds.len(), tol, arith);
        let mut new_ckpts: Vec<TinSnapshot> = Vec::with_capacity(ckpt_targets.len());
        let mut next_ckpt = 0usize;
        for (i, &s) in seeds.iter().enumerate() {
            if let Err(err) = tin.insert_v7(s, i) {
                if !new_ckpts.is_empty() {
                    let max_n = new_ckpts.last().map_or(0, |c| c.seed_count);
                    self.ckpt_seeds = seeds[..max_n].to_vec();
                    self.checkpoints = new_ckpts;
                }
                return Err(err);
            }
            let inserted = i + 1;
            if next_ckpt < ckpt_targets.len() && inserted == ckpt_targets[next_ckpt] {
                if let Some(snap) = tin.snapshot(e, inserted) {
                    new_ckpts.push(snap);
                }
                next_ckpt += 1;
            }
        }
        tin.flush_comb();
        let walk = tin.walk;
        let free_empty = tin.free.is_empty();
        let new_order = Arc::new(tin.into_hec_order()?);
        self.last_seeds = seeds.to_vec();
        self.last_frame = e;
        self.last_tol = tol;
        self.last_arith = arith;
        self.last_walk = walk;
        self.last_free_empty = free_empty;
        self.last_order = Some(Arc::clone(&new_order));
        if !new_ckpts.is_empty() {
            let max_n = new_ckpts.last().map_or(0, |c| c.seed_count);
            self.ckpt_seeds = seeds[..max_n].to_vec();
            self.checkpoints = new_ckpts;
        } else {
            self.ckpt_seeds.clear();
            self.checkpoints.clear();
        }
        if let Some(t) = t_prof {
            eprintln!(
                "[prof] mesh_tin: {:.1} ms (full)",
                t.elapsed().as_secs_f64() * 1e3
            );
        }
        Ok(new_order)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    struct Rng(u64);

    impl Rng {
        fn new(seed: u64) -> Self {
            Self(seed)
        }
        fn next_u64(&mut self) -> u64 {
            let mut x = self.0;
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            self.0 = x;
            x
        }
        fn f01(&mut self) -> f64 {
            (self.next_u64() >> 11) as f64 / (1u64 << 53) as f64
        }
        fn range(&mut self, lo: f64, hi: f64) -> f64 {
            lo + (hi - lo) * self.f01()
        }
    }

    fn assert_orders_identical(label: &str, got: &TinOrder, exp: &TinOrder) {
        assert_eq!(
            (got.offset[0].to_bits(), got.offset[1].to_bits()),
            (exp.offset[0].to_bits(), exp.offset[1].to_bits()),
            "{label}: offset mismatch"
        );
        assert_eq!(got.init_rank, exp.init_rank, "{label}: init_rank mismatch");
        assert_eq!(got.fans, exp.fans, "{label}: fans mismatch");
        assert_eq!(got.tin.start, exp.tin.start, "{label}: tin.start mismatch");
        assert_eq!(got.tin.tris, exp.tin.tris, "{label}: tin.tris mismatch");
        assert_eq!(
            got.tin.pts.len(),
            exp.tin.pts.len(),
            "{label}: tin.pts len mismatch"
        );
        for (i, (a, b)) in got.tin.pts.iter().zip(&exp.tin.pts).enumerate() {
            assert_eq!(
                (a[0].to_bits(), a[1].to_bits()),
                (b[0].to_bits(), b[1].to_bits()),
                "{label}: tin.pts[{i}] mismatch"
            );
        }
    }

    fn assert_matches_reference(
        label: &str,
        seeds: &[Point],
        per: &[Point],
        tol: f64,
        arith: TinArithmetic,
    ) {
        let got = hec_order_with(seeds, per, tol, arith);
        let exp = reference::hec_order_with(seeds, per, tol, arith);
        match (got, exp) {
            (Ok(g), Ok(e)) => assert_orders_identical(label, &g, &e),
            (Err(ge), Err(ee)) => assert_eq!(ge, ee, "{label}: error mismatch"),
            (g, e) => panic!("{label}: result mismatch: got={g:?} exp={e:?}"),
        }
    }

    #[test]
    fn grid_fans_are_ccw_and_complete() {
        let mut seeds = Vec::new();
        for j in 0..6 {
            for i in 0..7 {
                seeds.push([
                    1000.0 + 10.0 * i as f64 + 5.0,
                    2000.0 - 10.0 * j as f64 - 5.0,
                ]);
            }
        }
        let per = [
            [1000.0, 1940.0],
            [1070.0, 1940.0],
            [1070.0, 2000.0],
            [1000.0, 2000.0],
        ];
        let o = hec_order(&seeds, &per, 0.01).expect("tin");
        // Every rank is used once.
        let mut r = o.init_rank.clone();
        r.sort_unstable();
        assert_eq!(r, (0..seeds.len() as u32).collect::<Vec<_>>());
        // An interior seed sees its 4 axis neighbours, counter-clockwise.
        let c = 2 * 7 + 3;
        let f = &o.fans[c];
        for q in [c - 1, c + 1, c - 7, c + 7] {
            assert!(f.contains(&(q as u32)), "{f:?}");
        }
        let ang = |q: u32| {
            let (a, b) = (seeds[c], seeds[q as usize]);
            (b[1] - a[1]).atan2(b[0] - a[0])
        };
        let a: Vec<f64> = f.iter().map(|&q| ang(q)).collect();
        let turns = (0..a.len())
            .filter(|&i| {
                let d = a[(i + 1) % a.len()] - a[i];
                d.rem_euclid(std::f64::consts::TAU) < std::f64::consts::PI
            })
            .count();
        assert_eq!(turns, a.len());
    }

    /// The one in-circle decision of BaldEagle g10 Upstream2D (translated TIN
    /// coordinates, an exactly cocircular lattice quad) that `Ras.exe`'s x87
    /// arithmetic decides differently from double precision. Flipping it alone
    /// turns the double-precision numbering into HEC-RAS 7.0.1's.
    #[test]
    fn x87_flips_a_cocircular_decision() {
        let f = f64::from_bits;
        let a = [f(4663610509446508800), f(4668177097373033312)];
        let b = [f(4663390607120953600), f(4668287048535810912)];
        let c = [f(4663610509446508800), f(4666088025280258912)];
        let q = [f(4663390607120953600), f(4665978074117481312)];
        assert_eq!(in_circle_fast_filter(a, b, c, q), None);
        assert!(in_circle_two_stage(TinArithmetic::Double, a, b, c, q).unwrap());
        assert!(!in_circle_two_stage(TinArithmetic::X87Extended, a, b, c, q).unwrap());
        assert!(in_circle_x87(a, b, c, q).is_ok_and(|hit| !hit));
    }

    #[test]
    fn host_arithmetic_threshold() {
        assert_eq!(RAS_EXE_IN_PROCESS_MAX_CELLS, 5500);
        assert_eq!(
            crate::legacy::TargetHost::RasExe.tin_arithmetic(5500),
            TinArithmetic::X87Extended
        );
        assert_eq!(
            crate::legacy::TargetHost::RasExe.tin_arithmetic(5501),
            TinArithmetic::Double
        );
        assert_eq!(
            crate::legacy::TargetHost::RasMapper.tin_arithmetic(5500),
            TinArithmetic::Double
        );
    }

    /// Regression test for the comb exponent guard (Codex review blocker on #100):
    /// at `s = 1e103`, `cy * n3 = 1e309` overflows `f64::MAX` in `in_circle_double`,
    /// yielding infinite circumcenter coordinates and `Ok(true)` on a regular top
    /// triangle (`[[0,s],[s,s],[0,2s]]`, `q = [s,0]`). Small exponents (`s = 1e-105`)
    /// similarly underflow cubic products. The comb must decline activation outside
    /// `[COMB_MIN_STEP, COMB_MAX_STEP]` and match the reference bit-for-bit across
    /// both extreme and in-window scales.
    #[test]
    fn comb_exponent_guard_excludes_overflow_and_underflow() {
        let s_ovf = 1e103_f64;
        let a = [0.0, s_ovf];
        let b = [s_ovf, s_ovf];
        let c = [0.0, 2.0 * s_ovf];
        let q = [s_ovf, 0.0];
        assert_eq!(
            in_circle_double(a, b, c, q),
            Ok(true),
            "expected Double overflow probe at s=1e103 to return Ok(true)"
        );
        assert_eq!(in_circle_fast_filter(a, b, c, q), None);
        assert_eq!(in_circle_double_filtered(a, b, c, q), Ok(true));

        let build_grid = |s: f64| {
            let (nx, ny) = (10usize, 8usize);
            let mut seeds = Vec::with_capacity(nx * ny);
            for j in 0..ny {
                for i in 0..nx {
                    seeds.push([(i as f64 + 0.5) * s, ((ny - 1 - j) as f64 + 0.5) * s]);
                }
            }
            let per = [
                [0.0, 0.0],
                [nx as f64 * s, 0.0],
                [nx as f64 * s, ny as f64 * s],
                [0.0, ny as f64 * s],
            ];
            let tol = s * 0.01;
            (seeds, per, tol)
        };

        // Out-of-window scales: comb must NOT activate (`ff_steps == 0`), and
        // full TIN output (or error) must match reference identically.
        for &s in &[1e103_f64, 1e60_f64, 1e-60_f64, 1e-105_f64] {
            let (seeds, per, tol) = build_grid(s);
            for arith in [TinArithmetic::Double, TinArithmetic::X87Extended] {
                let (e, off, sup) = compute_frame(&seeds, &per, tol, arith);
                let mut ft = FastTin::new(e, off, sup, seeds.len(), tol, arith);
                let mut fast_res = Ok(());
                for (i, &pt) in seeds.iter().enumerate() {
                    if let Err(err) = ft.insert_v7(pt, i) {
                        fast_res = Err(err);
                        break;
                    }
                }
                assert_eq!(
                    ft.comb.ff_steps, 0,
                    "comb must stay inactive outside exponent guard at s={s:e} ({arith:?})"
                );
                let got = fast_res.and_then(|()| ft.into_hec_order());
                let exp = reference::hec_order_with(&seeds, &per, tol, arith);
                match (got, exp) {
                    (Ok(g), Ok(e)) => {
                        assert_orders_identical(&format!("extreme_s={s:e}_{arith:?}"), &g, &e)
                    }
                    (Err(ge), Err(ee)) => assert_eq!(ge, ee),
                    (g, e) => panic!("s={s:e} ({arith:?}): got={g:?} exp={e:?}"),
                }
            }
        }

        // In-window scales: comb activates (`ff_steps > 0`) and matches reference.
        for &s in &[1e20_f64, 1e-20_f64] {
            let (seeds, per, tol) = build_grid(s);
            for arith in [TinArithmetic::Double, TinArithmetic::X87Extended] {
                let (e, off, sup) = compute_frame(&seeds, &per, tol, arith);
                let mut ft = FastTin::new(e, off, sup, seeds.len(), tol, arith);
                for (i, &pt) in seeds.iter().enumerate() {
                    ft.insert_v7(pt, i).expect("in-window insert");
                }
                assert!(
                    ft.comb.ff_steps > 0,
                    "expected comb to activate in-window at s={s:e} ({arith:?})"
                );
                let got = ft.into_hec_order().expect("extract");
                let exp = reference::hec_order_with(&seeds, &per, tol, arith).expect("ref");
                assert_orders_identical(&format!("in_window_s={s:e}_{arith:?}"), &got, &exp);
            }
        }
    }

    #[test]
    fn duplicate_seed_is_reported() {
        let seeds = [[0.0, 0.0], [10.0, 0.0], [0.0, 10.0], [10.0, 0.001]];
        let per = [[-5.0, -5.0], [15.0, -5.0], [15.0, 15.0], [-5.0, 15.0]];
        assert_eq!(
            hec_order(&seeds, &per, 0.01).unwrap_err(),
            MeshTinError::Duplicate { seed: 3 }
        );
        assert_matches_reference("dup_single", &seeds, &per, 0.01, TinArithmetic::Double);
        assert_matches_reference(
            "dup_single_x87",
            &seeds,
            &per,
            0.01,
            TinArithmetic::X87Extended,
        );
    }

    #[test]
    fn every_near_duplicate_is_collected() {
        // Seeds 3 and 5 repeat seeds 1 and 2 within the tolerance; seed 4 is
        // close only to seed 3, which was left out, so it stays.
        let seeds = [
            [0.0, 0.0],
            [10.0, 0.0],
            [0.0, 10.0],
            [10.0, 0.001],
            [10.0, 0.015],
            [0.001, 10.0],
        ];
        let per = [[-5.0, -5.0], [15.0, -5.0], [15.0, 15.0], [-5.0, 15.0]];
        for arith in [TinArithmetic::Double, TinArithmetic::X87Extended] {
            assert_eq!(hec_duplicates(&seeds, &per, 0.01, arith), Ok(vec![3, 5]));
            assert_eq!(
                hec_duplicates(&seeds, &per, 0.01, arith),
                reference::hec_duplicates(&seeds, &per, 0.01, arith)
            );
            assert_eq!(hec_duplicates(&seeds[..3], &per, 0.01, arith), Ok(vec![]));
        }
    }

    /// Direct predicate fuzzing of Stage-1 (`in_circle_fast_filter`) and
    /// Stage-2 (`in_circle_double_filtered`) against exact `in_circle_double`
    /// and `in_circle_x87` on adversarial triangles: large offsets, extreme
    /// exponents, slivers, cocircular points, and axis-collinear queries.
    #[test]
    fn predicate_filters_never_disagree_with_exact() {
        let mut rng = Rng::new(0x5eed_cafe_1234_5678);
        let check = |a: Point, b: Point, c: Point, q: Point| {
            let exact_d = in_circle_double(a, b, c, q);
            let filt_d = in_circle_double_filtered(a, b, c, q);
            assert_eq!(
                filt_d, exact_d,
                "stage2 mismatch a={a:?} b={b:?} c={c:?} q={q:?}"
            );

            if let Some(res) = in_circle_fast_filter(a, b, c, q) {
                assert_eq!(
                    exact_d,
                    Ok(res),
                    "stage1 vs double mismatch a={a:?} b={b:?} c={c:?} q={q:?}"
                );
                let exact_x =
                    in_circle_x87(a, b, c, q).map(|hit| hit && !axis_excluded(a, b, c, q));
                assert_eq!(
                    exact_x,
                    Ok(res),
                    "stage1 vs x87 mismatch a={a:?} b={b:?} c={c:?} q={q:?}"
                );
            }
        };

        // Axis-collinear queries beyond edge endpoints (exercises `axis_excluded`).
        for &(a, b, c, q) in &[
            ([0.0, 0.0], [10.0, 0.0], [5.0, 10.0], [12.0, 0.0]),
            ([0.0, 0.0], [10.0, 0.0], [5.0, 10.0], [-2.0, 0.0]),
            ([0.0, 0.0], [0.0, 10.0], [-10.0, 5.0], [0.0, 15.0]),
            ([0.0, 0.0], [0.0, 10.0], [-10.0, 5.0], [0.0, -5.0]),
            // Extreme exponents (subnormal query / mixed subnormal / near-overflow / overflow).
            ([0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [1e-160, -1e-160]),
            ([0.0, 0.0], [1e-120, 0.0], [0.0, 1e-120], [5e-121, 1e-160]),
            ([0.0, 0.0], [1e-130, 0.0], [0.0, 1e-130], [5e-131, 5e-131]),
            ([0.0, 0.0], [1e-100, 0.0], [0.0, 1e-100], [5e-101, 5e-101]),
            ([0.0, 0.0], [1e100, 0.0], [0.0, 1e100], [5e99, 5e99]),
            ([0.0, 1e103], [1e103, 1e103], [0.0, 2e103], [1e103, 0.0]),
            (
                [0.0, 1e-105],
                [1e-105, 1e-105],
                [0.0, 2e-105],
                [1e-105, 0.0],
            ),
            ([0.0, 0.0], [1e130, 0.0], [0.0, 1e130], [5e129, 5e129]),
            // Huge origin offset with unit triangle.
            (
                [1e14, 1e14],
                [1e14 + 1.0, 1e14],
                [1e14, 1e14 + 1.0],
                [1e14 + 0.5, 1e14 + 0.5],
            ),
            (
                [1e14, 1e14],
                [1e14 + 1.0, 1e14],
                [1e14, 1e14 + 1.0],
                [1e14 + 1.0, 1e14 + 1.0],
            ),
        ] {
            check(a, b, c, q);
        }

        // Randomized mix: general, near-cocircular, slivers, large offsets.
        for case in 0..8_000 {
            let scale: f64 = match case % 5 {
                0 => 1.0,
                1 => 1e-6,
                2 => 1e5,
                3 => 0.1,
                _ => 100.0,
            };
            let off = match case % 4 {
                0 => 0.0,
                1 => 2_000_000.0,
                2 => 1e11 * scale.min(1.0),
                _ => 100.0,
            };
            let cx = off + rng.range(-10.0, 10.0) * scale;
            let cy = off + rng.range(-10.0, 10.0) * scale;
            let r = rng.range(0.5, 5.0) * scale;
            let t0 = rng.range(0.0, std::f64::consts::TAU);
            let t1 = t0 + rng.range(0.001, 2.5);
            let t2 = t1 + rng.range(0.001, 2.5);
            let a = [cx + r * t0.cos(), cy + r * t0.sin()];
            let b = [cx + r * t1.cos(), cy + r * t1.sin()];
            let c = [cx + r * t2.cos(), cy + r * t2.sin()];
            let tq = rng.range(0.0, std::f64::consts::TAU);
            let rq = match case % 6 {
                0 => r * (1.0 + rng.range(-1e-13, 1e-13)),
                1 => r * (1.0 + rng.range(-1e-8, 1e-8)),
                2 => r * rng.range(0.1, 0.99),
                3 => r * rng.range(1.01, 5.0),
                4 => r,
                _ => r * (1.0 + rng.range(-1e-15, 1e-15)),
            };
            let q = [cx + rq * tq.cos(), cy + rq * tq.sin()];
            check(a, b, c, q);
        }
    }

    /// Differential test on regular grids (verifying `v7` frontier compression
    /// fires and matches reference bit-for-bit across aspect ratios, holes,
    /// large offsets, and both arithmetics) plus jittered grids.
    #[test]
    fn differential_grids_and_v7_frontier_compression() {
        let mut rng = Rng::new(0x1111_2222_3333_4444);
        for &(nx, ny, dx, dy, ox, oy, hole) in &[
            (25usize, 18usize, 10.0, 10.0, 0.0, 0.0, false),
            (30, 15, 20.0, 10.0, 2_000_000.0, 300_000.0, false),
            (24, 20, 10.0, 20.0, 500_000.0, 1_200_000.0, true),
            (28, 16, 0.1, 0.05, 10.0, 20.0, false), // Weise-like SI spacing
        ] {
            let mut seeds = Vec::new();
            for j in 0..ny {
                for i in 0..nx {
                    if hole && (8..13).contains(&i) && (6..11).contains(&j) {
                        continue;
                    }
                    // Also vary row widths (shrinking / growing) to exercise W -> W-1 / W+1.
                    if hole && j > 12 && i >= nx - (j - 12) * 2 {
                        continue;
                    }
                    seeds.push([
                        ox + (i as f64 + 0.5) * dx,
                        oy + ((ny - 1 - j) as f64 + 0.5) * dy,
                    ]);
                }
            }
            let per = [
                [ox, oy],
                [ox + nx as f64 * dx, oy],
                [ox + nx as f64 * dx, oy + ny as f64 * dy],
                [ox, oy + ny as f64 * dy],
            ];
            let tol = (dx.min(dy) * 0.01).min(0.1);
            for arith in [TinArithmetic::Double, TinArithmetic::X87Extended] {
                // Verify v7 actually compressed steps on this regular lattice.
                let (e, off, sup) = compute_frame(&seeds, &per, tol, arith);
                let mut ft = FastTin::new(e, off, sup, seeds.len(), tol, arith);
                for (i, &s) in seeds.iter().enumerate() {
                    ft.insert_v7(s, i).expect("v7 insert");
                }
                assert!(
                    ft.comb.ff_steps > 0,
                    "expected v7 fast-forward steps on {nx}x{ny} grid ({arith:?})"
                );
                let got = ft.into_hec_order().expect("extract");
                let exp = reference::hec_order_with(&seeds, &per, tol, arith).expect("ref");
                assert_orders_identical("regular_grid", &got, &exp);
            }

            // Perturbed grid (random jitter).
            let jittered: Vec<Point> = seeds
                .iter()
                .map(|&p| {
                    [
                        p[0] + rng.range(-0.2, 0.2) * dx,
                        p[1] + rng.range(-0.2, 0.2) * dy,
                    ]
                })
                .collect();
            for arith in [TinArithmetic::Double, TinArithmetic::X87Extended] {
                assert_matches_reference("jittered_grid", &jittered, &per, tol, arith);
            }
        }
    }

    /// Differential test on cocircular 4- and 5-point clusters (including the
    /// exact 5-point non-local counterexample from research and randomized
    /// multi-cluster layouts).
    #[test]
    fn differential_cocircular_4_and_5_point_clusters() {
        let per = [[0.0, 0.0], [1000.0, 0.0], [1000.0, 1000.0], [0.0, 1000.0]];

        // Exact 5-point cocircular configuration where 4-point local rules fail.
        #[allow(clippy::excessive_precision)]
        let five_pt = [
            [8.26211951829386635e2, 6.69972149276498726e2],
            [7.76873705652094486e2, 7.48517705808304981e2],
            [6.82090611859253841e2, 7.49784884527514123e2],
            [6.38005262080122179e2, 7.01546445060671317e2],
            [6.37027474453302602e2, 6.27365376789437960e2],
        ];
        for arith in [TinArithmetic::Double, TinArithmetic::X87Extended] {
            assert_matches_reference("five_pt_exact", &five_pt, &per, 0.01, arith);
        }

        // Exact integer-lattice circles on x^2 + y^2 = 25 (zero rounding error in
        // coordinates), verifying Stage-1 returns None (exact path) and full TIN
        // matches reference across 8- and 12-point permutations and offsets.
        let int_circle_12: [Point; 12] = [
            [50.0, 0.0],
            [40.0, 30.0],
            [30.0, 40.0],
            [0.0, 50.0],
            [-30.0, 40.0],
            [-40.0, 30.0],
            [-50.0, 0.0],
            [-40.0, -30.0],
            [-30.0, -40.0],
            [0.0, -50.0],
            [30.0, -40.0],
            [40.0, -30.0],
        ];
        assert_eq!(
            in_circle_fast_filter(
                int_circle_12[0],
                int_circle_12[3],
                int_circle_12[6],
                int_circle_12[1]
            ),
            None,
            "exact integer cocircular quad must fall through Stage-1 filter"
        );
        let perms: &[&[usize]] = &[
            // 8-point exact integer circles in CCW, reversed, and interleaved order.
            &[0, 1, 3, 4, 6, 7, 9, 10],
            &[10, 9, 7, 6, 4, 3, 1, 0],
            &[0, 6, 3, 9, 1, 7, 4, 10],
            // Full 12-point exact integer circle in CCW and scrambled order.
            &[0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11],
            &[0, 5, 10, 3, 8, 1, 6, 11, 4, 9, 2, 7],
        ];
        for &(ox, oy) in &[(500.0, 500.0), (2_000_000.0, 300_000.0)] {
            let cper = [
                [ox - 200.0, oy - 200.0],
                [ox + 200.0, oy - 200.0],
                [ox + 200.0, oy + 200.0],
                [ox - 200.0, oy + 200.0],
            ];
            for (pi, perm) in perms.iter().enumerate() {
                let pts: Vec<Point> = perm
                    .iter()
                    .map(|&idx| [ox + int_circle_12[idx][0], oy + int_circle_12[idx][1]])
                    .collect();
                for arith in [TinArithmetic::Double, TinArithmetic::X87Extended] {
                    assert_matches_reference(
                        &format!("int_circle_p{pi}_off{ox}_{arith:?}"),
                        &pts,
                        &cper,
                        0.01,
                        arith,
                    );
                }
            }
        }

        // Randomized 4-, 5-, and 6-point cocircular clusters embedded in a domain.
        let mut rng = Rng::new(0xc0c1_c0c2_c0c3_c0c4);
        for trial in 0..25 {
            let mut seeds = Vec::new();
            for gx in 0..4 {
                for gy in 0..4 {
                    let cx = 125.0 + 250.0 * gx as f64 + rng.range(-10.0, 10.0);
                    let cy = 125.0 + 250.0 * gy as f64 + rng.range(-10.0, 10.0);
                    let r = rng.range(30.0, 70.0);
                    let k_pts = 4 + ((trial + gx + gy) % 3); // 4, 5, or 6 cocircular points
                    let base = rng.range(0.0, std::f64::consts::TAU);
                    for k in 0..k_pts {
                        let ang = base + (k as f64) * std::f64::consts::TAU / (k_pts as f64);
                        // Perturb half the trials by +/- 1..3 ulps to straddle ties.
                        let rr = if trial % 2 == 0 {
                            r
                        } else {
                            let shift = (rng.next_u64() % 5) as i64 - 2;
                            f64::from_bits(r.to_bits().wrapping_add_signed(shift))
                        };
                        seeds.push([cx + rr * ang.cos(), cy + rr * ang.sin()]);
                    }
                }
            }
            for arith in [TinArithmetic::Double, TinArithmetic::X87Extended] {
                assert_matches_reference(
                    &format!("cocirc_trial_{trial}_{arith:?}"),
                    &seeds,
                    &per,
                    0.01,
                    arith,
                );
            }
        }
    }

    /// Differential test on near-collinear points, axis-aligned chains, and
    /// long dense segments (breakline-like strings crossing a background grid).
    #[test]
    fn differential_near_collinear_and_long_segments() {
        let mut rng = Rng::new(0xabcd_ef01_2345_6789);
        let per = [[0.0, 0.0], [2000.0, 0.0], [2000.0, 1000.0], [0.0, 1000.0]];

        // Near-collinear ribbons with micro-perturbations (1e-12..1e-5) + axis lines.
        let mut seeds = Vec::new();
        for i in 0..60 {
            let x = 50.0 + 30.0 * i as f64;
            let eps = match i % 4 {
                0 => 0.0,
                1 => 1e-12,
                2 => -1e-9,
                _ => rng.range(-1e-5, 1e-5),
            };
            seeds.push([x, 500.0 + eps]);
        }
        // Vertical axis-collinear string.
        for j in 0..30 {
            seeds.push([1000.0, 50.0 + 30.0 * j as f64]);
        }
        // Surrounding scatter so triangles aren't globally collinear.
        for _ in 0..80 {
            seeds.push([rng.range(20.0, 1980.0), rng.range(20.0, 980.0)]);
        }
        for arith in [TinArithmetic::Double, TinArithmetic::X87Extended] {
            assert_matches_reference("near_collinear", &seeds, &per, 0.01, arith);
        }

        // Long dense breakline segments crossing a coarse lattice (forces long
        // locate jumps through the hybrid grid locator and comb breaks/recaptures).
        let mut bl_seeds = Vec::new();
        for j in 0..20 {
            for i in 0..35 {
                bl_seeds.push([30.0 + 55.0 * i as f64, 960.0 - 48.0 * j as f64]);
            }
        }
        // Three long diagonal / bent segments appended after the lattice.
        for s in 0..120 {
            let t = s as f64 / 119.0;
            bl_seeds.push([40.0 + 1900.0 * t, 60.0 + 880.0 * t]);
        }
        for s in 0..90 {
            let t = s as f64 / 89.0;
            bl_seeds.push([1920.0 - 1860.0 * t, 120.0 + 760.0 * t]);
        }
        for arith in [TinArithmetic::Double, TinArithmetic::X87Extended] {
            assert_matches_reference("long_segments", &bl_seeds, &per, 0.05, arith);
        }
    }

    /// Differential test covering extent-ratio thresholds on both sides of 100,
    /// 1,000, and 10,000, host arithmetic selection around 5,500,
    /// the minimum dx/dy ratio rule, the minimum-dimension rule, and small SI frames.
    #[test]
    fn differential_x87_frame_and_thresholds() {
        let mut rng = Rng::new(0x9876_5432_10fe_dcba);
        // Test seed counts straddling extent-ratio thresholds (99/100 and 999/1000).
        for &(n, per, tol) in &[
            (
                25usize,
                [[0.0, 0.0], [16.0, 0.0], [16.0, 0.8], [0.0, 0.8]],
                0.03,
            ),
            (
                99,
                [
                    [100.0, 200.0],
                    [200.0, 200.0],
                    [200.0, 202.0],
                    [100.0, 202.0],
                ],
                0.01,
            ),
            (
                100,
                [
                    [100.0, 200.0],
                    [200.0, 200.0],
                    [200.0, 202.0],
                    [100.0, 202.0],
                ],
                0.01,
            ),
            (
                999,
                [[0.0, 0.0], [500.0, 0.0], [500.0, 500.0], [0.0, 500.0]],
                0.05,
            ),
            (
                1000,
                [[0.0, 0.0], [500.0, 0.0], [500.0, 500.0], [0.0, 500.0]],
                0.05,
            ),
            // Tiny extent exercising the minimum-dimension rule (`tol * 10`).
            (
                20,
                [
                    [1000.0, 2000.0],
                    [1000.05, 2000.0],
                    [1000.05, 2000.05],
                    [1000.0, 2000.05],
                ],
                0.005,
            ),
        ] {
            let x0 = per[0][0];
            let x1 = per[1][0];
            let y0 = per[0][1];
            let y1 = per[2][1];
            let mut seeds = Vec::with_capacity(n);
            for _ in 0..n {
                seeds.push([
                    rng.range(x0 + 0.05 * (x1 - x0), x1 - 0.05 * (x1 - x0)),
                    rng.range(y0 + 0.05 * (y1 - y0), y1 - 0.05 * (y1 - y0)),
                ]);
            }
            for arith in [TinArithmetic::Double, TinArithmetic::X87Extended] {
                assert_matches_reference(
                    &format!("frame_n{n}_{arith:?}"),
                    &seeds,
                    &per,
                    tol,
                    arith,
                );
            }
        }

        // End-to-end host-selection threshold (5500 -> X87Extended, 5501 -> Double)
        // and extent-ratio 10,000 threshold (9999 -> ratio 1.1, 10000 -> no scaling).
        let build_rect = |nx: usize, ny: usize, target: usize| {
            let mut s = Vec::with_capacity(target);
            'outer: for j in 0..ny {
                for i in 0..nx {
                    if s.len() == target {
                        break 'outer;
                    }
                    s.push([10.0 + 10.0 * i as f64, (ny - j) as f64 * 10.0]);
                }
            }
            let per = [
                [0.0, 0.0],
                [(nx as f64 + 1.0) * 10.0, 0.0],
                [(nx as f64 + 1.0) * 10.0, (ny as f64 + 1.0) * 10.0],
                [0.0, (ny as f64 + 1.0) * 10.0],
            ];
            (s, per)
        };
        for &(n, expected_arith) in &[
            (5500usize, TinArithmetic::X87Extended),
            (5501, TinArithmetic::Double),
            (9999, TinArithmetic::Double),
            (10_000, TinArithmetic::Double),
        ] {
            let arith = crate::legacy::TargetHost::RasExe.tin_arithmetic(n);
            assert_eq!(arith, expected_arith);
            let side = (n as f64).sqrt().ceil() as usize;
            let (seeds, per) = build_rect(side, side, n);
            assert_matches_reference(
                &format!("threshold_n{n}_{arith:?}"),
                &seeds,
                &per,
                0.05,
                arith,
            );
        }
        // Verify extent-ratio 9999 vs 10000 actually changes the frame in both modes.
        let sb = [10.0, 10.0, 990.0, 990.0];
        let pb = [0.0, 0.0, 1000.0, 1000.0];
        assert_ne!(
            frame::<f64>(sb, pb, 9999, 0.05),
            frame::<f64>(sb, pb, 10_000, 0.05)
        );
        assert_ne!(
            frame::<Ext>(sb, pb, 9999, 0.05),
            frame::<Ext>(sb, pb, 10_000, 0.05)
        );
    }

    /// Fixture differential test: compares the fast `hec_order_with` path
    /// bit-for-bit against [`reference::hec_order_with`] on every reference
    /// fixture in `FAST_MESH_REFERENCE_DIR` (if set), plus an embedded
    /// nine-sided repair-like layout so CI always exercises a multi-feature
    /// differential check.
    #[test]
    fn fixture_differential_matches_reference() {
        // Unconditional embedded fixture-scale check (runs in CI without external data).
        let mut emb = vec![[50.0, 50.0]];
        for k in 0..9 {
            let a = std::f64::consts::TAU * k as f64 / 9.0;
            emb.push([50.0 + 10.0 * a.cos(), 50.0 + 10.0 * a.sin()]);
        }
        for i in 0..16 {
            for j in 0..16 {
                let p = [3.0 + 6.0 * i as f64, 97.0 - 6.0 * j as f64];
                if (p[0] - 50.0).hypot(p[1] - 50.0) > 16.0 {
                    emb.push(p);
                }
            }
        }
        let emb_per = [[0.0, 0.0], [100.0, 0.0], [100.0, 100.0], [0.0, 100.0]];
        for arith in [TinArithmetic::Double, TinArithmetic::X87Extended] {
            assert_matches_reference("embedded_fixture", &emb, &emb_per, 0.01, arith);
        }

        let Ok(dir) = std::env::var("FAST_MESH_REFERENCE_DIR") else {
            eprintln!("skipped external fixtures: FAST_MESH_REFERENCE_DIR not set");
            return;
        };
        let mut paths = Vec::new();
        fn walk(d: &std::path::Path, out: &mut Vec<std::path::PathBuf>) {
            let Ok(rd) = std::fs::read_dir(d) else {
                return;
            };
            for e in rd.filter_map(Result::ok) {
                let p = e.path();
                if p.is_dir() {
                    walk(&p, out);
                } else if p.extension().is_some_and(|x| x == "json") {
                    out.push(p);
                }
            }
        }
        walk(std::path::Path::new(&dir), &mut paths);
        paths.sort();
        let mut checked = 0usize;
        let mut x87_checked = 0usize;
        let mut double_checked = 0usize;
        for path in paths {
            let text = std::fs::read_to_string(&path).unwrap();
            let fx = crate::fixture::ReferenceFixture::from_json(&text)
                .unwrap_or_else(|e| panic!("{}: {e}", path.display()));
            let Some(inputs) = fx.inputs.as_ref() else {
                continue;
            };
            if inputs.seed_points.len() < 3 || inputs.perimeter.len() < 3 {
                continue;
            }
            let si = fx
                .provenance
                .units_system
                .to_ascii_uppercase()
                .contains("SI");
            let mut ring: Vec<Point> = Vec::with_capacity(inputs.perimeter.len());
            for &p in &inputs.perimeter {
                if ring.last() != Some(&p) {
                    ring.push(p);
                }
            }
            while ring.len() > 1 && ring.first() == ring.last() {
                ring.pop();
            }
            if crate::geom::signed_area(&ring) < 0.0 {
                ring.reverse();
            }
            let b = ring.iter().fold(
                [f64::INFINITY, f64::INFINITY, -f64::INFINITY, -f64::INFINITY],
                |b, p| {
                    [
                        b[0].min(p[0]),
                        b[1].min(p[1]),
                        b[2].max(p[0]),
                        b[3].max(p[1]),
                    ]
                },
            );
            let per_diag = (b[2] - b[0]).hypot(b[3] - b[1]);
            let tol = (if si { 0.03 } else { 0.1_f64 }).min(per_diag * 1e-4);
            let arith = crate::legacy::TargetHost::RasExe.tin_arithmetic(inputs.seed_points.len());
            let label = format!("fixture:{}({arith:?})", path.display());
            assert_matches_reference(&label, &inputs.seed_points, &ring, tol, arith);
            if arith == TinArithmetic::X87Extended {
                x87_checked += 1;
                assert_matches_reference(
                    &format!("fixture:{}(Double)", path.display()),
                    &inputs.seed_points,
                    &ring,
                    tol,
                    TinArithmetic::Double,
                );
            } else {
                double_checked += 1;
            }
            checked += 1;
        }
        eprintln!(
            "mesh_tin fixture differential checked: {checked} (x87={x87_checked}, double={double_checked})"
        );
        assert!(
            checked > 0,
            "FAST_MESH_REFERENCE_DIR={dir} had no fixtures with inputs"
        );
        if let Ok(expected_str) = std::env::var("FAST_MESH_REFERENCE_EXPECTED") {
            let expected: usize = expected_str
                .parse()
                .expect("FAST_MESH_REFERENCE_EXPECTED must be an integer");
            assert_eq!(
                checked, expected,
                "FAST_MESH_REFERENCE_DIR={dir} fixture count mismatch"
            );
        }
    }

    /// Pure-TIN microbenchmark + exact bit-equality check on corpus areas
    /// (including Cummins 1.5M, LBSG_504, BaldEagle g01, Muncie g02, Weise g08).
    /// Run in release mode with `-- --ignored --nocapture`.
    #[test]
    #[ignore]
    fn bench_fast_vs_reference_tin() {
        let cases: &[(&str, &str, &str, bool)] = &[
            ("weise_g08", r"<corpus>\hec_weise_g08.g08", "2DArea", true),
            (
                "muncie_g02",
                r"<corpus>\hec_muncie_g02.g02",
                "2D Interior Area",
                false,
            ),
            ("be_g01", r"<corpus>\hec_be_g01.g01", "BaldEagleCr", false),
            ("sg504", r"<corpus>\sg504_g05.g05", "1207020504", false),
            ("cummins_1m", r"<corpus>\Cummins2D.g01", "Cummins2D", false),
        ];
        for &(name, path, area_name, si) in cases {
            if !std::path::Path::new(path).exists() {
                eprintln!("[bench] skip {name}: {path} missing");
                continue;
            }
            let bytes = std::fs::read(path).expect("read gtext");
            let text = crate::pipeline::text::decode(&bytes);
            let parsed = crate::gtext::parse(&text).expect("parse gtext");
            let area = parsed.area(area_name).expect("area");
            let mut ring: Vec<Point> = Vec::with_capacity(area.perimeter.len());
            for &p in &area.perimeter {
                if ring.last() != Some(&p) {
                    ring.push(p);
                }
            }
            while ring.len() > 1 && ring.first() == ring.last() {
                ring.pop();
            }
            if crate::geom::signed_area(&ring) < 0.0 {
                ring.reverse();
            }
            let b = ring.iter().fold(
                [f64::INFINITY, f64::INFINITY, -f64::INFINITY, -f64::INFINITY],
                |b, p| {
                    [
                        b[0].min(p[0]),
                        b[1].min(p[1]),
                        b[2].max(p[0]),
                        b[3].max(p[1]),
                    ]
                },
            );
            let per_diag = (b[2] - b[0]).hypot(b[3] - b[1]);
            let tol = (if si { 0.03 } else { 0.1_f64 }).min(per_diag * 1e-4);
            let arith = crate::legacy::TargetHost::RasExe.tin_arithmetic(area.seeds.len());

            let mut ref_ms = Vec::new();
            let mut fast_ms = Vec::new();
            for rep in 0..3 {
                let (o_ref, o_fast) = if rep % 2 == 0 {
                    let t0 = std::time::Instant::now();
                    let r = reference::hec_order_with(&area.seeds, &ring, tol, arith).expect("ref");
                    ref_ms.push(t0.elapsed().as_secs_f64() * 1e3);
                    let t1 = std::time::Instant::now();
                    let f = hec_order_with(&area.seeds, &ring, tol, arith).expect("fast");
                    fast_ms.push(t1.elapsed().as_secs_f64() * 1e3);
                    (r, f)
                } else {
                    let t1 = std::time::Instant::now();
                    let f = hec_order_with(&area.seeds, &ring, tol, arith).expect("fast");
                    fast_ms.push(t1.elapsed().as_secs_f64() * 1e3);
                    let t0 = std::time::Instant::now();
                    let r = reference::hec_order_with(&area.seeds, &ring, tol, arith).expect("ref");
                    ref_ms.push(t0.elapsed().as_secs_f64() * 1e3);
                    (r, f)
                };
                if rep == 0 {
                    assert_orders_identical(name, &o_fast, &o_ref);
                }
            }
            ref_ms.sort_by(f64::total_cmp);
            fast_ms.sort_by(f64::total_cmp);
            let mr = ref_ms[1];
            let mf = fast_ms[1];
            eprintln!(
                "[bench] {name:12} n={:7} arith={arith:?}: ref={mr:8.1} ms  fast={mf:8.1} ms  speedup={:.2}x  (ref={ref_ms:.1?} fast={fast_ms:.1?})",
                area.seeds.len(),
                mr / mf,
            );
        }
    }

    #[test]
    fn tin_cache_ratio_bump_full_reuse() {
        let mut seeds = Vec::new();
        for j in 0..10 {
            for i in 0..10 {
                seeds.push([10.0 * i as f64 + 5.0, 100.0 - 10.0 * j as f64 - 5.0]);
            }
        }
        let per = [[0.0, 0.0], [100.0, 0.0], [100.0, 100.0], [0.0, 100.0]];
        let mut cache = TinCache::new();
        let o1 = cache
            .build_or_reuse(&seeds, &per, 0.01, TinArithmetic::Double)
            .unwrap();
        let o2 = cache
            .build_or_reuse(&seeds, &per, 0.01, TinArithmetic::Double)
            .unwrap();
        assert!(Arc::ptr_eq(&o1, &o2));
        assert_eq!(cache.stats().full_builds, 1);
        assert_eq!(cache.stats().ratio_reuses, 1);
        let ref_o = hec_order_with(&seeds, &per, 0.01, TinArithmetic::Double).unwrap();
        assert_orders_identical("ratio_reuse", &o2, &ref_o);
    }

    #[test]
    fn tin_cache_add_only_continuation() {
        let mut seeds = Vec::new();
        for j in 0..12 {
            for i in 0..12 {
                seeds.push([10.0 * i as f64 + 5.0, 120.0 - 10.0 * j as f64 - 5.0]);
            }
        }
        let per = [[0.0, 0.0], [120.0, 0.0], [120.0, 120.0], [0.0, 120.0]];
        let extra = [
            [22.3, 47.1],
            [51.7, 63.4],
            [88.2, 31.9],
            [40.0, 80.0],
            [73.5, 92.5],
        ];
        for arith in [TinArithmetic::Double, TinArithmetic::X87Extended] {
            let mut cache = TinCache::new();
            let o1 = cache.build_or_reuse(&seeds, &per, 0.01, arith).unwrap();
            let ref1 = hec_order_with(&seeds, &per, 0.01, arith).unwrap();
            assert_orders_identical("add_only_prefix", &o1, &ref1);

            let mut extended = seeds.clone();
            extended.extend_from_slice(&extra);
            let o2 = cache.build_or_reuse(&extended, &per, 0.01, arith).unwrap();
            let ref2 = hec_order_with(&extended, &per, 0.01, arith).unwrap();
            assert_orders_identical("add_only_extended", &o2, &ref2);
            assert_eq!(cache.stats().full_builds, 1);
            assert_eq!(cache.stats().add_only_continuations, 1);
            assert_eq!(cache.stats().guard_fallbacks, 0);
        }
    }

    #[test]
    fn tin_cache_checkpoint_resume_seed_removal() {
        let mut seeds = Vec::new();
        for j in 0..14 {
            for i in 0..15 {
                seeds.push([10.0 * i as f64 + 5.0, 140.0 - 10.0 * j as f64 - 5.0]);
            }
        }
        let per = [[0.0, 0.0], [150.0, 0.0], [150.0, 140.0], [0.0, 140.0]];
        // 210 seeds -> checkpoints at 157 (75%) and 189 (90%).
        for arith in [TinArithmetic::Double, TinArithmetic::X87Extended] {
            let mut cache = TinCache::new();
            let _ = cache.build_or_reuse(&seeds, &per, 0.01, arith).unwrap();

            // Remove at index 195 (> 90% checkpoint).
            let mut s1 = seeds.clone();
            s1.remove(195);
            let o1 = cache.build_or_reuse(&s1, &per, 0.01, arith).unwrap();
            let ref1 = hec_order_with(&s1, &per, 0.01, arith).unwrap();
            assert_orders_identical("ckpt_90", &o1, &ref1);
            assert_eq!(cache.stats().checkpoint_resumes, 1);

            // Remove at index 165 (between 75% and 90% checkpoints).
            let mut s2 = seeds.clone();
            s2.remove(165);
            let o2 = cache.build_or_reuse(&s2, &per, 0.01, arith).unwrap();
            let ref2 = hec_order_with(&s2, &per, 0.01, arith).unwrap();
            assert_orders_identical("ckpt_75", &o2, &ref2);
            assert_eq!(cache.stats().checkpoint_resumes, 2);
            assert_eq!(cache.stats().full_builds, 1);
            assert_eq!(cache.stats().guard_fallbacks, 0);
        }
    }

    #[test]
    fn tin_cache_guard_failures_fall_back_to_full_rebuild() {
        let mut seeds = Vec::new();
        for j in 0..10 {
            for i in 0..10 {
                if seeds.len() < 98 {
                    seeds.push([10.0 * i as f64 + 5.0, 100.0 - 10.0 * j as f64 - 5.0]);
                }
            }
        }
        let per = [[0.0, 0.0], [100.0, 0.0], [100.0, 100.0], [0.0, 100.0]];
        let mut cache = TinCache::new();
        let _ = cache
            .build_or_reuse(&seeds, &per, 0.01, TinArithmetic::Double)
            .unwrap();
        assert_eq!(cache.stats().full_builds, 1);

        // 1. Crossing extent-ratio threshold (98 -> 101 changes frame).
        let mut crossed = seeds.clone();
        crossed.extend_from_slice(&[[82.0, 5.0], [92.0, 5.0], [50.3, 50.7]]);
        let o = cache
            .build_or_reuse(&crossed, &per, 0.01, TinArithmetic::Double)
            .unwrap();
        let r = hec_order_with(&crossed, &per, 0.01, TinArithmetic::Double).unwrap();
        assert_orders_identical("guard_ratio_mbr", &o, &r);
        assert_eq!(cache.stats().guard_fallbacks, 1);
        assert_eq!(cache.stats().full_builds, 2);

        // 2. Removing an early seed (before 75% checkpoint).
        let mut early_rem = crossed.clone();
        early_rem.remove(5);
        let o = cache
            .build_or_reuse(&early_rem, &per, 0.01, TinArithmetic::Double)
            .unwrap();
        let r = hec_order_with(&early_rem, &per, 0.01, TinArithmetic::Double).unwrap();
        assert_orders_identical("guard_early_rem", &o, &r);
        assert_eq!(cache.stats().guard_fallbacks, 2);
        assert_eq!(cache.stats().full_builds, 3);

        // 3. Changing tolerance.
        let o = cache
            .build_or_reuse(&early_rem, &per, 0.02, TinArithmetic::Double)
            .unwrap();
        let r = hec_order_with(&early_rem, &per, 0.02, TinArithmetic::Double).unwrap();
        assert_orders_identical("guard_tol", &o, &r);
        assert_eq!(cache.stats().guard_fallbacks, 3);

        // 4. Changing arithmetic (Double -> X87Extended).
        let o = cache
            .build_or_reuse(&early_rem, &per, 0.02, TinArithmetic::X87Extended)
            .unwrap();
        let r = hec_order_with(&early_rem, &per, 0.02, TinArithmetic::X87Extended).unwrap();
        assert_orders_identical("guard_arith", &o, &r);
        assert_eq!(cache.stats().guard_fallbacks, 4);

        // 5. Changing perimeter extent (changes frame).
        let per2 = [[0.0, 0.0], [120.0, 0.0], [120.0, 100.0], [0.0, 100.0]];
        let o = cache
            .build_or_reuse(&early_rem, &per2, 0.02, TinArithmetic::X87Extended)
            .unwrap();
        let r = hec_order_with(&early_rem, &per2, 0.02, TinArithmetic::X87Extended).unwrap();
        assert_orders_identical("guard_perim", &o, &r);
        assert_eq!(cache.stats().guard_fallbacks, 5);
    }

    #[test]
    fn tin_cache_duplicate_preserves_checkpoints() {
        let mut seeds = Vec::new();
        for j in 0..10 {
            for i in 0..10 {
                seeds.push([10.0 * i as f64 + 5.0, 100.0 - 10.0 * j as f64 - 5.0]);
            }
        }
        let per = [[0.0, 0.0], [100.0, 0.0], [100.0, 100.0], [0.0, 100.0]];
        // Add a near-duplicate after the 90% checkpoint (index 95).
        let mut with_dup = seeds.clone();
        with_dup.insert(95, [seeds[10][0] + 0.001, seeds[10][1]]);
        let mut cache = TinCache::new();
        assert_eq!(
            cache
                .build_or_reuse(&with_dup, &per, 0.01, TinArithmetic::Double)
                .unwrap_err(),
            MeshTinError::Duplicate { seed: 95 }
        );
        // Removing index 95 resumes from the 90% checkpoint captured before the failure.
        let o = cache
            .build_or_reuse(&seeds, &per, 0.01, TinArithmetic::Double)
            .unwrap();
        let r = hec_order_with(&seeds, &per, 0.01, TinArithmetic::Double).unwrap();
        assert_orders_identical("dup_ckpt_resume", &o, &r);
        assert_eq!(cache.stats().checkpoint_resumes, 1);
    }

    #[test]
    #[ignore = "requires FAST_MESH_CUMMINS_GEOM pointing to a high-cell-count .g01 file"]
    fn tin_cache_cummins_guard_fallback_peak_rss() {
        let geom_path = std::env::var("FAST_MESH_CUMMINS_GEOM")
            .expect("set FAST_MESH_CUMMINS_GEOM to Cummins2D.g01");
        let text = std::fs::read_to_string(&geom_path).expect("read geom");
        let parsed = crate::gtext::parse(&text).expect("parse geom");
        let area = parsed.area("Cummins2D").unwrap_or(&parsed.areas[0]);
        let seeds = &area.seeds;
        let per = &area.perimeter;
        let mut cache = TinCache::new();
        let o1 = cache
            .build_or_reuse(seeds, per, 0.1, TinArithmetic::Double)
            .expect("round 1 full build");
        assert_eq!(o1.init_rank.len(), seeds.len());
        drop(o1);
        // Remove seed 0 (before the 75% checkpoint) to force a full-rebuild guard fallback.
        let mut seeds_r2 = Vec::with_capacity(seeds.len() - 1);
        seeds_r2.extend_from_slice(&seeds[1..]);
        let o2 = cache
            .build_or_reuse(&seeds_r2, per, 0.1, TinArithmetic::Double)
            .expect("round 2 guard fallback");
        assert_eq!(o2.init_rank.len(), seeds_r2.len());
        let st = cache.stats();
        assert_eq!(st.full_builds, 2);
        assert_eq!(st.guard_fallbacks, 1);
        println!(
            "[rss-probe] cached guard fallback: n1={} n2={} stats={st:?}",
            seeds.len(),
            seeds_r2.len()
        );
    }

    #[test]
    #[ignore = "requires FAST_MESH_CUMMINS_GEOM pointing to a high-cell-count .g01 file"]
    fn tin_nocache_cummins_two_round_peak_rss() {
        let geom_path = std::env::var("FAST_MESH_CUMMINS_GEOM")
            .expect("set FAST_MESH_CUMMINS_GEOM to Cummins2D.g01");
        let text = std::fs::read_to_string(&geom_path).expect("read geom");
        let parsed = crate::gtext::parse(&text).expect("parse geom");
        let area = parsed.area("Cummins2D").unwrap_or(&parsed.areas[0]);
        let seeds = &area.seeds;
        let per = &area.perimeter;
        let o1 = hec_order_with(seeds, per, 0.1, TinArithmetic::Double).expect("round 1");
        assert_eq!(o1.init_rank.len(), seeds.len());
        drop(o1);
        let mut seeds_r2 = Vec::with_capacity(seeds.len() - 1);
        seeds_r2.extend_from_slice(&seeds[1..]);
        let o2 = hec_order_with(&seeds_r2, per, 0.1, TinArithmetic::Double).expect("round 2");
        assert_eq!(o2.init_rank.len(), seeds_r2.len());
        println!(
            "[rss-probe] nocache two-round: n1={} n2={}",
            seeds.len(),
            seeds_r2.len()
        );
    }
}
