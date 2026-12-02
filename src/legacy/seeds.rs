//! Seed (computation point) generation for the legacy mesher, reproducing what
//! RAS Mapper's "Generate Computation Points" stores in `Storage Area 2D Points=`.
//!
//! HEC-RAS 7.0.1 does not generate seeds when it preprocesses geometry: it
//! rebuilds the mesh from the stored points. Stored points are therefore often
//! authored data (perimeters edited after generation, hand-placed points). The
//! rules below were measured on the areas whose stored points are generated;
//! see `docs/legacy-mesher.md` for the evidence and the open questions.
//!
//! Stages, in RAS Mapper's order (`RegenerateMeshPoints`):
//! 1. **Base lattice.** First point at the perimeter bounding box's
//!    `(min x + dx/2, max y - dy/2)` (or an explicit anchor); rows run top to
//!    bottom, columns left to right. A point is kept when it is inside the
//!    perimeter and farther than `0.25 max(dx, dy) - 0.0001` from it.
//! 2. **Refinement regions** (no corpus evidence): points inside the region are
//!    deleted and the region is filled the same way from its own extent and
//!    spacing. Perimeter spacing, near repeats and far spacing of regions are not
//!    modelled.
//! 3. **Breaklines**, in table order. Each part is resampled at equal arc
//!    steps `s = L / ceil(L / near)` into the points `D_k` (all on the line).
//!    Lattice and region points closer than `clear_rel x far` to the breakline
//!    are deleted. Seed pairs are placed at each chord midpoint
//!    `(D_k + D_k+1) / 2`, offset `+-near/2` along the chord's left normal (+
//!    first), for `near_repeats + 1` rows (rows beyond the first are
//!    unverified). If `far > near` a far row is added the same way from a
//!    resampling at `far` spacing, offset `+-far/2`. A candidate outside the
//!    perimeter, or within `dedupe_rel x near` of an earlier seed of the same
//!    line, is dropped.
//!
//! The seeds of each breakline pair straddle their chord symmetrically, so the
//! Voronoi face between a pair lies on the chord; [`BreaklineChords`] records the
//! pairs so the mesher can snap those faces onto `D` (see `enforce_breaklines`).

use super::predicates::inside;
use crate::geom::{self, Point};
use crate::settings::{LegacyMeshSettings, perimeter_buffer};
use std::fmt;

/// Which RAS Mapper seed rules to reproduce.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum SeedRules {
    /// RAS Mapper 7.0.1 `RegenerateMeshPoints` ([`super::seeds701`]).
    #[default]
    Ras701,
    /// v1 rules fitted to seeds stored by older RAS Mapper releases (the
    /// HEC-RAS 6.x example projects).
    V6Fit,
}

#[derive(Debug, Clone)]
pub struct SeedOptions {
    /// Rule set; `anchor` and the fields below apply to [`SeedRules::V6Fit`].
    pub rules: SeedRules,
    /// Lay the base lattice through this point instead of the bounding-box anchor.
    pub anchor: Option<Point>,
    /// Lattice points closer than this x far spacing to a breakline are removed.
    /// Measured bracket (0.8983, 0.9018) on Muncie and BaldEagleDamBrk.g08, where
    /// far spacing equals the base spacing; which of the two it scales with is
    /// not established.
    pub breakline_clear_rel: f64,
    /// A breakline candidate within this x near spacing of an earlier seed of the
    /// same line is dropped. Dropped at <= 0.451, kept at >= 0.507 (corpus).
    pub breakline_dedupe_rel: f64,
    /// A hexagonal perimeter lattice ([`SeedRules::Ras701`]): every odd row is
    /// shifted by half a cell in x. This is a fast-mesh option, not HEC-RAS
    /// 7.0.1 behavior. RAS Mapper 7.0.1 shows a "Generate as Hexagon" column
    /// for 2D areas, but it does not save it, resets it to false whenever a
    /// geometry is loaded, and its point generator never reads it, so 7.0.1
    /// always generates the rectangular lattice. Keep it off to match HEC-RAS.
    pub hexagon: bool,
    /// The same option for refinement-region lattices.
    pub hexagon_regions: bool,
    /// How points near lines and region boundaries are cleared
    /// ([`SeedRules::Ras701`]).
    pub clearing: Clearing,
}

/// How [`SeedRules::Ras701`] decides which existing points a line or region
/// boundary clears.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Clearing {
    /// RAS Mapper's construction: Clipper buffers (`super::clipper`, the
    /// bundled 6.2 build) triangulated as a clearing TIN
    /// (`super::clearing_tin`), with the `List.Sort` of the hosting process.
    RasMapper(super::clipper::NetSort),
    /// The v2-v4 analytic bands: square-joined buffers evaluated exactly, and
    /// the band on each side of a region ring.
    Analytic,
}

impl Default for Clearing {
    fn default() -> Self {
        Clearing::RasMapper(super::clipper::NetSort::Legacy)
    }
}

impl Default for SeedOptions {
    fn default() -> Self {
        Self {
            rules: SeedRules::Ras701,
            anchor: None,
            breakline_clear_rel: 0.9,
            breakline_dedupe_rel: 0.5,
            hexagon: false,
            hexagon_regions: false,
            clearing: Clearing::default(),
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SeedOrigin {
    Lattice {
        row: usize,
        col: usize,
    },
    Region {
        region: usize,
    },
    /// `row` 0 is the first near row; `far` marks the far row.
    Breakline {
        line: usize,
        part: usize,
        row: u32,
        far: bool,
        chord: usize,
        plus: bool,
    },
}

/// One resampled breakline part and the seed pairs straddling its chords.
#[derive(Debug, Clone, PartialEq)]
pub struct BreaklineChords {
    pub line: usize,
    pub part: usize,
    /// Resampled points `D_0..D_n` on the line.
    pub points: Vec<Point>,
    /// Arc length of each `D_k` along the part.
    pub arcs: Vec<f64>,
    /// The part's own vertices and their arc lengths.
    pub vertices: Vec<Point>,
    pub vertex_arcs: Vec<f64>,
    /// Seed indexes (into the seed list) of the near-row pair of each chord.
    pub pairs: Vec<(Option<usize>, Option<usize>)>,
}

impl BreaklineChords {
    /// Breakline vertices strictly between `D_k` and `D_k+1`, in that order.
    pub fn vertices_between(&self, k: usize) -> Vec<Point> {
        self.vertices_between_arcs(self.arcs[k], self.arcs[k + 1])
    }

    /// Breakline vertices with arc length strictly between `a0` and `a1`,
    /// ordered from `a0` to `a1` (either direction).
    pub fn vertices_between_arcs(&self, a0: f64, a1: f64) -> Vec<Point> {
        let (lo, hi) = (a0.min(a1), a0.max(a1));
        let eps = 1e-9 * (hi - lo).max(1.0);
        let mut v: Vec<Point> = self
            .vertices
            .iter()
            .zip(&self.vertex_arcs)
            .filter(|(_, a)| **a > lo + eps && **a < hi - eps)
            .map(|(p, _)| *p)
            .collect();
        if a1 < a0 {
            v.reverse();
        }
        v
    }

    /// Nearest point of the part's polyline to `p`, and its arc length.
    pub fn project(&self, p: Point) -> (Point, f64) {
        let mut best = (self.vertices[0], 0.0, f64::INFINITY);
        for (j, w) in self.vertices.windows(2).enumerate() {
            let (a, b) = (w[0], w[1]);
            let (abx, aby) = (b[0] - a[0], b[1] - a[1]);
            let l2 = abx * abx + aby * aby;
            let t = if l2 > 0.0 {
                (((p[0] - a[0]) * abx + (p[1] - a[1]) * aby) / l2).clamp(0.0, 1.0)
            } else {
                0.0
            };
            let q = [a[0] + t * abx, a[1] + t * aby];
            let d = geom::distance(p, q);
            if d < best.2 {
                best = (q, self.vertex_arcs[j] + t * l2.sqrt(), d);
            }
        }
        (best.0, best.1)
    }
}

#[derive(Debug, Clone, Default)]
pub struct SeedSet {
    pub points: Vec<Point>,
    pub origin: Vec<SeedOrigin>,
    pub breaklines: Vec<BreaklineChords>,
    pub stats: SeedStats,
}

#[derive(Debug, Clone, Default, PartialEq)]
pub struct SeedStats {
    pub lattice_points: usize,
    pub region_points: usize,
    pub cleared_by_breaklines: usize,
    pub breakline_candidates: usize,
    pub breakline_outside: usize,
    pub breakline_deduped: usize,
    pub breakline_seeds: usize,
    /// Wall time of the generation, in milliseconds.
    pub generation_ms: f64,
}

#[derive(Debug, Clone, PartialEq)]
pub enum SeedError {
    NonFinite {
        what: &'static str,
        index: usize,
    },
    DegeneratePerimeter,
    BadSpacing {
        what: &'static str,
        value: f64,
    },
    /// The lattice would exceed this many candidate points.
    TooManyPoints {
        count: f64,
    },
}

impl fmt::Display for SeedError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{self:?}")
    }
}

impl std::error::Error for SeedError {}

const MAX_CANDIDATES: f64 = 5.0e8;

fn dist_to_segment(p: Point, a: Point, b: Point) -> f64 {
    let (abx, aby) = (b[0] - a[0], b[1] - a[1]);
    let l2 = abx * abx + aby * aby;
    if l2 == 0.0 {
        return geom::distance(p, a);
    }
    let t = (((p[0] - a[0]) * abx + (p[1] - a[1]) * aby) / l2).clamp(0.0, 1.0);
    geom::distance(p, [a[0] + t * abx, a[1] + t * aby])
}

/// Distance from `p` to a closed ring.
fn dist_to_ring(p: Point, ring: &[Point]) -> f64 {
    let n = ring.len();
    (0..n)
        .map(|i| dist_to_segment(p, ring[i], ring[(i + 1) % n]))
        .fold(f64::INFINITY, f64::min)
}

fn dist_to_polyline(p: Point, line: &[Point]) -> f64 {
    line.windows(2)
        .map(|w| dist_to_segment(p, w[0], w[1]))
        .fold(f64::INFINITY, f64::min)
}

fn bbox(pts: &[Point]) -> [f64; 4] {
    let mut b = [f64::INFINITY, f64::INFINITY, -f64::INFINITY, -f64::INFINITY];
    for p in pts {
        b[0] = b[0].min(p[0]);
        b[1] = b[1].min(p[1]);
        b[2] = b[2].max(p[0]);
        b[3] = b[3].max(p[1]);
    }
    b
}

fn ring_of(perimeter: &[Point]) -> Vec<Point> {
    let mut ring: Vec<Point> = Vec::with_capacity(perimeter.len());
    for &p in perimeter {
        if ring.last() != Some(&p) {
            ring.push(p);
        }
    }
    while ring.len() > 1 && ring.first() == ring.last() {
        ring.pop();
    }
    ring
}

/// Regular lattice over `region` (its own extent), kept when inside `region`
/// and farther than the spacing buffer from it, and (when given) inside `outer`
/// and farther than `outer_buffer` from it.
fn lattice(
    region: &[Point],
    dx: f64,
    dy: f64,
    anchor: Option<Point>,
    outer: Option<(&[Point], f64)>,
) -> Result<Vec<(Point, usize, usize)>, SeedError> {
    let b = bbox(region);
    let (ax, ay) = match anchor {
        Some(a) => (a[0], a[1]),
        None => (b[0] + 0.5 * dx, b[3] - 0.5 * dy),
    };
    let (k0, k1) = (((b[0] - ax) / dx).ceil(), ((b[2] - ax) / dx).floor());
    let (m0, m1) = (((ay - b[3]) / dy).ceil(), ((ay - b[1]) / dy).floor());
    let count = (k1 - k0 + 1.0).max(0.0) * (m1 - m0 + 1.0).max(0.0);
    if !count.is_finite() || count > MAX_CANDIDATES {
        return Err(SeedError::TooManyPoints { count });
    }
    let buf = perimeter_buffer(dx, dy);
    let mut out = Vec::new();
    let (k0, k1, m0, m1) = (k0 as i64, k1 as i64, m0 as i64, m1 as i64);
    for m in m0..=m1 {
        let y = ay - dy * m as f64;
        for k in k0..=k1 {
            let p = [ax + dx * k as f64, y];
            if !inside(p, region) || dist_to_ring(p, region) <= buf {
                continue;
            }
            if let Some((o, ob)) = outer
                && (!inside(p, o) || dist_to_ring(p, o) <= ob)
            {
                continue;
            }
            out.push((p, (m - m0) as usize, (k - k0) as usize));
        }
    }
    Ok(out)
}

/// Resample a polyline at `n = ceil(L / spacing)` equal arc steps.
/// Returns the points, their arcs, the part's own vertex arcs, and the
/// zero-length-free vertices.
/// Resampled points, their arcs, the part's vertices and their arcs.
type Resampled = (Vec<Point>, Vec<f64>, Vec<Point>, Vec<f64>);

fn resample(line: &[Point], spacing: f64) -> Option<Resampled> {
    let mut v: Vec<Point> = Vec::with_capacity(line.len());
    for &p in line {
        if v.last() != Some(&p) {
            v.push(p);
        }
    }
    if v.len() < 2 {
        return None;
    }
    let mut cum = vec![0.0];
    for w in v.windows(2) {
        cum.push(cum[cum.len() - 1] + geom::distance(w[0], w[1]));
    }
    let total = cum[cum.len() - 1];
    if total.partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater)
        || spacing.partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater)
    {
        return None;
    }
    let n = ((total / spacing).ceil() as usize).max(1);
    let s = total / n as f64;
    let mut pts = Vec::with_capacity(n + 1);
    let mut arcs = Vec::with_capacity(n + 1);
    let mut j = 0;
    for k in 0..n {
        let a = k as f64 * s;
        while j + 2 < cum.len() && cum[j + 1] <= a {
            j += 1;
        }
        let t = (a - cum[j]) / (cum[j + 1] - cum[j]);
        pts.push([
            v[j][0] + t * (v[j + 1][0] - v[j][0]),
            v[j][1] + t * (v[j + 1][1] - v[j][1]),
        ]);
        arcs.push(a);
    }
    pts.push(v[v.len() - 1]);
    arcs.push(total);
    Some((pts, arcs, v, cum))
}

/// Generate seeds for one area from its perimeter and settings.
pub fn generate_seeds(
    perimeter: &[Point],
    settings: &LegacyMeshSettings,
    opts: &SeedOptions,
) -> Result<SeedSet, SeedError> {
    match opts.rules {
        SeedRules::Ras701 if opts.anchor.is_none() => super::seeds701::generate_with(
            perimeter,
            settings,
            opts.hexagon,
            opts.hexagon_regions,
            opts.clearing,
        ),
        _ => generate_seeds_v6fit(perimeter, settings, opts),
    }
}

/// The v1 rules, fitted to seeds stored by HEC-RAS 6.x example projects.
pub fn generate_seeds_v6fit(
    perimeter: &[Point],
    settings: &LegacyMeshSettings,
    opts: &SeedOptions,
) -> Result<SeedSet, SeedError> {
    let ring = ring_of(perimeter);
    if let Some(index) = ring
        .iter()
        .position(|p| !p[0].is_finite() || !p[1].is_finite())
    {
        return Err(SeedError::NonFinite {
            what: "perimeter",
            index,
        });
    }
    if ring.len() < 3 || geom::signed_area(&ring) == 0.0 {
        return Err(SeedError::DegeneratePerimeter);
    }
    let (dx, dy) = (settings.spacing_dx.value, settings.spacing_dy.value);
    for (what, v) in [("spacing_dx", dx), ("spacing_dy", dy)] {
        if !(v.is_finite() && v > 0.0) {
            return Err(SeedError::BadSpacing { what, value: v });
        }
    }
    let mut set = SeedSet::default();
    let mut pts: Vec<Point> = Vec::new();
    let mut origin: Vec<SeedOrigin> = Vec::new();
    for (p, row, col) in lattice(&ring, dx, dy, opts.anchor, None)? {
        pts.push(p);
        origin.push(SeedOrigin::Lattice { row, col });
    }
    set.stats.lattice_points = pts.len();

    let area_buf = perimeter_buffer(dx, dy);
    // v6fit rules: each part of a multi-part region is treated as its own region.
    for (ri, r) in settings.refinement_regions.iter().enumerate() {
        for region in r.rings() {
            if geom::signed_area(&region) == 0.0 {
                continue;
            }
            let keep: Vec<bool> = pts.iter().map(|&p| !inside(p, &region)).collect();
            let mut k = 0;
            pts.retain(|_| {
                k += 1;
                keep[k - 1]
            });
            let mut k = 0;
            origin.retain(|_| {
                k += 1;
                keep[k - 1]
            });
            for (p, _, _) in lattice(
                &region,
                r.spacing_dx,
                r.spacing_dy,
                None,
                Some((&ring, area_buf)),
            )? {
                pts.push(p);
                origin.push(SeedOrigin::Region { region: ri });
                set.stats.region_points += 1;
            }
        }
    }

    // Breakline candidates: computed against the original lines, emitted after
    // every line has cleared the lattice.
    let mut bl_pts: Vec<Point> = Vec::new();
    let mut bl_origin: Vec<SeedOrigin> = Vec::new();
    for (li, b) in settings.breaklines.iter().enumerate() {
        let (near, far) = (b.near_spacing.value, b.far_spacing.value);
        if !(near.is_finite() && near > 0.0) || !(far.is_finite() && far > 0.0) {
            return Err(SeedError::BadSpacing {
                what: "breakline spacing",
                value: near.min(far),
            });
        }
        for (pi, &(start, count)) in b.parts.iter().enumerate() {
            let Some(part) = b.points.get(start..start + count) else {
                continue;
            };
            if part.iter().any(|p| !p[0].is_finite() || !p[1].is_finite()) {
                return Err(SeedError::NonFinite {
                    what: "breakline",
                    index: li,
                });
            }
            let Some((d, arcs, verts, vertex_arcs)) = resample(part, near) else {
                continue;
            };
            // Clear lattice and region points near the line.
            let clear = opts.breakline_clear_rel * far;
            let lb = bbox(&verts);
            let keep: Vec<bool> = pts
                .iter()
                .map(|&p| {
                    p[0] < lb[0] - clear
                        || p[0] > lb[2] + clear
                        || p[1] < lb[1] - clear
                        || p[1] > lb[3] + clear
                        || dist_to_polyline(p, &verts) >= clear
                })
                .collect();
            set.stats.cleared_by_breaklines += keep.iter().filter(|k| !**k).count();
            let mut k = 0;
            pts.retain(|_| {
                k += 1;
                keep[k - 1]
            });
            let mut k = 0;
            origin.retain(|_| {
                k += 1;
                keep[k - 1]
            });

            let mut chords = BreaklineChords {
                line: li,
                part: pi,
                points: d.clone(),
                arcs,
                vertices: verts.clone(),
                vertex_arcs,
                pairs: vec![(None, None); d.len() - 1],
            };
            // Rows: (row, far, offset, chord points).
            let mut rows: Vec<(u32, bool, f64, Vec<Point>)> = Vec::new();
            for r in 0..=b.near_repeats.value {
                rows.push((r, false, near * (r as f64 + 0.5), d.clone()));
            }
            if far > near
                && let Some((df, ..)) = resample(part, far)
            {
                rows.push((0, true, 0.5 * far, df));
            }
            let line_start = bl_pts.len();
            let dedupe = opts.breakline_dedupe_rel * near;
            for (row, is_far, offset, dd) in rows {
                for k in 0..dd.len() - 1 {
                    let (a, c) = (dd[k], dd[k + 1]);
                    let len = geom::distance(a, c);
                    if len == 0.0 {
                        continue;
                    }
                    let m = [0.5 * (a[0] + c[0]), 0.5 * (a[1] + c[1])];
                    let nrm = [-(c[1] - a[1]) / len, (c[0] - a[0]) / len];
                    for plus in [true, false] {
                        let sg = if plus { 1.0 } else { -1.0 };
                        let q = [m[0] + sg * offset * nrm[0], m[1] + sg * offset * nrm[1]];
                        set.stats.breakline_candidates += 1;
                        if !inside(q, &ring) {
                            set.stats.breakline_outside += 1;
                            continue;
                        }
                        if bl_pts[line_start..]
                            .iter()
                            .any(|&o| geom::distance(o, q) < dedupe)
                        {
                            set.stats.breakline_deduped += 1;
                            continue;
                        }
                        if row == 0 && !is_far {
                            let slot = &mut chords.pairs[k];
                            let idx = Some(bl_pts.len());
                            if plus { slot.0 = idx } else { slot.1 = idx }
                        }
                        bl_pts.push(q);
                        bl_origin.push(SeedOrigin::Breakline {
                            line: li,
                            part: pi,
                            row,
                            far: is_far,
                            chord: k,
                            plus,
                        });
                    }
                }
            }
            set.breaklines.push(chords);
        }
    }
    set.stats.breakline_seeds = bl_pts.len();
    let base = pts.len();
    for c in &mut set.breaklines {
        for (p, m) in &mut c.pairs {
            *p = p.map(|i| i + base);
            *m = m.map(|i| i + base);
        }
    }
    pts.extend(bl_pts);
    origin.extend(bl_origin);
    set.points = pts;
    set.origin = origin;
    Ok(set)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::settings::{BreaklineSettings, Setting, Source};

    fn settings(dx: f64) -> LegacyMeshSettings {
        LegacyMeshSettings {
            area: "a".into(),
            spacing_dx: Setting {
                value: dx,
                source: Source::Text,
            },
            spacing_dy: Setting {
                value: dx,
                source: Source::Default,
            },
            shift_dx: None,
            shift_dy: None,
            min_face_length_ratio: Setting {
                value: 0.05,
                source: Source::Default,
            },
            breaklines: vec![],
            connection_lines: vec![],
            refinement_regions: vec![],
            program_version: None,
        }
    }

    #[test]
    fn lattice_anchor_order_and_buffer() {
        let per = vec![[0.0, 0.0], [100.0, 0.0], [100.0, 50.0], [0.0, 50.0]];
        let s = generate_seeds(&per, &settings(10.0), &SeedOptions::default()).unwrap();
        // 10 x 5 lattice; every point is 5 ft from the edge > buffer 2.4999.
        assert_eq!(s.points.len(), 50);
        assert_eq!(s.points[0], [5.0, 45.0]);
        assert_eq!(s.points[1], [15.0, 45.0]);
        assert_eq!(s.points[10], [5.0, 35.0]);
        // Shrink the area so its edge passes 2 ft from a column: buffer drops it.
        let per = vec![[0.0, 0.0], [97.0, 0.0], [97.0, 50.0], [0.0, 50.0]];
        let s = generate_seeds(&per, &settings(10.0), &SeedOptions::default()).unwrap();
        assert!(s.points.iter().all(|p| p[0] < 90.0));
        // Explicit anchor shifts the phase.
        let o = SeedOptions {
            anchor: Some([0.0, 0.0]),
            ..Default::default()
        };
        let s = generate_seeds(&per, &settings(10.0), &o).unwrap();
        assert!(
            s.points
                .iter()
                .all(|p| p[0] % 10.0 == 0.0 && p[1] % 10.0 == 0.0)
        );
    }

    #[test]
    fn breakline_pairs_straddle_chords() {
        let v6 = SeedOptions {
            rules: SeedRules::V6Fit,
            ..Default::default()
        };
        let per = vec![[0.0, 0.0], [200.0, 0.0], [200.0, 100.0], [0.0, 100.0]];
        let mut st = settings(20.0);
        st.breaklines.push(BreaklineSettings {
            name: "b".into(),
            points: vec![[30.0, 50.0], [170.0, 50.0]],
            parts: vec![(0, 2)],
            near_spacing: Setting {
                value: 20.0,
                source: Source::Default,
            },
            far_spacing: Setting {
                value: 20.0,
                source: Source::Default,
            },
            near_repeats: Setting {
                value: 0,
                source: Source::Default,
            },
            protection_radius: Setting {
                value: false,
                source: Source::Default,
            },
        });
        let s = generate_seeds(&per, &st, &v6).unwrap();
        // 140 ft line, near 20: 7 chords, 14 seeds at y = 50 +- 10.
        assert_eq!(s.stats.breakline_seeds, 14);
        let c = &s.breaklines[0];
        assert_eq!(c.points.len(), 8);
        for (k, &(p, m)) in c.pairs.iter().enumerate() {
            let (p, m) = (s.points[p.unwrap()], s.points[m.unwrap()]);
            assert_eq!(p, [40.0 + 20.0 * k as f64, 60.0]);
            assert_eq!(m, [40.0 + 20.0 * k as f64, 40.0]);
        }
        // Lattice points within 0.9 x 20 = 18 ft of the line are gone.
        for (p, o) in s.points.iter().zip(&s.origin) {
            if matches!(o, SeedOrigin::Lattice { .. }) {
                assert!(dist_to_polyline(*p, &[[30.0, 50.0], [170.0, 50.0]]) >= 18.0);
            }
        }
        assert!(s.stats.cleared_by_breaklines > 0);
        // Far row when far > near.
        st.breaklines[0].far_spacing.value = 70.0;
        let s = generate_seeds(&per, &st, &v6).unwrap();
        let far: Vec<_> = s
            .points
            .iter()
            .zip(&s.origin)
            .filter(|(_, o)| matches!(o, SeedOrigin::Breakline { far: true, .. }))
            .collect();
        assert_eq!(far.len(), 4);
        assert!(far.iter().all(|(p, _)| (p[1] - 50.0).abs() == 35.0));
    }

    #[test]
    fn typed_errors() {
        let per = vec![[0.0, 0.0], [1.0, 0.0], [1.0, 1.0]];
        assert_eq!(
            generate_seeds(&per[..2], &settings(1.0), &SeedOptions::default()).unwrap_err(),
            SeedError::DegeneratePerimeter
        );
        assert!(matches!(
            generate_seeds(&per, &settings(0.0), &SeedOptions::default()),
            Err(SeedError::BadSpacing { .. })
        ));
        assert!(matches!(
            generate_seeds(&per, &settings(1e-9), &SeedOptions::default()),
            Err(SeedError::TooManyPoints { .. })
        ));
    }
}
