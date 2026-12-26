//! Independent topology and geometry validation for 7.x meshes.
//!
//! Structural consistency (index bounds, orientation, manifold edges) is
//! enforced when a [`MeshTopology`] is constructed. This module checks the
//! geometric and quality properties a valid planar subdivision must satisfy.

use crate::fxhash::FxHashMap;
use crate::geom::{self, Point};
use crate::legacy::run_quietly;
use crate::table_layout::{self, LayoutHints, LayoutTables};
use crate::topology::{MeshTopology, TopologyError};
use std::collections::HashMap;

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Severity {
    Info,
    Warning,
    Error,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Finding {
    pub severity: Severity,
    pub code: &'static str,
    pub message: String,
}

#[derive(Debug, Clone)]
pub struct ValidationOptions {
    /// HEC-RAS documents cells with up to eight sides.
    pub max_sides: usize,
    /// Relative tolerance for convexity and coincidence checks.
    pub rel_tol: f64,
    /// Maximum findings recorded per code (counts are still totaled).
    pub max_examples: usize,
}

impl Default for ValidationOptions {
    fn default() -> Self {
        Self {
            max_sides: 8,
            rel_tol: 1e-9,
            max_examples: 5,
        }
    }
}

#[derive(Debug, Clone, Default)]
pub struct Report {
    pub findings: Vec<Finding>,
    pub counts: HashMap<&'static str, (Severity, usize)>,
    pub metrics: Vec<(&'static str, f64)>,
    /// Error codes a profile accepts, each with its rule ([`Report::accept`]).
    pub accepted: Vec<(&'static str, &'static str)>,
}

impl Report {
    pub(crate) fn add(
        &mut self,
        opts: &ValidationOptions,
        severity: Severity,
        code: &'static str,
        message: String,
    ) {
        let e = self.counts.entry(code).or_insert((severity, 0));
        e.1 += 1;
        if e.1 <= opts.max_examples {
            self.findings.push(Finding {
                severity,
                code,
                message,
            });
        }
    }

    /// Append the findings of `later`, a report of checks that run after
    /// everything in `self`, as if its `add` calls had been made on `self`:
    /// counts add up, and the first `max_examples` findings per code are kept.
    fn merge(&mut self, opts: &ValidationOptions, later: Report) {
        let mut replayed: HashMap<&'static str, usize> = HashMap::new();
        for f in later.findings {
            *replayed.entry(f.code).or_insert(0) += 1;
            self.add(opts, f.severity, f.code, f.message);
        }
        let mut codes: Vec<_> = later.counts.into_iter().collect();
        codes.sort_by_key(|c| c.0);
        for (code, (severity, n)) in codes {
            let rest = n - replayed.get(code).copied().unwrap_or(0);
            self.counts.entry(code).or_insert((severity, 0)).1 += rest;
        }
        self.metrics.extend(later.metrics);
    }

    pub fn error_count(&self) -> usize {
        self.counts
            .values()
            .filter(|(s, _)| *s == Severity::Error)
            .map(|(_, n)| n)
            .sum()
    }

    pub fn count(&self, code: &str) -> usize {
        self.counts.get(code).map_or(0, |c| c.1)
    }

    /// Keep the errors of `code` as warnings because a profile's reference
    /// accepts them, recording `rule` (the reason). Returns how many there
    /// were; 0 when `code` has no errors.
    pub fn accept(&mut self, code: &'static str, rule: &'static str) -> usize {
        let Some(c) = self.counts.get_mut(code) else {
            return 0;
        };
        if c.0 != Severity::Error {
            return 0;
        }
        c.0 = Severity::Warning;
        for f in self.findings.iter_mut().filter(|f| f.code == code) {
            f.severity = Severity::Warning;
        }
        self.accepted.push((code, rule));
        c.1
    }
}

/// Validate `m` without retaining the derived HEC connectivity tables.
pub fn validate(m: &MeshTopology, opts: &ValidationOptions) -> Report {
    validate_face_centric_with_layout(m, opts).0
}

pub(crate) fn validate_face_centric_with_layout(
    m: &MeshTopology,
    opts: &ValidationOptions,
) -> (Report, Option<LayoutTables>) {
    let nt = crate::par::threads();
    std::thread::scope(|scope| {
        // Reserve a thread for each helper before starting the per-cell and
        // per-face pass. Helpers run inline internally and never spawn workers.
        let derive = (nt >= 2).then(|| {
            scope.spawn(|| crate::par::with_threads(1, || run_quietly(|| table_layout::derive(m))))
        });
        let crossings = (nt >= 3).then(|| {
            scope.spawn(|| crate::par::with_threads(1, || run_quietly(|| crossing_report(m, opts))))
        });
        let cell_threads = nt - usize::from(derive.is_some()) - usize::from(crossings.is_some());
        let cells_faces =
            crate::par::with_threads(cell_threads, || validate_cells_and_faces(m, opts));
        let remaining_threads = nt - usize::from(crossings.is_some());
        crate::par::with_threads(remaining_threads, || {
            let tables = derive
                .and_then(joined)
                .unwrap_or_else(|| table_layout::derive(m));
            let (derive_error, tables) = match tables {
                Ok(tables) => (None, Some(tables)),
                Err(e) => (Some(e), None),
            };
            let r = finish_validation(m, opts, cells_faces, derive_error, || {
                crossings
                    .and_then(joined)
                    .unwrap_or_else(|| crossing_report(m, opts))
            });
            (r, tables)
        })
    })
}

/// If a helper panics, redo its check at the normal point in validation so
/// the panic surfaces in the same order as it would in a sequential run.
fn joined<T>(
    h: std::thread::ScopedJoinHandle<'_, (Option<T>, crate::legacy::netpow::Captured)>,
) -> Option<T> {
    let (result, counts) = h.join().ok()?;
    crate::legacy::netpow::add_captured(counts);
    result
}

fn crossing_report(m: &MeshTopology, opts: &ValidationOptions) -> Report {
    let mut r = Report::default();
    check_crossings(m, &mut r, opts);
    r
}

pub(crate) fn validate_legacy(m: &MeshTopology, opts: &ValidationOptions) -> Report {
    validate_with_layout(m, None, opts).0
}

/// Validate `m` and return the HEC connectivity tables derived with `hints`
/// (when derivation succeeded), so callers writing the geometry HDF do not
/// derive the tables a second time.
///
/// The validation report is identical to [`validate`] (which derives with
/// `hints = None`):
/// - When `derive_with(m, hints)` returns `Ok(tables)` and
///   [`table_layout::all_interior_fans_closed`] holds (true for every valid mesh),
///   `derive(m)` is provably `Ok` as well, so no second derivation runs.
/// - Otherwise (any derivation failure or an open non-perimeter fan on a
///   malformed topology), `table_layout::derive(m)` runs to preserve the exact
///   `non_manifold_vertex` error condition and message.
pub fn validate_with_layout(
    m: &MeshTopology,
    hints: Option<&LayoutHints>,
    opts: &ValidationOptions,
) -> (Report, Option<LayoutTables>) {
    // Independent stages run in parallel with a thread budget that does not
    // oversubscribe the host:
    // - branch A: HEC table derivation + per-cell/per-face checks
    // - branch B: face-crossing scan
    // All findings, sums, minima, maxima and metrics are reduced and merged in
    // the exact sequential order.
    let nt = crate::par::threads();
    let ((derived, cells_faces), crossings) = if nt <= 1 {
        let cf = validate_cells_and_faces(m, opts);
        let d = table_layout::derive_with(m, hints);
        ((d, cf), crossing_report(m, opts))
    } else {
        let na = (nt - nt / 2).max(1);
        let nb = (nt / 2).max(1);
        crate::par::join(
            || {
                crate::par::with_threads(na, || {
                    let d = table_layout::derive_with(m, hints);
                    let cf = validate_cells_and_faces(m, opts);
                    (d, cf)
                })
            },
            || crate::par::with_threads(nb, || crossing_report(m, opts)),
        )
    };

    // Facepoint fan closure (manifold vertices).
    let (derive_error, tables) = match derived {
        Ok(tables) => {
            if hints.is_none() || table_layout::all_interior_fans_closed(m, &tables) {
                (None, Some(tables))
            } else {
                (table_layout::derive(m).err(), Some(tables))
            }
        }
        Err(e) => {
            let err = if hints.is_none() {
                Some(e)
            } else {
                table_layout::derive(m).err()
            };
            (err, None)
        }
    };
    let r = finish_validation(m, opts, cells_faces, derive_error, || crossings);
    (r, tables)
}

fn finish_validation(
    m: &MeshTopology,
    opts: &ValidationOptions,
    cells_faces: CellsFaces,
    derive_error: Option<TopologyError>,
    crossings: impl FnOnce() -> Report,
) -> Report {
    let nt = crate::par::threads();
    let CellsFaces {
        mut r,
        area_sum,
        min_area,
        max_area,
        side_hist,
        lengths,
        zero_tol,
    } = cells_faces;
    let n_real = m.n_real_cells();

    if let Some(e) = derive_error {
        r.add(
            opts,
            Severity::Error,
            "non_manifold_vertex",
            format!("facepoint fan walk failed: {e}"),
        );
    }

    // Unused and coincident facepoints.
    let mut used = vec![false; m.facepoints.len()];
    for f in &m.faces {
        used[f.a as usize] = true;
        used[f.b as usize] = true;
    }
    for (i, u) in used.iter().enumerate() {
        if !u {
            r.add(
                opts,
                Severity::Warning,
                "unused_facepoint",
                format!("facepoint {i} is not referenced by any face"),
            );
        }
    }
    let (coincident, loops) = if nt <= 1 {
        (find_coincident(m, zero_tol), perimeter_loops(m))
    } else {
        let na = (nt - 1).max(1);
        crate::par::join(
            || crate::par::with_threads(na, || find_coincident(m, zero_tol)),
            || perimeter_loops(m),
        )
    };
    for (i, j) in coincident {
        r.add(
            opts,
            Severity::Error,
            "coincident_facepoints",
            format!("facepoints {i} and {j} coincide"),
        );
    }

    // Perimeter loops and face crossings.
    match loops {
        Some(loops) => {
            let mut outer = 0usize;
            let mut enclosed = 0.0;
            for lp in &loops {
                let a = geom::signed_area(lp);
                enclosed += a;
                if a > 0.0 {
                    outer += 1;
                }
            }
            if outer != 1 {
                r.add(
                    opts,
                    Severity::Warning,
                    "outer_boundary_count",
                    format!("{outer} counter-clockwise perimeter loops (expected 1)"),
                );
            }
            if loops.len() > outer {
                r.add(
                    opts,
                    Severity::Info,
                    "holes",
                    format!("{} interior hole loops", loops.len() - outer),
                );
            }
            r.metrics.push(("perimeter_loops", loops.len() as f64));
            r.metrics.push(("perimeter_enclosed_area", enclosed));
            if area_sum > 0.0 {
                r.metrics
                    .push(("chord_area_over_enclosed", area_sum / enclosed));
            }
        }
        None => r.add(
            opts,
            Severity::Error,
            "open_perimeter",
            "perimeter faces do not form closed loops".into(),
        ),
    }
    r.merge(opts, crossings());

    r.metrics.push(("real_cells", n_real as f64));
    r.metrics.push(("ghost_cells", m.n_ghost_cells() as f64));
    r.metrics.push(("faces", m.faces.len() as f64));
    r.metrics.push(("facepoints", m.facepoints.len() as f64));
    r.metrics.push(("cell_area_sum_chord", area_sum));
    if n_real > 0 {
        r.metrics.push(("cell_area_min", min_area));
        r.metrics.push(("cell_area_max", max_area));
    }
    if let (Some(min), Some(max)) = (
        lengths.iter().copied().reduce(f64::min),
        lengths.iter().copied().reduce(f64::max),
    ) {
        r.metrics.push(("face_length_min", min));
        r.metrics.push(("face_length_max", max));
    }
    for (s, &n) in side_hist.iter().enumerate() {
        if n > 0 {
            r.metrics.push((side_label(s), n as f64));
        }
    }
    r
}

/// Per-cell results, computed in parallel and reported in cell order.
struct CellCheck {
    sides: usize,
    area: f64,
    convex: bool,
    center_inside: bool,
}

struct CellsFaces {
    r: Report,
    area_sum: f64,
    min_area: f64,
    max_area: f64,
    side_hist: [usize; 16],
    lengths: Vec<f64>,
    zero_tol: f64,
}

fn validate_cells_and_faces(m: &MeshTopology, opts: &ValidationOptions) -> CellsFaces {
    let mut r = Report::default();
    let n_real = m.n_real_cells();

    // Per-cell geometry: independent per cell; stack buffer avoids per-cell
    // heap allocation for rings up to 16 vertices.
    let checks: Vec<CellCheck> = crate::par::map_ranges(n_real, 4096, |range| {
        let mut out = Vec::with_capacity(range.len());
        let mut heap_ring: Vec<Point> = Vec::new();
        for ci in range {
            let cell = &m.cells[ci];
            let sides = cell.len();
            let mut stack_ring = [[0.0f64; 2]; 16];
            let ring: &[Point] = if sides <= stack_ring.len() {
                for (dst, &idx) in stack_ring.iter_mut().zip(cell) {
                    *dst = m.facepoints[idx as usize];
                }
                &stack_ring[..sides]
            } else {
                heap_ring.clear();
                heap_ring.extend(cell.iter().map(|&idx| m.facepoints[idx as usize]));
                &heap_ring
            };
            let a = geom::signed_area(ring);
            out.push(CellCheck {
                sides,
                area: a,
                convex: a <= 0.0 || geom::is_convex_ccw(ring, opts.rel_tol),
                center_inside: geom::point_in_polygon(m.centers[ci], ring),
            });
        }
        out
    })
    .into_iter()
    .flatten()
    .collect();

    // Sequential reduction in exact cell order keeps `area_sum` bit-identical
    // and findings in cell order.
    let mut area_sum = 0.0;
    let mut min_area = f64::INFINITY;
    let mut max_area: f64 = 0.0;
    let mut side_hist = [0usize; 16];
    for (ci, c) in checks.iter().enumerate() {
        let sides = c.sides;
        side_hist[sides.min(15)] += 1;
        if sides > opts.max_sides {
            r.add(
                opts,
                Severity::Error,
                "too_many_sides",
                format!("cell {ci} has {sides} sides (max {})", opts.max_sides),
            );
        }
        let a = c.area;
        if a <= 0.0 {
            r.add(
                opts,
                Severity::Error,
                "non_positive_area",
                format!("cell {ci} signed area {a}"),
            );
        } else {
            area_sum += a;
            min_area = min_area.min(a);
            max_area = max_area.max(a);
            if !c.convex {
                r.add(
                    opts,
                    Severity::Warning,
                    "non_convex_cell",
                    format!("cell {ci} is not convex"),
                );
            }
        }
        if !c.center_inside {
            r.add(
                opts,
                Severity::Warning,
                "center_outside_cell",
                format!("cell {ci} center {:?} lies outside its ring", m.centers[ci]),
            );
        }
    }

    // Faces: lengths computed in parallel, reduced and checked in face order.
    let lengths: Vec<f64> = crate::par::map(m.faces.len(), 8192, |fi| m.face_chord_length(fi));
    let mut scale: f64 = 0.0;
    for &l in &lengths {
        scale = scale.max(l);
    }
    let zero_tol = opts.rel_tol * scale.max(1.0);
    for (fi, &l) in lengths.iter().enumerate() {
        if l <= zero_tol {
            r.add(
                opts,
                Severity::Error,
                "zero_length_face",
                format!("face {fi} chord length {l}"),
            );
        }
    }
    CellsFaces {
        r,
        area_sum,
        min_area,
        max_area,
        side_hist,
        lengths,
        zero_tol,
    }
}

fn side_label(s: usize) -> &'static str {
    const L: [&str; 16] = [
        "sides_0",
        "sides_1",
        "sides_2",
        "sides_3",
        "sides_4",
        "sides_5",
        "sides_6",
        "sides_7",
        "sides_8",
        "sides_9",
        "sides_10",
        "sides_11",
        "sides_12",
        "sides_13",
        "sides_14",
        "sides_15+",
    ];
    L[s]
}

/// Perimeter loops built from perimeter faces (with intermediate points), oriented
/// with the mesh on the left. Returns `None` if the perimeter is not a set of closed loops.
pub fn perimeter_loops(m: &MeshTopology) -> Option<Vec<Vec<Point>>> {
    let mut next: FxHashMap<u32, usize> = FxHashMap::default();
    for (fi, f) in m.faces.iter().enumerate() {
        if m.is_ghost(f.cell1) && next.insert(f.a, fi).is_some() {
            return None; // Two perimeter faces leave one facepoint: pinch point.
        }
    }
    let mut visited = vec![false; m.faces.len()];
    let mut loops = Vec::new();
    let mut starts: Vec<usize> = next.values().copied().collect();
    starts.sort_unstable();
    for s in starts {
        if visited[s] {
            continue;
        }
        let mut pts = Vec::new();
        let mut cur = s;
        loop {
            if visited[cur] {
                return None;
            }
            visited[cur] = true;
            let poly = m.face_polyline(cur);
            pts.extend_from_slice(&poly[..poly.len() - 1]);
            cur = *next.get(&m.faces[cur].b)?;
            if cur == s {
                break;
            }
        }
        loops.push(pts);
    }
    Some(loops)
}

fn find_coincident(m: &MeshTopology, tol: f64) -> Vec<(usize, usize)> {
    if tol <= 0.0 || m.facepoints.is_empty() {
        return Vec::new();
    }
    let cell = tol * 4.0;
    let key = |p: Point| ((p[0] / cell).floor() as i64, (p[1] / cell).floor() as i64);
    let mut grid: FxHashMap<(i64, i64), Vec<usize>> =
        crate::fxhash::map_with_capacity(m.facepoints.len());
    for (i, &p) in m.facepoints.iter().enumerate() {
        grid.entry(key(p)).or_default().push(i);
    }
    // Pairs per facepoint in parallel; returned in the exact sequential order
    // (facepoint, then neighbor bucket, then bucket order).
    let parts: Vec<Vec<(usize, usize)>> =
        crate::par::map_ranges(m.facepoints.len(), 16384, |range| {
            let mut out = Vec::new();
            for i in range {
                let p = m.facepoints[i];
                let (kx, ky) = key(p);
                for dx in -1..=1 {
                    for dy in -1..=1 {
                        if let Some(v) = grid.get(&(kx + dx, ky + dy)) {
                            for &j in v {
                                if j > i && geom::distance(p, m.facepoints[j]) <= tol {
                                    out.push((i, j));
                                }
                            }
                        }
                    }
                }
            }
            out
        });
    parts.into_iter().flatten().collect()
}

/// Detect crossings between face polylines that do not share an endpoint.
fn check_crossings(m: &MeshTopology, r: &mut Report, opts: &ValidationOptions) {
    // Segments: (face, p, q), without building a temporary polyline Vec per face.
    let mut segs: Vec<(usize, Point, Point)> = Vec::with_capacity(m.faces.len());
    for (fi, f) in m.faces.iter().enumerate() {
        let mut prev = m.facepoints[f.a as usize];
        for &q in f
            .interior
            .iter()
            .chain(std::iter::once(&m.facepoints[f.b as usize]))
        {
            segs.push((fi, prev, q));
            prev = q;
        }
    }
    if segs.is_empty() {
        return;
    }
    let seg_lens: Vec<f64> = crate::par::map(segs.len(), 16384, |si| {
        geom::distance(segs[si].1, segs[si].2)
    });
    // Sequential sum preserves exact floating-point evaluation order of `mean_len`.
    let mean_len = seg_lens.iter().sum::<f64>() / segs.len() as f64;
    let cell = (mean_len * 2.0).max(f64::MIN_POSITIVE);
    let mut grid: FxHashMap<(i64, i64), Vec<usize>> = crate::fxhash::map_with_capacity(segs.len());
    for (si, s) in segs.iter().enumerate() {
        let (x0, x1) = (s.1[0].min(s.2[0]), s.1[0].max(s.2[0]));
        let (y0, y1) = (s.1[1].min(s.2[1]), s.1[1].max(s.2[1]));
        let (i0, i1) = ((x0 / cell).floor() as i64, (x1 / cell).floor() as i64);
        let (j0, j1) = ((y0 / cell).floor() as i64, (y1 / cell).floor() as i64);
        if (i1 - i0 + 1).saturating_mul(j1 - j0 + 1) > 10_000 {
            continue; // Pathologically long segment; skipped rather than exhausting memory.
        }
        for i in i0..=i1 {
            for j in j0..=j1 {
                grid.entry((i, j)).or_default().push(si);
            }
        }
    }
    // Crossing pairs `(lower face, higher face)`, reported in ascending order
    // after the scan: the grid is a hash map, so its visiting order is not
    // stable, and only the first `max_examples` findings are kept.
    // Buckets are scanned in parallel; the set of pairs does not depend on
    // the scan order.
    let buckets: Vec<&Vec<usize>> = grid.values().filter(|b| b.len() > 1).collect();
    let sets = crate::par::map_ranges(buckets.len(), 4096, |range| {
        let mut pairs: std::collections::BTreeSet<(usize, usize)> =
            std::collections::BTreeSet::new();
        for bucket in &buckets[range] {
            scan_bucket(m, &segs, bucket, &mut pairs);
        }
        pairs
    });
    let mut pairs: std::collections::BTreeSet<(usize, usize)> = std::collections::BTreeSet::new();
    for s in sets {
        pairs.extend(s);
    }
    for (fa, fb) in pairs {
        r.add(
            opts,
            Severity::Error,
            "face_crossing",
            format!("faces {fa} and {fb} intersect"),
        );
    }
}

fn scan_bucket(
    m: &MeshTopology,
    segs: &[(usize, Point, Point)],
    bucket: &[usize],
    pairs: &mut std::collections::BTreeSet<(usize, usize)>,
) {
    for (x, &si) in bucket.iter().enumerate() {
        for &sj in &bucket[x + 1..] {
            let (fa, a0, a1) = segs[si];
            let (fb, b0, b1) = segs[sj];
            if fa == fb {
                continue;
            }
            let (fa_f, fb_f) = (&m.faces[fa], &m.faces[fb]);
            let shared = [fa_f.a, fa_f.b]
                .iter()
                .any(|p| *p == fb_f.a || *p == fb_f.b);
            if shared {
                // Adjacent faces legitimately touch at the shared facepoint; only
                // test segments that do not end at it.
                let touches = |p: Point| {
                    [fa_f.a, fa_f.b]
                        .iter()
                        .filter(|q| **q == fb_f.a || **q == fb_f.b)
                        .any(|&q| m.facepoints[q as usize] == p)
                };
                if touches(a0) || touches(a1) || touches(b0) || touches(b1) {
                    continue;
                }
            }
            // Cheap axis-aligned reject before the orientation tests.
            // Comparisons only (no arithmetic), and touching boxes still
            // fall through, so no true crossing is dropped. It can drop
            // false positives the f64 orientation test reports for pairs
            // whose boxes are disjoint (near-degenerate rounding cases).
            let disjoint = a0[0].max(a1[0]) < b0[0].min(b1[0])
                || b0[0].max(b1[0]) < a0[0].min(a1[0])
                || a0[1].max(a1[1]) < b0[1].min(b1[1])
                || b0[1].max(b1[1]) < a0[1].min(a1[1]);
            if !disjoint && geom::segments_intersect(a0, a1, b0, b1) {
                pairs.insert((fa.min(fb), fa.max(fb)));
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::topology::tests::grid2x2;

    #[test]
    fn merge_replays_adds_with_the_example_limit() {
        for max_examples in [0, 1, 2, 5] {
            let opts = ValidationOptions {
                max_examples,
                ..Default::default()
            };
            let mut seq = Report::default();
            let mut first = Report::default();
            let mut later = Report::default();
            for (k, code) in ["x", "y", "x", "x", "z"].into_iter().enumerate() {
                seq.add(&opts, Severity::Error, code, format!("a{k}"));
                first.add(&opts, Severity::Error, code, format!("a{k}"));
            }
            for (k, code) in ["x", "x", "w", "y", "x"].into_iter().enumerate() {
                seq.add(&opts, Severity::Warning, code, format!("b{k}"));
                later.add(&opts, Severity::Warning, code, format!("b{k}"));
            }
            first.merge(&opts, later);
            assert_eq!(first.findings, seq.findings, "{max_examples}");
            assert_eq!(first.counts, seq.counts, "{max_examples}");
        }
    }

    #[test]
    fn threaded_checks_give_the_sequential_report() {
        let opts = ValidationOptions::default();
        for m in [crossing_grid(6), crossing_grid(12), grid2x2()] {
            let a = crate::par::with_threads(8, || validate(&m, &opts));
            let b = crate::par::with_threads(1, || validate(&m, &opts));
            assert_eq!(a.findings, b.findings);
            assert_eq!(a.counts, b.counts);
            assert_eq!(a.metrics, b.metrics);
        }
    }

    #[test]
    fn validate_with_layout_shares_tables_and_preserves_report() {
        let m = grid2x2();
        let default_row = table_layout::derive(&m)
            .unwrap()
            .facepoints_face_orientation
            .row(4)
            .to_vec();
        let mut fan_start = vec![u32::MAX; m.facepoints.len()];
        fan_start[4] = default_row[2][0] as u32;
        let hints = LayoutHints {
            fan_start,
            ..Default::default()
        };
        let opts = ValidationOptions::default();
        let (r_plain, t_plain) = validate_with_layout(&m, None, &opts);
        let (r_hint, t_hint) = validate_with_layout(&m, Some(&hints), &opts);
        assert_eq!(r_plain.findings, r_hint.findings);
        assert_eq!(r_plain.counts, r_hint.counts);
        assert_eq!(r_plain.metrics, r_hint.metrics);
        assert_eq!(t_plain.unwrap(), table_layout::derive(&m).unwrap());
        assert_eq!(
            t_hint.unwrap(),
            table_layout::derive_with(&m, Some(&hints)).unwrap()
        );

        // On an artificially broken open interior fan where hints allow
        // `derive_with` to succeed while `derive` fails, `validate_with_layout`
        // still reports the exact `non_manifold_vertex` finding of `validate`.
        let mut fps = Vec::new();
        for j in 0..4 {
            for i in 0..4 {
                fps.push([i as f64, j as f64]);
            }
        }
        let mut cells = Vec::new();
        let mut centers = Vec::new();
        for j in 0..3 {
            for i in 0..3 {
                let k = (j * 4 + i) as u32;
                cells.push(vec![k, k + 1, k + 5, k + 4]);
                centers.push([i as f64 + 0.5, j as f64 + 0.5]);
            }
        }
        let mut broken = MeshTopology::from_cells(fps, cells, centers).unwrap();
        let row9 = table_layout::derive(&broken)
            .unwrap()
            .facepoints_face_orientation
            .row(9)
            .to_vec();
        let f_end = row9[0][0] as usize;
        let f_head = row9[1][0] as usize;
        let ghost = broken.n_real_cells() as u32;
        if broken.faces[f_end].a == 9 {
            broken.faces[f_end].cell0 = ghost;
        } else {
            broken.faces[f_end].cell1 = ghost;
        }
        let mut bh = vec![u32::MAX; broken.facepoints.len()];
        bh[9] = f_head as u32;
        let b_hints = LayoutHints {
            fan_start: bh,
            ..Default::default()
        };
        assert!(table_layout::derive_with(&broken, Some(&b_hints)).is_ok());
        assert!(table_layout::derive(&broken).is_err());
        let r_ref = validate(&broken, &opts);
        let (r_got, t_got) = validate_with_layout(&broken, Some(&b_hints), &opts);
        assert!(t_got.is_some());
        assert_eq!(r_ref.findings, r_got.findings);
        assert_eq!(r_ref.counts, r_got.counts);
        assert_eq!(r_ref.count("non_manifold_vertex"), 1);
    }

    /// An `n` x `n` grid of unit cells whose interior facepoints are pushed
    /// far enough that many faces cross.
    fn crossing_grid(n: usize) -> MeshTopology {
        let w = n + 1;
        let mut fp: Vec<Point> = Vec::new();
        for j in 0..=n {
            for i in 0..=n {
                let interior = i > 0 && j > 0 && i < n && j < n;
                let push = if interior && (i + j) % 2 == 0 {
                    1.6
                } else {
                    0.0
                };
                fp.push([i as f64 + push, j as f64 + push * 0.3]);
            }
        }
        let mut cells = Vec::new();
        let mut centers = Vec::new();
        for j in 0..n {
            for i in 0..n {
                let k = (j * w + i) as u32;
                cells.push(vec![k, k + 1, k + 1 + w as u32, k + w as u32]);
                centers.push([i as f64 + 0.5, j as f64 + 0.5]);
            }
        }
        MeshTopology::from_cells(fp, cells, centers).unwrap()
    }

    #[test]
    fn crossing_findings_are_deterministic() {
        let m = crossing_grid(12);
        let opts = ValidationOptions::default();
        let a = validate(&m, &opts);
        assert!(
            a.count("face_crossing") > opts.max_examples,
            "{}",
            a.count("face_crossing")
        );
        let msgs = |r: &Report| {
            r.findings
                .iter()
                .filter(|f| f.code == "face_crossing")
                .map(|f| f.message.clone())
                .collect::<Vec<_>>()
        };
        // Repeated runs (the grid's map order no longer varies, but the helper
        // threads' timing does) give the same findings.
        for _ in 0..8 {
            let b = validate(&m, &opts);
            assert_eq!(msgs(&a), msgs(&b));
            assert_eq!(a.count("face_crossing"), b.count("face_crossing"));
        }
        // The kept examples are the lowest face pairs, in order.
        let pairs: Vec<(usize, usize)> = msgs(&a)
            .iter()
            .map(|s| {
                let n: Vec<usize> = s
                    .split(|c: char| !c.is_ascii_digit())
                    .filter_map(|t| t.parse().ok())
                    .collect();
                (n[0], n[1])
            })
            .collect();
        let mut sorted = pairs.clone();
        sorted.sort_unstable();
        assert_eq!(pairs, sorted);
        assert!(pairs.iter().all(|(a, b)| a < b));
    }

    #[test]
    fn clean_grid_has_no_errors() {
        let m = grid2x2();
        let r = validate(&m, &ValidationOptions::default());
        assert_eq!(r.error_count(), 0, "{:?}", r.findings);
        assert_eq!(r.count("outer_boundary_count"), 0);
        let enclosed = r
            .metrics
            .iter()
            .find(|m| m.0 == "perimeter_enclosed_area")
            .unwrap()
            .1;
        assert!((enclosed - 4.0).abs() < 1e-12);
    }

    #[test]
    fn flags_center_outside_and_too_many_sides() {
        let mut m = grid2x2();
        m.centers[0] = [5.0, 5.0];
        let opts = ValidationOptions {
            max_sides: 3,
            ..Default::default()
        };
        let r = validate(&m, &opts);
        assert_eq!(r.count("center_outside_cell"), 1);
        assert_eq!(r.count("too_many_sides"), 4);
    }

    #[test]
    fn flags_crossing_interior_points() {
        let mut m = grid2x2();
        // Bend a perimeter face across the interior of the mesh.
        let fi = m.faces.iter().position(|f| m.is_ghost(f.cell1)).unwrap();
        m.faces[fi].interior = vec![[1.5, 1.5]];
        let r = validate(&m, &ValidationOptions::default());
        assert!(r.count("face_crossing") > 0);
    }

    #[test]
    fn accepted_errors_become_reported_warnings() {
        let mut m = grid2x2();
        let fi = m.faces.iter().position(|f| m.is_ghost(f.cell1)).unwrap();
        m.faces[fi].interior = vec![[1.5, 1.5]];
        m.centers[0] = [5.0, 5.0];
        let opts = ValidationOptions {
            max_sides: 3,
            ..Default::default()
        };
        let mut r = validate(&m, &opts);
        let crossings = r.count("face_crossing");
        let sides = r.count("too_many_sides");
        assert!(crossings > 0 && sides > 0);
        let errors = r.error_count();
        assert_eq!(r.accept("face_crossing", "rule"), crossings);
        // Only the accepted code changes; the counts stay.
        assert_eq!(r.error_count(), errors - crossings);
        assert_eq!(r.count("face_crossing"), crossings);
        assert_eq!(r.counts["face_crossing"].0, Severity::Warning);
        assert_eq!(r.counts["too_many_sides"].0, Severity::Error);
        assert!(
            r.findings
                .iter()
                .filter(|f| f.code == "face_crossing")
                .all(|f| f.severity == Severity::Warning)
        );
        assert_eq!(r.accepted, vec![("face_crossing", "rule")]);
        // Accepting again, or a code without errors, changes nothing.
        assert_eq!(r.accept("face_crossing", "rule"), 0);
        assert_eq!(r.accept("center_outside_cell", "rule"), 0);
        assert_eq!(r.accepted.len(), 1);
    }
}
