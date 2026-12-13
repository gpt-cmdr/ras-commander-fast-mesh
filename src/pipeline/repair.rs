//! Opt-in mesh repair for `legacy_701` (`mesh --repair`).
//!
//! A port of the seed and perimeter repairs RAS Commander's
//! `GeomMesh.generate` applies when RAS Mapper's mesher (RAS Mapper's mesher) reports
//! an error state. fast-mesh's `legacy_701` mesher reproduces that mesher, so
//! its errors identify the same cells. The rules, their RAS Commander sources
//! and what is not ported are in `docs/mesh-repair.md`.
//!
//! Each round meshes the current seeds and applies the first rule that matches
//! the result, in RAS Commander's order:
//!
//! | Mesher result | HEC `MeshStatus` | Action | Fix tag |
//! |---|---|---|---|
//! | `DuplicateSeed` | `DuplicatePoints` | drop every exact repeat (first kept) | `DuplicatePoints:dedupe(-n pts,tol=0)` |
//! | `SeedOutsidePerimeter` | `PointsOutsidePerimeter` | drop every seed not inside | `PointsOutsidePerimeter:seed-removal(-n pts)` |
//! | `DisconnectedCell`, `PinchedCell` | `FacePerimeterConnectionError` | drop that cell's seed (budget) | `FacePerimeterConnectionError:native-seed-removal(-1pts)` |
//! | `EmptyCell` | `CellMinFaceError` | drop that cell's seed (budget) | `CellMinFaceError:native-seed-removal(-1pts)` |
//! | a cell with more than 8 faces | `MaxFacesPerCellExceeded` | midpoints of the 2 longest straight faces per cell (≤ 5 rounds) | `MaxFaces:midpoints(+n pts)` |
//! | perimeter errors | `PerimeterPolygonError` | drop consecutive perimeter vertices within 1e-6 | `Perim:remove(-n pts)` |
//!
//! Anything else stops the repair; the mesh then goes through the normal
//! validation gate, so `--repair` never writes a mesh the gate would refuse.

use super::PipelineError;
use super::text;
use crate::fxhash::{FxHashMap as HashMap, FxHashSet as HashSet};
use crate::geom::{self, Point};
use crate::legacy::{self, LegacyError, LegacyMesh, LegacyOptions, TargetHost};
use crate::topology::MeshTopology;
use serde_json::{Value, json};

/// Schema of the per-area `repair` manifest section.
pub const REPAIR_SCHEMA: &str = "fast-mesh-repair/v1";
/// HEC-RAS rejects a cell above this many faces (`ValidateNumFacesPerCell`).
pub const MAX_FACES_PER_CELL: usize = 8;
/// RAS Commander `PERIMETER_MIDPOINT_INSET_RATIO`.
pub const PERIMETER_MIDPOINT_INSET_RATIO: f64 = 0.01;
/// RAS Commander `PERIMETER_NEAR_DUPLICATE_TOL` (project units).
pub const PERIMETER_NEAR_DUPLICATE_TOL: f64 = 1e-6;
/// RAS Commander `_RATIO_LADDER`: `2D Face Min Length Ratio` values tried, in
/// order, above the area's own, when no specific fix applies.
pub const RATIO_LADDER: [f64; 4] = [0.05, 0.10, 0.15, 0.25];

/// `generate`'s ratio list: the area's ratio, then the ladder values above it.
pub fn ratio_ladder(start: f64) -> Vec<f64> {
    let mut v = vec![start];
    v.extend(RATIO_LADDER.iter().copied().filter(|r| *r > start));
    v
}

#[derive(Debug, Clone, PartialEq)]
pub struct RepairOptions {
    /// Mesh rounds, each followed by at most one fix (`generate`'s
    /// `max_iterations`, default 8).
    pub max_iterations: usize,
    /// MaxFaces midpoint rounds (`MAX_MIDPOINT_ATTEMPTS`).
    pub max_midpoint_rounds: usize,
    /// Cumulative seeds the error-identified removal may drop (PR #809's
    /// `native_seed_removal_budget`; 0 disables that rule).
    pub seed_removal_budget: usize,
    /// Drop generated seeds that are not strictly inside the perimeter before
    /// the first round (`generate` does this for RAS Mapper seeds).
    pub remove_boundary_seeds: bool,
    /// Seeds the cell-polygon rule may drop (RAS Commander
    /// `plan_compiled_polygon_seed_removal`'s `max_removals`, 1 to 32; 0
    /// disables the rule).
    pub polygon_removal_budget: usize,
    /// Replay HEC-RAS's face construction and perimeter checks on every
    /// mesh (`LegacyOptions::hec_face_checks`), so decisions follow HEC's
    /// verdict and the final mesh passes it.
    pub hec_face_checks: bool,
}

impl Default for RepairOptions {
    fn default() -> Self {
        Self {
            max_iterations: 8,
            max_midpoint_rounds: 5,
            seed_removal_budget: 64,
            remove_boundary_seeds: true,
            polygon_removal_budget: 32,
            hec_face_checks: true,
        }
    }
}

impl RepairOptions {
    pub fn json(&self) -> Value {
        json!({
            "max_iterations": self.max_iterations,
            "max_midpoint_rounds": self.max_midpoint_rounds,
            "seed_removal_budget": self.seed_removal_budget,
            "remove_boundary_seeds": self.remove_boundary_seeds,
            "hec_face_checks": self.hec_face_checks,
            "polygon_removal_budget": self.polygon_removal_budget,
            "max_faces_per_cell": MAX_FACES_PER_CELL,
            "perimeter_midpoint_inset_ratio": PERIMETER_MIDPOINT_INSET_RATIO,
            "perimeter_near_duplicate_tol": PERIMETER_NEAR_DUPLICATE_TOL,
            "decision_host": "RasMapper",
        })
    }
}

/// Result of a repair run: the final mesh (or the error that stopped it),
/// the seeds and perimeter it was built from, and the evidence.
#[derive(Debug)]
pub struct RepairOutcome {
    pub mesh: Result<LegacyMesh, LegacyError>,
    pub seeds: Vec<Point>,
    /// Closed counter-clockwise perimeter (as given when unchanged).
    pub perimeter: Vec<Point>,
    pub perimeter_changed: bool,
    /// The `2D Face Min Length Ratio` the final mesh was built with.
    pub min_face_length_ratio: f64,
    /// Ratio escalation changed it (persist it to the text and HDF).
    pub ratio_changed: bool,
    pub fixes_applied: Vec<String>,
    pub evidence: Value,
}

/// HEC-RAS `MeshStatus` name for a mesher error.
pub fn hec_state(e: &LegacyError) -> &'static str {
    match e {
        LegacyError::DuplicateSeed { .. } | LegacyError::DuplicatePoints { .. } => {
            "DuplicatePoints"
        }
        LegacyError::SeedOutsidePerimeter { .. } => "PointsOutsidePerimeter",
        LegacyError::DisconnectedCell { .. }
        | LegacyError::PinchedCell { .. }
        | LegacyError::FacePerimeterConnection { .. } => "FacePerimeterConnectionError",
        LegacyError::CellAreaTotal { .. } => "CellAreaTotalError",
        LegacyError::DisconnectedGraphs { .. } => "DisconnectedGraphs",
        LegacyError::EmptyCell { .. } => "CellMinFaceError",
        LegacyError::TooFewSeeds { .. } => "FewerThanMinNumCells",
        LegacyError::DegeneratePerimeter { .. } | LegacyError::MultiPartPerimeter { .. } => {
            "FewerThanMinPerimeterPoints"
        }
        LegacyError::PerimeterSelfIntersection { .. }
        | LegacyError::InconsistentClipping { .. }
        | LegacyError::InconsistentPerimeterParts { .. }
        | LegacyError::PerimeterNotCrossed => "PerimeterPolygonError",
        _ => "UnknownError",
    }
}

/// Strictly inside the closed ring `ring` (first == last): inside by winding
/// number and not on it.
fn strictly_inside(p: Point, ring: &[Point]) -> bool {
    let open = &ring[..ring.len() - 1];
    legacy::predicates::inside(p, open) && ring_distance(p, ring) > 0.0
}

/// [`strictly_inside`] for many points, through a segment index: the same
/// winding-number test (`RingIndex::inside` equals `predicates::inside`) and
/// the same per-segment distance, from the segments near each point.
fn strictly_inside_all(points: &[Point], ring: &[Point]) -> Vec<bool> {
    let open = &ring[..ring.len() - 1];
    let rix = legacy::ringindex::RingIndex::new(open);
    crate::par::map(points.len(), 4096, |i| {
        let p = points[i];
        rix.inside(p) && rix.farther_than(p, 0.0, seg_distance)
    })
}

fn seg_distance(p: Point, a: Point, b: Point) -> f64 {
    geom::distance(p, foot(p, a, b))
}

/// Closest point of segment a-b to p (shapely `interpolate(project(p))`).
fn foot(p: Point, a: Point, b: Point) -> Point {
    let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
    let l2 = dx * dx + dy * dy;
    if l2 == 0.0 {
        return a;
    }
    let t = (((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / l2).clamp(0.0, 1.0);
    [a[0] + t * dx, a[1] + t * dy]
}

fn ring_distance(p: Point, ring: &[Point]) -> f64 {
    ring.windows(2)
        .map(|w| seg_distance(p, w[0], w[1]))
        .fold(f64::INFINITY, f64::min)
}

/// RAS Commander `_inset_perimeter_midpoint`: a midpoint on or within
/// `0.01 × face length` of the perimeter moves to that distance inside, along
/// the inward normal of the nearest perimeter segment (first one on ties).
/// Returns the point and whether it moved; a point that cannot be moved
/// inside is returned unchanged.
pub fn inset_perimeter_midpoint(mid: Point, face_length: f64, ring: &[Point]) -> (Point, bool) {
    let mut best = (f64::INFINITY, 0usize);
    for (i, w) in ring.windows(2).enumerate() {
        let d = seg_distance(mid, w[0], w[1]);
        if d < best.0 {
            best = (d, i);
        }
    }
    let (a, b) = (ring[best.1], ring[best.1 + 1]);
    let length = geom::distance(a, b);
    let reference = if face_length > 0.0 {
        face_length
    } else {
        length
    };
    let inset = PERIMETER_MIDPOINT_INSET_RATIO * reference;
    if strictly_inside(mid, ring) && best.0 >= inset {
        return (mid, false);
    }
    if length == 0.0 || inset.is_nan() || inset <= 0.0 {
        return (mid, false);
    }
    let f = foot(mid, a, b);
    // Left normal of a counter-clockwise ring points into the polygon.
    let q = [
        f[0] - (b[1] - a[1]) / length * inset,
        f[1] + (b[0] - a[0]) / length * inset,
    ];
    if !strictly_inside(q, ring) {
        return (mid, false);
    }
    (q, true)
}

/// A cell's boundary as HEC-RAS writes it: each face's polyline (facepoints
/// and intermediate points), in ring order.
pub fn cell_polygon(
    m: &MeshTopology,
    cell: usize,
    lookup: &HashMap<(u32, u32), usize>,
) -> Vec<Point> {
    let ring = &m.cells[cell];
    let mut out: Vec<Point> = Vec::with_capacity(ring.len() * 2);
    for t in 0..ring.len() {
        let (a, b) = (ring[t], ring[(t + 1) % ring.len()]);
        out.push(m.facepoints[a as usize]);
        if let Some(&f) = lookup.get(&(a.min(b), a.max(b))) {
            let face = &m.faces[f];
            if face.a == a {
                out.extend_from_slice(&face.interior);
            } else {
                out.extend(face.interior.iter().rev());
            }
        }
    }
    out.dedup();
    if out.len() > 1 && out.first() == out.last() {
        out.pop();
    }
    out
}

/// Whether the closed ring `pts` is a simple polygon: no two non-adjacent
/// edges touch, and no edge doubles back over the next one.
pub fn ring_is_simple(pts: &[Point]) -> bool {
    use crate::legacy::predicates::{orient, segments_intersect};
    let n = pts.len();
    if n < 3 {
        return false;
    }
    let seg = |i: usize| (pts[i], pts[(i + 1) % n]);
    for i in 0..n {
        let (a, b) = seg(i);
        let (_, c) = seg((i + 1) % n);
        // Adjacent edges a-b, b-c: collinear and turning back overlaps.
        if orient(a, b, c) == 0.0
            && (b[0] - a[0]) * (c[0] - b[0]) + (b[1] - a[1]) * (c[1] - b[1]) < 0.0
        {
            return false;
        }
        for j in i + 2..n {
            if i == 0 && j == n - 1 {
                continue; // adjacent through the closing vertex
            }
            let (p, q) = seg(j);
            if segments_intersect(a, b, p, q) {
                return false;
            }
        }
    }
    true
}

/// Real cells whose boundary polygon is not simple, in index order. HEC-RAS
/// keeps such a cell, but no cell polygon can be built from its faces (RAS
/// Commander's `diagnose_mesh_cell_polygons` reports `no_polygon`).
pub fn non_simple_cells(m: &MeshTopology) -> Vec<usize> {
    // Only faces with intermediate points contribute extra vertices in
    // `cell_polygon`; indexing only those (plus a facepoint bitmap) skips hash
    // lookups for >99% of straight cells while producing the exact same polygon.
    let mut lookup: HashMap<(u32, u32), usize> = HashMap::default();
    let mut has_int = vec![false; m.facepoints.len()];
    for (i, f) in m.faces.iter().enumerate() {
        if !f.interior.is_empty() {
            lookup.insert((f.a.min(f.b), f.a.max(f.b)), i);
            has_int[f.a as usize] = true;
            has_int[f.b as usize] = true;
        }
    }
    let chunks = crate::par::map_ranges(m.cells.len(), 4096, |range| {
        let mut bad = Vec::new();
        let mut pts: Vec<Point> = Vec::with_capacity(16);
        for c in range {
            let ring = &m.cells[c];
            pts.clear();
            let may_have_int = !lookup.is_empty() && ring.iter().any(|&v| has_int[v as usize]);
            if may_have_int {
                for t in 0..ring.len() {
                    let (a, b) = (ring[t], ring[(t + 1) % ring.len()]);
                    pts.push(m.facepoints[a as usize]);
                    if has_int[a as usize]
                        && has_int[b as usize]
                        && let Some(&f) = lookup.get(&(a.min(b), a.max(b)))
                    {
                        let face = &m.faces[f];
                        if face.a == a {
                            pts.extend_from_slice(&face.interior);
                        } else {
                            pts.extend(face.interior.iter().rev().copied());
                        }
                    }
                }
            } else {
                pts.extend(ring.iter().map(|&a| m.facepoints[a as usize]));
            }
            pts.dedup();
            if pts.len() > 1 && pts.first() == pts.last() {
                pts.pop();
            }
            if !ring_is_simple(&pts) {
                bad.push(c);
            }
        }
        bad
    });
    let mut out = Vec::new();
    for ch in chunks {
        out.extend(ch);
    }
    out
}

/// One midpoint proposed by the MaxFaces rule.
#[derive(Debug, Clone, PartialEq)]
pub struct Midpoint {
    pub cell: usize,
    pub face: usize,
    pub face_length: f64,
    pub point: Point,
    pub moved_inside: bool,
}

/// RAS Commander `_autofix_max_faces` on a mesh: for every cell above 8 faces,
/// in cell order, the midpoints of its 2 longest faces without intermediate
/// points (ties keep the cell's face order); a face shared by two such cells
/// is used once. Midpoints near the perimeter are moved inside; those that
/// stay outside are counted in the second value and dropped.
pub fn max_faces_midpoints(m: &MeshTopology, ring: &[Point]) -> (Vec<Midpoint>, usize) {
    let over_cells: Vec<usize> = m
        .cells
        .iter()
        .enumerate()
        .filter_map(|(ci, c)| (c.len() > MAX_FACES_PER_CELL).then_some(ci))
        .collect();
    if over_cells.is_empty() {
        return (Vec::new(), 0);
    }
    let mut is_over = vec![false; m.cells.len()];
    for &ci in &over_cells {
        is_over[ci] = true;
    }
    // Only faces bounding an over-limit cell are ever queried below.
    let mut lookup: HashMap<(u32, u32), usize> = HashMap::default();
    let n_real = m.cells.len();
    for (i, f) in m.faces.iter().enumerate() {
        if is_over[f.cell0 as usize] || ((f.cell1 as usize) < n_real && is_over[f.cell1 as usize]) {
            lookup.insert((f.a.min(f.b), f.a.max(f.b)), i);
        }
    }
    let mut seen: HashSet<usize> = HashSet::default();
    let mut out = Vec::new();
    let mut discarded = 0;
    for ci in over_cells {
        let cell = &m.cells[ci];
        let mut faces: Vec<(usize, f64)> = Vec::with_capacity(cell.len());
        for t in 0..cell.len() {
            let (a, b) = (cell[t], cell[(t + 1) % cell.len()]);
            let Some(&f) = lookup.get(&(a.min(b), a.max(b))) else {
                continue;
            };
            if !m.faces[f].interior.is_empty() {
                continue;
            }
            let len = geom::distance(m.facepoints[a as usize], m.facepoints[b as usize]);
            faces.push((f, len));
        }
        // Stable: equal lengths keep the cell's face order.
        faces.sort_by(|x, y| y.1.total_cmp(&x.1));
        let mut added = 0;
        for (f, len) in faces {
            if added >= 2 {
                break;
            }
            if seen.contains(&f) {
                continue;
            }
            seen.insert(f);
            let (pa, pb) = (
                m.facepoints[m.faces[f].a as usize],
                m.facepoints[m.faces[f].b as usize],
            );
            let mid = [0.5 * (pa[0] + pb[0]), 0.5 * (pa[1] + pb[1])];
            let (q, moved) = inset_perimeter_midpoint(mid, len, ring);
            if !strictly_inside(q, ring) {
                discarded += 1;
                continue;
            }
            out.push(Midpoint {
                cell: ci,
                face: f,
                face_length: len,
                point: q,
                moved_inside: moved,
            });
            added += 1;
        }
    }
    (out, discarded)
}

/// Consecutive perimeter vertices within `tol` of the last kept vertex, and
/// trailing vertices within `tol` of the first (RAS Commander
/// `GeomStorage.plan_2d_flow_area_perimeter`; the first of a pair is kept).
/// `ring` is closed; the returned indexes are into the open ring.
pub fn perimeter_near_duplicates(ring: &[Point], tol: f64) -> Vec<usize> {
    let open = &ring[..ring.len().saturating_sub(1)];
    let mut drop = Vec::new();
    let Some(&first) = open.first() else {
        return drop;
    };
    let mut last = first;
    let mut kept = vec![0usize];
    for (i, &p) in open.iter().enumerate().skip(1) {
        if geom::distance(p, last) <= tol {
            drop.push(i);
        } else {
            kept.push(i);
            last = p;
        }
    }
    while kept.len() > 1 {
        let i = *kept.last().unwrap();
        if geom::distance(open[i], first) <= tol {
            kept.pop();
            drop.push(i);
        } else {
            break;
        }
    }
    drop.sort_unstable();
    drop
}

fn close(open: &[Point]) -> Vec<Point> {
    let mut v = open.to_vec();
    if let Some(&p) = v.first() {
        v.push(p);
    }
    v
}

fn decision_opts(opts: &LegacyOptions, ropts: &RepairOptions) -> LegacyOptions {
    LegacyOptions {
        hec_host: TargetHost::RasMapper,
        hec_face_checks: opts.hec_face_checks || ropts.hec_face_checks,
        ..opts.clone()
    }
}

/// Run the repair rounds (see the module docs). `seeds` are RAS Mapper's
/// in-memory seeds (generated seeds unrounded; stored seeds as read). When the
/// rounds complete, the returned seeds are the final RAS Mapper mesh's cell
/// centres rounded to the text field, and the mesh is the one HEC-RAS compiles
/// from them. `generated` says whether they came from seed generation (the boundary-seed
/// pre-pass applies only to those). `perimeter` is closed and
/// counter-clockwise.
pub fn repair_legacy(
    seeds: &[Point],
    generated: bool,
    perimeter: &[Point],
    lines: &[Vec<Point>],
    opts: &LegacyOptions,
    ropts: &RepairOptions,
) -> Result<RepairOutcome, PipelineError> {
    repair_legacy_inner(seeds, generated, perimeter, lines, opts, ropts, true)
        .map(|(outcome, _)| outcome)
}

fn repair_legacy_inner(
    seeds: &[Point],
    generated: bool,
    perimeter: &[Point],
    lines: &[Vec<Point>],
    opts: &LegacyOptions,
    ropts: &RepairOptions,
    use_tin_cache: bool,
) -> Result<(RepairOutcome, legacy::mesh_tin::TinReuseStats), PipelineError> {
    let mut seeds = seeds.to_vec();
    let mut ring = perimeter.to_vec();
    let mut fixes: Vec<String> = Vec::new();
    let mut decisions: Vec<Value> = Vec::new();
    let mut perimeter_repairs: Vec<Value> = Vec::new();
    let seed_count_before = seeds.len();
    let mut dopts = decision_opts(opts, ropts);

    if generated && ropts.remove_boundary_seeds {
        let before = seeds.len();
        let keep = strictly_inside_all(&seeds, &ring);
        let removed: Vec<Value> = seeds
            .iter()
            .enumerate()
            .filter(|(i, _)| !keep[*i])
            .map(|(i, p)| json!({"index": i, "x": p[0], "y": p[1]}))
            .collect();
        if !removed.is_empty() {
            let mut k = keep.iter();
            seeds.retain(|_| *k.next().unwrap_or(&false));
            let tag = format!("removed_{}_outside_or_boundary_seeds", removed.len());
            decisions.push(json!({
                "iteration": 0, "state": "PreMesh", "action": "boundary_seed_removal",
                "fix": tag, "seed_count_before": before, "seed_count_after": seeds.len(),
                "removed_points": removed,
            }));
            fixes.push(tag);
        }
    }

    let ratios = ratio_ladder(opts.short_face_rel);
    let mut ratio_idx = 0usize;
    let mut midpoint_rounds = 0usize;
    let mut removed_total = 0usize;
    let mut iterations = 0usize;
    let mut stop: Option<String> = None;
    let mut last: Result<LegacyMesh, LegacyError> = Err(LegacyError::TooFewSeeds { count: 0 });
    let mut complete = false;
    let mut polygon_removed = 0usize;
    // Polygon-rule rounds come after `generate`'s rounds, as in RAS Commander,
    // so they extend the iteration allowance.
    let mut allowance = ropts.max_iterations;
    // No specific fix applies: raise the ratio (RAS Commander's `Ratio:a->b`
    // tier) or stop with `reason`.
    macro_rules! escalate_or_stop {
        ($it:expr, $state:expr, $reason:expr) => {{
            if ratio_idx + 1 < ratios.len() {
                let old = ratios[ratio_idx];
                ratio_idx += 1;
                dopts.short_face_rel = ratios[ratio_idx];
                if dopts.effective_short_face_rel.is_some() {
                    dopts.effective_short_face_rel = Some(
                        crate::settings::effective_min_face_length_ratio(ratios[ratio_idx]),
                    );
                }
                let tag = format!("Ratio:{}->{}", old, ratios[ratio_idx]);
                fixes.push(tag.clone());
                decisions.push(json!({
                    "iteration": $it, "state": $state, "action": "ratio_escalation",
                    "fix": tag, "reason": $reason,
                    "min_face_length_ratio_before": old,
                    "min_face_length_ratio_after": ratios[ratio_idx],
                    "seed_count_before": seeds.len(), "seed_count_after": seeds.len(),
                }));
                continue;
            }
            stop = Some($reason);
            break;
        }};
    }
    let mut tin_cache = use_tin_cache.then(legacy::mesh_tin::TinCache::new);
    let mut it = 0usize;
    loop {
        it += 1;
        if it > allowance {
            break;
        }
        iterations = it;
        last = super::prof::time("repair: mesh round", || {
            legacy::generate_with_lines_cached(&seeds, &ring, lines, &dopts, tin_cache.as_mut())
        });
        if super::prof::enabled() {
            if let Ok(m) = &last {
                eprintln!("[prof]   round {it}: {:?}", m.stats.timings_ms);
            } else {
                eprintln!("[prof]   round {it}: error");
            }
        }
        let before = seeds.len();
        match &last {
            Ok(mesh) => {
                let over: usize = mesh
                    .topology
                    .cells
                    .iter()
                    .filter(|c| c.len() > MAX_FACES_PER_CELL)
                    .count();
                if over == 0 {
                    let bad = if ropts.polygon_removal_budget > 0 {
                        super::prof::time("repair: non_simple_cells", || {
                            non_simple_cells(&mesh.topology)
                        })
                    } else {
                        Vec::new()
                    };
                    if bad.is_empty() {
                        complete = true;
                        break;
                    }
                    if polygon_removed + bad.len() > ropts.polygon_removal_budget
                        || seeds.len() - bad.len() < 3
                    {
                        stop = Some(format!(
                            "CellPolygon: {} cell(s) with a self-intersecting polygon exceed the remaining removal budget {}",
                            bad.len(),
                            ropts.polygon_removal_budget - polygon_removed
                        ));
                        break;
                    }
                    let removed: Vec<Value> = bad
                        .iter()
                        .map(|&c| json!({"generated_point_index": c, "x": seeds[c][0], "y": seeds[c][1],
                                         "reason_code": "no_polygon", "face_count": mesh.topology.cells[c].len()}))
                        .collect();
                    for &c in bad.iter().rev() {
                        seeds.remove(c);
                    }
                    polygon_removed += bad.len();
                    allowance += 1;
                    let tag = format!("CompiledPolygon:seed-removal(-{}pts)", bad.len());
                    fixes.push(tag.clone());
                    decisions.push(json!({
                        "iteration": it, "state": "Complete", "action": "cell_polygon_seed_removal",
                        "method": "compiled_polygon_omission_seed_removal",
                        "reason": "cell boundary polygon is not simple (faces cross or double back)",
                        "fix": tag, "index_basis": "input_seed_order_for_iteration",
                        "removed_points": removed,
                        "perimeter_changed": false, "features_changed": false,
                        "seed_count_before": before, "seed_count_after": seeds.len(),
                        "cumulative_removed": polygon_removed,
                        "remaining_budget": ropts.polygon_removal_budget - polygon_removed,
                    }));
                    continue;
                }
                if midpoint_rounds >= ropts.max_midpoint_rounds {
                    escalate_or_stop!(
                        it,
                        "MaxFacesPerCellExceeded",
                        format!(
                            "MaxFacesPerCellExceeded: {over} cell(s) above {MAX_FACES_PER_CELL} faces after {midpoint_rounds} midpoint rounds"
                        )
                    );
                }
                let (mids, discarded) = super::prof::time("repair: max_faces_midpoints", || {
                    max_faces_midpoints(&mesh.topology, &ring)
                });
                // RAS Commander keeps the midpoints in memory, unrounded, and
                // meshes them so in the following rounds (RAS Mapper's
                // point lists); the text is written once, at the end.
                let rounded: Vec<Point> = mids.iter().map(|m| m.point).collect();
                let existing: HashSet<(u64, u64)> = seeds
                    .iter()
                    .map(|p| (p[0].to_bits(), p[1].to_bits()))
                    .collect();
                let mut added = Vec::new();
                let mut added_json = Vec::new();
                let mut dup = 0;
                for (m, q) in mids.iter().zip(&rounded) {
                    if existing.contains(&(q[0].to_bits(), q[1].to_bits())) || added.contains(q) {
                        dup += 1;
                        continue;
                    }
                    added.push(*q);
                    added_json.push(json!({
                        "cell": m.cell, "face": m.face, "face_length": m.face_length,
                        "x": q[0], "y": q[1], "moved_inside": m.moved_inside,
                    }));
                }
                if added.is_empty() {
                    escalate_or_stop!(
                        it,
                        "MaxFacesPerCellExceeded",
                        format!(
                            "MaxFacesPerCellExceeded: {over} cell(s) above {MAX_FACES_PER_CELL} faces and no new midpoint"
                        )
                    );
                }
                midpoint_rounds += 1;
                let n_inset = mids.iter().filter(|m| m.moved_inside).count();
                let tag = format!("MaxFaces:midpoints(+{}pts)", added.len());
                fixes.push(tag.clone());
                if n_inset > 0 {
                    fixes.push(format!("MaxFaces:perimeter-inset({n_inset})"));
                }
                seeds.extend(added.iter().copied());
                decisions.push(json!({
                    "iteration": it, "state": "MaxFacesPerCellExceeded",
                    "action": "max_faces_midpoints", "fix": tag,
                    "cells_over_limit": over, "midpoint_round": midpoint_rounds,
                    "inset": n_inset, "discarded_outside": discarded, "already_present": dup,
                    "seed_count_before": before, "seed_count_after": seeds.len(),
                    "added_points": added_json,
                }));
            }
            Err(e) => {
                let state = hec_state(e);
                let detail = e.to_string();
                match e {
                    LegacyError::DuplicateSeed { .. } => {
                        let mut seen: HashSet<(u64, u64)> = HashSet::default();
                        let mut removed = Vec::new();
                        let mut kept = Vec::with_capacity(seeds.len());
                        for (i, p) in seeds.iter().enumerate() {
                            // -0.0 and +0.0 are the same coordinate.
                            let k = ((p[0] + 0.0).to_bits(), (p[1] + 0.0).to_bits());
                            if seen.insert(k) {
                                kept.push(*p);
                            } else {
                                removed.push(json!({"index": i, "x": p[0], "y": p[1]}));
                            }
                        }
                        seeds = kept;
                        let tag = format!("DuplicatePoints:dedupe(-{}pts,tol=0)", removed.len());
                        fixes.push(tag.clone());
                        decisions.push(json!({
                            "iteration": it, "state": state, "mesher_error": detail,
                            "action": "duplicate_seed_removal", "fix": tag,
                            "index_basis": "input_seed_order_for_iteration",
                            "seed_count_before": before, "seed_count_after": seeds.len(),
                            "removed_points": removed,
                        }));
                    }
                    LegacyError::DuplicatePoints { seeds: bad } => {
                        // RAS Commander: `DuplicatePoints` with bad indexes
                        // removes those seeds, in one round, keeping the order.
                        let mut bad: Vec<usize> = bad.iter().map(|&i| i as usize).collect();
                        bad.sort_unstable();
                        bad.dedup();
                        if bad.is_empty() || bad.iter().any(|&c| c >= seeds.len()) {
                            stop =
                                Some(format!("{state}: no removable seed identified ({detail})"));
                            break;
                        }
                        if seeds.len() - bad.len() < 3 {
                            stop = Some(format!("{state}: removal would leave fewer than 3 seeds"));
                            break;
                        }
                        let removed: Vec<Value> = bad
                            .iter()
                            .map(|&c| json!({"generated_point_index": c, "x": seeds[c][0], "y": seeds[c][1]}))
                            .collect();
                        for &c in bad.iter().rev() {
                            seeds.remove(c);
                        }
                        let tag = format!("DuplicatePoints:bad-index-removal(-{}pts)", bad.len());
                        fixes.push(tag.clone());
                        decisions.push(json!({
                            "iteration": it, "state": state, "mesher_error": detail,
                            "action": "duplicate_bad_index_removal", "fix": tag,
                            "index_basis": "input_seed_order_for_iteration",
                            "seed_count_before": before, "seed_count_after": seeds.len(),
                            "removed_points": removed,
                        }));
                    }
                    LegacyError::SeedOutsidePerimeter { .. } => {
                        let open = &ring[..ring.len() - 1];
                        let rix = legacy::ringindex::RingIndex::new(open);
                        let keep = crate::par::map(seeds.len(), 4096, |i| rix.inside(seeds[i]));
                        let removed: Vec<Value> = seeds
                            .iter()
                            .enumerate()
                            .filter(|(i, _)| !keep[*i])
                            .map(|(i, p)| json!({"index": i, "x": p[0], "y": p[1]}))
                            .collect();
                        if removed.is_empty() {
                            stop = Some(format!("{state}: no outside seed identified ({detail})"));
                            break;
                        }
                        let mut k = keep.iter();
                        seeds.retain(|_| *k.next().unwrap_or(&false));
                        let tag =
                            format!("PointsOutsidePerimeter:seed-removal(-{}pts)", removed.len());
                        fixes.push(tag.clone());
                        decisions.push(json!({
                            "iteration": it, "state": state, "mesher_error": detail,
                            "action": "outside_seed_removal", "fix": tag,
                            "index_basis": "input_seed_order_for_iteration",
                            "seed_count_before": before, "seed_count_after": seeds.len(),
                            "removed_points": removed,
                        }));
                    }
                    LegacyError::DisconnectedCell { .. }
                    | LegacyError::PinchedCell { .. }
                    | LegacyError::EmptyCell { .. }
                    | LegacyError::FacePerimeterConnection { .. } => {
                        // As HEC-RAS reports them: every named cell at once.
                        let mut cells: Vec<usize> = match e {
                            LegacyError::FacePerimeterConnection { cells } => {
                                cells.iter().map(|&c| c as usize).collect()
                            }
                            LegacyError::DisconnectedCell { cell, .. }
                            | LegacyError::PinchedCell { cell }
                            | LegacyError::EmptyCell { cell } => vec![*cell],
                            _ => Vec::new(),
                        };
                        cells.sort_unstable();
                        cells.dedup();
                        if cells.is_empty() || cells.iter().any(|&c| c >= seeds.len()) {
                            stop =
                                Some(format!("{state}: no removable seed identified ({detail})"));
                            break;
                        }
                        if removed_total + cells.len() > ropts.seed_removal_budget {
                            stop = Some(format!(
                                "{state}: {} seed(s) to remove exceed the remaining removal budget {} ({detail})",
                                cells.len(),
                                ropts.seed_removal_budget - removed_total
                            ));
                            break;
                        }
                        if seeds.len() - cells.len() < 3 {
                            stop = Some(format!("{state}: removal would leave fewer than 3 seeds"));
                            break;
                        }
                        let removed: Vec<Value> = cells
                            .iter()
                            .map(|&c| json!({"generated_point_index": c, "x": seeds[c][0], "y": seeds[c][1]}))
                            .collect();
                        for &c in cells.iter().rev() {
                            seeds.remove(c);
                        }
                        removed_total += cells.len();
                        let tag = format!("{state}:native-seed-removal(-{}pts)", cells.len());
                        fixes.push(tag.clone());
                        decisions.push(json!({
                            "iteration": it, "state": state, "mesher_error": detail,
                            "action": "identified_seed_removal",
                            "method": "native_identified_generated_seed_removal",
                            "fix": tag, "index_basis": "input_seed_order_for_iteration",
                            "removed_points": removed,
                            "perimeter_changed": false, "features_changed": false,
                            "seed_count_before": before, "seed_count_after": seeds.len(),
                            "cumulative_removed": removed_total,
                            "remaining_budget": ropts.seed_removal_budget - removed_total,
                        }));
                    }
                    LegacyError::PerimeterSelfIntersection { .. }
                    | LegacyError::DegeneratePerimeter { .. }
                    | LegacyError::InconsistentClipping { .. }
                    | LegacyError::InconsistentPerimeterParts { .. }
                    | LegacyError::PerimeterNotCrossed => {
                        let bad = perimeter_near_duplicates(&ring, PERIMETER_NEAR_DUPLICATE_TOL);
                        let open = &ring[..ring.len() - 1];
                        if bad.is_empty() || open.len() - bad.len() < 3 {
                            escalate_or_stop!(
                                it,
                                state,
                                format!(
                                    "{state}: no near-duplicate perimeter vertex to remove ({detail})"
                                )
                            );
                        }
                        let new_open: Vec<Point> = open
                            .iter()
                            .enumerate()
                            .filter(|(i, _)| bad.binary_search(i).is_err())
                            .map(|(_, p)| *p)
                            .collect();
                        let new_ring = close(&new_open);
                        let tag = format!("Perim:remove(-{}pts)", bad.len());
                        let disp = bad
                            .iter()
                            .map(|&i| ring_distance(open[i], &new_ring))
                            .fold(0.0, f64::max);
                        let rec = json!({
                            "iteration": it, "state": state, "mesher_error": detail,
                            "action": "perimeter_near_duplicate_removal", "fix": tag,
                            "tolerance": PERIMETER_NEAR_DUPLICATE_TOL,
                            "removed_vertices": bad.iter().map(|&i| json!({"index": i, "x": open[i][0], "y": open[i][1]})).collect::<Vec<_>>(),
                            "vertex_count_before": open.len(), "vertex_count_after": new_open.len(),
                            "max_vertex_displacement": disp,
                            "area_change": geom::signed_area(&new_ring).abs() - geom::signed_area(&ring).abs(),
                        });
                        fixes.push(tag);
                        perimeter_repairs.push(rec.clone());
                        decisions.push(rec);
                        ring = new_ring;
                    }
                    _ => {
                        escalate_or_stop!(it, state, format!("{state}: no repair rule ({detail})"));
                    }
                }
            }
        }
    }
    let tin_reuse_stats = tin_cache
        .as_ref()
        .map(legacy::mesh_tin::TinCache::stats)
        .unwrap_or_default();
    if super::prof::enabled() && use_tin_cache {
        eprintln!(
            "[prof] repair tin reuse: full={} ratio={} add_only={} ckpt={} fallback={}",
            tin_reuse_stats.full_builds,
            tin_reuse_stats.ratio_reuses,
            tin_reuse_stats.add_only_continuations,
            tin_reuse_stats.checkpoint_resumes,
            tin_reuse_stats.guard_fallbacks,
        );
    }
    // Release cached TIN snapshots before the final text-rounded Ras.exe rebuild
    // so peak working set does not retain repair checkpoints alongside the final mesh.
    drop(tin_cache);

    if !complete && stop.is_none() {
        stop = Some(format!(
            "max iterations ({}) reached before a complete mesh",
            ropts.max_iterations
        ));
    }
    // RAS Commander writes the text from the final RAS Mapper mesh: its cell
    // centres (`Cells Center Coordinate`, the seeds after HEC's TIN
    // translation), each rounded once to the 16-character field
    // (`_patch_text_seeds`). HEC-RAS then compiles the mesh from that text, so
    // the mesh is rebuilt from the written seeds with `Ras.exe`'s arithmetic
    // (identical decisions, possibly other numbering).
    if complete {
        let decided = seeds.clone();
        if let Ok(decision) = &last {
            let centres = &decision.topology.centers;
            if centres.len() == seeds.len() {
                seeds = text::round_points(centres)?;
            } else {
                seeds = text::round_points(&seeds)?;
            }
        }
        // RAS Mapper's own mesh (`--numbering rasmapper`) is the decision
        // mesh itself, built from the in-memory seeds; only `Ras.exe`
        // recompiles from the text.
        // The mesher reads the host only through `tin_arithmetic`. When the
        // written seeds are the decision seeds bit for bit and both hosts use
        // the same arithmetic (above 5500 cells), the rebuild would reproduce
        // the decision mesh exactly, so it is skipped.
        let same_seeds = decided.len() == seeds.len()
            && decided
                .iter()
                .zip(&seeds)
                .all(|(a, b)| a[0].to_bits() == b[0].to_bits() && a[1].to_bits() == b[1].to_bits());
        if opts.hec_host != TargetHost::RasMapper
            && !(same_seeds
                && opts.hec_host.tin_arithmetic(seeds.len())
                    == dopts.hec_host.tin_arithmetic(seeds.len()))
        {
            let fopts = LegacyOptions {
                short_face_rel: dopts.short_face_rel,
                hec_face_checks: dopts.hec_face_checks,
                ..opts.clone()
            };
            last = super::prof::time("repair: final host rebuild", || {
                legacy::generate_with_lines(&seeds, &ring, lines, &fopts)
            });
        }
    }
    let final_state = match &last {
        Ok(m)
            if m.topology
                .cells
                .iter()
                .all(|c| c.len() <= MAX_FACES_PER_CELL)
                && (ropts.polygon_removal_budget == 0 || complete) =>
        {
            "Complete"
        }
        Ok(m)
            if m.topology
                .cells
                .iter()
                .all(|c| c.len() <= MAX_FACES_PER_CELL) =>
        {
            "CellPolygon"
        }
        Ok(_) => "MaxFacesPerCellExceeded",
        Err(e) => hec_state(e),
    };
    let perimeter_changed = !perimeter_repairs.is_empty();
    let ratio_changed = ratio_idx > 0;
    let evidence = json!({
        "schema": REPAIR_SCHEMA,
        "applicable": true,
        "options": ropts.json(),
        "seed_source": if generated { "generated" } else { "stored" },
        "seed_count_before": seed_count_before,
        "seed_count_after": seeds.len(),
        "seeds_added": decisions.iter().filter_map(|d| d["added_points"].as_array()).map(Vec::len).sum::<usize>(),
        "seeds_removed": decisions.iter().filter_map(|d| d["removed_points"].as_array()).map(Vec::len).sum::<usize>(),
        "iterations": iterations,
        "fixes_applied": fixes,
        "final_state": final_state,
        "complete": complete,
        "stopped": stop,
        "perimeter_changed": perimeter_changed,
        "perimeter_repairs": perimeter_repairs,
        "min_face_length_ratio": {"start": ratios[0], "final": dopts.short_face_rel, "changed": ratio_changed, "ladder": ratios},
        "decisions": decisions,
    });
    Ok((
        RepairOutcome {
            mesh: last,
            seeds,
            perimeter: ring,
            perimeter_changed,
            min_face_length_ratio: dopts.short_face_rel,
            ratio_changed,
            fixes_applied: fixes,
            evidence,
        },
        tin_reuse_stats,
    ))
}

/// Pairs of faces whose polylines cross (the validator's `face_crossing`),
/// with the real cells on either side of them, in face order.
pub fn crossing_face_cells(m: &MeshTopology) -> Vec<([usize; 2], Vec<usize>)> {
    let opts = crate::validate::ValidationOptions {
        max_examples: usize::MAX,
        ..Default::default()
    };
    let r = crate::validate::validate_legacy(m, &opts);
    let n_real = m.n_real_cells() as u32;
    let mut out = Vec::new();
    for f in r.findings.iter().filter(|f| f.code == "face_crossing") {
        // "faces {a} and {b} intersect"
        let nums: Vec<usize> = f
            .message
            .split(|c: char| !c.is_ascii_digit())
            .filter_map(|t| t.parse().ok())
            .collect();
        let [a, b] = nums[..] else { continue };
        let mut cells: Vec<usize> = [a, b]
            .iter()
            .flat_map(|&i| [m.faces[i].cell0, m.faces[i].cell1])
            .filter(|&c| c < n_real)
            .map(|c| c as usize)
            .collect();
        cells.sort_unstable();
        cells.dedup();
        out.push(([a, b], cells));
    }
    out.sort();
    out
}

/// Manifest section for a mode the repair does not apply to.
pub fn not_applicable(reason: &str) -> Value {
    json!({"schema": REPAIR_SCHEMA, "applicable": false, "reason": reason})
}

/// Decision parity against a reference fixture whose stored seeds are RAS
/// Mapper's seeds followed by the seeds RAS Commander's repair appended
/// (`GeomMesh.generate` appends MaxFaces midpoints in order).
///
/// The repair runs on RAS Mapper's seeds: the first `kept` stored seeds, with
/// RAS Commander's removals (`removed_reference`, `(input index, point)`) put
/// back. The report compares the seeds it adds and removes with RAS
/// Commander's, in order, within `tol`.
pub fn compare_fixture(
    fx: &crate::fixture::ReferenceFixture,
    kept: usize,
    removed_reference: &[(usize, Point)],
    with_regions: bool,
    ropts: &RepairOptions,
    tol: f64,
    start_ratio: Option<f64>,
) -> Result<Value, String> {
    use crate::legacy::compare::{enforced_lines, enforced_lines_with_regions};
    use crate::settings::LegacyMeshSettings;
    let inputs = fx.inputs.as_ref().ok_or("fixture has no mesher inputs")?;
    let stored = &inputs.seed_points;
    if kept > stored.len() {
        return Err(format!(
            "--kept-seeds {kept} exceeds the {} stored seeds",
            stored.len()
        ));
    }
    let mut input: Vec<Point> = stored[..kept].to_vec();
    let mut back: Vec<&(usize, Point)> = removed_reference.iter().collect();
    back.sort_by_key(|r| r.0);
    for (i, p) in back {
        if *i > input.len() {
            return Err(format!("--removed index {i} is beyond the input seeds"));
        }
        input.insert(*i, *p);
    }
    let reference_added: Vec<Point> = stored[kept..].to_vec();
    let settings =
        LegacyMeshSettings::from_fixture(inputs).map_err(|e| format!("mesh settings: {e}"))?;
    let mut opts = LegacyOptions::from_settings(&settings);
    if let Some(r) = start_ratio {
        opts.short_face_rel = r;
    }
    opts.si_units = fx
        .provenance
        .units_system
        .to_ascii_uppercase()
        .contains("SI");
    let lines = if with_regions {
        enforced_lines_with_regions(inputs)
    } else {
        enforced_lines(inputs)
    };
    let perimeter = super::ccw_closed(&inputs.perimeter);
    let out = repair_legacy(&input, false, &perimeter, &lines, &opts, ropts)
        .map_err(|e| e.to_string())?;
    let xy = |v: &Value| {
        [
            v["x"].as_f64().unwrap_or(f64::NAN),
            v["y"].as_f64().unwrap_or(f64::NAN),
        ]
    };
    let mut ours_added: Vec<Point> = Vec::new();
    let mut ours_removed: Vec<(usize, Point)> = Vec::new();
    for d in out.evidence["decisions"].as_array().into_iter().flatten() {
        for a in d["added_points"].as_array().into_iter().flatten() {
            ours_added.push(xy(a));
        }
        for r in d["removed_points"].as_array().into_iter().flatten() {
            let i = r["generated_point_index"]
                .as_u64()
                .or(r["index"].as_u64())
                .unwrap_or(u64::MAX) as usize;
            ours_removed.push((i, xy(r)));
        }
    }
    let near = |a: Point, b: Point| geom::distance(a, b) <= tol;
    let in_order = ours_added.len() == reference_added.len()
        && ours_added
            .iter()
            .zip(&reference_added)
            .all(|(a, b)| near(*a, *b));
    let matched_any_order = ours_added
        .iter()
        .filter(|a| reference_added.iter().any(|b| near(**a, *b)))
        .count();
    let max_diff = ours_added
        .iter()
        .zip(&reference_added)
        .map(|(a, b)| geom::distance(*a, *b))
        .fold(0.0, f64::max);
    let removed_match = ours_removed.len() == removed_reference.len()
        && ours_removed
            .iter()
            .zip(removed_reference)
            .all(|(a, b)| a.0 == b.0 && near(a.1, b.1));
    let final_seeds_equal =
        out.seeds.len() == stored.len() && out.seeds.iter().zip(stored).all(|(a, b)| near(*a, *b));
    let cells = out.mesh.as_ref().map(|m| m.topology.n_real_cells()).ok();
    let crossings = out
        .mesh
        .as_ref()
        .map(|m| crossing_face_cells(&m.topology))
        .unwrap_or_default();
    Ok(json!({
        "fixture": {"source_file": fx.provenance.source_file, "area": fx.provenance.area, "stored_seeds": stored.len(), "cells": fx.cell_count},
        "input_seeds": input.len(),
        "enforced_lines": lines.len(),
        "with_region_boundaries": with_regions,
        "tolerance": tol,
        "reference": {"added": reference_added.len(), "removed": removed_reference.len()},
        "fast_mesh": {"added": ours_added.len(), "removed": ours_removed.len(), "fixes_applied": out.fixes_applied, "final_state": out.evidence["final_state"], "cells": cells},
        "added_in_order": in_order,
        "added_matched_any_order": matched_any_order,
        "added_max_ordered_difference": max_diff,
        "removed_match": removed_match,
        "final_seed_list_equal": final_seeds_equal,
        "crossing_faces": crossings.iter().map(|c| json!({"faces": c.0, "cells": c.1})).collect::<Vec<_>>(),
        "reference_removed_cells": out.mesh.as_ref().ok().map(|m| removed_reference.iter().map(|(i, _)| {
            let ring = &m.topology.cells[*i];
            let faces: Vec<Value> = (0..ring.len()).map(|t| {
                let (a, b) = (ring[t], ring[(t + 1) % ring.len()]);
                let f = m.topology.faces.iter().position(|f| (f.a == a && f.b == b) || (f.a == b && f.b == a));
                json!({"face": f, "a": m.topology.facepoints[a as usize], "b": m.topology.facepoints[b as usize],
                       "interior": f.map(|f| m.topology.faces[f].interior.clone())})
            }).collect();
            json!({"cell": i, "center": m.topology.centers[*i], "area": geom::signed_area(&m.topology.ring_points(*i)), "faces": faces})
        }).collect::<Vec<_>>()),
        "final_validation": out.mesh.as_ref().ok().map(|m| {
            let r = crate::validate::validate_legacy(&m.topology, &crate::validate::ValidationOptions::default());
            r.counts.iter().map(|(k, v)| (k.to_string(), json!(v.1))).collect::<serde_json::Map<_, _>>()
        }),
        "decisions_equal": in_order && removed_match,
        "repair": out.evidence,
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn square(n: f64) -> Vec<Point> {
        vec![[0.0, 0.0], [n, 0.0], [n, n], [0.0, n], [0.0, 0.0]]
    }

    #[test]
    fn inset_matches_ras_commander_cases() {
        // tests/test_geom_mesh.py: a perimeter face midpoint (10, 0) of a
        // 20-long face moves to (10, 0.2).
        let r = square(100.0);
        let (q, moved) = inset_perimeter_midpoint([10.0, 0.0], 20.0, &r);
        assert!(moved);
        assert!((q[0] - 10.0).abs() < 1e-12 && (q[1] - 0.2).abs() < 1e-12);
        // Zero face length uses the nearest segment's length (100 → 1.0).
        let (q, _) = inset_perimeter_midpoint([10.0, 0.0], 0.0, &r);
        assert!((q[1] - 1.0).abs() < 1e-12);
        // Already far enough inside: unchanged.
        assert_eq!(
            inset_perimeter_midpoint([50.0, 50.0], 20.0, &r),
            ([50.0, 50.0], false)
        );
        // A narrow neck the inset point leaves: unchanged (caller discards).
        let neck = vec![[0.0, 0.0], [10.0, 0.0], [10.0, 0.1], [0.0, 0.1], [0.0, 0.0]];
        let (q, moved) = inset_perimeter_midpoint([5.0, 0.0], 20.0, &neck);
        assert!(!moved && q == [5.0, 0.0]);
    }

    #[test]
    fn near_duplicate_perimeter_vertices() {
        let r = vec![
            [0.0, 0.0],
            [1e-7, 0.0],
            [10.0, 0.0],
            [10.0, 10.0],
            [0.0, 10.0],
            [0.0, 5e-7],
            [0.0, 0.0],
        ];
        assert_eq!(perimeter_near_duplicates(&r, 1e-6), vec![1, 5]);
        assert!(perimeter_near_duplicates(&square(1.0), 1e-6).is_empty());
    }

    #[test]
    fn indexed_strict_inside_matches_brute_force() {
        let mut ring: Vec<Point> = (0..40)
            .map(|k| {
                let a = k as f64 * std::f64::consts::TAU / 40.0;
                let r = if k % 2 == 0 { 100.0 } else { 37.5 };
                [(r * a.cos()).round(), (r * a.sin()).round()]
            })
            .collect();
        ring.push(ring[0]);
        let mut pts: Vec<Point> = Vec::new();
        for i in -110..=110 {
            for j in -110..=110 {
                pts.push([i as f64, j as f64 * 0.97]);
            }
        }
        // Vertices and points on edges: on the ring, so not strictly inside.
        pts.extend(ring.iter().copied());
        pts.push([
            (ring[0][0] + ring[1][0]) / 2.0,
            (ring[0][1] + ring[1][1]) / 2.0,
        ]);
        let fast = strictly_inside_all(&pts, &ring);
        for (p, f) in pts.iter().zip(&fast) {
            assert_eq!(*f, strictly_inside(*p, &ring), "{p:?}");
        }
    }

    #[test]
    fn ring_simplicity() {
        assert!(ring_is_simple(&[
            [0.0, 0.0],
            [1.0, 0.0],
            [1.0, 1.0],
            [0.0, 1.0]
        ]));
        // Bow tie.
        assert!(!ring_is_simple(&[
            [0.0, 0.0],
            [1.0, 1.0],
            [1.0, 0.0],
            [0.0, 1.0]
        ]));
        // A spike that crosses the next edge (Cummins low-detail cell 473's shape).
        assert!(!ring_is_simple(&[
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 10.0],
            [0.5, 10.0],
            [0.6, -0.5],
            [0.2, 0.2],
        ]));
        // Doubling back along the next edge.
        assert!(!ring_is_simple(&[
            [0.0, 0.0],
            [2.0, 0.0],
            [1.0, 0.0],
            [1.0, 1.0]
        ]));
    }

    #[test]
    fn ratio_ladder_follows_generate() {
        assert_eq!(ratio_ladder(0.05), vec![0.05, 0.10, 0.15, 0.25]);
        assert_eq!(ratio_ladder(0.0025), vec![0.0025, 0.05, 0.10, 0.15, 0.25]);
        assert_eq!(ratio_ladder(0.3), vec![0.3]);
        assert_eq!(format!("Ratio:{}->{}", 0.05, 0.1), "Ratio:0.05->0.1");
    }

    #[test]
    fn hec_state_names() {
        assert_eq!(
            hec_state(&LegacyError::DisconnectedCell { cell: 1, loops: 2 }),
            "FacePerimeterConnectionError"
        );
        assert_eq!(
            hec_state(&LegacyError::EmptyCell { cell: 1 }),
            "CellMinFaceError"
        );
        assert_eq!(
            hec_state(&LegacyError::FacePerimeterConnection { cells: vec![3, 1] }),
            "FacePerimeterConnectionError"
        );
        assert_eq!(
            hec_state(&LegacyError::CellAreaTotal { cell: None }),
            "CellAreaTotalError"
        );
        assert_eq!(
            hec_state(&LegacyError::DisconnectedGraphs { cells: vec![7] }),
            "DisconnectedGraphs"
        );
        assert!(RepairOptions::default().hec_face_checks);
        assert_eq!(
            hec_state(&LegacyError::DuplicateSeed {
                first: 0,
                second: 1
            }),
            "DuplicatePoints"
        );
    }

    #[test]
    fn duplicate_and_outside_seeds_are_removed() {
        let per = vec![
            [0.0, 0.0],
            [100.0, 0.0],
            [100.0, 100.0],
            [0.0, 100.0],
            [0.0, 0.0],
        ];
        let mut seeds = Vec::new();
        for i in 0..10 {
            for j in 0..10 {
                seeds.push([5.0 + 10.0 * i as f64, 5.0 + 10.0 * j as f64]);
            }
        }
        seeds.push([25.0, 25.0]); // exact duplicate of a lattice seed
        seeds.push([150.0, 50.0]); // outside
        let out = repair_legacy(
            &seeds,
            false,
            &per,
            &[],
            &LegacyOptions::default(),
            &RepairOptions::default(),
        )
        .unwrap();
        assert!(out.mesh.is_ok(), "{:?}", out.mesh.err());
        assert_eq!(out.seeds.len(), 100);
        assert_eq!(out.evidence["final_state"], "Complete");
        let fixes: Vec<&str> = out.fixes_applied.iter().map(String::as_str).collect();
        assert!(
            fixes.contains(&"DuplicatePoints:dedupe(-1pts,tol=0)"),
            "{fixes:?}"
        );
        assert!(
            fixes.contains(&"PointsOutsidePerimeter:seed-removal(-1pts)"),
            "{fixes:?}"
        );
    }

    #[test]
    fn boundary_generated_seeds_are_dropped_first() {
        let per = square(100.0);
        let mut seeds = vec![[0.0, 50.0]]; // on the perimeter
        for i in 0..5 {
            for j in 0..5 {
                seeds.push([10.0 + 20.0 * i as f64, 10.0 + 20.0 * j as f64]);
            }
        }
        let out = repair_legacy(
            &seeds,
            true,
            &per,
            &[],
            &LegacyOptions::default(),
            &RepairOptions::default(),
        )
        .unwrap();
        assert_eq!(out.fixes_applied[0], "removed_1_outside_or_boundary_seeds");
        assert_eq!(out.seeds.len(), 25);
        assert!(out.mesh.is_ok());
    }

    /// A jittered 9-seed ring around one seed inside a square lattice: the
    /// center cell has 9 sides.
    pub(crate) fn nine_sided_seeds() -> (Vec<Point>, Vec<Point>) {
        let c = [50.0, 50.0];
        let mut seeds = vec![c];
        for k in 0..9 {
            let a = std::f64::consts::TAU * k as f64 / 9.0;
            let r = 10.0;
            seeds.push([c[0] + r * a.cos(), c[1] + r * a.sin()]);
        }
        for k in 0..15 {
            let a = std::f64::consts::TAU * (k as f64 + 0.37) / 15.0;
            let r = 21.0 + 0.11 * (k % 3) as f64;
            seeds.push([c[0] + r * a.cos(), c[1] + r * a.sin()]);
        }
        for i in 0..11 {
            for j in 0..11 {
                let p = [5.0 + 9.0 * i as f64 + 0.01 * j as f64, 5.0 + 9.0 * j as f64];
                if geom::distance(p, c) > 30.0 {
                    seeds.push(p);
                }
            }
        }
        (seeds, square(100.0))
    }

    #[test]
    fn max_faces_midpoints_take_two_longest_straight_faces() {
        let (seeds, per) = nine_sided_seeds();
        let mesh = legacy::generate_with_lines(&seeds, &per, &[], &LegacyOptions::default())
            .expect("mesh");
        assert_eq!(mesh.topology.cells[0].len(), 9);
        let (mids, discarded) = max_faces_midpoints(&mesh.topology, &per);
        assert_eq!(discarded, 0);
        let own: Vec<&Midpoint> = mids.iter().filter(|m| m.cell == 0).collect();
        assert_eq!(own.len(), 2);
        assert!(own[0].face_length >= own[1].face_length);
        // Each midpoint is the face's chord midpoint.
        for m in &mids {
            let f = &mesh.topology.faces[m.face];
            let (a, b) = (
                mesh.topology.facepoints[f.a as usize],
                mesh.topology.facepoints[f.b as usize],
            );
            assert!(geom::distance(m.point, [(a[0] + b[0]) / 2.0, (a[1] + b[1]) / 2.0]) < 1e-12);
        }
        // The repair loop converges and keeps every input seed, in order.
        let out = repair_legacy(
            &seeds,
            false,
            &per,
            &[],
            &LegacyOptions::default(),
            &RepairOptions::default(),
        )
        .unwrap();
        assert_eq!(out.evidence["final_state"], "Complete", "{}", out.evidence);
        // The written seeds are the final RAS Mapper mesh's cell centres in
        // text form (as `GeomMesh.generate` writes them): every input seed is
        // kept, in order, within the text rounding.
        for (q, p) in out.seeds.iter().zip(&seeds) {
            assert!(geom::distance(*q, *p) < 1e-6, "{q:?} {p:?}");
            assert_eq!(text::round_points(&[*q]).unwrap()[0], *q);
        }
        assert!(out.seeds.len() > seeds.len());
    }

    fn assert_repair_matches_from_scratch(
        label: &str,
        seeds: &[Point],
        generated: bool,
        per: &[Point],
        lines: &[Vec<Point>],
        opts: &LegacyOptions,
        ropts: &RepairOptions,
    ) -> (RepairOutcome, legacy::mesh_tin::TinReuseStats) {
        let (cached, stats) =
            repair_legacy_inner(seeds, generated, per, lines, opts, ropts, true).unwrap();
        let (scratch, _) =
            repair_legacy_inner(seeds, generated, per, lines, opts, ropts, false).unwrap();
        assert_eq!(cached.seeds.len(), scratch.seeds.len(), "{label}: seed len");
        for (i, (a, b)) in cached.seeds.iter().zip(&scratch.seeds).enumerate() {
            assert_eq!(
                (a[0].to_bits(), a[1].to_bits()),
                (b[0].to_bits(), b[1].to_bits()),
                "{label}: seed[{i}] bits"
            );
        }
        assert_eq!(cached.perimeter, scratch.perimeter, "{label}: perimeter");
        assert_eq!(
            cached.perimeter_changed, scratch.perimeter_changed,
            "{label}: perimeter_changed"
        );
        assert_eq!(
            cached.min_face_length_ratio, scratch.min_face_length_ratio,
            "{label}: ratio"
        );
        assert_eq!(
            cached.ratio_changed, scratch.ratio_changed,
            "{label}: ratio_changed"
        );
        assert_eq!(
            cached.fixes_applied, scratch.fixes_applied,
            "{label}: fixes"
        );
        assert_eq!(cached.evidence, scratch.evidence, "{label}: evidence");
        match (&cached.mesh, &scratch.mesh) {
            (Ok(mc), Ok(ms)) => {
                assert_eq!(mc.topology.cells, ms.topology.cells, "{label}: cells");
                assert_eq!(
                    mc.topology.faces.len(),
                    ms.topology.faces.len(),
                    "{label}: faces len"
                );
                for (i, (fc, fs)) in mc.topology.faces.iter().zip(&ms.topology.faces).enumerate() {
                    assert_eq!(
                        (fc.a, fc.b, fc.cell0, fc.cell1, &fc.interior),
                        (fs.a, fs.b, fs.cell0, fs.cell1, &fs.interior),
                        "{label}: face[{i}]"
                    );
                }
                assert_eq!(
                    mc.topology.facepoints.len(),
                    ms.topology.facepoints.len(),
                    "{label}: facepoints len"
                );
                for (i, (a, b)) in mc
                    .topology
                    .facepoints
                    .iter()
                    .zip(&ms.topology.facepoints)
                    .enumerate()
                {
                    assert_eq!(
                        (a[0].to_bits(), a[1].to_bits()),
                        (b[0].to_bits(), b[1].to_bits()),
                        "{label}: fp[{i}] bits"
                    );
                }
                assert_eq!(mc.layout, ms.layout, "{label}: layout");
            }
            (Err(ec), Err(es)) => assert_eq!(ec, es, "{label}: err"),
            (c, s) => panic!(
                "{label}: mesh ok/err mismatch: {:?} vs {:?}",
                c.is_ok(),
                s.is_ok()
            ),
        }
        (cached, stats)
    }

    #[test]
    fn rank3_add_only_rounds_match_from_scratch() {
        let (seeds, per) = nine_sided_seeds();
        let (out, stats) = assert_repair_matches_from_scratch(
            "add_only",
            &seeds,
            false,
            &per,
            &[],
            &LegacyOptions::default(),
            &RepairOptions::default(),
        );
        assert_eq!(out.evidence["final_state"], "Complete");
        assert!(
            stats.add_only_continuations >= 1,
            "expected add-only TIN continuation: {stats:?}"
        );
    }

    #[test]
    fn rank3_ratio_bump_reuses_full_tin_and_matches_from_scratch() {
        let (seeds, per) = nine_sided_seeds();
        let ropts = RepairOptions {
            max_midpoint_rounds: 0,
            ..Default::default()
        };
        let (out, stats) = assert_repair_matches_from_scratch(
            "ratio_bump",
            &seeds,
            false,
            &per,
            &[],
            &LegacyOptions::default(),
            &ropts,
        );
        assert!(
            out.fixes_applied.iter().any(|f| f.starts_with("Ratio:")),
            "expected ratio escalation: {:?}",
            out.fixes_applied
        );
        assert!(
            stats.ratio_reuses >= 1,
            "expected full TIN reuse on ratio bump: {stats:?}"
        );
    }

    #[test]
    fn rank3_seed_removal_checkpoint_matches_from_scratch() {
        // 1000 x 600 rectangle with an outside slot (`tests/legacy_disconnected.rs`
        // layout): dropping [575, 375] creates a FacePerimeterConnection error on
        // Round 1. Order the lattice so the offending cells sit in the late suffix
        // (after the 75% checkpoint), exercising checkpoint resume on Round 2.
        let rel = vec![
            [0.0, 0.0],
            [1000.0, 0.0],
            [1000.0, 600.0],
            [528.0, 600.0],
            [528.0, 160.0],
            [488.0, 160.0],
            [488.0, 600.0],
            [0.0, 600.0],
            [0.0, 0.0],
        ];
        let mut early = Vec::new();
        let mut late = Vec::new();
        let mut y = 575.0;
        while y > 0.0 {
            let mut x = 25.0;
            while x < 1000.0 {
                let p = [x, y];
                if strictly_inside(p, &rel) && ring_distance(p, &rel) > 12.4 && p != [575.0, 375.0]
                {
                    if (440.0..=610.0).contains(&x) && (200.0..=450.0).contains(&y) {
                        late.push(p);
                    } else {
                        early.push(p);
                    }
                }
                x += 50.0;
            }
            y -= 50.0;
        }
        let mut seeds = early;
        seeds.extend(late);
        let (out, stats) = assert_repair_matches_from_scratch(
            "seed_removal_ckpt",
            &seeds,
            false,
            &rel,
            &[],
            &LegacyOptions::default(),
            &RepairOptions::default(),
        );
        assert!(
            out.fixes_applied
                .iter()
                .any(|f| f.starts_with("FacePerimeterConnectionError:native-seed-removal")),
            "expected FacePerimeterConnection removal: {:?}",
            out.fixes_applied
        );
        assert!(
            stats.checkpoint_resumes >= 1,
            "expected late-suffix checkpoint resume: {stats:?}"
        );
        assert!(
            stats.guard_fallbacks >= 1 && stats.ratio_reuses >= 1,
            "expected subsequent fallback and ratio reuse on slot trajectory: {stats:?}"
        );

        // Also test near-duplicate seed removal (DuplicatePoints) in the late suffix.
        let mut dup_seeds = Vec::new();
        for j in 0..10 {
            for i in 0..10 {
                dup_seeds.push([5.0 + 10.0 * i as f64, 95.0 - 10.0 * j as f64]);
            }
        }
        // Near-duplicate (within filter_tol ~0.014, not exact duplicate) at index 98.
        dup_seeds.insert(98, [dup_seeds[10][0] + 0.002, dup_seeds[10][1]]);
        let (out_dup, stats_dup) = assert_repair_matches_from_scratch(
            "dup_points_ckpt",
            &dup_seeds,
            false,
            &square(100.0),
            &[],
            &LegacyOptions::default(),
            &RepairOptions::default(),
        );
        assert_eq!(out_dup.evidence["final_state"], "Complete");
        assert!(
            out_dup
                .fixes_applied
                .iter()
                .any(|f| f.starts_with("DuplicatePoints:bad-index-removal")),
            "{:?}",
            out_dup.fixes_applied
        );
        assert!(stats_dup.checkpoint_resumes >= 1, "{stats_dup:?}");
    }

    #[test]
    fn rank3_codex_repro_error_precedence_matches_from_scratch() {
        // Independent-review regression reproducer: a slotted 8-vertex perimeter
        // with 14 seeds where index 13 is a near-duplicate of index 0, AND Voronoi
        // clipping produces `InconsistentClipping` before HEC's late TIN error is
        // translated (`hec_or` keeps `InconsistentClipping` when `tin.is_err()`).
        // Cached generation and cached repair MUST preserve exact error precedence.
        let perimeter = vec![
            [0.0, 0.0],
            [100.0, 0.0],
            [100.0, 100.0],
            [49.996646135000304, 100.0],
            [49.996646135000304, 24.111749075672883],
            [39.72191553605337, 24.111749075672883],
            [39.72191553605337, 100.0],
            [0.0, 100.0],
        ];
        let seeds = vec![
            [32.413807491915094, 46.554455096480275],
            [33.84954951190854, 16.06157423874681],
            [9.675317701997832, 55.320966888002175],
            [74.25611944604252, 70.12666918144768],
            [65.19690890563345, 95.235264400176],
            [63.8256492753992, 8.671454296035485],
            [56.337725497082204, 3.246663409430728],
            [51.49154723698174, 48.287391311461036],
            [26.106796562153068, 26.96072427427243],
            [82.36921403271201, 62.748598608957664],
            [66.24777036712145, 68.27961481840853],
            [16.925005038237007, 46.32608403120906],
            [64.10918857585777, 49.29536679290931],
            [32.41480749191509, 46.554455096480275],
        ];

        // 1. Direct generation call with `hec_face_checks: true` must return
        //    the identical `InconsistentClipping` error (not `DuplicatePoints`).
        let direct_opts = LegacyOptions {
            hec_face_checks: true,
            ..Default::default()
        };
        let mut cache = legacy::mesh_tin::TinCache::new();
        let err_ref =
            legacy::generate_with_lines(&seeds, &perimeter, &[], &direct_opts).unwrap_err();
        let err_cached = legacy::generate_with_lines_cached(
            &seeds,
            &perimeter,
            &[],
            &direct_opts,
            Some(&mut cache),
        )
        .unwrap_err();
        assert_eq!(err_cached, err_ref, "direct error precedence mismatch");
        assert!(
            matches!(err_cached, LegacyError::InconsistentClipping { .. }),
            "expected InconsistentClipping, got {err_cached:?}"
        );

        // 2. Full repair trajectory must keep all 14 seeds, escalate ratios
        //    identically, and finish with the identical `InconsistentClipping`
        //    error and per-round decision log.
        let (out, _stats) = assert_repair_matches_from_scratch(
            "codex_repro_precedence",
            &seeds,
            false,
            &perimeter,
            &[],
            &LegacyOptions::default(),
            &RepairOptions::default(),
        );
        assert_eq!(out.seeds.len(), 14, "repair must keep all 14 seeds");
        assert!(
            matches!(out.mesh, Err(LegacyError::InconsistentClipping { .. })),
            "expected InconsistentClipping at end of repair, got {:?}",
            out.mesh.as_ref().err()
        );
    }

    #[test]
    fn rank3_randomized_repair_matches_from_scratch_every_round() {
        // Deterministic xorshift64 PRNG for repeatable randomized differential
        // testing of cached vs from-scratch repair across every round's
        // decision, verdict, error precedence, and final mesh.
        struct Rng(u64);
        impl Rng {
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

        let mut rng = Rng(0xC0DE_7010_0103_ABCD);
        let mut total_stats = legacy::mesh_tin::TinReuseStats::default();
        let mut saw_complete = false;
        let mut saw_inconsistent_clipping = false;
        let mut saw_fpc_fix = false;
        let mut saw_dup_fix = false;

        for case in 0..30usize {
            // Mix slotted/notched perimeters (like the error-precedence reproducer)
            // with square perimeters and varied seed layouts.
            let slotted = case % 2 == 0;
            let per = if slotted {
                let slot_x = rng.range(30.0, 60.0);
                let slot_w = rng.range(5.0, 14.0);
                let slot_y = rng.range(18.0, 55.0);
                vec![
                    [0.0, 0.0],
                    [100.0, 0.0],
                    [100.0, 100.0],
                    [slot_x + slot_w, 100.0],
                    [slot_x + slot_w, slot_y],
                    [slot_x, slot_y],
                    [slot_x, 100.0],
                    [0.0, 100.0],
                ]
            } else {
                square(100.0)
            };

            let mut seeds: Vec<Point> = Vec::new();
            match case % 3 {
                0 => {
                    // Random interior scatter (12..32 seeds) + occasional near-dup
                    // to provoke clipping vs DuplicatePoints vs FacePerimeterConnection races.
                    let target = 12 + (rng.next_u64() as usize % 21);
                    let mut attempts = 0;
                    while seeds.len() < target && attempts < 2000 {
                        attempts += 1;
                        let p = [rng.range(1.5, 98.5), rng.range(1.5, 98.5)];
                        if strictly_inside(p, &per)
                            && ring_distance(p, &per) > 0.6
                            && seeds.iter().all(|&q| geom::distance(p, q) > 0.2)
                        {
                            seeds.push(p);
                        }
                    }
                    if seeds.len() >= 6 && (case % 4 == 0 || case % 4 == 2) {
                        let base = seeds[rng.next_u64() as usize % (seeds.len() / 2)];
                        let near = [base[0] + 0.001, base[1] + 0.0005];
                        if strictly_inside(near, &per) {
                            let pos = if case % 4 == 0 {
                                seeds.len()
                            } else {
                                (seeds.len() / 4).max(1)
                            };
                            seeds.insert(pos, near);
                        }
                    }
                }
                1 => {
                    // Structured grid inside the perimeter with random dropped
                    // cells and optional late near-duplicate (exercises checkpoints
                    // and FPC removals).
                    let step = if case % 6 == 1 { 10.0 } else { 12.5 };
                    let mut y = 100.0 - 0.5 * step;
                    while y > 0.0 {
                        let mut x = 0.5 * step;
                        while x < 100.0 {
                            let p = [x, y];
                            if strictly_inside(p, &per) && ring_distance(p, &per) > 1.2 {
                                // Drop ~10% randomly to introduce irregular cells.
                                if rng.f01() > 0.10 {
                                    seeds.push(p);
                                }
                            }
                            x += step;
                        }
                        y -= step;
                    }
                    if seeds.len() >= 20 && case % 4 == 1 {
                        let base = seeds[seeds.len() / 3];
                        let near = [base[0] + 0.0015, base[1]];
                        if strictly_inside(near, &per) {
                            let ins = (seeds.len() * 19) / 20;
                            seeds.insert(ins, near);
                        }
                    }
                }
                _ => {
                    // 9-sided hub in a square or slightly perturbed grid (exercises
                    // MaxFaces:midpoints add-only + extent-ratio 99->101 fallback).
                    let (mut hub_seeds, _) = nine_sided_seeds();
                    if case % 6 == 2 {
                        hub_seeds.truncate(99);
                    }
                    // Filter to current perimeter and ensure valid scatter.
                    seeds = hub_seeds
                        .into_iter()
                        .filter(|&p| strictly_inside(p, &per) && ring_distance(p, &per) > 0.5)
                        .collect();
                }
            }
            if seeds.len() < 5 {
                continue;
            }

            let opts = LegacyOptions {
                hec_host: if case % 5 == 0 {
                    legacy::TargetHost::RasExe
                } else {
                    legacy::TargetHost::RasMapper
                },
                ..Default::default()
            };
            let ropts = RepairOptions {
                max_midpoint_rounds: if case % 7 == 0 { 0 } else { 5 },
                ..Default::default()
            };
            let generated = case % 3 == 1;
            let label = format!("rand_case_{case}");
            let (out, stats) = assert_repair_matches_from_scratch(
                &label,
                &seeds,
                generated,
                &per,
                &[],
                &opts,
                &ropts,
            );
            total_stats.full_builds += stats.full_builds;
            total_stats.ratio_reuses += stats.ratio_reuses;
            total_stats.add_only_continuations += stats.add_only_continuations;
            total_stats.checkpoint_resumes += stats.checkpoint_resumes;
            total_stats.guard_fallbacks += stats.guard_fallbacks;

            if out.evidence["final_state"] == "Complete" {
                saw_complete = true;
            }
            if matches!(out.mesh, Err(LegacyError::InconsistentClipping { .. })) {
                saw_inconsistent_clipping = true;
            }
            if out
                .fixes_applied
                .iter()
                .any(|f| f.starts_with("FacePerimeterConnectionError:"))
            {
                saw_fpc_fix = true;
            }
            if out
                .fixes_applied
                .iter()
                .any(|f| f.starts_with("DuplicatePoints:"))
            {
                saw_dup_fix = true;
            }
        }

        // Full TIN reuse on a ratio escalation is pinned by
        // `rank3_ratio_bump_reuses_full_tin_and_matches_from_scratch` and the
        // slot-trajectory test. The random cases reached it only through
        // Voronoi edges that re-enter the area, which mesh since HEC's
        // first-crossing rule (`legacy::drop_reentries`), so it is not
        // required here.
        assert!(
            total_stats.full_builds >= 10
                && total_stats.add_only_continuations >= 1
                && total_stats.checkpoint_resumes >= 1
                && total_stats.guard_fallbacks >= 1,
            "randomized suite must exercise every TinCache path: {total_stats:?}"
        );
        assert!(
            saw_complete && saw_dup_fix && (saw_fpc_fix || saw_inconsistent_clipping),
            "randomized suite coverage: complete={saw_complete} dup={saw_dup_fix} fpc={saw_fpc_fix} clip={saw_inconsistent_clipping}"
        );
    }

    #[test]
    fn rank3_guard_failure_falls_back_cleanly_to_full_rebuild() {
        // 1. Crossing extent-ratio threshold (n = 99 -> n = 101 after MaxFaces midpoints)
        //    changes `frame`, so the bit-equal frame guard must fail on Round 2 and
        //    fall back to a full rebuild matching from-scratch bit-for-bit.
        let (mut seeds_99, per) = nine_sided_seeds();
        seeds_99.truncate(99);
        assert_eq!(seeds_99.len(), 99);
        let (out_mbr, stats_mbr) = assert_repair_matches_from_scratch(
            "ratio_mbr_frame_fallback",
            &seeds_99,
            false,
            &per,
            &[],
            &LegacyOptions::default(),
            &RepairOptions::default(),
        );
        assert_eq!(out_mbr.evidence["final_state"], "Complete");
        assert!(
            stats_mbr.guard_fallbacks >= 1,
            "expected guard fallback when crossing extent-ratio threshold: {stats_mbr:?}"
        );
        assert!(stats_mbr.full_builds >= 2, "{stats_mbr:?}");

        // 2. Early-index near-duplicate removal (index 5 < 75% checkpoint): Round 1
        //    aborts before any checkpoint is saved; Round 2 does a clean full rebuild
        //    matching from-scratch bit-for-bit.
        let mut seeds = Vec::new();
        for j in 0..10 {
            for i in 0..10 {
                seeds.push([5.0 + 10.0 * i as f64, 95.0 - 10.0 * j as f64]);
            }
        }
        seeds.insert(5, [seeds[0][0] + 0.002, seeds[0][1]]);
        let (out, stats) = assert_repair_matches_from_scratch(
            "early_removal_fallback",
            &seeds,
            false,
            &square(100.0),
            &[],
            &LegacyOptions::default(),
            &RepairOptions::default(),
        );
        assert_eq!(out.evidence["final_state"], "Complete");
        assert!(stats.full_builds >= 2, "{stats:?}");
    }

    #[test]
    fn rank2_repair_helpers_match_single_threaded() {
        let (seeds, per) = nine_sided_seeds();
        let mesh = legacy::generate_with_lines(&seeds, &per, &[], &LegacyOptions::default())
            .expect("mesh");
        let t = &mesh.topology;
        let (mid1, disc1) = crate::par::with_threads(1, || max_faces_midpoints(t, &per));
        let (mid8, disc8) = crate::par::with_threads(8, || max_faces_midpoints(t, &per));
        assert_eq!(mid1.len(), mid8.len());
        assert_eq!(disc1, disc8);
        for (a, b) in mid1.iter().zip(&mid8) {
            assert_eq!(a.cell, b.cell);
            assert_eq!(a.face, b.face);
            assert_eq!(a.point, b.point);
        }
        let ns1 = crate::par::with_threads(1, || non_simple_cells(t));
        let ns8 = crate::par::with_threads(8, || non_simple_cells(t));
        assert_eq!(ns1, ns8);
        let mut pts = seeds.clone();
        pts.push([-50.0, -50.0]);
        pts.push([0.0, 0.0]);
        let si1 = crate::par::with_threads(1, || strictly_inside_all(&pts, &per));
        let si8 = crate::par::with_threads(8, || strictly_inside_all(&pts, &per));
        assert_eq!(si1, si8);
    }
}
