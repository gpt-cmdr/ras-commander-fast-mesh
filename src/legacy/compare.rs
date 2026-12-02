//! Compare a generated legacy mesh with the HEC-RAS-written mesh of a fixture.
//!
//! Cells correspond by seed: generated cell `i` is built from seed `i`, and the
//! HEC-RAS real cell `i` has seed `i` as its computational center. Facepoints and
//! faces have no shared numbering, so they are matched geometrically (facepoints)
//! or by the pair of real cells they separate (interior faces).

use super::seeds::{self, SeedOptions, SeedOrigin, SeedSet};
use super::{BuildStats, LegacyError, LegacyMesh, LegacyOptions};
use crate::fixture::{MesherInputs, ReferenceFixture};
use crate::geom::{self, Point};
use crate::settings::LegacyMeshSettings;
use crate::topology::MeshTopology;
use crate::validate::{self, ValidationOptions};
use std::collections::{BTreeMap, HashMap};
use std::fmt;

/// Which seeds the generated mesh is built from.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SeedMode {
    /// HEC-RAS's stored `Cell Points` (isolates the mesher from seed generation).
    Stored,
    /// Seeds generated from the perimeter and settings (end to end).
    Generated,
    /// HEC-RAS's `Cells Center Coordinate`: the points its TIN was built
    /// from (after a translate-and-back round trip). For meshes RAS Mapper
    /// built from freshly generated points these carry full precision, while
    /// the stored `.g##` text keeps 8 decimals; only HEC's triangle order
    /// ([`super::mesh_tin`]) can tell the two apart.
    Centers,
}

#[derive(Debug, Clone)]
pub struct CompareOptions {
    /// Absolute coordinate tolerance (projected units) for "matching" vertices.
    pub tol: f64,
    /// Internal mesher constants. `short_face_rel` is replaced by the area's
    /// `Min Face Length Ratio` setting unless `short_face_override` is set.
    pub mesher: LegacyOptions,
    pub short_face_override: Option<f64>,
    pub seed_mode: SeedMode,
    pub seed: SeedOptions,
    /// Also enforce refinement-region boundaries as mesh lines, as RAS
    /// Mapper's own mesh build does ([`enforced_lines_with_regions`]). Off by
    /// default: HEC-RAS 7.0.1's saved-point compile and `GeomMesh.generate`
    /// do not pass region polygons to the mesh constructor.
    pub enforce_region_boundaries: bool,
}

impl Default for CompareOptions {
    fn default() -> Self {
        Self {
            tol: 1e-6,
            mesher: LegacyOptions::default(),
            short_face_override: None,
            seed_mode: SeedMode::Stored,
            seed: SeedOptions::default(),
            enforce_region_boundaries: false,
        }
    }
}

/// Generated seeds against HEC-RAS's stored seeds (positions within `tol`).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct SeedComparison {
    pub generated: usize,
    pub stored: usize,
    /// Stored seeds with a generated seed within `tol`.
    pub stored_matched: usize,
    /// Generated seeds with a stored seed within `tol`.
    pub generated_matched: usize,
    /// Seeds equal in position and index.
    pub same_index: usize,
    /// (matched, total) generated lattice/region seeds.
    pub lattice: (usize, usize),
    /// (matched, total) generated breakline seeds.
    pub breakline: (usize, usize),
    /// Largest distance of a matched pair.
    pub max_matched_deviation: f64,
    pub stats: seeds::SeedStats,
}

/// Distribution summary of non-negative values.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Dist {
    pub n: usize,
    pub p50: f64,
    pub p90: f64,
    pub p99: f64,
    pub max: f64,
}

impl Dist {
    pub fn of(mut v: Vec<f64>) -> Self {
        if v.is_empty() {
            return Self::default();
        }
        v.sort_by(f64::total_cmp);
        let q = |f: f64| v[((v.len() - 1) as f64 * f).round() as usize];
        Self {
            n: v.len(),
            p50: q(0.5),
            p90: q(0.9),
            p99: q(0.99),
            max: v[v.len() - 1],
        }
    }
}

impl fmt::Display for Dist {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "n={} p50={:.3e} p90={:.3e} p99={:.3e} max={:.3e}",
            self.n, self.p50, self.p90, self.p99, self.max
        )
    }
}

#[derive(Debug, Clone, Default)]
pub struct Comparison {
    pub label: String,
    /// Mesh-generation settings used, when the fixture carries inputs.
    pub settings: Option<LegacyMeshSettings>,
    pub seed_mode: Option<SeedMode>,
    pub seed_comparison: Option<SeedComparison>,
    pub seed_error: Option<String>,
    /// Parts of the enforced polyline (breaklines, region boundaries, structures).
    pub enforced_lines: usize,
    /// Generated cells with a corresponding HEC-RAS cell (same seed).
    pub cells_matched: usize,
    pub spacing: f64,
    pub tol: f64,
    pub stats: BuildStats,
    // Counts (ours, hec).
    pub cells: (usize, usize),
    pub faces: (usize, usize),
    pub interior_faces: (usize, usize),
    pub perimeter_faces: (usize, usize),
    pub facepoints: (usize, usize),
    pub perimeter_facepoints: (usize, usize),
    pub perimeter_interior_points: (usize, usize),
    pub max_sides: (usize, usize),
    /// Cells with equal side count.
    pub cells_same_sides: usize,
    /// Cells with equal side count and every vertex within `tol` of a HEC vertex (and back).
    pub cells_exact: usize,
    /// Interior cells (no perimeter face in either mesh) exact / total.
    pub interior_cells_exact: (usize, usize),
    /// Per-cell symmetric vertex Hausdorff distance.
    pub cell_vertex_distance: Dist,
    /// Interior cells only.
    pub interior_cell_vertex_distance: Dist,
    /// |area_ours - area_hec| / area_hec per cell (chord rings).
    pub cell_area_rel_diff: Dist,
    /// Hausdorff thresholds (fraction of spacing) -> cells within.
    pub cells_within: Vec<(f64, usize)>,
    /// Facepoints matched within `tol` (hec->ours, ours->hec).
    pub facepoints_matched: (usize, usize),
    /// HEC facepoint -> nearest generated facepoint distance.
    pub facepoint_distance: Dist,
    /// Real-real adjacency (cell pair) multiset comparison.
    pub adjacency_common: usize,
    pub adjacency_ours_only: usize,
    pub adjacency_hec_only: usize,
    /// Chord length / spacing of faces present only in one mesh.
    pub ours_only_face_rel_length: Dist,
    pub hec_only_face_rel_length: Dist,
    /// Shortest interior face / spacing in each mesh.
    pub min_interior_face_rel: (f64, f64),
    /// Cells whose number of perimeter faces differs.
    pub cells_perimeter_face_count_differs: usize,
    /// Perimeter facepoints lying on (within `tol` of) a perimeter polygon vertex.
    pub perimeter_facepoints_on_vertex: (usize, usize),
    pub validation_errors: usize,
    pub validation_codes: Vec<(String, usize)>,
    pub examples: Vec<String>,
    /// HDF tables derived from the generated mesh against HEC-RAS's, compared
    /// exactly (only when cells correspond by index).
    pub tables: Vec<crate::conformance::TableResult>,
    /// The generated mesh carries HEC-RAS's numbering.
    pub hec_numbering: bool,
}

/// Uniform-grid point index with an exact nearest-point query.
pub(crate) struct PointGrid {
    cell: f64,
    map: HashMap<(i64, i64), Vec<usize>>,
    /// Key bounds of the populated buckets.
    bounds: Option<(i64, i64, i64, i64)>,
}

impl PointGrid {
    pub(crate) fn new(pts: &[Point], cell: f64) -> Self {
        let mut map: HashMap<(i64, i64), Vec<usize>> = HashMap::new();
        let cell = if cell.is_finite() && cell > 0.0 {
            cell
        } else {
            1.0
        };
        let mut bounds: Option<(i64, i64, i64, i64)> = None;
        for (i, p) in pts.iter().enumerate() {
            let k = Self::key(cell, *p);
            bounds = Some(match bounds {
                None => (k.0, k.1, k.0, k.1),
                Some((x0, y0, x1, y1)) => (x0.min(k.0), y0.min(k.1), x1.max(k.0), y1.max(k.1)),
            });
            map.entry(k).or_default().push(i);
        }
        Self { cell, map, bounds }
    }
    fn key(cell: f64, p: Point) -> (i64, i64) {
        // Saturating float->int casts keep far or non-finite points in range.
        ((p[0] / cell).floor() as i64, (p[1] / cell).floor() as i64)
    }
    /// Exact nearest point. Rings of buckets are searched outward until the
    /// best distance found cannot be beaten by any unsearched bucket, or every
    /// populated bucket has been searched.
    pub(crate) fn nearest(&self, pts: &[Point], p: Point) -> Option<(usize, f64)> {
        let (x0, y0, x1, y1) = self.bounds?;
        let (kx, ky) = Self::key(self.cell, p);
        // Rings needed to cover every populated bucket from (kx, ky).
        let reach = [
            kx.saturating_sub(x0),
            x1.saturating_sub(kx),
            ky.saturating_sub(y0),
            y1.saturating_sub(ky),
        ]
        .into_iter()
        .max()
        .unwrap_or(0)
        .max(0);
        let mut best: Option<(usize, f64)> = None;
        let visit = |bx: i64, by: i64, best: &mut Option<(usize, f64)>| {
            for &i in self.map.get(&(bx, by)).into_iter().flatten() {
                let d = geom::distance(p, pts[i]);
                if best.is_none_or(|b| d < b.1 || (d == b.1 && i < b.0)) {
                    *best = Some((i, d));
                }
            }
        };
        let mut r: i64 = 0;
        loop {
            if r == 0 {
                visit(kx, ky, &mut best);
            } else if (2 * r + 1).saturating_mul(2 * r + 1) as usize > 4 * self.map.len() + 16 {
                // Sparse rings: scanning every bucket is cheaper and exact.
                for &(bx, by) in self.map.keys() {
                    if (bx - kx).abs().max((by - ky).abs()) >= r {
                        visit(bx, by, &mut best);
                    }
                }
                return best;
            } else {
                for t in -r..=r {
                    visit(kx + t, ky - r, &mut best);
                    visit(kx + t, ky + r, &mut best);
                }
                for t in -r + 1..r {
                    visit(kx - r, ky + t, &mut best);
                    visit(kx + r, ky + t, &mut best);
                }
            }
            // Any point in ring r+1 or beyond is at least r * cell away.
            if best.is_some_and(|b| b.1 <= r as f64 * self.cell) || r >= reach {
                return best;
            }
            r += 1;
        }
    }
}

fn hausdorff(a: &[Point], b: &[Point]) -> f64 {
    let one = |x: &[Point], y: &[Point]| {
        x.iter()
            .map(|p| {
                y.iter()
                    .map(|q| geom::distance(*p, *q))
                    .fold(f64::INFINITY, f64::min)
            })
            .fold(0.0, f64::max)
    };
    one(a, b).max(one(b, a))
}

fn adjacency(m: &MeshTopology) -> BTreeMap<(u32, u32), Vec<usize>> {
    let mut out: BTreeMap<(u32, u32), Vec<usize>> = BTreeMap::new();
    for (fi, f) in m.faces.iter().enumerate() {
        if !m.is_ghost(f.cell1) {
            out.entry((f.cell0.min(f.cell1), f.cell0.max(f.cell1)))
                .or_default()
                .push(fi);
        }
    }
    out
}

fn perimeter_faces_per_cell(m: &MeshTopology) -> Vec<usize> {
    let mut v = vec![0; m.n_real_cells()];
    for f in &m.faces {
        if m.is_ghost(f.cell1) {
            v[f.cell0 as usize] += 1;
        }
    }
    v
}

fn perimeter_facepoints(m: &MeshTopology) -> Vec<u32> {
    let mut v: Vec<u32> = m
        .faces
        .iter()
        .filter(|f| m.is_ghost(f.cell1))
        .flat_map(|f| [f.a, f.b])
        .collect();
    v.sort_unstable();
    v.dedup();
    v
}

/// Generated topology as JSON for external inspection (not a HEC-RAS format):
/// `facepoints`, `cells` (CCW rings), `centers` and `faces` (`a`, `b`, `cell0`,
/// `cell1`, `interior`; `cell1 >= cells.len()` is a ghost cell).
pub fn topology_json(m: &MeshTopology) -> serde_json::Value {
    let faces: Vec<serde_json::Value> = m
        .faces
        .iter()
        .map(|f| {
            serde_json::json!({
                "a": f.a, "b": f.b, "cell0": f.cell0, "cell1": f.cell1, "interior": f.interior
            })
        })
        .collect();
    serde_json::json!({
        "facepoints": m.facepoints,
        "cells": m.cells,
        "centers": m.centers,
        "faces": faces,
    })
}

/// Compare generated seeds with stored ones.
pub fn compare_seeds(set: &SeedSet, stored: &[Point], tol: f64, spacing: f64) -> SeedComparison {
    let gs = PointGrid::new(stored, spacing);
    let gg = PointGrid::new(&set.points, spacing);
    let mut c = SeedComparison {
        generated: set.points.len(),
        stored: stored.len(),
        stats: set.stats.clone(),
        ..Default::default()
    };
    for (i, (&p, o)) in set.points.iter().zip(&set.origin).enumerate() {
        let hit = gs.nearest(stored, p).filter(|b| b.1 <= tol);
        let is_bl = matches!(o, SeedOrigin::Breakline { .. });
        let slot = if is_bl {
            &mut c.breakline
        } else {
            &mut c.lattice
        };
        slot.1 += 1;
        if let Some((j, d)) = hit {
            slot.0 += 1;
            c.generated_matched += 1;
            c.max_matched_deviation = c.max_matched_deviation.max(d);
            c.same_index += (i == j) as usize;
        }
    }
    c.stored_matched = stored
        .iter()
        .filter(|&&p| gg.nearest(&set.points, p).is_some_and(|b| b.1 <= tol))
        .count();
    c
}

/// One feature as the mesh constructor receives it: its parts (`(start,
/// count)` into `points`; none means one part) joined in order into a single
/// polyline, each ring closed when `closed`.
///
/// RAS Mapper merges the constraint features with
/// the multipart-line merge, which starts one part per
/// feature and copies the feature's points into it. A multi-part feature's
/// parts therefore become one line, and the gap between them a segment of
/// it. Seed generation, by contrast, keeps the parts apart. Qualified on the
/// RAS Mapper 7.0.1 mesh of a two-part breakline (sg_f, see
/// `docs/legacy-mesher.md`).
fn feature_line(points: &[Point], parts: &[[i64; 2]], closed: bool) -> Option<Vec<Point>> {
    feature_line_min(points, parts, closed, 2)
}

/// [`feature_line`] keeping a line of at least `min_points` points (one-point
/// breaklines are parts of HEC's polyline, see [`lines_of`]).
fn feature_line_min(
    points: &[Point],
    parts: &[[i64; 2]],
    closed: bool,
    min_points: usize,
) -> Option<Vec<Point>> {
    let ranges: Vec<(usize, usize)> = if parts.is_empty() {
        vec![(0, points.len())]
    } else {
        parts
            .iter()
            .map(|&[s, c]| (s.max(0) as usize, c.max(0) as usize))
            .collect()
    };
    let mut line = Vec::new();
    for p in ranges.into_iter().filter_map(|(s, c)| points.get(s..s + c)) {
        line.extend_from_slice(p);
        if closed && p.len() >= 3 && p.first() != p.last() {
            line.push(p[0]);
        }
    }
    (line.len() >= min_points.max(1)).then_some(line)
}

/// The lines HEC-RAS 7.0.1 enforces when it compiles a mesh from saved
/// points: breaklines, then structure centerlines (SA/2D connections and
/// lateral structures), one line per feature ([`feature_line`]). Refinement regions shape the seeds only; their
/// polygons are not passed to the mesh constructor (verified on s5/s6, see
/// `docs/legacy-mesher.md`).
pub fn enforced_lines(inputs: &MesherInputs) -> Vec<Vec<Point>> {
    lines_of(inputs, false)
}

/// RAS Mapper's own merged polyline (`GetEnforceableBreaklines`): breakline
/// parts, then refinement-region boundaries (closed rings), then structure
/// centerlines. Used when RAS Mapper itself rebuilds the mesh with its
/// region layer loaded; not qualified against a written mesh.
pub fn enforced_lines_with_regions(inputs: &MesherInputs) -> Vec<Vec<Point>> {
    lines_of(inputs, true)
}

/// One-point breakline parts are kept: they have no segment, but HEC's
/// polyline counts them as parts, which changes how it labels crossings (see
/// `construction::Lines`).
///
/// With `other_breaklines` (schema v5), every breakline of the file is
/// enforced in table order, as `Ras.exe` passes them.
fn lines_of(inputs: &MesherInputs, regions: bool) -> Vec<Vec<Point>> {
    let mut out = Vec::new();
    let mut bls: Vec<&crate::fixture::Breakline> = inputs
        .breaklines
        .iter()
        .chain(&inputs.other_breaklines)
        .collect();
    if !inputs.other_breaklines.is_empty() {
        bls.sort_by_key(|b| b.index);
    }
    for b in bls {
        if b.points.is_empty() {
            out.push(Vec::new());
            continue;
        }
        out.extend(feature_line_min(&b.points, &b.parts, false, 1));
    }
    if regions {
        for r in &inputs.refinement_regions {
            out.extend(feature_line(&r.points, &r.parts, true));
        }
    }
    for s in &inputs.structures {
        out.extend(feature_line(&s.points, &s.parts, false));
    }
    out
}

/// The area's perimeter as parts: the shared `Polygon` tables when they hold
/// several parts (`[start, count]` rows), otherwise the per-area perimeter.
fn perimeter_parts(
    perimeter: &[Point],
    points: &[Point],
    parts: &[[i64; 2]],
) -> Result<Vec<Vec<Point>>, String> {
    if parts.len() <= 1 {
        return Ok(vec![perimeter.to_vec()]);
    }
    parts
        .iter()
        .map(|&[start, count]| {
            usize::try_from(start)
                .ok()
                .zip(usize::try_from(count).ok())
                .and_then(|(s, n)| points.get(s..s.checked_add(n)?))
                .map(<[Point]>::to_vec)
                .ok_or_else(|| format!("polygon part [{start}, {count}] out of range"))
        })
        .collect()
}

/// Generate from the fixture's inputs and compare with its HEC-RAS mesh.
///
/// Settings come from the fixture ([`LegacyMeshSettings::from_fixture`]): the
/// carried `.g##` text when present, otherwise the HDF attributes. Seeds are
/// generated in both modes so the seed comparison is always reported; in
/// [`SeedMode::Stored`] the mesh is built from HEC-RAS's stored seeds, with
/// breakline chords mapped onto them by position.
pub fn compare_fixture(
    fx: &ReferenceFixture,
    opts: &CompareOptions,
) -> Result<(Comparison, LegacyMesh), String> {
    let inputs = fx
        .inputs
        .as_ref()
        .ok_or("fixture has no mesher inputs (schema v1); re-export with schema v2")?;
    let parts = perimeter_parts(
        &inputs.perimeter,
        &inputs.polygon_points,
        &inputs.polygon_parts,
    )?;
    let hec = fx
        .topology_with_hec_faces()
        .map_err(|e| format!("HEC topology: {e}"))?;
    let settings =
        LegacyMeshSettings::from_fixture(inputs).map_err(|e| format!("mesh settings: {e}"))?;
    let mut mesher = opts.mesher.clone();
    mesher.short_face_rel = opts
        .short_face_override
        .unwrap_or(settings.min_face_length_ratio.value);
    mesher.si_units = fx
        .provenance
        .units_system
        .to_ascii_uppercase()
        .contains("SI");
    let lines = if opts.enforce_region_boundaries {
        enforced_lines_with_regions(inputs)
    } else {
        enforced_lines(inputs)
    };
    let spacing = settings.spacing_dx.value;
    let tol = opts.tol;
    let seed_set = seeds::generate_seeds(&inputs.perimeter, &settings, &opts.seed);
    let (seed_cmp, seed_error) = match &seed_set {
        Ok(set) => (
            Some(compare_seeds(set, &inputs.seed_points, tol, spacing)),
            None,
        ),
        Err(e) => (None, Some(e.to_string())),
    };
    let (mesh, cell_map) = match opts.seed_mode {
        SeedMode::Stored => {
            let mesh = super::generate_with_parts(&inputs.seed_points, &parts, &lines, &mesher)
                .map_err(|e: LegacyError| format!("legacy_701 generation: {e}"))?;
            (mesh, None)
        }
        SeedMode::Centers => {
            let centers = &fx.cells_center_coordinate[..fx.cell_count];
            let mesh = super::generate_with_parts(centers, &parts, &lines, &mesher)
                .map_err(|e: LegacyError| format!("legacy_701 generation: {e}"))?;
            (mesh, None)
        }
        SeedMode::Generated => {
            let set = seed_set.map_err(|e| format!("seed generation: {e}"))?;
            let mesh = super::generate_with_parts(&set.points, &parts, &lines, &mesher)
                .map_err(|e: LegacyError| format!("legacy_701 generation: {e}"))?;
            let g = PointGrid::new(&inputs.seed_points, spacing);
            let map: Vec<Option<u32>> = set
                .points
                .iter()
                .map(|&p| {
                    g.nearest(&inputs.seed_points, p)
                        .filter(|b| b.1 <= tol)
                        .map(|b| b.0 as u32)
                })
                .collect();
            (mesh, Some(map))
        }
    };
    let label = format!(
        "{} / {} ({})",
        fx.provenance.source_file, fx.provenance.area, fx.provenance.file_version
    );
    let mut c = compare_mapped(
        &label,
        &mesh,
        &hec,
        &inputs.perimeter,
        spacing,
        tol,
        cell_map.as_deref(),
    );
    c.settings = Some(settings);
    c.seed_mode = Some(opts.seed_mode);
    c.seed_comparison = seed_cmp;
    c.seed_error = seed_error;
    c.enforced_lines = lines.len();
    c.hec_numbering = mesh.stats.hec.hec_numbering;
    if cell_map.is_none() {
        c.tables = exact_tables(&mesh, fx)?;
    }
    Ok((c, mesh))
}

/// The generated mesh's HDF tables against the fixture's, exactly.
pub fn exact_tables(
    mesh: &LegacyMesh,
    fx: &ReferenceFixture,
) -> Result<Vec<crate::conformance::TableResult>, String> {
    let ours = crate::table_layout::derive_with(&mesh.topology, mesh.layout.as_ref())
        .map_err(|e| format!("tables: {e}"))?;
    Ok(crate::conformance::compare_exact(
        &ours,
        &mesh.topology.facepoints,
        &fx.hec_tables(),
        &fx.facepoints_coordinate,
    ))
}

/// Compare a generated mesh with a reference mesh whose real cell `i` corresponds to ours.
pub fn compare(
    label: &str,
    mesh: &LegacyMesh,
    hec: &MeshTopology,
    perimeter: &[Point],
    spacing: f64,
    tol: f64,
) -> Comparison {
    compare_mapped(label, mesh, hec, perimeter, spacing, tol, None)
}

/// [`compare`] with an explicit cell correspondence: `cell_map[i]` is the HEC
/// cell of generated cell `i` (`None`: no counterpart). `None` means identity.
pub fn compare_mapped(
    label: &str,
    mesh: &LegacyMesh,
    hec: &MeshTopology,
    perimeter: &[Point],
    spacing: f64,
    tol: f64,
    cell_map: Option<&[Option<u32>]>,
) -> Comparison {
    let map_cell = |ci: usize| -> Option<usize> {
        match cell_map {
            None => (ci < hec.n_real_cells()).then_some(ci),
            Some(m) => m.get(ci).copied().flatten().map(|v| v as usize),
        }
    };
    let ours = &mesh.topology;
    let mut c = Comparison {
        label: label.to_string(),
        spacing,
        tol,
        stats: mesh.stats.clone(),
        ..Default::default()
    };
    let per_o = perimeter_faces_per_cell(ours);
    let per_h = perimeter_faces_per_cell(hec);
    c.cells = (ours.n_real_cells(), hec.n_real_cells());
    c.faces = (ours.faces.len(), hec.faces.len());
    c.perimeter_faces = (ours.n_ghost_cells(), hec.n_ghost_cells());
    c.interior_faces = (
        c.faces.0 - c.perimeter_faces.0,
        c.faces.1 - c.perimeter_faces.1,
    );
    c.facepoints = (ours.facepoints.len(), hec.facepoints.len());
    let pfo = perimeter_facepoints(ours);
    let pfh = perimeter_facepoints(hec);
    c.perimeter_facepoints = (pfo.len(), pfh.len());
    let interior_pts = |m: &MeshTopology| m.faces.iter().map(|f| f.interior.len()).sum::<usize>();
    c.perimeter_interior_points = (interior_pts(ours), interior_pts(hec));
    c.max_sides = (
        ours.cells.iter().map(Vec::len).max().unwrap_or(0),
        hec.cells.iter().map(Vec::len).max().unwrap_or(0),
    );

    // Per-cell comparison by seed correspondence.
    let thresholds = [1e-6, 1e-3, 1e-2, 0.1, 0.5];
    let mut within = vec![0usize; thresholds.len()];
    let (mut haus, mut haus_int, mut area_rel) = (Vec::new(), Vec::new(), Vec::new());
    let mut interior_total = 0;
    #[allow(clippy::needless_range_loop)]
    for ci in 0..ours.n_real_cells() {
        let Some(hj) = map_cell(ci) else {
            continue;
        };
        c.cells_matched += 1;
        let (ro, rh) = (ours.ring_points(ci), hec.ring_points(hj));
        let h = hausdorff(&ro, &rh);
        let same = ro.len() == rh.len();
        c.cells_same_sides += same as usize;
        let exact = same && h <= tol;
        c.cells_exact += exact as usize;
        haus.push(h);
        for (k, t) in thresholds.iter().enumerate() {
            if h <= t * spacing {
                within[k] += 1;
            }
        }
        if per_o[ci] == 0 && per_h[hj] == 0 {
            interior_total += 1;
            c.interior_cells_exact.0 += exact as usize;
            haus_int.push(h);
            if !exact && c.examples.len() < 6 {
                c.examples.push(format!(
                    "interior cell {ci}: {} vs {} sides, hausdorff {h:.4e}",
                    ro.len(),
                    rh.len()
                ));
            }
        }
        let (ao, ah) = (geom::signed_area(&ro), geom::signed_area(&rh));
        if ah > 0.0 {
            area_rel.push((ao - ah).abs() / ah);
        }
        if per_o[ci] != per_h[hj] {
            c.cells_perimeter_face_count_differs += 1;
        }
    }
    c.interior_cells_exact.1 = interior_total;
    c.cell_vertex_distance = Dist::of(haus);
    c.interior_cell_vertex_distance = Dist::of(haus_int);
    c.cell_area_rel_diff = Dist::of(area_rel);
    c.cells_within = thresholds.iter().copied().zip(within).collect();

    // Facepoints.
    let go = PointGrid::new(&ours.facepoints, spacing);
    let gh = PointGrid::new(&hec.facepoints, spacing);
    let mut fp_d = Vec::with_capacity(hec.facepoints.len());
    for p in &hec.facepoints {
        let d = go
            .nearest(&ours.facepoints, *p)
            .map_or(f64::INFINITY, |b| b.1);
        c.facepoints_matched.0 += (d <= tol) as usize;
        fp_d.push(d);
    }
    for p in &ours.facepoints {
        let d = gh
            .nearest(&hec.facepoints, *p)
            .map_or(f64::INFINITY, |b| b.1);
        c.facepoints_matched.1 += (d <= tol) as usize;
    }
    c.facepoint_distance = Dist::of(fp_d);

    // Real-real adjacency.
    // Our adjacency keyed by HEC cell ids; pairs with an unmatched cell get
    // a key no HEC pair has.
    let mut ao: BTreeMap<(u32, u32), Vec<usize>> = BTreeMap::new();
    for (k, v) in adjacency(ours) {
        let key = match (map_cell(k.0 as usize), map_cell(k.1 as usize)) {
            (Some(a), Some(b)) => ((a.min(b)) as u32, (a.max(b)) as u32),
            _ => (u32::MAX, u32::MAX),
        };
        ao.entry(key).or_default().extend(v);
    }
    let ah = adjacency(hec);
    let (mut only_o, mut only_h) = (Vec::new(), Vec::new());
    for (k, fo) in &ao {
        let nh = ah.get(k).map_or(0, Vec::len);
        c.adjacency_common += fo.len().min(nh);
        for &fi in fo.iter().skip(nh) {
            only_o.push(ours.face_chord_length(fi) / spacing);
        }
    }
    for (k, fh) in &ah {
        let no = ao.get(k).map_or(0, Vec::len);
        for &fi in fh.iter().skip(no) {
            only_h.push(hec.face_chord_length(fi) / spacing);
            if c.examples.len() < 12 {
                c.examples.push(format!(
                    "HEC-only interior face {fi} between cells {k:?}, length {:.4e} x spacing",
                    hec.face_chord_length(fi) / spacing
                ));
            }
        }
    }
    c.adjacency_ours_only = only_o.len();
    c.adjacency_hec_only = only_h.len();
    c.ours_only_face_rel_length = Dist::of(only_o);
    c.hec_only_face_rel_length = Dist::of(only_h);
    let min_int = |m: &MeshTopology| {
        (0..m.faces.len())
            .filter(|&fi| !m.is_ghost(m.faces[fi].cell1))
            .map(|fi| m.face_chord_length(fi) / spacing)
            .fold(f64::INFINITY, f64::min)
    };
    c.min_interior_face_rel = (min_int(ours), min_int(hec));

    // Perimeter facepoints on perimeter polygon vertices.
    let gp = PointGrid::new(perimeter, spacing);
    let on_vertex = |m: &MeshTopology, ids: &[u32]| {
        ids.iter()
            .filter(|&&i| {
                gp.nearest(perimeter, m.facepoints[i as usize])
                    .is_some_and(|b| b.1 <= tol)
            })
            .count()
    };
    c.perimeter_facepoints_on_vertex = (on_vertex(ours, &pfo), on_vertex(hec, &pfh));

    let r = validate::validate_legacy(ours, &ValidationOptions::default());
    c.validation_errors = r.error_count();
    let mut codes: Vec<(String, usize)> = r
        .counts
        .iter()
        .map(|(k, (_, n))| (k.to_string(), *n))
        .collect();
    codes.sort();
    c.validation_codes = codes;
    c
}

impl fmt::Display for Comparison {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let pair = |f: &mut fmt::Formatter<'_>, k: &str, v: (usize, usize)| {
            let mark = if v.0 == v.1 { "" } else { "  (differs)" };
            writeln!(f, "  {k:<36} ours {:>7}  hec {:>7}{mark}", v.0, v.1)
        };
        writeln!(f, "{}", self.label)?;
        writeln!(
            f,
            "  spacing {} ; vertex tolerance {:.1e}",
            self.spacing, self.tol
        )?;
        if let Some(st) = &self.settings {
            for line in st.to_string().lines() {
                writeln!(f, "  settings: {line}")?;
            }
        }
        if let Some(m) = self.seed_mode {
            writeln!(f, "  mesh built from {m:?} seeds")?;
        }
        if let Some(e) = &self.seed_error {
            writeln!(f, "  seed generation failed: {e}")?;
        }
        if let Some(sc) = &self.seed_comparison {
            writeln!(
                f,
                "  seeds: generated {} stored {}; stored matched {} / {}, generated matched {} / {}, same index {}",
                sc.generated,
                sc.stored,
                sc.stored_matched,
                sc.stored,
                sc.generated_matched,
                sc.generated,
                sc.same_index
            )?;
            writeln!(
                f,
                "  seeds: lattice {} / {}, breakline {} / {}; max matched deviation {:.3e}",
                sc.lattice.0,
                sc.lattice.1,
                sc.breakline.0,
                sc.breakline.1,
                sc.max_matched_deviation
            )?;
            let t = &sc.stats;
            writeln!(
                f,
                "  seeds: cleared by breaklines {}, breakline candidates {} (outside {}, deduped {}); generated in {:.0} ms",
                t.cleared_by_breaklines,
                t.breakline_candidates,
                t.breakline_outside,
                t.breakline_deduped,
                t.generation_ms,
            )?;
        }
        let s = &self.stats;
        writeln!(
            f,
            "  build: {} triangles, {} circumcenters merged, {} Voronoi edges collapsed, {} perimeter crossings",
            s.triangles, s.merged_circumcenters, s.collapsed_voronoi_edges, s.perimeter_crossings
        )?;
        writeln!(
            f,
            "  build: perimeter splits {}, short faces collapsed {} (kept {}, regrown {}), zero-length intervals {}",
            s.perimeter_vertex_splits,
            s.short_faces_collapsed,
            s.short_faces_kept,
            s.short_faces_regrown,
            s.zero_length_intervals_dropped
        )?;
        if s.reentries_dropped > 0 {
            writeln!(
                f,
                "  build: {} perimeter re-entries dropped (HEC: one face per TIN edge)",
                s.reentries_dropped
            )?;
        }
        if !s.timings_ms.is_empty() {
            let total: f64 = s.timings_ms.iter().map(|t| t.1).sum();
            let parts: Vec<String> = s
                .timings_ms
                .iter()
                .map(|(n, ms)| format!("{n} {ms:.0}"))
                .collect();
            writeln!(f, "  timings (ms): total {total:.0}; {}", parts.join(", "))?;
        }
        if self.enforced_lines > 0 {
            let h = &s.hec;
            writeln!(
                f,
                "  enforced lines: {} parts; magnetized {} (to crossings {}, with collapse {}), refused {}; faces with line points {} ({} points)",
                self.enforced_lines,
                h.magnetized,
                h.magnetized_to_crossing,
                h.magnetized_with_collapse,
                h.magnetize_refused,
                h.internal_point_faces,
                s.breakline_interior_points
            )?;
        }
        if s.hec.collapse_passes > 0 {
            writeln!(f, "  collapse passes {}", s.hec.collapse_passes)?;
        }
        if s.hec.line_crossings_thread_dependent > 0 {
            writeln!(
                f,
                "  line crossings {}, of which {} depend on Ras.exe's thread scheduling (x87 vs double)",
                s.hec.line_crossings, s.hec.line_crossings_thread_dependent
            )?;
        }
        pair(f, "real cells", self.cells)?;
        pair(f, "faces", self.faces)?;
        pair(f, "  interior faces", self.interior_faces)?;
        pair(f, "  perimeter faces (ghost cells)", self.perimeter_faces)?;
        pair(f, "facepoints", self.facepoints)?;
        pair(f, "  perimeter facepoints", self.perimeter_facepoints)?;
        pair(
            f,
            "  perimeter fps on polygon vertex",
            self.perimeter_facepoints_on_vertex,
        )?;
        pair(
            f,
            "perimeter face interior points",
            self.perimeter_interior_points,
        )?;
        pair(f, "max sides", self.max_sides)?;
        let n = self.cells_matched;
        writeln!(
            f,
            "  cells same side count               {} / {n}",
            self.cells_same_sides
        )?;
        writeln!(
            f,
            "  cells exact (sides + vertices)      {} / {n}",
            self.cells_exact
        )?;
        writeln!(
            f,
            "  interior cells exact                {} / {}",
            self.interior_cells_exact.0, self.interior_cells_exact.1
        )?;
        writeln!(
            f,
            "  cell vertex hausdorff (all)         {}",
            self.cell_vertex_distance
        )?;
        writeln!(
            f,
            "  cell vertex hausdorff (interior)    {}",
            self.interior_cell_vertex_distance
        )?;
        for (t, k) in &self.cells_within {
            writeln!(f, "    within {t:>6} x spacing            {k} / {n}")?;
        }
        writeln!(
            f,
            "  cell area relative difference       {}",
            self.cell_area_rel_diff
        )?;
        writeln!(
            f,
            "  facepoints matched (hec->ours, ours->hec) {} / {}, {} / {}",
            self.facepoints_matched.0,
            self.facepoints.1,
            self.facepoints_matched.1,
            self.facepoints.0
        )?;
        writeln!(
            f,
            "  hec facepoint -> nearest ours       {}",
            self.facepoint_distance
        )?;
        writeln!(
            f,
            "  real-real adjacency: common {}, ours-only {}, hec-only {}",
            self.adjacency_common, self.adjacency_ours_only, self.adjacency_hec_only
        )?;
        writeln!(
            f,
            "  ours-only face length / spacing     {}",
            self.ours_only_face_rel_length
        )?;
        writeln!(
            f,
            "  hec-only face length / spacing      {}",
            self.hec_only_face_rel_length
        )?;
        writeln!(
            f,
            "  min interior face / spacing         ours {:.3e}  hec {:.3e}",
            self.min_interior_face_rel.0, self.min_interior_face_rel.1
        )?;
        writeln!(
            f,
            "  cells with differing perimeter face count {}",
            self.cells_perimeter_face_count_differs
        )?;
        writeln!(
            f,
            "  validator on generated mesh: {} errors; codes {:?}",
            self.validation_errors, self.validation_codes
        )?;
        for e in &self.examples {
            writeln!(f, "    e.g. {e}")?;
        }
        if !self.tables.is_empty() {
            let exact = self
                .tables
                .iter()
                .filter(|t| t.outcome == crate::conformance::Outcome::Exact)
                .count();
            writeln!(
                f,
                "  HDF tables exact: {exact} / {} (HEC numbering {})",
                self.tables.len(),
                if self.hec_numbering {
                    "replayed"
                } else {
                    "not replayed"
                }
            )?;
            for t in &self.tables {
                if t.outcome != crate::conformance::Outcome::Exact {
                    writeln!(f, "    {t}")?;
                }
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn perimeter_parts_reads_the_polygon_tables() {
        let ring = vec![[0.0, 0.0], [1.0, 0.0], [1.0, 1.0]];
        let pts: Vec<[f64; 2]> = (0..7).map(|i| [i as f64, 0.0]).collect();
        // One part: the per-area perimeter.
        assert_eq!(
            super::perimeter_parts(&ring, &pts, &[[0, 7]]).unwrap(),
            vec![ring.clone()]
        );
        // Several parts: `[start, count]` slices of the shared points.
        let p = super::perimeter_parts(&ring, &pts, &[[0, 4], [4, 3]]).unwrap();
        assert_eq!(p, vec![pts[..4].to_vec(), pts[4..].to_vec()]);
        assert!(super::perimeter_parts(&ring, &pts, &[[0, 4], [5, 3]]).is_err());
        assert!(super::perimeter_parts(&ring, &pts, &[[0, 4], [-1, 3]]).is_err());
    }

    use super::*;

    #[test]
    fn a_multi_part_feature_is_one_enforced_line() {
        // RAS Mapper's multipart-line merge: the parts joined in order.
        let pts = [[0.0, 0.0], [1.0, 0.0], [5.0, 0.0], [6.0, 1.0]];
        assert_eq!(
            feature_line(&pts, &[[0, 2], [2, 2]], false),
            Some(pts.to_vec())
        );
        assert_eq!(feature_line(&pts[..1], &[], false), None);
        // Rings are closed part by part.
        let rings = [
            [0.0, 0.0],
            [1.0, 0.0],
            [1.0, 1.0],
            [5.0, 5.0],
            [6.0, 5.0],
            [6.0, 6.0],
        ];
        let line = feature_line(&rings, &[[0, 3], [3, 3]], true).unwrap();
        assert_eq!(line.len(), 8);
        assert_eq!((line[3], line[7]), ([0.0, 0.0], [5.0, 5.0]));
    }

    /// A breakline with no vertices stays in the enforced polyline as an empty
    /// part, in its table position: HEC-RAS 7.0.1 counts it in the part
    /// table (see `construction::Lines::new`). A one-point line stays a one-point part.
    #[test]
    fn empty_breaklines_are_empty_parts() {
        use crate::fixture::{AreaAttributes, Breakline, BreaklineAttributes, StructureInput};
        let bl = |index: usize, points: Vec<Point>| Breakline {
            index,
            attributes: BreaklineAttributes::default(),
            parts: vec![[0, points.len() as i64]],
            points,
        };
        let inputs = MesherInputs {
            attributes: AreaAttributes::default(),
            area_group_attributes: serde_json::Map::new(),
            seed_points: Vec::new(),
            perimeter: Vec::new(),
            polygon_points: Vec::new(),
            polygon_parts: Vec::new(),
            breaklines_in_file: 4,
            breaklines: vec![bl(0, vec![[0.0, 0.0], [1.0, 0.0]]), bl(3, vec![[2.0, 2.0]])],
            other_breaklines: vec![bl(1, Vec::new()), bl(2, Vec::new())],
            geometry_text: None,
            refinement_regions: Vec::new(),
            structures: vec![StructureInput {
                index: 0,
                attributes: serde_json::Map::new(),
                points: vec![[5.0, 5.0], [6.0, 6.0]],
                parts: Vec::new(),
            }],
        };
        assert_eq!(
            enforced_lines(&inputs),
            vec![
                vec![[0.0, 0.0], [1.0, 0.0]],
                vec![],
                vec![],
                vec![[2.0, 2.0]],
                vec![[5.0, 5.0], [6.0, 6.0]],
            ]
        );
    }

    #[test]
    fn nearest_is_exact_beyond_one_ring() {
        // Reviewer's case: unit squares 3 apart with a grid cell of 1.
        let generated = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
        let reference = [[3.0, 0.0], [4.0, 0.0], [4.0, 1.0], [3.0, 1.0]];
        let g = PointGrid::new(&generated, 1.0);
        for p in reference {
            let (_, d) = g.nearest(&generated, p).unwrap();
            let brute = generated
                .iter()
                .map(|q| geom::distance(p, *q))
                .fold(f64::INFINITY, f64::min);
            assert_eq!(d, brute);
            assert!(d <= 4.0);
        }
        assert!(PointGrid::new(&[], 1.0).nearest(&[], [0.0, 0.0]).is_none());
        // Many random-ish points: agree with brute force.
        let pts: Vec<Point> = (0..500)
            .map(|i| {
                let t = i as f64;
                [(t * 7.31).sin() * 100.0, (t * 3.17).cos() * 37.0 + t * 0.1]
            })
            .collect();
        let g = PointGrid::new(&pts, 0.7);
        for i in 0..50 {
            let p = [i as f64 * 9.0 - 200.0, i as f64 * -3.0 + 40.0];
            let (_, d) = g.nearest(&pts, p).unwrap();
            let brute = pts
                .iter()
                .map(|q| geom::distance(p, *q))
                .fold(f64::INFINITY, f64::min);
            assert_eq!(d, brute);
        }
    }
}
