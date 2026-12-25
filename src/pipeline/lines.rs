//! Enforced lines for `legacy_701`: breakline parts, then structure
//! centerlines. Refinement regions are collected for seed generation; HEC-RAS
//! 7.0.1's saved-point compile does not enforce their boundaries.
//!
//! HEC-RAS 7.x stores refinement regions and lateral-structure centerlines
//! (often derived from the river stationing) only in the geometry HDF, so they
//! come from the source `.g##.hdf`. Features the text alone cannot give
//! (lateral structures that end in the area, unreadable structure records) are
//! listed in [`AreaLines::unrepresented`].
//!
//! Breaklines and SA/2D connection centerlines (`Connection Line=`) are in the
//! text and in the HDF, and the text decides, because `Ras.exe` compiles the
//! mesh from it. When both hold the same lines (paired one to one, in any
//! order, by name and points within [`SAME_POINT_TOL`]), the HDF rows are used,
//! in HDF order, so their part tables and full precision are kept. Otherwise,
//! or without a source HDF, the text's lines are, with a warning when an HDF
//! was read; [`text_connections`] gives them as `Ras.exe` writes them. A
//! connection may run the other way in the HDF. One whose text record cannot be
//! read is an error in every case ([`unreadable_connections`]).
//!
//! The rows that are used are exactly what `legacy-compare` reads from a
//! reference fixture, and both paths order the lines with
//! [`legacy::compare::enforced_lines`].
//!
//! A feature belongs to an area when it touches it the way the reference
//! fixture exporter (`tools/export_reference_fixture.py`) decides: a vertex of
//! a part is inside the perimeter, a part meets the perimeter, or (polygons)
//! a perimeter vertex is inside the part. Each part is tested on its own.
//!
//! Refinement-region settings come from [`crate::settings::region_from_input`],
//! the mapping `LegacyMeshSettings::from_fixture` uses.

use crate::export::SkippedFeature;
use crate::fixture::{
    AreaAttributes, Breakline, BreaklineAttributes, MesherInputs, RefinementRegionInput,
    StructureInput,
};
use crate::geom::Point;
use crate::gtext::{GeometryText, TextBreakline, TextConnection};
use crate::legacy::{self, predicates};
use crate::settings::LegacyMeshSettings;
use serde_json::{Map, Value, json};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::path::PathBuf;

/// Text and HDF breakline coordinates are the same point when they differ by
/// at most this much (projected units). Text fields carry 16 characters.
pub const SAME_POINT_TOL: f64 = 1e-4;

pub const BREAKLINES: &str = "Geometry/2D Flow Area Break Lines";
pub const REGIONS: &str = "Geometry/2D Flow Area Refinement Regions";
pub const STRUCTURES: &str = "Geometry/Structures";

/// One feature row of a geometry HDF table (see `export::reader::read_features`).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Feature {
    pub index: usize,
    pub attributes: Map<String, Value>,
    pub points: Vec<Point>,
    pub parts: Vec<[i64; 2]>,
}

impl Feature {
    pub fn name(&self) -> String {
        self.attributes
            .get("Name")
            .and_then(Value::as_str)
            .unwrap_or("")
            .trim()
            .to_string()
    }
}

/// The feature tables of the source geometry HDF.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct SourceFeatures {
    /// The file they were read from; `None` when there is none to read.
    pub source: Option<PathBuf>,
    /// Why no tables were read (no source HDF, or no `hdf5` feature).
    pub unavailable: Option<String>,
    /// The run does not use source features at all (face_centric with a
    /// conceptual-mesh JSON for every area), so an unread source HDF is not
    /// a skipped input.
    pub not_needed: bool,
    /// Features or datasets skipped in an otherwise readable source.
    pub skipped: Vec<SkippedFeature>,
    /// `None`: the file has no such table.
    pub breaklines: Option<Vec<Feature>>,
    pub regions: Option<Vec<Feature>>,
    pub structures: Option<Vec<Feature>>,
}

impl SourceFeatures {
    pub fn skip_warnings(&self) -> impl Iterator<Item = String> + '_ {
        self.skipped
            .iter()
            .map(|skipped| format!("source HDF skipped {skipped}"))
    }

    pub fn unavailable(reason: impl Into<String>) -> Self {
        Self {
            unavailable: Some(reason.into()),
            ..Self::default()
        }
    }

    /// No features are read because the run does not use them.
    pub fn not_needed(reason: impl Into<String>) -> Self {
        Self {
            not_needed: true,
            ..Self::unavailable(reason)
        }
    }

    /// A supplied source HDF that the run needed but did not read.
    pub fn source_skipped(&self, source_hdf: Option<&std::path::Path>) -> bool {
        source_hdf.is_some() && self.source.is_none() && !self.not_needed
    }
}

/// Read the source HDF's breakline, refinement-region and structure tables.
#[cfg(feature = "hdf5")]
pub fn read_source_features(
    path: Option<&std::path::Path>,
    areas: &[&str],
) -> Result<SourceFeatures, super::PipelineError> {
    use crate::export::reader::read_features_report;
    let Some(path) = path else {
        return Ok(SourceFeatures::unavailable("no source geometry HDF"));
    };
    if let Err(error) = crate::export::reader::validate_source_geometry(path, areas) {
        return Ok(SourceFeatures {
            skipped: vec![SkippedFeature {
                group: "Geometry".into(),
                dataset: "source geometry".into(),
                row: None,
                name: None,
                reason: error.to_string(),
            }],
            ..SourceFeatures::unavailable("source geometry validation failed")
        });
    }
    let conv = |rows: Option<Vec<crate::export::reader::FeatureRow>>| {
        rows.map(|v| {
            v.into_iter()
                .map(|r| Feature {
                    index: r.index,
                    attributes: r.attributes,
                    points: r.points,
                    parts: r.parts,
                })
                .collect()
        })
    };
    let breaklines = read_features_report(path, BREAKLINES, "Polyline")?;
    let regions = read_features_report(path, REGIONS, "Polygon")?;
    let structures = read_features_report(path, STRUCTURES, "Centerline")?;
    Ok(SourceFeatures {
        source: Some(path.to_path_buf()),
        unavailable: None,
        not_needed: false,
        skipped: breaklines
            .skipped
            .into_iter()
            .chain(regions.skipped)
            .chain(structures.skipped)
            .collect(),
        breaklines: conv(breaklines.rows),
        regions: conv(regions.rows),
        structures: conv(structures.rows),
    })
}

/// Without the `hdf5` feature the source HDF cannot be read.
#[cfg(not(feature = "hdf5"))]
pub fn read_source_features(
    path: Option<&std::path::Path>,
    _areas: &[&str],
) -> Result<SourceFeatures, super::PipelineError> {
    Ok(SourceFeatures::unavailable(match path {
        Some(_) => "built without the `hdf5` feature: the source geometry HDF was not read",
        None => "no source geometry HDF",
    }))
}

fn ranges(points: &[Point], parts: &[[i64; 2]]) -> Vec<(usize, usize)> {
    let r: Vec<(usize, usize)> = parts
        .iter()
        .filter(|p| p[0] >= 0 && p[1] > 0 && (p[0] + p[1]) as usize <= points.len())
        .map(|p| (p[0] as usize, p[1] as usize))
        .collect();
    if r.is_empty() {
        vec![(0, points.len())]
    } else {
        r
    }
}

fn open_ring(per: &[Point]) -> Vec<Point> {
    let mut v = per.to_vec();
    if v.len() >= 2 && v.first() == v.last() {
        v.pop();
    }
    v
}

/// The exporter's touching rule (see the module note).
pub fn touches(points: &[Point], parts: &[[i64; 2]], perimeter: &[Point], closed: bool) -> bool {
    let ring = open_ring(perimeter);
    if ring.len() < 3 {
        return false;
    }
    let rix = legacy::ringindex::RingIndex::new(&ring);
    touches_indexed(points, parts, &ring, &rix, closed)
}

fn touches_indexed(
    points: &[Point],
    parts: &[[i64; 2]],
    ring: &[Point],
    rix: &legacy::ringindex::RingIndex,
    closed: bool,
) -> bool {
    let n = ring.len();
    if n < 3 {
        return false;
    }
    ranges(points, parts).into_iter().any(|(s, c)| {
        let part = &points[s..s + c];
        if part.is_empty() {
            return false;
        }
        if part.iter().any(|&p| rix.inside(p)) {
            return true;
        }
        let seg_hits = |a: Point, b: Point| {
            let bb = [
                a[0].min(b[0]),
                a[1].min(b[1]),
                a[0].max(b[0]),
                a[1].max(b[1]),
            ];
            rix.any_segment_in(bb, |i| {
                predicates::segments_intersect(a, b, ring[i], ring[(i + 1) % n])
            })
        };
        let crosses = part.windows(2).any(|w| seg_hits(w[0], w[1]))
            || (closed && part.len() >= 2 && seg_hits(part[part.len() - 1], part[0]));
        crosses || (closed && part.len() >= 3 && ring.iter().any(|&p| predicates::inside(p, part)))
    })
}

/// Text breaklines that touch the area, in text order.
pub fn text_breaklines_in<'a>(g: &'a GeometryText, perimeter: &[Point]) -> Vec<&'a TextBreakline> {
    let ring = open_ring(perimeter);
    if ring.len() < 3 {
        return Vec::new();
    }
    let rix = legacy::ringindex::RingIndex::new(&ring);
    let mask = crate::par::map(g.breaklines.len(), 256, |i| {
        touches_indexed(&g.breaklines[i].points, &[], &ring, &rix, false)
    });
    g.breaklines
        .iter()
        .enumerate()
        .filter(|(i, _)| mask[*i])
        .map(|(_, b)| b)
        .collect()
}

fn same_points(a: &[Point], b: &[Point]) -> bool {
    a.len() == b.len()
        && a.iter().zip(b).all(|(p, q)| {
            (p[0] - q[0]).abs() <= SAME_POINT_TOL && (p[1] - q[1]).abs() <= SAME_POINT_TOL
        })
}

/// A multi-part HDF row whose first part is `text`: the `.g##` text has no
/// part field, so RAS Commander's `GeomMesh.set_breakline_parts` writes the
/// parts to the HDF and leaves the first part in the text.
fn first_part_is(f: &Feature, text: &[Point]) -> bool {
    let r = ranges(&f.points, &f.parts);
    r.len() > 1
        && f.points
            .get(r[0].0..r[0].0 + r[0].1)
            .is_some_and(|p| same_points(p, text))
}

/// Pair every text breakline with its own HDF row (same name, and the same
/// points or, for a multi-part row, a first part equal to the text's line),
/// whatever the row order. `Some(hdf_of_text)` (text index -> HDF row) only
/// when the two sets pair up completely, one to one; `None` otherwise.
pub fn pair_breaklines(hdf: &[Feature], text: &[TextBreakline]) -> Option<Vec<usize>> {
    if hdf.len() != text.len() {
        return None;
    }
    // Rows by name, each list in row order, so every text line tests only the
    // rows of its own name (the candidate lists are the same, in the same order).
    let mut by_name: HashMap<String, Vec<usize>> = HashMap::new();
    for (j, f) in hdf.iter().enumerate() {
        by_name.entry(f.name()).or_default().push(j);
    }
    let ok: Vec<Vec<usize>> = text
        .iter()
        .map(|t| {
            by_name.get(t.name.trim()).map_or_else(Vec::new, |rows| {
                rows.iter()
                    .copied()
                    .filter(|&j| {
                        same_points(&hdf[j].points, &t.points) || first_part_is(&hdf[j], &t.points)
                    })
                    .collect()
            })
        })
        .collect();
    pair_rows(&ok, hdf.len()).into_iter().collect()
}

/// Give each line a row of its own, one of `ok[line]`, for as many lines as
/// possible. `None` for a line that is left without one.
fn pair_rows(ok: &[Vec<usize>], rows: usize) -> Vec<Option<usize>> {
    // Bipartite matching by augmenting paths (Kuhn); the sets are small.
    // `seen[j] == stamp`: row `j` was visited in this text line's search (a
    // stamp per line instead of a cleared vector per line).
    fn augment(
        i: usize,
        ok: &[Vec<usize>],
        seen: &mut [usize],
        stamp: usize,
        text_of: &mut [Option<usize>],
    ) -> bool {
        for &j in &ok[i] {
            if seen[j] == stamp {
                continue;
            }
            seen[j] = stamp;
            if text_of[j].is_none_or(|k| augment(k, ok, seen, stamp, text_of)) {
                text_of[j] = Some(i);
                return true;
            }
        }
        false
    }
    let mut text_of: Vec<Option<usize>> = vec![None; rows];
    let mut seen = vec![0usize; rows];
    for i in 0..ok.len() {
        augment(i, ok, &mut seen, i + 1, &mut text_of);
    }
    let mut row_of = vec![None; ok.len()];
    for (j, i) in text_of.iter().enumerate() {
        if let Some(i) = i {
            row_of[*i] = Some(j);
        }
    }
    row_of
}

fn breakline_from_feature(f: &Feature) -> Breakline {
    let num = |k: &str| f.attributes.get(k).and_then(Value::as_f64);
    Breakline {
        index: f.index,
        attributes: BreaklineAttributes {
            name: f.name(),
            cell_spacing_near: num("Cell Spacing Near"),
            cell_spacing_far: num("Cell Spacing Far"),
            near_repeats: num("Near Repeats").map(|v| v as i64),
            protection_radius: num("Protection Radius").map(|v| v as i64),
        },
        points: f.points.clone(),
        parts: f.parts.clone(),
    }
}

fn breakline_from_text(index: usize, b: &TextBreakline) -> Breakline {
    Breakline {
        index,
        attributes: BreaklineAttributes {
            name: b.name.trim().to_string(),
            ..BreaklineAttributes::default()
        },
        points: b.points.clone(),
        parts: vec![[0, b.points.len() as i64]],
    }
}

/// The enforced lines of one area and the inputs they were built from.
#[derive(Debug, Clone)]
pub struct AreaLines {
    /// The breaklines touching the area, from the text.
    pub text_breaklines: Vec<TextBreakline>,
    /// Breaklines, regions and structures as `legacy-compare` sees them.
    pub inputs: MesherInputs,
    /// Enforced mesh lines: breakline parts, then structure centerlines.
    pub lines: Vec<Vec<Point>>,
    /// `"source HDF"` or `"geometry text"`.
    pub breakline_source: &'static str,
    /// With `"source HDF"`: the HDF row (index into `inputs.breaklines`) paired
    /// with each text breakline.
    pub hdf_of_text: Option<Vec<usize>>,
    /// Where the SA/2D connections come from: `"source HDF"`, `"geometry text"`
    /// (lateral structures are still the HDF's, if there is one) or `"none"`.
    pub structure_source: &'static str,
    /// Without a source HDF: features HEC-RAS 7.0.1 would enforce in this area
    /// that the text alone cannot reproduce.
    pub unrepresented: Vec<String>,
    pub warnings: Vec<String>,
}

impl AreaLines {
    /// Manifest section.
    pub fn info(&self) -> Value {
        let names = |v: Vec<String>| json!(v);
        json!({
            "parts": self.lines.len(),
            "breakline_source": self.breakline_source,
            "structure_source": self.structure_source,
            "unrepresented": self.unrepresented,
            "breaklines": names(self.inputs.breaklines.iter().map(|b| b.attributes.name.clone()).collect()),
            "refinement_regions": names(self.inputs.refinement_regions.iter().map(|r| {
                r.attributes.get("Name").and_then(Value::as_str).unwrap_or("").trim().to_string()
            }).collect()),
            "structures": names(self.inputs.structures.iter().map(|s| {
                let a = &s.attributes;
                let get = |k: &str| a.get(k).and_then(Value::as_str).unwrap_or("").trim().to_string();
                let label = [get("Type"), get("Connection"), get("River"), get("Reach"), get("RS")]
                    .into_iter().filter(|x| !x.is_empty()).collect::<Vec<_>>().join(" ");
                format!("#{} {label}", s.index)
            }).collect()),
            "warnings": self.warnings,
        })
    }

    /// Settings with the breakline parts and refinement regions filled in, so
    /// seed generation sees the same inputs as `LegacyMeshSettings::from_fixture`.
    /// `s.breaklines` must be the settings of `text_breaklines`, in that order
    /// (as `LegacyMeshSettings::from_text` builds them). With HDF breaklines
    /// they are reordered to HDF order, each taking its own paired row's points
    /// and parts.
    pub fn complete_settings(&self, s: &mut LegacyMeshSettings) {
        if let Some(hdf_of) = &self.hdf_of_text
            && s.breaklines.len() == hdf_of.len()
        {
            let mut text_of = vec![0; hdf_of.len()];
            for (i, &j) in hdf_of.iter().enumerate() {
                text_of[j] = i;
            }
            s.breaklines = text_of
                .iter()
                .enumerate()
                .map(|(j, &i)| {
                    let h = &self.inputs.breaklines[j];
                    let mut b = s.breaklines[i].clone();
                    b.points = h.points.clone();
                    b.parts = ranges(&h.points, &h.parts);
                    b
                })
                .collect();
        }
        let dx = s.spacing_dx.value;
        s.refinement_regions = self
            .inputs
            .refinement_regions
            .iter()
            .map(|r| crate::settings::region_from_input(r, dx))
            .collect();
        s.connection_lines = crate::settings::connection_lines(&self.inputs.structures, dx);
    }
}

/// The SA/2D connections of the text as `Geometry/Structures` rows, in text
/// order, the way HEC-RAS 7.0.1 writes them when it compiles the text:
/// `Type` `Connection`, the centerline from `Connection Line=`, `Cell
/// Spacing Near` / `Far` from `Conn CellSize Min` / `Max` (blank: unset),
/// `Near Repeats` from `Conn Near Repeats` and `Protection Radius` 1 when
/// `Conn Protection Radius` is non-zero (checked on BLE TXB2 and TXB3).
pub fn text_connections(g: &GeometryText) -> Vec<Feature> {
    g.connections
        .iter()
        .filter(|c| !c.unreadable)
        .enumerate()
        .map(|(index, c)| {
            let num = |k: &str| {
                c.keys
                    .get(k)
                    .and_then(|v| crate::gtext::parse_optional_f64(v).ok().flatten())
            };
            let mut a = Map::new();
            a.insert("Type".into(), json!("Connection"));
            a.insert("Connection".into(), json!(c.name.trim()));
            a.insert(
                "Cell Spacing Near".into(),
                num("Conn CellSize Min").map_or(Value::Null, |v| json!(v)),
            );
            a.insert(
                "Cell Spacing Far".into(),
                num("Conn CellSize Max").map_or(Value::Null, |v| json!(v)),
            );
            a.insert(
                "Near Repeats".into(),
                json!(num("Conn Near Repeats").unwrap_or(0.0)),
            );
            a.insert(
                "Protection Radius".into(),
                json!(f64::from(u8::from(
                    num("Conn Protection Radius").is_some_and(|v| v != 0.0)
                ))),
            );
            Feature {
                index,
                attributes: a,
                parts: vec![[0, c.points.len() as i64]],
                points: c.points.clone(),
            }
        })
        .collect()
}

/// The name of the SA/2D connection a `Geometry/Structures` row holds; `None`
/// for another kind of structure.
fn connection_name(f: &Feature) -> Option<&str> {
    let text = |k: &str| (f.attributes.get(k).and_then(Value::as_str)).map_or("", str::trim);
    (text("Type").eq_ignore_ascii_case("Connection")).then(|| text("Connection"))
}

/// The two-point minimum of a line: a second point away from the first.
fn is_line(points: &[Point]) -> bool {
    points.iter().any(|p| *p != points[0])
}

/// The rows of `Geometry/Structures` that the mesh of one area uses, by the
/// rule in the module note: their source, and what differs when an HDF was read
/// and the text's connections replace its connection rows. `touching` keeps the
/// rows that touch the area.
fn structure_rows(
    g: &GeometryText,
    src: &SourceFeatures,
    touching: impl Fn(&[Feature]) -> Vec<Feature>,
) -> (Vec<Feature>, &'static str, Option<String>) {
    let mut text = touching(&text_connections(g));
    if src.source.is_none() {
        return (text, "geometry text", None);
    }
    let stored = src.structures.as_deref().unwrap_or_default();
    let mut rows = touching(stored);
    // The text has no line for these, so their rows stay.
    let without_line: HashSet<&str> = (g.connections.iter())
        .filter(|c| c.unreadable || !is_line(&c.points))
        .map(|c| c.name.trim())
        .collect();
    text.retain(|f| is_line(&f.points));
    let same = |f: &Feature, t: &Feature| {
        let reversed: Vec<Point> = t.points.iter().rev().copied().collect();
        connection_name(f) == connection_name(t)
            && [&t.points, &reversed]
                .iter()
                .any(|p| same_points(&f.points, p) || first_part_is(f, p))
    };
    let ok: Vec<Vec<usize>> = (text.iter())
        .map(|t| (0..rows.len()).filter(|&j| same(&rows[j], t)).collect())
        .collect();
    let row_of = pair_rows(&ok, rows.len());
    let replaced = |f: &Feature| connection_name(f).is_some_and(|n| !without_line.contains(n));
    let mut differ: BTreeMap<&str, &str> = BTreeMap::new();
    for t in (text.iter().zip(&row_of)).filter_map(|(t, row)| row.is_none().then_some(t)) {
        let name = connection_name(t).unwrap_or("");
        let in_hdf = stored.iter().any(|f| connection_name(f) == Some(name));
        differ.insert(
            name,
            if in_hdf {
                "is drawn elsewhere in the HDF"
            } else {
                "is not in the HDF"
            },
        );
    }
    let unpaired = (rows.iter().enumerate())
        .filter(|(j, f)| replaced(f) && !row_of.contains(&Some(*j)))
        .filter_map(|(_, f)| connection_name(f));
    for name in unpaired {
        let in_text = g.connections.iter().any(|c| c.name.trim() == name);
        let how = if in_text {
            "is drawn elsewhere in the HDF"
        } else {
            "is only in the HDF"
        };
        differ.entry(name).or_insert(how);
    }
    if differ.is_empty() {
        let source = match &src.structures {
            Some(_) => "source HDF",
            None if g.connections.is_empty() => "none",
            None => "geometry text",
        };
        return (rows, source, None);
    }
    let differ = differ.iter().map(|(name, how)| format!("{name:?} {how}"));
    let differ = super::listed(differ.collect());
    // The text's connections take the place of the first row they replace.
    let at = rows.iter().position(replaced).unwrap_or(rows.len());
    rows.retain(|f| !replaced(f));
    rows.splice(at..at, text);
    (rows, "geometry text", Some(differ))
}

/// The named ends of a connection: storage areas and 2D areas.
fn ends(c: &TextConnection) -> Vec<&str> {
    let ends = ["Connection Up SA", "Connection Dn SA"].iter();
    ends.filter_map(|k| c.keys.get(*k).map(|v| v.trim()))
        .collect()
}

/// SA/2D connections whose `Connection Line=` cannot be read, so the mesh of
/// the area `name` cannot be known to follow it: (name, reason). One that ends
/// at another 2D area and not at this one is that area's.
pub fn unreadable_connections(
    g: &GeometryText,
    name: &str,
    src: &SourceFeatures,
) -> Vec<(String, String)> {
    let is_2d = |end: &str| {
        let mut areas = g.areas.iter().filter(|a| a.is_2d == Some(true));
        areas.any(|a| a.name.trim() == end)
    };
    (g.connections.iter())
        .filter(|c| c.unreadable)
        .filter(|c| {
            let ends = ends(c);
            ends.contains(&name.trim()) || !ends.iter().any(|end| is_2d(end))
        })
        .map(|c| {
            let name = c.name.trim();
            let mut why = format!(
                "its Connection Line cannot be read: it has a bad number, not as many values as it \
                 announces, or a second, different record (geometry text line {})",
                c.line
            );
            let mut stored = src.structures.iter().flatten().filter_map(connection_name);
            if stored.any(|n| n == name) {
                why +=
                    "; the mesh has the source geometry HDF's line of that name, which can differ";
            }
            (name.to_string(), why)
        })
        .collect()
}

/// Lines of the text that are in no mesh and that no area names: breaklines
/// that are no line or touch no 2D area, connections that are no line, and
/// unreadable connections of 2D areas other than those meshed `from_text`. If
/// that is none, every area has a supplied conceptual mesh, and only the
/// unreadable connections are named.
pub(super) fn text_warnings(
    g: &GeometryText,
    src: &SourceFeatures,
    from_text: &[&str],
) -> Vec<String> {
    let mut out = Vec::new();
    let mut warn = |what: &str, lines: Vec<String>| {
        if !lines.is_empty() {
            let (n, lines) = (lines.len(), super::listed(lines));
            out.push(format!("geometry text: {n} {what}: {lines}"));
        }
    };
    if !from_text.is_empty() {
        let quoted = |b: &TextBreakline| format!("{:?}", b.name.trim());
        let (drawn, bare): (Vec<&TextBreakline>, Vec<&TextBreakline>) =
            g.breaklines.iter().partition(|b| is_line(&b.points));
        warn(
            "breakline(s) have fewer than two distinct points and add nothing to a mesh",
            bare.into_iter().map(quoted).collect(),
        );
        warn(
            "breakline(s) touch no 2D area, so no mesh has them",
            in_no_area(g, drawn).into_iter().map(quoted).collect(),
        );
        warn(
            "SA/2D connection(s) have fewer than two distinct points in the text, so a mesh has \
             them only if the source geometry HDF does",
            (g.connections.iter())
                .filter(|c| !c.unreadable && !is_line(&c.points))
                .map(|c| format!("{:?}", c.name.trim()))
                .collect(),
        );
    }
    let named: HashSet<String> = (from_text.iter())
        .flat_map(|name| unreadable_connections(g, name, src))
        .map(|(name, _)| name)
        .collect();
    warn(
        "SA/2D connection(s) with a Connection Line that cannot be read belong to no 2D area \
         that this run meshes from the text",
        (g.connections.iter())
            .filter(|c| c.unreadable && !named.contains(c.name.trim()))
            .map(|c| format!("{:?} (line {})", c.name.trim(), c.line))
            .collect(),
    );
    out
}

/// The `breaklines` that touch none of the 2D areas of the text.
fn in_no_area<'a>(g: &GeometryText, breaklines: Vec<&'a TextBreakline>) -> Vec<&'a TextBreakline> {
    let areas = g.areas.iter().filter(|a| a.is_2d == Some(true));
    let mut left = breaklines;
    for a in areas {
        let ring = open_ring(&a.perimeter);
        if ring.len() < 3 {
            return Vec::new(); // nothing can be said about this area
        }
        let rix = legacy::ringindex::RingIndex::new(&ring);
        let touched = crate::par::map(left.len(), 256, |i| {
            touches_indexed(&left[i].points, &[], &ring, &rix, false)
        });
        let mut touched = touched.into_iter();
        left.retain(|_| !touched.next().unwrap_or(false));
    }
    left
}

/// Without a source HDF's structure table: structures HEC-RAS 7.0.1 would
/// enforce in the area (`name`, `perimeter`) that the text cannot reproduce.
pub fn unrepresented_in_text(g: &GeometryText, name: &str, perimeter: &[Point]) -> Vec<String> {
    let mut out = Vec::new();
    for c in g.connections.iter().filter(|c| c.unreadable) {
        out.push(format!(
            "SA/2D connection {} (line {}): unreadable Connection Line",
            c.name.trim(),
            c.line
        ));
    }
    for l in &g.laterals {
        let ends_here = l.tail_area.as_deref().is_some_and(|a| a == name.trim());
        let crosses = !l.centerline.is_empty() && touches(&l.centerline, &[], perimeter, false);
        if ends_here || crosses || (l.unreadable && l.tail_area.is_none()) {
            out.push(format!(
                "lateral structure (line {}): its centerline is stored only in the geometry HDF",
                l.line
            ));
        }
    }
    out
}

/// Build the enforced lines of the area with this `perimeter`, for `Ras.exe`
/// compiling it from the text ([`area_lines_for`]).
pub fn area_lines(g: &GeometryText, perimeter: &[Point], src: &SourceFeatures) -> AreaLines {
    area_lines_for(g, perimeter, src, legacy::TargetHost::RasExe)
}

/// Build the enforced lines of the area with this `perimeter` for the program
/// that builds the mesh.
///
/// Seed generation always sees the HDF rows when they pair with the text, so
/// a multi-part breakline's parts are generated as RAS Mapper generates them.
/// The mesh enforces the HDF rows too, except a multi-part row under `Ras.exe`:
/// `Ras.exe` compiles from the text, which holds only the first part, and
/// writes that line back to the HDF (qualification run sg_e, see
/// `docs/legacy-mesher.md`). RAS Mapper enforces the row's parts joined into
/// one line.
pub fn area_lines_for(
    g: &GeometryText,
    perimeter: &[Point],
    src: &SourceFeatures,
    host: legacy::TargetHost,
) -> AreaLines {
    let mut warnings = Vec::new();
    let ring = open_ring(perimeter);
    let rix = (ring.len() >= 3).then(|| legacy::ringindex::RingIndex::new(&ring));
    let test_mask = |v: &[Feature], closed: bool| -> Vec<bool> {
        match &rix {
            Some(rix) => crate::par::map(v.len(), 256, |i| {
                touches_indexed(&v[i].points, &v[i].parts, &ring, rix, closed)
            }),
            None => vec![false; v.len()],
        }
    };
    let text_mask = match &rix {
        Some(rix) => crate::par::map(g.breaklines.len(), 256, |i| {
            touches_indexed(&g.breaklines[i].points, &[], &ring, rix, false)
        }),
        None => vec![false; g.breaklines.len()],
    };
    let text_bls: Vec<TextBreakline> = g
        .breaklines
        .iter()
        .enumerate()
        .filter(|(i, _)| text_mask[*i])
        .map(|(_, b)| b.clone())
        .collect();
    let touching = |v: &[Feature], closed: bool| -> Vec<Feature> {
        let mask = test_mask(v, closed);
        v.iter()
            .enumerate()
            .filter(|(i, _)| mask[*i])
            .map(|(_, f)| f.clone())
            .collect()
    };
    // Breaklines: the HDF rows when they are the text's, otherwise the text.
    let hdf_mask = src
        .breaklines
        .as_deref()
        .map(|v| test_mask(v, false))
        .unwrap_or_default();
    let hdf_bls: Vec<Feature> = src
        .breaklines
        .as_deref()
        .map(|v| {
            v.iter()
                .enumerate()
                .filter(|(i, _)| hdf_mask[*i])
                .map(|(_, f)| f.clone())
                .collect()
        })
        .unwrap_or_default();
    let hdf_of_text = if src.unavailable.is_none() {
        pair_breaklines(&hdf_bls, &text_bls)
    } else {
        None
    };
    // `Ras.exe` passes every breakline of the geometry to the mesher; those
    // that do not touch the area still change how HEC labels crossings.
    let mut other_breaklines: Vec<Breakline> = Vec::new();
    let (breaklines, breakline_source) =
        if hdf_of_text.is_some() {
            other_breaklines = src
                .breaklines
                .as_deref()
                .into_iter()
                .flatten()
                .enumerate()
                .filter(|(i, _)| !hdf_mask[*i])
                .map(|(_, f)| breakline_from_feature(f))
                .collect();
            (
                hdf_bls.iter().map(breakline_from_feature).collect(),
                "source HDF",
            )
        } else {
            if src.unavailable.is_none() && !(hdf_bls.is_empty() && text_bls.is_empty()) {
                warnings.push(format!(
                "the source geometry HDF's breaklines ({}) differ from the text's ({}); the text \
                 breaklines are enforced",
                hdf_bls.iter().map(Feature::name).collect::<Vec<_>>().join(", "),
                text_bls
                    .iter()
                    .map(|b| b.name.trim().to_string())
                    .collect::<Vec<_>>()
                    .join(", ")
            ));
            }
            let mut touching_bls = Vec::new();
            for (i, b) in g.breaklines.iter().enumerate() {
                if text_mask[i] {
                    touching_bls.push(breakline_from_text(i, b));
                } else {
                    other_breaklines.push(breakline_from_text(i, b));
                }
            }
            (touching_bls, "geometry text")
        };
    let regions: Vec<RefinementRegionInput> = touching(src.regions.as_deref().unwrap_or(&[]), true)
        .into_iter()
        .map(|f| RefinementRegionInput {
            index: f.index,
            attributes: f.attributes,
            points: f.points,
            parts: f.parts,
        })
        .collect();
    let (rows, structure_source, differ) = structure_rows(g, src, |v| touching(v, false));
    if let Some(differ) = differ {
        warnings.push(format!(
            "the source geometry HDF's SA/2D connections differ from the text's: {differ}; the \
             text's connections are enforced"
        ));
    }
    let structures: Vec<StructureInput> = rows
        .into_iter()
        .map(|f| StructureInput {
            index: f.index,
            attributes: f.attributes,
            points: f.points,
            parts: f.parts,
        })
        .collect();
    if let Some(why) = &src.unavailable {
        warnings.push(format!(
            "{why}: text breaklines and SA/2D connection centerlines are enforced from the text; \
             refinement-region boundaries and lateral-structure centerlines are stored only in \
             the geometry HDF and are not enforced, so the mesh can differ from HEC-RAS's"
        ));
    }
    let inputs = MesherInputs {
        attributes: AreaAttributes::default(),
        area_group_attributes: Map::new(),
        seed_points: Vec::new(),
        perimeter: perimeter.to_vec(),
        polygon_points: Vec::new(),
        polygon_parts: Vec::new(),
        breaklines_in_file: src.breaklines.as_ref().map_or(g.breaklines.len(), Vec::len),
        breaklines,
        other_breaklines,
        geometry_text: None,
        refinement_regions: regions,
        structures,
    };
    let multi_part = |b: &Breakline| ranges(&b.points, &b.parts).len() > 1;
    let lines = match &hdf_of_text {
        Some(hdf_of)
            if host == legacy::TargetHost::RasExe && inputs.breaklines.iter().any(multi_part) =>
        {
            let mut text_of = vec![0; hdf_of.len()];
            for (i, &j) in hdf_of.iter().enumerate() {
                text_of[j] = i;
            }
            let mut compiled = inputs.clone();
            for (j, b) in compiled.breaklines.iter_mut().enumerate() {
                if multi_part(b) {
                    let t = &text_bls[text_of[j]];
                    warnings.push(format!(
                        "breakline {}: seeds from the source HDF's {} parts; Ras.exe enforces the                          text's single line",
                        t.name.trim(),
                        ranges(&b.points, &b.parts).len()
                    ));
                    b.points = t.points.clone();
                    b.parts = vec![[0, t.points.len() as i64]];
                }
            }
            legacy::compare::enforced_lines(&compiled)
        }
        _ => legacy::compare::enforced_lines(&inputs),
    };
    AreaLines {
        text_breaklines: text_bls,
        inputs,
        lines,
        breakline_source,
        hdf_of_text,
        structure_source,
        unrepresented: Vec::new(),
        warnings,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `pair_breaklines` as it was before the name index (every row tested).
    fn pair_reference(hdf: &[Feature], text: &[TextBreakline]) -> Option<Vec<usize>> {
        if hdf.len() != text.len() {
            return None;
        }
        let ok: Vec<Vec<usize>> = text
            .iter()
            .map(|t| {
                (0..hdf.len())
                    .filter(|&j| {
                        hdf[j].name() == t.name.trim()
                            && (same_points(&hdf[j].points, &t.points)
                                || first_part_is(&hdf[j], &t.points))
                    })
                    .collect()
            })
            .collect();
        fn augment(
            i: usize,
            ok: &[Vec<usize>],
            seen: &mut [bool],
            of: &mut [Option<usize>],
        ) -> bool {
            for &j in &ok[i] {
                if seen[j] {
                    continue;
                }
                seen[j] = true;
                if of[j].is_none_or(|k| augment(k, ok, seen, of)) {
                    of[j] = Some(i);
                    return true;
                }
            }
            false
        }
        let mut of: Vec<Option<usize>> = vec![None; hdf.len()];
        for i in 0..text.len() {
            if !augment(i, &ok, &mut vec![false; hdf.len()], &mut of) {
                return None;
            }
        }
        let mut hdf_of = vec![0; text.len()];
        for (j, i) in of.iter().enumerate() {
            hdf_of[(*i)?] = j;
        }
        Some(hdf_of)
    }

    #[test]
    fn breakline_pairing_matches_the_full_scan() {
        let pt = |x: f64| vec![[x, 0.0], [x + 1.0, 1.0]];
        let feat = |name: Option<&str>, pts: Vec<Point>, parts: Vec<[i64; 2]>| {
            let mut attributes = Map::new();
            if let Some(n) = name {
                attributes.insert("Name".into(), json!(n));
            }
            Feature {
                index: 0,
                attributes,
                points: pts,
                parts,
            }
        };
        let text = |name: &str, pts: Vec<Point>| TextBreakline {
            name: name.into(),
            line: 0,
            points: pts,
            keys: Default::default(),
        };
        // Two-part HDF row whose first part is line 1's points.
        let mut two = pt(1.0);
        two.extend(pt(9.0));
        let hdf = vec![
            feat(Some(" A "), pt(1.0), vec![]),
            feat(Some("A"), two, vec![[0, 2], [2, 2]]),
            feat(None, pt(3.0), vec![]),
            feat(Some("Road"), pt(4.0), vec![]),
        ];
        let cases = [
            // Duplicate names: both A lines fit both A rows (the search reassigns
            // line 0 when line 1 arrives); a blank text name pairs with the
            // nameless row.
            vec![
                text("A", pt(1.0)),
                text("A", pt(1.0)),
                text("  ", pt(3.0)),
                text("Road", pt(4.0)),
            ],
            // Case differs: no pairing.
            vec![
                text("A", pt(1.0)),
                text("A", pt(1.0)),
                text("", pt(3.0)),
                text("road", pt(4.0)),
            ],
            vec![
                text("A", pt(1.0)),
                text("A", pt(2.0)),
                text("", pt(3.0)),
                text("Road", pt(4.0)),
            ],
        ];
        let got: Vec<_> = cases.iter().map(|t| pair_breaklines(&hdf, t)).collect();
        let want: Vec<_> = cases.iter().map(|t| pair_reference(&hdf, t)).collect();
        assert_eq!(got, want);
        assert_eq!(got[0], Some(vec![1, 0, 2, 3]));
        assert_eq!(got[1], None);
    }
    const SQ: [Point; 4] = [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]];

    #[test]
    fn touching_rule_matches_the_exporter() {
        // Vertex inside.
        assert!(touches(&[[5.0, 5.0], [20.0, 5.0]], &[], &SQ, false));
        // Crosses without a vertex inside.
        assert!(touches(&[[-5.0, 5.0], [15.0, 5.0]], &[], &SQ, false));
        // Ends on the perimeter (inclusive).
        assert!(touches(&[[-5.0, 5.0], [0.0, 5.0]], &[], &SQ, false));
        // Outside.
        assert!(!touches(&[[-5.0, 5.0], [-1.0, 5.0]], &[], &SQ, false));
        // Only the second part touches; the gap between parts is not a segment.
        let pts = [
            [-5.0, -5.0],
            [-1.0, -5.0],
            [20.0, 20.0],
            [30.0, 30.0],
            [5.0, 5.0],
            [6.0, 5.0],
        ];
        assert!(touches(&pts, &[[0, 2], [4, 2]], &SQ, false));
        assert!(!touches(&pts, &[[0, 2], [2, 2]], &SQ, false));
        // A polygon around the whole area.
        let big = [[-1.0, -1.0], [11.0, -1.0], [11.0, 11.0], [-1.0, 11.0]];
        assert!(touches(&big, &[], &SQ, true));
        assert!(!touches(&big, &[], &SQ, false));
    }

    /// Without a source HDF, SA/2D connection centerlines come from the text
    /// (`Connection Line=`), after the breaklines, as HEC-RAS 7.0.1 enforces
    /// them (BLE TXB2 and TXB3 text-only: 15 / 15 tables).
    #[test]
    fn text_connections_are_enforced_without_an_hdf() {
        let text = "Storage Area=A,0,0\nStorage Area Is2D=-1\n\n\
            BreakLine Name=b\nBreakLine Polyline= 2 \n              -5               5              15               5\n\n\
            Connection=inside ,0,0\nConnection Desc=\nConnection Line=2\n               2               2               8               8\n\
            Connection Centerline Profile=0\nConn CellSize Min=50\nConn CellSize Max=20\n\
            Conn Near Repeats=0\nConn Protection Radius=-1\nConnection Up SA=A\nConnection Dn SA=A\n\
            Conn Weir SE= 2 \n       0     100      10     101\n\n\
            Connection=outside,0,0\nConnection Line=2\n             100             100             110             110\n\
            Conn Near Repeats=1\n";
        let g = crate::gtext::parse(text).unwrap();
        assert_eq!(g.connections.len(), 2);
        let rows = text_connections(&g);
        assert_eq!(rows[0].attributes["Type"], "Connection");
        assert_eq!(rows[0].attributes["Connection"], "inside");
        assert_eq!(rows[0].attributes["Cell Spacing Near"], 50.0);
        assert_eq!(rows[0].attributes["Cell Spacing Far"], 20.0);
        assert_eq!(rows[0].attributes["Near Repeats"], 0.0);
        assert_eq!(rows[0].attributes["Protection Radius"], 1.0);
        assert_eq!(rows[1].attributes["Cell Spacing Near"], Value::Null);
        assert_eq!(rows[1].attributes["Near Repeats"], 1.0);
        assert_eq!(rows[1].attributes["Protection Radius"], 0.0);

        let l = area_lines(
            &g,
            &SQ,
            &SourceFeatures::unavailable("no source geometry HDF"),
        );
        assert_eq!(l.structure_source, "geometry text");
        assert_eq!(
            l.lines,
            vec![vec![[-5.0, 5.0], [15.0, 5.0]], vec![[2.0, 2.0], [8.0, 8.0]]]
        );
        let c = crate::settings::connection_lines(&l.inputs.structures, 10.0);
        assert_eq!(c.len(), 1);
        assert_eq!(c[0].name, "inside");
        assert_eq!(c[0].near_spacing.value, 50.0);
        assert_eq!(c[0].far_spacing.value, 20.0);
        assert!(c[0].protection_radius.value);
        assert!(unrepresented_in_text(&g, "A", &SQ).is_empty());
    }

    fn structure(kind: &str, name: &str, points: &[Point]) -> Feature {
        let attributes = [("Type", kind), ("Connection", name)];
        Feature {
            attributes: (attributes.iter())
                .map(|(k, v)| (k.to_string(), json!(v)))
                .collect(),
            ..feat(0, "", points.to_vec())
        }
    }

    fn with_structures(rows: Option<Vec<Feature>>) -> SourceFeatures {
        SourceFeatures {
            source: Some("x.g01.hdf".into()),
            breaklines: Some(Vec::new()),
            structures: rows,
            ..SourceFeatures::default()
        }
    }

    /// The text decides which SA/2D connections an area has. The HDF rows are
    /// used when they are the text's, in either direction; otherwise the text's
    /// take their place, and a warning names every difference.
    #[test]
    fn connections_are_the_texts_when_the_source_hdf_differs() {
        let text = "Storage Area=A,0,0\nStorage Area Is2D=-1\n\n\
            Connection=c               ,0,0\nConnection Line=2\n\
            \x20              2               2               8               8\n\n\
            Connection=drawn only in the HDF,0,0\n\n\
            Connection=far,0,0\nConnection Line=2\n\
            \x20            100             100             110             110\n";
        let g = crate::gtext::parse(text).unwrap();
        let line: [Point; 2] = [[2.0, 2.0], [8.0, 8.0]];
        let row = |points: &[Point]| structure("Connection", "c", points);
        let lateral = structure("Lateral", "", &[[1.0, 9.0], [9.0, 9.0]]);
        let other = structure("Connection", "old", &[[1.0, 5.0], [9.0, 5.0]]);
        let bare = structure(
            "Connection",
            "drawn only in the HDF",
            &[[1.0, 4.0], [9.0, 4.0]],
        );
        let far = structure("Connection", "far", &[[1.0, 6.0], [9.0, 6.0]]);
        let mut parts = row(&[line[0], line[1], [3.0, 6.0], [4.0, 7.0]]);
        parts.parts = vec![[0, 2], [2, 2]];
        // The rows (`None`: no table), the source, the lines, the differences.
        type Case = (
            Option<Vec<Feature>>,
            &'static str,
            Vec<Vec<Point>>,
            Vec<&'static str>,
        );
        let l = |f: &Feature| f.points.clone();
        let cases: Vec<Case> = vec![
            (
                Some(vec![row(&line)]),
                "source HDF",
                vec![line.to_vec()],
                vec![],
            ),
            (
                Some(vec![row(&[line[1], line[0]])]),
                "source HDF",
                vec![vec![line[1], line[0]]],
                vec![],
            ),
            (
                Some(vec![parts.clone()]),
                "source HDF",
                vec![l(&parts)],
                vec![],
            ),
            (
                Some(vec![lateral.clone(), row(&line), bare.clone()]),
                "source HDF",
                vec![l(&lateral), line.to_vec(), l(&bare)],
                vec![],
            ),
            (
                Some(vec![
                    lateral.clone(),
                    row(&[line[0], [8.0, 7.0]]),
                    bare.clone(),
                ]),
                "geometry text",
                vec![l(&lateral), line.to_vec(), l(&bare)],
                vec!["\"c\" is drawn elsewhere in the HDF"],
            ),
            (
                Some(vec![other.clone(), row(&line), lateral.clone()]),
                "geometry text",
                vec![line.to_vec(), l(&lateral)],
                vec!["\"old\" is only in the HDF"],
            ),
            (
                Some(vec![row(&line), far]),
                "geometry text",
                vec![line.to_vec()],
                vec!["\"far\" is drawn elsewhere in the HDF"],
            ),
            (
                Some(vec![other]),
                "geometry text",
                vec![line.to_vec()],
                vec!["\"c\" is not in the HDF", "\"old\" is only in the HDF"],
            ),
            (
                Some(vec![row(&line), row(&line)]),
                "geometry text",
                vec![line.to_vec()],
                vec!["\"c\" is drawn elsewhere in the HDF"],
            ),
            (
                None,
                "geometry text",
                vec![line.to_vec()],
                vec!["\"c\" is not in the HDF"],
            ),
        ];
        for (rows, source, lines, differences) in cases {
            let a = area_lines(&g, &SQ, &with_structures(rows.clone()));
            assert_eq!((a.structure_source, &a.lines), (source, &lines), "{rows:?}");
            assert_eq!(a.warnings.len(), usize::from(!differences.is_empty()));
            for d in &differences {
                assert!(a.warnings[0].contains(d), "{d}: {:?}", a.warnings);
            }
            assert!(!a.warnings.iter().any(|w| w.contains("drawn only")));
        }
        // An area that no connection touches has none and nothing to report.
        let elsewhere = SQ.map(|p| [p[0] + 50.0, p[1]]);
        let a = area_lines(&g, &elsewhere, &with_structures(Some(vec![row(&line)])));
        assert_eq!((a.lines.len(), a.warnings.len()), (0, 0));
    }

    /// A connection whose line cannot be read belongs to the 2D areas it ends
    /// at, or to every area when it names none.
    #[test]
    fn unreadable_connections_are_named_by_their_areas() {
        let area = |name: &str, is_2d: i32| {
            format!("Storage Area={name},0,0\nStorage Area Is2D={is_2d}\n\n")
        };
        for (ends, named) in [
            ("", [true, true]),
            (
                "Connection Up SA=\nConnection Dn SA=                \n",
                [true, true],
            ),
            ("Connection Up SA=A\nConnection Dn SA=\n", [true, false]),
            (
                "Connection Up SA=Pond\nConnection Dn SA=A               \n",
                [true, false],
            ),
            ("Connection Up SA=A\nConnection Dn SA=B\n", [true, true]),
            ("Connection Up SA=Pond\n", [true, true]),
        ] {
            let text = area("A", -1)
                + &area("B", -1)
                + &area("Pond", 0)
                + "Connection=bad ,0,0\nConnection Line=2\n   not a number\n"
                + ends;
            let g = crate::gtext::parse(&text).unwrap();
            for rows in [
                None,
                Some(Vec::new()),
                Some(vec![structure(
                    "Connection",
                    "bad",
                    &[[2.0, 2.0], [8.0, 8.0]],
                )]),
                Some(vec![structure("Lateral", "bad", &[[2.0, 2.0], [8.0, 8.0]])]),
            ] {
                let stored = rows
                    .as_ref()
                    .is_some_and(|r| r.iter().any(|f| connection_name(f) == Some("bad")));
                let src = with_structures(rows);
                for (name, named) in ["A", "B"].into_iter().zip(named) {
                    let found = unreadable_connections(&g, name, &src);
                    assert_eq!(found.len(), usize::from(named), "{ends:?} {name}");
                    for (connection, why) in found {
                        assert_eq!(connection, "bad");
                        assert_eq!(why.contains("source geometry HDF"), stored, "{why}");
                    }
                }
                // A run that meshes only B still names a connection of A's.
                let left = text_warnings(&g, &src, &["B"]);
                assert_eq!(left.len(), usize::from(!named[1]), "{ends:?} {left:?}");
                // So does one in which every area has a supplied conceptual mesh.
                let all = text_warnings(&g, &src, &[]);
                assert_eq!(all.len(), 1, "{ends:?} {all:?}");
                assert!(left.iter().chain(&all).all(|w| w.contains("\"bad\"")));
            }
        }
    }

    /// A lateral structure whose tail water is the area, or whose stored
    /// centerline touches it, is enforced by HEC-RAS from the geometry HDF
    /// only: a text-only run cannot reproduce it.
    #[test]
    fn laterals_ending_in_the_area_are_unrepresented_in_text() {
        let text = "River Reach=R,1\nType RM Length L Ch R = 6 ,100     ,,,\n\
            Lateral Weir Pos= 0 \n\
            Lateral Weir End=                ,                ,        ,A               \n\
            Lateral Weir Centerline= 0 \n\
            Type RM Length L Ch R = 6 ,90      ,,,\n\
            Lateral Weir End=                ,                ,        ,Other\n\
            Lateral Weir Centerline= 2 \n               5              -5               5              15\n\
            Type RM Length L Ch R = 6 ,80      ,,,\n\
            Lateral Weir End=                ,                ,        ,Other\n\
            Lateral Weir Centerline= 2 \n             100             100             110             100\n\
            Type RM Length L Ch R = 1 ,70      ,1,1,1\n";
        let g = crate::gtext::parse(text).unwrap();
        assert_eq!(g.laterals.len(), 3);
        assert_eq!(g.laterals[0].tail_area.as_deref(), Some("A"));
        assert_eq!(g.laterals[1].centerline.len(), 2);
        let u = unrepresented_in_text(&g, "A", &SQ);
        assert_eq!(u.len(), 2, "{u:?}");
        assert!(u[0].contains("line 2") && u[1].contains("line 6"), "{u:?}");
        assert!(
            unrepresented_in_text(&g, "B", &[[200.0, 200.0], [210.0, 200.0], [210.0, 210.0]])
                .is_empty()
        );
    }

    #[test]
    fn text_breaklines_without_an_hdf_warn() {
        let g = GeometryText {
            program_version: None,
            areas: Vec::new(),
            breaklines: vec![TextBreakline {
                name: "b".into(),
                line: 1,
                points: vec![[-5.0, 5.0], [15.0, 5.0]],
                keys: Default::default(),
            }],
            ..Default::default()
        };
        let l = area_lines(
            &g,
            &SQ,
            &SourceFeatures::unavailable("no source geometry HDF"),
        );
        assert_eq!(l.lines, vec![vec![[-5.0, 5.0], [15.0, 5.0]]]);
        assert_eq!(l.breakline_source, "geometry text");
        assert_eq!(l.warnings.len(), 1);
        // With an HDF holding the same breakline (two parts), its rows win, and
        // structures follow. Region boundaries are not enforced mesh lines
        // (`legacy::compare::enforced_lines`).
        let f = |name: &str, pts: Vec<Point>, parts: Vec<[i64; 2]>| Feature {
            index: 0,
            attributes: [("Name".to_string(), json!(name))].into_iter().collect(),
            points: pts,
            parts,
        };
        let src = SourceFeatures {
            source: Some("x.g01.hdf".into()),
            unavailable: None,
            not_needed: false,
            skipped: Vec::new(),
            breaklines: Some(vec![f("b", vec![[-5.0, 5.0], [15.0, 5.0]], vec![[0, 2]])]),
            regions: Some(vec![f(
                "r",
                vec![[1.0, 1.0], [3.0, 1.0], [3.0, 3.0]],
                vec![],
            )]),
            structures: Some(vec![
                f("", vec![[50.0, 50.0], [60.0, 50.0]], vec![]),
                f("", vec![[2.0, 8.0], [8.0, 8.0]], vec![]),
            ]),
        };
        let l = area_lines(&g, &SQ, &src);
        assert_eq!(l.breakline_source, "source HDF");
        assert!(l.warnings.is_empty(), "{:?}", l.warnings);
        assert_eq!(l.lines.len(), 2);
        assert_eq!(
            l.inputs.refinement_regions.len(),
            1,
            "region kept for seeds"
        );
        assert_eq!(l.lines[1], vec![[2.0, 8.0], [8.0, 8.0]]);
        // A stale HDF breakline: the text wins, with a warning.
        let mut stale = src.clone();
        stale.breaklines.as_mut().unwrap()[0].points[1] = [15.0, 6.0];
        let l = area_lines(&g, &SQ, &stale);
        assert_eq!(l.breakline_source, "geometry text");
        assert_eq!(l.warnings.len(), 1);
        // A multi-part HDF row whose first part is the text's line (RAS
        // Commander's `set_breakline_parts`): the row pairs, and its parts reach
        // seed generation. Ras.exe enforces the text's line; RAS Mapper the
        // row's parts joined.
        let mut parts = src.clone();
        parts.breaklines = Some(vec![f(
            "b",
            vec![[-5.0, 5.0], [15.0, 5.0], [2.0, 2.0], [8.0, 3.0]],
            vec![[0, 2], [2, 2]],
        )]);
        let l = area_lines(&g, &SQ, &parts);
        assert_eq!(l.breakline_source, "source HDF");
        assert_eq!(l.inputs.breaklines[0].parts, vec![[0, 2], [2, 2]]);
        assert_eq!(l.lines[0], vec![[-5.0, 5.0], [15.0, 5.0]]);
        assert_eq!(l.warnings.len(), 1, "{:?}", l.warnings);
        let l = area_lines_for(&g, &SQ, &parts, legacy::TargetHost::RasMapper);
        assert_eq!(
            l.lines[0],
            vec![[-5.0, 5.0], [15.0, 5.0], [2.0, 2.0], [8.0, 3.0]]
        );
        assert!(l.warnings.is_empty(), "{:?}", l.warnings);
        assert_eq!(l.lines.len(), 2);
    }

    fn feat(i: usize, name: &str, pts: Vec<Point>) -> Feature {
        Feature {
            index: i,
            attributes: [("Name".to_string(), json!(name))].into_iter().collect(),
            parts: vec![[0, pts.len() as i64]],
            points: pts,
        }
    }

    fn tbl(name: &str, pts: Vec<Point>) -> TextBreakline {
        TextBreakline {
            name: name.into(),
            line: 1,
            points: pts,
            keys: Default::default(),
        }
    }

    #[test]
    fn breaklines_pair_one_to_one_in_any_order() {
        let (a, b) = (vec![[1.0, 1.0], [9.0, 1.0]], vec![[1.0, 5.0], [9.0, 5.0]]);
        // Rows in another order still pair; each row with its own text line.
        let hdf = [feat(0, "b", b.clone()), feat(1, "a", a.clone())];
        let text = [tbl("a", a.clone()), tbl("b", b.clone())];
        assert_eq!(pair_breaklines(&hdf, &text), Some(vec![1, 0]));
        // Two text lines cannot share one row.
        let hdf2 = [feat(0, "a", a.clone()), feat(1, "x", b.clone())];
        assert_eq!(
            pair_breaklines(&hdf2, &[tbl("a", a.clone()), tbl("a", a.clone())]),
            None
        );
        // Duplicate names with identical points pair one to one.
        let dup = [feat(0, "d", a.clone()), feat(1, "d", a.clone())];
        assert_eq!(
            pair_breaklines(&dup, &[tbl("d", a.clone()), tbl("d", a.clone())]).map(|mut v| {
                v.sort();
                v
            }),
            Some(vec![0, 1])
        );
        // Different counts never pair.
        assert_eq!(pair_breaklines(&hdf[..1], &text), None);

        // area_lines keeps HDF order; complete_settings follows it with each
        // breakline's own coordinates.
        let g = GeometryText {
            program_version: None,
            areas: Vec::new(),
            breaklines: text.to_vec(),
            ..Default::default()
        };
        let src = SourceFeatures {
            source: Some("x.g01.hdf".into()),
            unavailable: None,
            not_needed: false,
            skipped: Vec::new(),
            breaklines: Some(hdf.to_vec()),
            regions: Some(Vec::new()),
            structures: Some(Vec::new()),
        };
        let sq = [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]];
        let l = area_lines(&g, &sq, &src);
        assert_eq!(l.breakline_source, "source HDF");
        assert_eq!(l.lines, vec![b.clone(), a.clone()]);
        let area = crate::gtext::parse(super::super::tests::G)
            .unwrap()
            .areas
            .remove(0);
        let refs: Vec<&TextBreakline> = l.text_breaklines.iter().collect();
        let mut s = LegacyMeshSettings::from_text(&area, &refs, None).unwrap();
        assert_eq!(s.breaklines[0].name.trim(), "a");
        l.complete_settings(&mut s);
        let names: Vec<&str> = s.breaklines.iter().map(|x| x.name.trim()).collect();
        assert_eq!(names, ["b", "a"]);
        assert_eq!(s.breaklines[0].points, b);
        assert_eq!(s.breaklines[1].points, a);
    }

    #[test]
    fn touches_indexed_matches_brute_force_and_threaded() {
        let per = vec![
            [0.0, 0.0],
            [100.0, 0.0],
            [100.0, 40.0],
            [60.0, 40.0],
            [60.0, 100.0],
            [0.0, 100.0],
            [0.0, 0.0],
        ];
        let open = open_ring(&per);
        let rix = legacy::ringindex::RingIndex::new(&open);
        let brute = |pts: &[Point], closed: bool| -> bool {
            if pts.iter().any(|&p| predicates::inside(p, &open)) {
                return true;
            }
            let n = open.len();
            let mut segs: Vec<(Point, Point)> = pts.windows(2).map(|w| (w[0], w[1])).collect();
            if closed && pts.len() >= 2 {
                segs.push((pts[pts.len() - 1], pts[0]));
            }
            let crosses = segs.iter().any(|&(a, b)| {
                (0..n).any(|i| predicates::segments_intersect(a, b, open[i], open[(i + 1) % n]))
            });
            crosses
                || (closed && pts.len() >= 3 && open.iter().any(|&p| predicates::inside(p, pts)))
        };
        let mut bls = Vec::new();
        for k in 0..120 {
            let x = (k % 15) as f64 * 10.0 - 20.0;
            let y = (k / 15) as f64 * 15.0 - 10.0;
            let pts = vec![[x, y], [x + 25.0, y + 7.0], [x + 10.0, y + 20.0]];
            assert_eq!(
                touches_indexed(&pts, &[], &open, &rix, false),
                brute(&pts, false),
                "open k={k}"
            );
            assert_eq!(
                touches_indexed(&pts, &[], &open, &rix, true),
                brute(&pts, true),
                "closed k={k}"
            );
            bls.push(tbl(&format!("bl_{k}"), pts));
        }
        let g = GeometryText {
            program_version: None,
            areas: Vec::new(),
            breaklines: bls,
            ..Default::default()
        };
        let src = SourceFeatures::default();
        let r1 = crate::par::with_threads(1, || area_lines(&g, &per, &src));
        let r8 = crate::par::with_threads(8, || area_lines(&g, &per, &src));
        assert_eq!(r1.lines, r8.lines);
        assert_eq!(r1.text_breaklines.len(), r8.text_breaklines.len());
    }
}
