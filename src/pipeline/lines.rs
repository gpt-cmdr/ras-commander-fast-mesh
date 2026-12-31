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
//! was read. For breaklines that is all of the area's lines or none.
//! Connections are taken one by one: a row that pairs stays, and one that does
//! not gives way to the text ([`text_connections`] gives its lines as `Ras.exe`
//! writes them). A connection may run the other way in the HDF. One whose text
//! record cannot be read is an error in every case ([`unreadable_connections`]).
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

use super::SeedSource;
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

/// The points of a row that an entry of its part table stands for; `None` if
/// there are none or the row does not have them.
fn part_of(points: &[Point], [start, count]: [i64; 2]) -> Option<(usize, usize)> {
    let start = usize::try_from(start).ok()?;
    let count = usize::try_from(count).ok().filter(|&c| c > 0)?;
    (start.checked_add(count)? <= points.len()).then_some((start, count))
}

fn ranges(points: &[Point], parts: &[[i64; 2]]) -> Vec<(usize, usize)> {
    let r: Vec<(usize, usize)> = (parts.iter()).filter_map(|&p| part_of(points, p)).collect();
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

/// The points of an HDF row that the text's connection is compared with: its
/// only part, or the first of several, which is all that the `.g##` text can
/// hold (see [`first_part_is`]). Points in two parts have no segment between
/// them, so they are not the same points in one. `None`: a part is not a range
/// of the row's points.
fn text_part(f: &Feature) -> Option<&[Point]> {
    let mut parts = f.parts.iter().map(|&p| part_of(&f.points, p));
    let Some(first) = parts.next() else {
        return Some(&f.points);
    };
    let (start, count) = first?;
    (parts.all(|p| p.is_some())).then(|| &f.points[start..start + count])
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
    /// Where the SA/2D connections come from: `"source HDF"`, `"geometry text"`,
    /// `"source HDF and geometry text"` or `"none"`. Lateral structures are the
    /// HDF's in any case, if there is one.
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
    connection_in(&f.attributes)
}

fn connection_in(row: &Map<String, Value>) -> Option<&str> {
    let text = |k: &str| (row.get(k).and_then(Value::as_str)).map_or("", str::trim);
    (text("Type").eq_ignore_ascii_case("Connection")).then(|| text("Connection"))
}

/// The two-point minimum of a line: a second point away from the first.
fn is_line(points: &[Point]) -> bool {
    points.iter().any(|p| *p != points[0])
}

/// The rows of `Geometry/Structures` that the mesh of one area uses, by the
/// rule in the module note, and their source. `touching` tells which rows touch
/// the area. When an HDF was read, also a record for each name whose
/// connections in the text and the HDF differ: `name`, `difference` and the HDF
/// table's rows of that name that are left out (`hdf_rows`, from 0).
fn structure_rows(
    g: &GeometryText,
    src: &SourceFeatures,
    touching: impl Fn(&[Feature]) -> Vec<bool>,
) -> (Vec<Feature>, &'static str, Vec<Value>) {
    let mut text = text_connections(g);
    if src.source.is_none() {
        let mut here = touching(&text).into_iter();
        text.retain(|_| here.next() == Some(true));
        return (text, "geometry text", Vec::new());
    }
    let rows = src.structures.as_deref().unwrap_or_default();
    // The text has no line for these, so their rows stay.
    let without_line: HashSet<&str> = (g.connections.iter())
        .filter(|c| c.unreadable || !is_line(&c.points))
        .map(|c| c.name.trim())
        .collect();
    text.retain(|f| is_line(&f.points));
    let same = |f: &Feature, t: &Feature| {
        let reversed = || t.points.iter().rev().copied().collect::<Vec<Point>>();
        connection_name(f) == connection_name(t)
            && text_part(f)
                .is_some_and(|part| same_points(part, &t.points) || same_points(part, &reversed()))
    };
    let here = touching(rows);
    let text_here = touching(&text);
    let mut by_name: HashMap<&str, Vec<usize>> = HashMap::new();
    for (j, f) in rows.iter().enumerate() {
        if let Some(name) = connection_name(f) {
            by_name.entry(name).or_default().push(j);
        }
    }
    // Pairs the lines in this area, or those elsewhere, with the rows `of`.
    let pair = |in_area: bool, of: &dyn Fn(usize) -> bool| -> Vec<(usize, Option<usize>)> {
        let lines: Vec<usize> = (0..text.len())
            .filter(|&i| text_here[i] == in_area)
            .collect();
        let row_of = |&i: &usize| -> Vec<usize> {
            let named = connection_name(&text[i]).and_then(|name| by_name.get(name));
            let named = named.into_iter().flatten().copied().filter(|&j| of(j));
            named.filter(|&j| same(&rows[j], &text[i])).collect()
        };
        let ok: Vec<Vec<usize>> = lines.iter().map(row_of).collect();
        let row_of = pair_rows(&ok, rows.len());
        lines.into_iter().zip(row_of).collect()
    };
    let own = pair(true, &|j| here[j]);
    let mut paired: HashSet<usize> = own.iter().filter_map(|(_, row)| *row).collect();
    let mut without_row = vec![false; text.len()];
    for (i, row) in own {
        without_row[i] = row.is_none();
    }
    // The text has only the first part of a row. If that is elsewhere, so is the
    // line of a row that has another part here.
    let first_parts: Vec<(usize, Feature)> = (rows.iter().enumerate())
        .filter(|(j, f)| here[*j] && f.parts.len() > 1)
        .filter_map(|(j, f)| {
            let points = text_part(f)?.to_vec();
            let first = Feature {
                points,
                ..Feature::default()
            };
            Some((j, first))
        })
        .collect();
    let (first_of, first): (Vec<usize>, Vec<Feature>) = first_parts.into_iter().unzip();
    let elsewhere: HashSet<usize> = (first_of.into_iter().zip(touching(&first)))
        .filter_map(|(j, touches)| (!touches).then_some(j))
        .collect();
    if !elsewhere.is_empty() {
        let rows_there = pair(false, &|j| !here[j] || elsewhere.contains(&j));
        let rows_there = rows_there.into_iter().filter_map(|(_, row)| row);
        paired.extend(rows_there.filter(|j| elsewhere.contains(j)));
    }
    let mut added: Vec<Feature> = (text.into_iter().zip(without_row))
        .filter_map(|(t, without)| without.then_some(t))
        .collect();
    let left_out = |j: usize, f: &Feature| {
        connection_name(f).is_some_and(|n| !without_line.contains(n)) && !paired.contains(&j)
    };
    // By name: what differs, and the rows that are left out.
    let mut differ: BTreeMap<&str, (&str, Vec<&Feature>)> = BTreeMap::new();
    for t in &added {
        let name = connection_name(t).unwrap_or("");
        let in_hdf = rows.iter().any(|f| connection_name(f) == Some(name));
        let how = if in_hdf {
            "is drawn differently in the HDF"
        } else {
            "is not in the HDF"
        };
        differ.insert(name, (how, Vec::new()));
    }
    for (_, f) in (rows.iter().enumerate()).filter(|(j, f)| here[*j] && left_out(*j, f)) {
        let name = connection_name(f).unwrap_or("");
        let drawn = |c: &&TextConnection| c.name.trim() == name;
        let how = match g.connections.iter().find(drawn) {
            None => "is only in the HDF",
            // The text's line has its row, or is not in this area.
            Some(_)
                if paired
                    .iter()
                    .any(|&j| connection_name(&rows[j]) == Some(name)) =>
            {
                "has another row in the HDF"
            }
            Some(_) => "is drawn differently in the HDF",
        };
        (differ.entry(name).or_insert((how, Vec::new())).1).push(f);
    }
    let differ: Vec<Value> = (differ.into_iter())
        .map(|(name, (how, rows))| {
            let how = match rows.iter().map(|f| f.parts.len()).max() {
                Some(parts) if parts > 1 => format!("{how} ({parts} parts)"),
                _ => how.to_string(),
            };
            let rows: Vec<usize> = rows.iter().map(|f| f.index).collect();
            json!({"name": name, "difference": how, "hdf_rows": rows})
        })
        .collect();
    // A line of the text takes the place of a row of its name that is left out;
    // one without such a row comes last.
    let from_text = !added.is_empty();
    let mut chosen: Vec<Feature> = Vec::new();
    let mut from_hdf = false;
    for (j, f) in rows.iter().enumerate().filter(|(j, _)| here[*j]) {
        if !left_out(j, f) {
            from_hdf |= connection_name(f).is_some();
            chosen.push(f.clone());
            continue;
        }
        let name = connection_name(f);
        if let Some(i) = added.iter().position(|t| connection_name(t) == name) {
            chosen.push(added.remove(i));
        }
    }
    chosen.append(&mut added);
    let source = match (from_hdf, from_text) {
        (true, true) => "source HDF and geometry text",
        (true, false) => "source HDF",
        (false, true) => "geometry text",
        // No connection is in this area.
        (false, false) if !differ.is_empty() => "geometry text",
        (false, false) => match &src.structures {
            Some(_) => "source HDF",
            None if g.connections.is_empty() => "none",
            None => "geometry text",
        },
    };
    (chosen, source, differ)
}

/// The named ends of a connection: storage areas and 2D areas.
fn ends(c: &TextConnection) -> Vec<&str> {
    let ends = ["Connection Up SA", "Connection Dn SA"].iter();
    ends.filter_map(|k| c.keys.get(*k).map(|v| v.trim()))
        .collect()
}

/// SA/2D connections whose `Connection Line=` cannot be read, so the mesh of
/// the area `name` cannot be known to follow it: (name, reason). One that ends
/// at another 2D area and not at this one is that area's. `chosen` is the
/// area's [`MesherInputs::structures`].
pub fn unreadable_connections(
    g: &GeometryText,
    name: &str,
    src: &SourceFeatures,
    chosen: &[StructureInput],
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
                "its Connection Line cannot be read: it has a bad count or number, not as many \
                 values as it announces, or a second record with other points (geometry text line \
                 {})",
                c.line
            );
            let mut stored = src.structures.iter().flatten().filter_map(connection_name);
            let mut chosen = chosen.iter().filter_map(|s| connection_in(&s.attributes));
            if chosen.any(|n| n == name) {
                why += "; the source geometry HDF's line of that name is used, which can differ";
            } else if stored.any(|n| n == name) {
                why += "; the source geometry HDF has a line of that name, which does not touch \
                        this area";
            }
            (name.to_string(), why)
        })
        .collect()
}

/// Lines of the text that are in no mesh and that no area names: breaklines
/// that are no line or touch no 2D area, connections that are no line, and
/// unreadable connections of 2D areas other than those meshed `from_text`. If
/// that is none, every area has a supplied conceptual mesh, and only the
/// unreadable connections are named. Returns a warning for each of these
/// causes, and all of its lines, with their `name` and the text's `line`.
pub(super) fn text_warnings(
    g: &GeometryText,
    src: &SourceFeatures,
    from_text: &[&str],
) -> (Vec<String>, Map<String, Value>) {
    let mut out = Vec::new();
    let mut all = Map::new();
    let mut warn = |cause: &str, what: &str, lines: Vec<(&str, usize)>| {
        if !lines.is_empty() {
            let named = |(name, line): &(&str, usize)| format!("{:?} (line {line})", name.trim());
            let shown = super::listed(lines.iter().map(named).collect());
            out.push(format!(
                "geometry text: {} {what}: {shown} (manifest areas[0].lines_in_no_mesh.{cause})",
                lines.len()
            ));
            let record = |(name, line): &(&str, usize)| json!({"name": name.trim(), "line": line});
            all.insert(cause.into(), lines.iter().map(record).collect());
        }
    };
    if !from_text.is_empty() {
        let (drawn, bare): (Vec<&TextBreakline>, Vec<&TextBreakline>) =
            g.breaklines.iter().partition(|b| is_line(&b.points));
        fn named<'a>(lines: &[&'a TextBreakline]) -> Vec<(&'a str, usize)> {
            lines.iter().map(|b| (b.name.as_str(), b.line)).collect()
        }
        warn(
            "breaklines_without_two_points",
            "breakline(s) have fewer than two distinct points and add nothing to a mesh",
            named(&bare),
        );
        warn(
            "breaklines_outside_the_areas",
            "breakline(s) touch no 2D area, so no mesh has them",
            named(&in_no_area(g, drawn)),
        );
        warn(
            "connections_without_two_points",
            "SA/2D connection(s) have fewer than two distinct points in the text, so a mesh has \
             them only if the source geometry HDF does",
            (g.connections.iter())
                .filter(|c| !c.unreadable && !is_line(&c.points))
                .map(|c| (c.name.as_str(), c.line))
                .collect(),
        );
    }
    let named: HashSet<String> = (from_text.iter())
        .flat_map(|name| unreadable_connections(g, name, src, &[]))
        .map(|(name, _)| name)
        .collect();
    warn(
        "unreadable_connections",
        "SA/2D connection(s) with a Connection Line that cannot be read belong to no 2D area \
         that this run meshes from the text",
        (g.connections.iter())
            .filter(|c| c.unreadable && !named.contains(c.name.trim()))
            .map(|c| (c.name.as_str(), c.line))
            .collect(),
    );
    (out, all)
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
    chosen_lines(g, perimeter, src, host, None).0
}

/// What a run without source features (`why`) misses, for the seeds that a
/// `legacy_701` run meshes (`None`: another use of the lines). Refinement regions
/// shape generated seeds only: neither HEC-RAS's compile of saved points nor
/// [`legacy::compare::enforced_lines`] has their boundaries as mesh lines.
fn unavailable_warning(why: &str, seeds: Option<SeedSource>) -> String {
    let effect = match seeds {
        Some(SeedSource::Stored) => {
            "With stored seeds the mesh does not depend on refinement regions, as HEC-RAS compiles \
             saved points without them. A lateral structure of the text that ends in or touches \
             the area has its own warning"
        }
        Some(SeedSource::Generated) => {
            "Refinement regions shape generated seeds, so if the geometry has any, the mesh can \
             differ from RAS Mapper's: pass a readable source .g##.hdf (--source-hdf), or mesh the \
             saved points of the text, which do not depend on them (--seeds stored). A lateral \
             structure of the text that ends in or touches the area has its own warning"
        }
        None => {
            "If the geometry has any, the mesh can differ: pass a readable source .g##.hdf \
             (--source-hdf)"
        }
    };
    format!(
        "{why}: text breaklines and SA/2D connection centerlines are enforced from the text; \
         refinement regions and lateral-structure centerlines are stored only in the geometry HDF \
         and are not used. {effect}"
    )
}

/// [`area_lines_for`], and a record of every difference between the SA/2D
/// connections of the text and the HDF ([`structure_rows`]). `seeds` only words
/// the warning about missing source features ([`unavailable_warning`]).
pub(super) fn chosen_lines(
    g: &GeometryText,
    perimeter: &[Point],
    src: &SourceFeatures,
    host: legacy::TargetHost,
    seeds: Option<SeedSource>,
) -> (AreaLines, Vec<Value>) {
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
    let (rows, structure_source, differ) = structure_rows(g, src, |v| test_mask(v, false));
    if !differ.is_empty() {
        let text = |d: &Value, key: &str| d[key].as_str().unwrap_or("").to_string();
        let named = |d: &Value| format!("{:?} {}", text(d, "name"), text(d, "difference"));
        warnings.push(format!(
            "the source geometry HDF's SA/2D connections differ from the text's: {}; for these \
             the text's line is enforced, or none if the text has none (the manifest area lists \
             all of them under connection_differences)",
            super::listed(differ.iter().map(named).collect())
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
        warnings.push(unavailable_warning(why, seeds));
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
    let chosen = AreaLines {
        text_breaklines: text_bls,
        inputs,
        lines,
        breakline_source,
        hdf_of_text,
        structure_source,
        unrepresented: Vec::new(),
        warnings,
    };
    (chosen, differ)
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

    /// The text decides which SA/2D connections an area has. An HDF row is used
    /// when it is the text's, in either direction; otherwise the text's line
    /// takes its place, and a warning names every difference.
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
                "source HDF and geometry text",
                vec![l(&lateral), line.to_vec(), l(&bare)],
                vec!["\"c\" is drawn differently in the HDF"],
            ),
            (
                Some(vec![other.clone(), row(&line), lateral.clone()]),
                "source HDF",
                vec![line.to_vec(), l(&lateral)],
                vec!["\"old\" is only in the HDF"],
            ),
            (
                Some(vec![row(&line), far]),
                "source HDF",
                vec![line.to_vec()],
                vec!["\"far\" is drawn differently in the HDF"],
            ),
            (
                Some(vec![other]),
                "geometry text",
                vec![line.to_vec()],
                vec!["\"c\" is not in the HDF", "\"old\" is only in the HDF"],
            ),
            (
                Some(vec![row(&line), row(&line)]),
                "source HDF",
                vec![line.to_vec()],
                vec!["\"c\" has another row in the HDF"],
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

    /// Text with one `Connection Line=` for each name and its points.
    fn with_connections(connections: &[(&str, &[Point])]) -> GeometryText {
        let mut text = String::from("Storage Area=A,0,0\nStorage Area Is2D=-1\n");
        for (name, points) in connections {
            text += &format!(
                "\nConnection={name},0,0\nConnection Line={}\n",
                points.len()
            );
            for p in *points {
                text += &format!("{:16}{:16}\n", p[0], p[1]);
            }
        }
        crate::gtext::parse(&text).unwrap()
    }

    /// The points of two parts have no segment between them, so a row is the
    /// text's line only if its one part is, or the first of several.
    #[test]
    fn a_connection_is_compared_with_the_parts_of_its_row() {
        let line: [Point; 4] = [[1.0, 2.0], [9.0, 2.0], [1.0, 8.0], [9.0, 8.0]];
        let back: Vec<Point> = line.iter().rev().copied().collect();
        // The text's points, the parts of the row with `line`'s, and whether
        // they are the same line.
        type Case<'a> = (&'a [Point], &'a [[i64; 2]], bool);
        let cases: [Case; 21] = [
            (&line, &[], true),
            (&back, &[], true),
            (&line, &[[0, 4]], true),
            (&back, &[[0, 4]], true),
            // No segment joins the second point to the third.
            (&line, &[[0, 2], [2, 2]], false),
            (&back, &[[0, 2], [2, 2]], false),
            (&line, &[[0, 1], [1, 3]], false),
            // The first of several parts, in either direction, and no other.
            (&line[..2], &[[0, 2], [2, 2]], true),
            (&[line[1], line[0]], &[[0, 2], [2, 2]], true),
            (&line[2..], &[[0, 2], [2, 2]], false),
            (&line[2..], &[[2, 2], [0, 2]], true),
            // One part need not have all points of the row.
            (&line[..2], &[[0, 2]], true),
            (&line, &[[0, 2]], false),
            (&back, &[[1, 3]], false),
            (&line[..2], &[], false),
            // A range that the row does not have is no line.
            (&line, &[[0, 5]], false),
            (&line, &[[-1, 4]], false),
            (&line[..2], &[[0, 2], [2, 3]], false),
            (&line[..2], &[[0, 2], [4, 0]], false),
            (&line[..2], &[[0, 2], [i64::MAX, 2]], false),
            (&line[..2], &[[0, 2], [-2, 2]], false),
        ];
        for (text, parts, same) in cases {
            let g = with_connections(&[("c", text)]);
            let mut row = structure("Connection", "c", &line);
            row.parts = parts.to_vec();
            let a = area_lines(&g, &SQ, &with_structures(Some(vec![row.clone()])));
            let case = format!("{text:?} {parts:?}");
            let source = ["geometry text", "source HDF"][usize::from(same)];
            assert_eq!(a.structure_source, source, "{case}");
            assert_eq!(a.warnings.len(), usize::from(!same), "{case}");
            assert_eq!(a.inputs.structures.len(), 1, "{case}");
            if !same {
                assert_eq!(a.lines, [text.to_vec()], "{case}");
                assert_eq!(a.warnings[0].contains(" parts)"), parts.len() > 1, "{case}");
            }
        }
        // One point in each of two parts is no line at all.
        let text: [Point; 2] = [[1.0, 2.0], [9.0, 2.0]];
        let mut row = structure("Connection", "c", &text);
        row.parts = vec![[0, 1], [1, 1]];
        let g = with_connections(&[("c", &text)]);
        let a = area_lines(&g, &SQ, &with_structures(Some(vec![row])));
        assert_eq!((a.lines, a.warnings.len()), (vec![text.to_vec()], 1));
    }

    /// The text holds only the first part of a row. The others can be in an area
    /// that this part is not in.
    #[test]
    fn a_later_part_of_a_connection_is_in_its_own_area() {
        let points = [[21.0, 2.0], [29.0, 2.0], [1.0, 8.0], [9.0, 8.0]];
        let mut row = structure("Connection", "c", &points);
        row.parts = vec![[0, 2], [2, 2]];
        let src = with_structures(Some(vec![row]));
        let other = SQ.map(|p| [p[0] + 20.0, p[1]]);
        for first in [[points[0], points[1]], [points[1], points[0]]] {
            let g = with_connections(&[("c", &first)]);
            for area in [&SQ, &other] {
                let a = area_lines(&g, area, &src);
                assert_eq!(a.structure_source, "source HDF");
                assert_eq!(a.warnings, Vec::<String>::new());
                assert_eq!(a.inputs.structures.len(), 1);
                assert_eq!(a.inputs.structures[0].parts, [[0, 2], [2, 2]]);
            }
        }
        // A row that differs from the text is in neither area.
        let g = with_connections(&[("c", &[[21.0, 3.0], [29.0, 3.0]])]);
        let a = area_lines(&g, &SQ, &src);
        assert_eq!((a.inputs.structures.len(), a.warnings.len()), (0, 1));
        let a = area_lines(&g, &other, &src);
        assert_eq!(a.lines, [vec![[21.0, 3.0], [29.0, 3.0]]]);
    }

    /// Two connections of one name that are the same within the tolerance, on
    /// either side of a perimeter: each area has its own, once and whole.
    #[test]
    fn a_line_takes_a_row_of_its_own_area_first() {
        let [inside, outside] = [9.99996, 10.00004].map(|x| [[x, 2.0], [x, 8.0]]);
        let row = |line: &[Point]| structure("Connection", "c", line);
        let right = SQ.map(|p| [p[0] + 10.0, p[1]]);
        for lines in [[inside, outside], [outside, inside]] {
            let g = with_connections(&[("c", &lines[0]), ("c", &lines[1])]);
            for rows in [[inside, outside], [outside, inside]] {
                let src = with_structures(Some(rows.iter().map(|r| row(r)).collect()));
                for (area, line) in [(&SQ, inside), (&right, outside)] {
                    let a = area_lines(&g, area, &src);
                    assert_eq!(a.lines, [line.to_vec()]);
                    assert_eq!((a.structure_source, a.warnings.len()), ("source HDF", 0));
                }
            }
        }
        // The row outside the area does not take the line from the one with a
        // second part.
        let mut whole = row(&[[0.0, 2.0], [0.0, 8.0], [3.0, 2.0], [3.0, 8.0]]);
        whole.parts = vec![[0, 2], [2, 2]];
        let near = row(&[[-5e-5, 2.0], [-5e-5, 8.0]]);
        let g = with_connections(&[("c", &[[0.0, 2.0], [0.0, 8.0]])]);
        for rows in [vec![near.clone(), whole.clone()], vec![whole, near]] {
            let a = area_lines(&g, &SQ, &with_structures(Some(rows)));
            assert_eq!(a.inputs.structures.len(), 1);
            assert_eq!(a.inputs.structures[0].parts, [[0, 2], [2, 2]]);
            assert_eq!(a.warnings.len(), 0);
        }
    }

    /// A line elsewhere keeps no row but one whose first part is there, too, and
    /// only the row that it has there.
    #[test]
    fn a_line_elsewhere_keeps_only_the_other_parts_of_its_row() {
        let [inside, outside] = [9.99996, 10.00004].map(|x| [[x, 2.0], [x, 8.0]]);
        let row = |line: &[Point]| structure("Connection", "c", line);
        let area = |lines: &[&[Point]], rows: &[Feature]| {
            let lines: Vec<(&str, &[Point])> = lines.iter().map(|l| ("c", *l)).collect();
            let g = with_connections(&lines);
            let a = area_lines(&g, &SQ, &with_structures(Some(rows.to_vec())));
            let used: Vec<Vec<Point>> = (a.inputs.structures.iter())
                .map(|s| s.points.clone())
                .collect();
            (used, a.warnings.len())
        };
        // The area's line moved, or is no longer in the text.
        let moved = [[5.0, 2.0], [5.0, 8.0]];
        let both = [row(&inside), row(&outside)];
        assert_eq!(area(&[&moved, &outside], &both), (vec![moved.to_vec()], 1));
        assert_eq!(area(&[&outside], &both), (vec![], 1));
        // So does a row with its first part in the area.
        let mut whole = row(&[inside[0], inside[1], [3.0, 2.0], [3.0, 8.0]]);
        whole.parts = vec![[0, 2], [2, 2]];
        let rows = [whole, row(&outside)];
        assert_eq!(area(&[&moved, &outside], &rows), (vec![moved.to_vec()], 1));
        // The line has another row where it is, as in the area there.
        let line = [[21.0, 2.0], [29.0, 2.0]];
        let mut parts = row(&[line[0], line[1], [1.0, 8.0], [9.0, 8.0]]);
        parts.parts = vec![[0, 2], [2, 2]];
        assert_eq!(area(&[&line], &[row(&line), parts.clone()]), (vec![], 1));
        let kept = (vec![parts.points.clone()], 0);
        assert_eq!(area(&[&line], &[parts, row(&line)]), kept);
    }

    /// Only the rows that are not the text's give way to it: the others stay,
    /// with every part, and all keep their places.
    #[test]
    fn a_row_that_differs_leaves_the_others_alone() {
        let across = |y: f64| -> [Point; 2] { [[1.0, y], [9.0, y]] };
        let row = |index: usize, name: &str, y: f64| Feature {
            index,
            ..structure("Connection", name, &across(y))
        };
        // The text cannot hold the second part of "two".
        let mut two = row(4, "two", 2.0);
        two.points.extend(across(5.0));
        two.parts = vec![[0, 2], [2, 2]];
        let lateral = Feature {
            index: 5,
            ..structure("Lateral", "", &across(9.0))
        };
        let g = with_connections(&[
            ("new", &across(1.0)),
            ("moved", &across(8.0)),
            ("two", &across(2.0)),
        ]);
        let chosen = |rows: Vec<Feature>| {
            let a = area_lines(&g, &SQ, &with_structures(Some(rows)));
            let name =
                |s: &StructureInput| s.attributes["Connection"].as_str().unwrap().to_string();
            let names: Vec<String> = a.inputs.structures.iter().map(name).collect();
            (names, a)
        };
        let (names, a) = chosen(vec![
            row(3, "moved", 7.0),
            two.clone(),
            row(6, "old", 6.0),
            lateral.clone(),
        ]);
        assert_eq!(names, ["moved", "two", "", "new"]);
        assert_eq!(a.inputs.structures[0].points, across(8.0));
        assert_eq!(a.inputs.structures[1].points, two.points);
        assert_eq!(a.inputs.structures[1].parts, two.parts);
        assert_eq!(a.structure_source, "source HDF and geometry text");
        assert!(!a.warnings[0].contains("\"two\""), "{:?}", a.warnings);
        // In the other order too.
        let (names, a) = chosen(vec![lateral, two.clone(), row(7, "moved", 7.0)]);
        assert_eq!(names, ["", "two", "moved", "new"]);
        assert_eq!(a.inputs.structures[1].parts, two.parts);
        // A row that gives way takes its other parts with it, and says so.
        two.points[0] = [1.0, 3.0];
        let (names, a) = chosen(vec![two, row(8, "moved", 8.0), row(9, "new", 1.0)]);
        assert_eq!(names, ["two", "moved", "new"]);
        assert_eq!(a.inputs.structures[0].points, across(2.0));
        assert!(a.warnings[0].contains("\"two\" is drawn differently in the HDF (2 parts);"));
    }

    /// The record names each connection that differs, how, and the rows that are
    /// left out. A warning shows ten; the record has them all.
    #[test]
    fn every_difference_is_recorded() {
        let line: [Point; 2] = [[1.0, 2.0], [9.0, 2.0]];
        let other: [Point; 2] = [[1.0, 7.0], [9.0, 7.0]];
        let chosen = |g: &GeometryText, rows: Vec<Feature>| {
            let src = with_structures(Some(rows));
            chosen_lines(g, &SQ, &src, legacy::TargetHost::RasExe, None)
        };
        let row = |index: usize, name: &str, line: &[Point]| Feature {
            index,
            ..structure("Connection", name, line)
        };
        let mut parts = row(9, "parts", &[line, other].concat());
        parts.parts = vec![[0, 2], [2, 2]];
        let g = with_connections(&[
            ("same", &line),
            ("new", &line),
            ("moved", &line),
            ("parts", &other),
        ]);
        let rows = vec![
            row(3, "moved", &other),
            row(4, "same", &line),
            parts,
            row(6, "old", &line),
        ];
        assert_eq!(
            Value::Array(chosen(&g, rows).1),
            json!([
                {"name": "moved", "difference": "is drawn differently in the HDF", "hdf_rows": [3]},
                {"name": "new", "difference": "is not in the HDF", "hdf_rows": []},
                {"name": "old", "difference": "is only in the HDF", "hdf_rows": [6]},
                {"name": "parts", "difference": "is drawn differently in the HDF (2 parts)",
                 "hdf_rows": [9]},
            ])
        );
        let rows = (0..12).map(|k| row(k, &format!("old{k:02}"), &line));
        let (a, differences) = chosen(&with_connections(&[]), rows.collect());
        assert_eq!((a.lines.len(), a.warnings.len()), (0, 1));
        assert!(a.warnings[0].contains("\"old09\" is only in the HDF; and 2 more;"));
        assert!(!a.warnings[0].contains("old10"), "{:?}", a.warnings);
        assert!(a.warnings[0].contains("lists all of them under connection_differences"));
        for (k, d) in differences.iter().enumerate() {
            assert_eq!(d["name"], format!("old{k:02}"));
            assert_eq!(d["hdf_rows"], json!([k]));
        }
        assert_eq!(differences.len(), 12);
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
            let row = |kind: &str, x: f64| {
                Some(vec![structure(kind, "bad", &[[x, 2.0], [x + 6.0, 8.0]])])
            };
            // The HDF's row of that name, if any, is used only where it is.
            for (rows, note) in [
                (None, None),
                (Some(Vec::new()), None),
                (row("Lateral", 2.0), None),
                (
                    row("Connection", 2.0),
                    Some("'s line of that name is used, which can differ"),
                ),
                (
                    row("Connection", 102.0),
                    Some(" has a line of that name, which does not touch this area"),
                ),
            ] {
                let src = with_structures(rows);
                let chosen = area_lines(&g, &SQ, &src).inputs.structures;
                for (name, named) in ["A", "B"].into_iter().zip(named) {
                    let found = unreadable_connections(&g, name, &src, &chosen);
                    assert_eq!(found.len(), usize::from(named), "{ends:?} {name}");
                    for (connection, why) in found {
                        assert_eq!(connection, "bad");
                        let hdf = why.split_once("; the source geometry HDF").map(|w| w.1);
                        assert_eq!(hdf, note, "{why}");
                    }
                }
                let line = g.connections[0].line;
                assert_eq!(text.lines().nth(line - 1), Some("Connection=bad ,0,0"));
                let record = json!([{"name": "bad", "line": line}]);
                // A run that meshes only B still names a connection of A's.
                let (left, lines) = text_warnings(&g, &src, &["B"]);
                assert_eq!(left.len(), usize::from(!named[1]), "{ends:?} {left:?}");
                assert_eq!(lines.len(), left.len());
                // So does one in which every area has a supplied conceptual mesh.
                let (all, lines) = text_warnings(&g, &src, &[]);
                assert_eq!(all.len(), 1, "{ends:?} {all:?}");
                assert_eq!(lines["unreadable_connections"], record);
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
