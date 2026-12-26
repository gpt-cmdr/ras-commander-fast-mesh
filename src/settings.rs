//! Typed 2D mesh-generation settings of one flow area ([`LegacyMeshSettings`]).
//!
//! HEC-RAS stores these in the plain-text geometry (`.g##`) and mirrors most of
//! them into the geometry HDF. A key may be omitted from the text when it is at
//! its default, so every field records where its value came from
//! ([`Source`]). Each default and its evidence is listed in [`DEFAULTS`] and in
//! `docs/legacy-mesher.md`.
//!
//! Text keys (from `.g##` files of HEC-RAS 5.03 to 6.70 and the 7.0.1 rebuilds):
//!
//! | Setting | `.g##` key | HDF field |
//! |---|---|---|
//! | base spacing | `Storage Area Point Generation Data=` fields 3, 4 | `Attributes` `Spacing dx/dy` |
//! | grid shift | same, fields 1, 2 | `Shift dx/dy` |
//! | short-face ratio | `2D Face Min Length Ratio=` | `Min Face Length Ratio` (6.6+ files) |
//! | breakline near/far spacing | `BreakLine CellSize Min=` / `Max=` | `Cell Spacing Near` / `Far` |
//! | breakline near repeats | `BreakLine Near Repeats=` | `Near Repeats` |
//! | breakline protection | `BreakLine Protection Radius=` (-1/0/1) | `Protection Radius` (u8 flag) |
//! | refinement regions | none (HDF only) | `2D Flow Area Refinement Regions/Attributes` |

use crate::fixture::{MesherInputs, RefinementRegionInput, StructureInput};
use crate::geom::Point;
use crate::gtext::{self, GtextError, TextArea, TextBreakline};
use std::fmt;

/// Where a setting's value came from.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Source {
    /// Read from the plain-text geometry.
    Text,
    /// Read from the geometry HDF (fixture attributes).
    Hdf,
    /// Not stored (or blank / zero where HEC-RAS treats that as unset); the
    /// documented default was used.
    Default,
    /// Not stored and without a documented default; inferred from other
    /// inputs (the RAS2025 derivation records how, as an approximation).
    Inferred,
}

/// A value and its provenance.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Setting<T> {
    pub value: T,
    pub source: Source,
}

impl<T> Setting<T> {
    fn new(value: T, source: Source) -> Self {
        Self { value, source }
    }
}

/// HEC-RAS's documented and observed default for the short-face ratio.
pub const DEFAULT_MIN_FACE_LENGTH_RATIO: f64 = 0.05;

/// Lower clamp of HEC-RAS's `Min Face Length Ratio` (HEC-RAS 7.0.1 / 7.0.2).
pub const MIN_FACE_LENGTH_RATIO_MIN: f64 = 0.05;

/// Upper clamp of HEC-RAS's `Min Face Length Ratio` (HEC-RAS 7.0.1 / 7.0.2).
pub const MIN_FACE_LENGTH_RATIO_MAX: f64 = 0.25;

/// Effective `Min Face Length Ratio` after single-precision transport and
/// HEC-RAS's `[0.05, 0.25]` clamp.
///
/// The 2D flow-area `Attributes` row and mesh COM boundary carry the authored
/// ratio as IEEE-754 `f32`, which is widened to `f64` before clamping to
/// `[0.05, 0.25]` (non-finite values, `-1.0`, and values `< 0.05` map to
/// `0.05_f64`; values `> 0.25` map to `0.25_f64`). For the default `0.05`,
/// `(0.05_f32) as f64 = 0.05000000074505806` lies inside `[0.05, 0.25]` and is
/// preserved verbatim, matching both the short-face collapse threshold and the
/// per-area `Min Face Length Ratio` HDF attribute written by HEC-RAS 7.0.1 and
/// 7.0.2. The clamp bounds are double literals applied after the widening: a native HEC-RAS diagnostic (2026-12-08, BE g09 with authored `2D Face Min Length Ratio=0`, 7.0.2 rebuild) wrote exact `0.05_f64` (bits `0x3fa999999999999a`), not the widened `0.05000000074505806`.
pub fn effective_min_face_length_ratio(ratio: f64) -> f64 {
    let widened = (ratio as f32) as f64;
    if !widened.is_finite() || widened < MIN_FACE_LENGTH_RATIO_MIN {
        MIN_FACE_LENGTH_RATIO_MIN
    } else if widened > MIN_FACE_LENGTH_RATIO_MAX {
        MIN_FACE_LENGTH_RATIO_MAX
    } else {
        widened
    }
}

/// One documented default with its evidence.
#[derive(Debug, Clone, Copy)]
pub struct DefaultInfo {
    pub setting: &'static str,
    pub key: &'static str,
    pub default: &'static str,
    pub provenance: &'static str,
}

pub const DEFAULTS: &[DefaultInfo] = &[
    DefaultInfo {
        setting: "spacing_dy",
        key: "Storage Area Point Generation Data= field 4",
        default: "spacing_dx when blank or not positive",
        provenance: "RAS Mapper computation-point generation (6.5-7.0.1, ras-commander \
            feature_dev_notes/Mesh_Grid_Anchor); all corpus areas have dx = dy except Weise (0.1/0.05)",
    },
    DefaultInfo {
        setting: "shift_dx, shift_dy",
        key: "Storage Area Point Generation Data= fields 1, 2",
        default: "none (blank); stored but not used by RAS Mapper's generator",
        provenance: "Weise.g08 `0,0,0.1,0.05` and Davis `0,0,150,150` give HDF Shift 0/0; \
            blank gives NaN. Mesh_Grid_Anchor notes: no effect on RAS Mapper 6.6 seeds",
    },
    DefaultInfo {
        setting: "min_face_length_ratio",
        key: "2D Face Min Length Ratio=",
        default: "0.05 (of the distance between the two cell centers)",
        provenance: "HEC-RAS 2D User's Manual 6.6/7.0 and RAS Mapper 6.6 manual ('Min Face \
            Length Ratio', 5%); HEC-RAS 7.0.1 writes 0.05 to the HDF for all 13 corpus areas \
            whose text omits the key; ras-commander GeomMesh falls back to 0.05",
    },
    DefaultInfo {
        setting: "breakline near spacing",
        key: "BreakLine CellSize Min=",
        default: "area spacing_dx when blank, 0 or NaN",
        provenance: "RAS Mapper 6.6/7.0 manual ('defaults to the 2D area point spacing'); \
            Muncie (0 -> 50 ft) reproduces all 126 breakline seeds",
    },
    DefaultInfo {
        setting: "breakline far spacing",
        key: "BreakLine CellSize Max=",
        default: "area spacing_dx when blank, 0 or NaN",
        provenance: "RAS Mapper 6.6/7.0 manual; BaldEagleDamBrk.g08 (Max=0, dx 250) has a \
            far row at 250 ft along-line spacing, 125 ft offset",
    },
    DefaultInfo {
        setting: "breakline near repeats",
        key: "BreakLine Near Repeats=",
        default: "0 (key absent in 5.x files)",
        provenance: "RAS Mapper 6.6/7.0 manual; g08 text omits the key",
    },
    DefaultInfo {
        setting: "breakline protection radius",
        key: "BreakLine Protection Radius=",
        default: "off (0); -1 and 1 mean on",
        provenance: "RAS Mapper manual ('Enforce 1 Cell Protection Radius' checkbox); \
            ras-commander _protection_radius_flag. Not modelled by the seeder",
    },
];

#[derive(Debug, Clone, PartialEq)]
pub enum SettingsError {
    Text(GtextError),
    /// No positive base spacing in text or HDF.
    MissingSpacing {
        area: String,
    },
    /// Seeds were asked to be generated, but the area has no positive base
    /// spacing to generate them from (imported seeds: `Storage Area Point
    /// Generation Data=` with `Spacing dx` 0 or blank). RAS Mapper cannot
    /// generate seeds for such an area either.
    NoSeedSpacing {
        area: String,
        /// `Storage Area Point Generation Data=` as stored (`None`: absent).
        point_generation: Option<String>,
        /// `Storage Area 2D Points=` count.
        stored_seeds: usize,
    },
    BadValue {
        key: &'static str,
        value: String,
    },
}

impl fmt::Display for SettingsError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Text(e) => write!(f, "geometry text: {e}"),
            Self::MissingSpacing { area } => write!(f, "area {area:?}: no positive Spacing dx"),
            Self::NoSeedSpacing {
                area,
                point_generation,
                stored_seeds,
            } => {
                write!(f, "area {area:?}: cannot generate seeds: ")?;
                match point_generation {
                    Some(raw) => write!(
                        f,
                        "`Storage Area Point Generation Data={raw}` has no positive Spacing dx"
                    )?,
                    None => write!(f, "the area has no `Storage Area Point Generation Data=`")?,
                }
                write!(
                    f,
                    ", so there is no cell size to generate them from, and RAS Mapper cannot \
                     generate them either"
                )?;
                if *stored_seeds > 0 {
                    write!(
                        f,
                        ". The area's {stored_seeds} seeds were imported: mesh them with \
                         --seeds stored"
                    )
                } else {
                    write!(
                        f,
                        ". Set a cell spacing in RAS Mapper, or import seeds and use \
                         --seeds stored"
                    )
                }
            }
            Self::BadValue { key, value } => write!(f, "{key}: invalid value {value:?}"),
        }
    }
}

impl std::error::Error for SettingsError {}

impl From<GtextError> for SettingsError {
    fn from(e: GtextError) -> Self {
        Self::Text(e)
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct BreaklineSettings {
    pub name: String,
    /// Polyline vertices (all parts concatenated; see `parts`).
    pub points: Vec<Point>,
    /// (start, count) ranges of `points`; one part when not stored.
    pub parts: Vec<(usize, usize)>,
    pub near_spacing: Setting<f64>,
    pub far_spacing: Setting<f64>,
    pub near_repeats: Setting<u32>,
    pub protection_radius: Setting<bool>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct RefinementRegion {
    pub name: String,
    /// Vertices of every part, concatenated (see `parts`).
    pub polygon: Vec<Point>,
    /// (start, count) ranges of `polygon`, one per part (ring). One part when
    /// the source stores no part table.
    pub parts: Vec<(usize, usize)>,
    pub spacing_dx: f64,
    pub spacing_dy: f64,
    /// Perimeter spacing; defaults to `spacing_dx` (RAS Mapper manual).
    pub perimeter_spacing: f64,
    pub near_repeats: u32,
    /// Far spacing; defaults to the area spacing (RAS Mapper manual).
    pub far_spacing: f64,
    pub protection_radius: bool,
}

impl RefinementRegion {
    /// The region's rings, one per part, without a closing duplicate vertex.
    /// Parts with fewer than three distinct vertices are dropped.
    pub fn rings(&self) -> Vec<Vec<Point>> {
        let parts = if self.parts.is_empty() {
            vec![(0, self.polygon.len())]
        } else {
            self.parts.clone()
        };
        parts
            .into_iter()
            .filter_map(|(start, count)| {
                let pts = self.polygon.get(start..start.checked_add(count)?)?;
                let mut ring: Vec<Point> = Vec::with_capacity(pts.len());
                for &p in pts {
                    if ring.last() != Some(&p) {
                        ring.push(p);
                    }
                }
                while ring.len() > 1 && ring.first() == ring.last() {
                    ring.pop();
                }
                (ring.len() >= 3).then_some(ring)
            })
            .collect()
    }
}

/// Mesh-generation settings of one 2D flow area.
#[derive(Debug, Clone, PartialEq)]
pub struct LegacyMeshSettings {
    pub area: String,
    pub spacing_dx: Setting<f64>,
    pub spacing_dy: Setting<f64>,
    pub shift_dx: Option<f64>,
    pub shift_dy: Option<f64>,
    /// Interior faces shorter than this fraction of the distance between the
    /// two cell centers they separate are collapsed.
    pub min_face_length_ratio: Setting<f64>,
    pub breaklines: Vec<BreaklineSettings>,
    /// SA/2D connection centerlines. RAS Mapper adds them as temporary
    /// breaklines, after the real ones and with their own spacing columns,
    /// when it regenerates seed points ([`connection_lines`]).
    pub connection_lines: Vec<BreaklineSettings>,
    pub refinement_regions: Vec<RefinementRegion>,
    /// Program version of the text file, when known.
    pub program_version: Option<String>,
}

fn positive(v: Option<f64>) -> Option<f64> {
    v.filter(|x| x.is_finite() && *x > 0.0)
}

fn text_f64(
    keys: &std::collections::BTreeMap<String, String>,
    key: &'static str,
) -> Result<Option<f64>, SettingsError> {
    match keys.get(key) {
        None => Ok(None),
        Some(v) => gtext::parse_optional_f64(v).map_err(|_| SettingsError::BadValue {
            key,
            value: v.clone(),
        }),
    }
}

fn text_i64(
    keys: &std::collections::BTreeMap<String, String>,
    key: &'static str,
) -> Result<Option<i64>, SettingsError> {
    match keys.get(key).map(|v| v.trim()) {
        None | Some("") => Ok(None),
        Some(v) => v
            .parse::<i64>()
            .map(Some)
            .map_err(|_| SettingsError::BadValue {
                key,
                value: v.to_string(),
            }),
    }
}

/// Breakline spacing: blank, zero and NaN mean "use the area spacing".
fn spacing_setting(v: Option<f64>, src: Source, dx: f64) -> Setting<f64> {
    match positive(v) {
        Some(x) => Setting::new(x, src),
        None => Setting::new(dx, Source::Default),
    }
}

impl BreaklineSettings {
    fn from_text(b: &TextBreakline, dx: f64) -> Result<Self, SettingsError> {
        let near = text_f64(&b.keys, "BreakLine CellSize Min")?;
        let far = text_f64(&b.keys, "BreakLine CellSize Max")?;
        let repeats = text_i64(&b.keys, "BreakLine Near Repeats")?;
        let prot = text_i64(&b.keys, "BreakLine Protection Radius")?;
        if let Some(r) = repeats
            && r < 0
        {
            return Err(SettingsError::BadValue {
                key: "BreakLine Near Repeats",
                value: r.to_string(),
            });
        }
        if let Some(p) = prot
            && !(-1..=1).contains(&p)
        {
            return Err(SettingsError::BadValue {
                key: "BreakLine Protection Radius",
                value: p.to_string(),
            });
        }
        Ok(Self {
            name: b.name.clone(),
            parts: vec![(0, b.points.len())],
            points: b.points.clone(),
            near_spacing: spacing_setting(near, Source::Text, dx),
            far_spacing: spacing_setting(far, Source::Text, dx),
            near_repeats: match repeats {
                Some(r) => Setting::new(r as u32, Source::Text),
                None => Setting::new(0, Source::Default),
            },
            protection_radius: match prot {
                Some(p) => Setting::new(p != 0, Source::Text),
                None => Setting::new(false, Source::Default),
            },
        })
    }
}

fn parts_of(raw: &[[i64; 2]], n: usize) -> Vec<(usize, usize)> {
    let parts: Vec<(usize, usize)> = raw
        .iter()
        .filter(|p| p[0] >= 0 && p[1] > 0)
        .filter(|p| p[0].checked_add(p[1]).is_some_and(|end| end as usize <= n))
        .map(|p| (p[0] as usize, p[1] as usize))
        .collect();
    if parts.is_empty() {
        vec![(0, n)]
    } else {
        parts
    }
}

/// SA/2D connection centerlines (`Type` = `Connection`) of `Geometry/Structures`
/// rows, as the temporary breaklines RAS Mapper adds for seed generation. The
/// spacing columns are `Cell Spacing Near`, `Cell Spacing Far`, `Near Repeats`
/// and `Protection Radius`; unset spacings default like a breakline's.
pub fn connection_lines(structures: &[StructureInput], dx: f64) -> Vec<BreaklineSettings> {
    let num = |s: &StructureInput, k: &str| s.attributes.get(k).and_then(|v| v.as_f64());
    structures
        .iter()
        .filter(|s| {
            s.attributes
                .get("Type")
                .and_then(|v| v.as_str())
                .is_some_and(|t| t.trim().eq_ignore_ascii_case("Connection"))
                && s.points.len() >= 2
        })
        .map(|s| BreaklineSettings {
            name: s
                .attributes
                .get("Connection")
                .and_then(|v| v.as_str())
                .unwrap_or("")
                .trim()
                .to_string(),
            points: s.points.clone(),
            parts: parts_of(&s.parts, s.points.len()),
            near_spacing: spacing_setting(num(s, "Cell Spacing Near"), Source::Hdf, dx),
            far_spacing: spacing_setting(num(s, "Cell Spacing Far"), Source::Hdf, dx),
            near_repeats: match num(s, "Near Repeats") {
                Some(r) if r >= 0.0 => Setting::new(r as u32, Source::Hdf),
                _ => Setting::new(0, Source::Default),
            },
            protection_radius: match num(s, "Protection Radius") {
                Some(p) => Setting::new(p != 0.0, Source::Hdf),
                None => Setting::new(false, Source::Default),
            },
        })
        .collect()
}

/// A refinement region's ring as RAS Mapper 7.0.1 holds it after loading
/// the HDF row: all stored points in order as one ring, whatever the part
/// table says, reversed when that ring is counter-clockwise (RAS Mapper keeps
/// regions clockwise) and closed.
///
/// For a single-part row this is the stored ring (RAS Mapper writes regions
/// clockwise and closed). A row with several parts becomes one "keyhole"
/// ring: the parts joined by zero-width slits. Qualified on two-part regions
/// written with `GeomMesh.replace_refinement_regions` and loaded by RAS
/// Mapper 7.0.1: RAS Mapper saved that ring in every run, and where the parts
/// touch at the joining vertex (zero-length slit, sg_i and sg_j in
/// `docs/legacy-mesher.md`) its seeds follow from it point for point.
pub fn rasmapper_region_ring(points: &[Point]) -> Vec<Point> {
    let mut ring = points.to_vec();
    if crate::geom::signed_area(&ring) > 0.0 {
        ring.reverse();
    }
    if ring.len() >= 2 && ring.first() != ring.last() {
        ring.push(ring[0]);
    }
    ring
}

/// A refinement region's settings from its HDF row, with RAS Mapper's
/// defaults for unset spacing values (`dx` is the area's spacing). The ring
/// is RAS Mapper's ([`rasmapper_region_ring`]).
pub fn region_from_input(r: &RefinementRegionInput, dx: f64) -> RefinementRegion {
    let num = |k: &str| r.attributes.get(k).and_then(|v| v.as_f64());
    let sdx = positive(num("Spacing dx")).unwrap_or(dx);
    let sdy = positive(num("Spacing dy")).unwrap_or(sdx);
    RefinementRegion {
        name: r
            .attributes
            .get("Name")
            .and_then(|v| v.as_str())
            .unwrap_or("")
            .to_string(),
        polygon: rasmapper_region_ring(&r.points),
        parts: Vec::new(),
        spacing_dx: sdx,
        spacing_dy: sdy,
        perimeter_spacing: positive(num("Perimeter Spacing")).unwrap_or(sdx),
        near_repeats: num("Near Spacing Repeats")
            .filter(|v| *v >= 0.0)
            .unwrap_or(0.0) as u32,
        far_spacing: positive(num("Far Spacing")).unwrap_or(dx),
        protection_radius: num("Protection Radius").is_some_and(|v| v != 0.0),
    }
}

impl LegacyMeshSettings {
    /// Settings from a parsed text area and the breaklines that touch it.
    pub fn from_text(
        area: &TextArea,
        breaklines: &[&TextBreakline],
        program_version: Option<String>,
    ) -> Result<Self, SettingsError> {
        let pg = area.point_generation.clone().unwrap_or_default();
        let dx = positive(pg.spacing_dx).ok_or_else(|| SettingsError::MissingSpacing {
            area: area.name.clone(),
        })?;
        let ratio = text_f64(&area.keys, "2D Face Min Length Ratio")?;
        let ratio = match ratio {
            Some(r) if r.is_finite() && r >= 0.0 => Setting::new(r, Source::Text),
            Some(r) => {
                return Err(SettingsError::BadValue {
                    key: "2D Face Min Length Ratio",
                    value: r.to_string(),
                });
            }
            None => Setting::new(DEFAULT_MIN_FACE_LENGTH_RATIO, Source::Default),
        };
        Ok(Self {
            area: area.name.clone(),
            spacing_dx: Setting::new(dx, Source::Text),
            spacing_dy: match positive(pg.spacing_dy) {
                Some(dy) => Setting::new(dy, Source::Text),
                None => Setting::new(dx, Source::Default),
            },
            shift_dx: pg.shift_dx,
            shift_dy: pg.shift_dy,
            min_face_length_ratio: ratio,
            breaklines: breaklines
                .iter()
                .map(|b| BreaklineSettings::from_text(b, dx))
                .collect::<Result<_, _>>()?,
            connection_lines: Vec::new(),
            refinement_regions: Vec::new(),
            program_version,
        })
    }

    /// Settings for a fixture: the carried `.g##` text blocks when present
    /// (schema v3), otherwise the HDF attributes. Breaklines are those the
    /// exporter selected as touching the area; text values are matched by name.
    /// Refinement regions always come from the HDF.
    pub fn from_fixture(inputs: &MesherInputs) -> Result<Self, SettingsError> {
        let area_name = inputs.attributes.name.clone();
        let hdf_dx = positive(inputs.attributes.spacing_dx);
        let mut s = match &inputs.geometry_text {
            Some(gt) if !gt.area_block.is_empty() => {
                let (area, bls) = gtext::parse_blocks(&gt.area_block, &gt.breakline_blocks)?;
                let wanted: Vec<&TextBreakline> = inputs
                    .breaklines
                    .iter()
                    .filter_map(|b| bls.iter().find(|t| t.name == b.attributes.name.trim()))
                    .collect();
                let mut s = Self::from_text(&area, &wanted, None)?;
                // Keep HDF point parts (text has no part table).
                for (bs, b) in s.breaklines.iter_mut().zip(
                    inputs
                        .breaklines
                        .iter()
                        .filter(|b| bls.iter().any(|t| t.name == b.attributes.name.trim())),
                ) {
                    let parts = parts_of(&b.parts, b.points.len());
                    if parts.len() > 1 {
                        // A multi-part line exists only in the HDF (RAS
                        // Mapper's own rows, or `GeomMesh.set_breakline_parts`),
                        // and RAS Mapper meshes the HDF row.
                        bs.points = b.points.clone();
                        bs.parts = parts;
                    } else if bs.points.len() == b.points.len() {
                        bs.parts = parts;
                    }
                }
                s
            }
            _ => {
                let dx = hdf_dx.ok_or_else(|| SettingsError::MissingSpacing {
                    area: area_name.clone(),
                })?;
                let a = &inputs.attributes;
                Self {
                    area: area_name.clone(),
                    spacing_dx: Setting::new(dx, Source::Hdf),
                    spacing_dy: match positive(a.spacing_dy) {
                        Some(dy) => Setting::new(dy, Source::Hdf),
                        None => Setting::new(dx, Source::Default),
                    },
                    shift_dx: a.shift_dx,
                    shift_dy: a.shift_dy,
                    min_face_length_ratio: match a.min_face_length_ratio {
                        Some(r) if r.is_finite() && r >= 0.0 => Setting::new(r, Source::Hdf),
                        _ => Setting::new(DEFAULT_MIN_FACE_LENGTH_RATIO, Source::Default),
                    },
                    breaklines: inputs
                        .breaklines
                        .iter()
                        .map(|b| {
                            let at = &b.attributes;
                            BreaklineSettings {
                                name: at.name.trim().to_string(),
                                parts: parts_of(&b.parts, b.points.len()),
                                points: b.points.clone(),
                                near_spacing: spacing_setting(
                                    at.cell_spacing_near,
                                    Source::Hdf,
                                    dx,
                                ),
                                far_spacing: spacing_setting(at.cell_spacing_far, Source::Hdf, dx),
                                near_repeats: match at.near_repeats {
                                    Some(r) if r >= 0 => Setting::new(r as u32, Source::Hdf),
                                    _ => Setting::new(0, Source::Default),
                                },
                                protection_radius: match at.protection_radius {
                                    Some(p) => Setting::new(p != 0, Source::Hdf),
                                    None => Setting::new(false, Source::Default),
                                },
                            }
                        })
                        .collect(),
                    connection_lines: Vec::new(),
                    refinement_regions: Vec::new(),
                    program_version: None,
                }
            }
        };
        let dx = s.spacing_dx.value;
        s.refinement_regions = inputs
            .refinement_regions
            .iter()
            .map(|r| region_from_input(r, dx))
            .collect();
        s.connection_lines = connection_lines(&inputs.structures, dx);
        Ok(s)
    }

    /// RAS Mapper's perimeter buffer for generated points:
    /// `0.25 * max(dx, dy) - 0.0001` (`GetCellSizeDistanceBuffer`).
    pub fn perimeter_buffer(&self) -> f64 {
        perimeter_buffer(self.spacing_dx.value, self.spacing_dy.value)
    }
}

/// the cell-size distance buffer as documented in
/// ras-commander's Mesh_Grid_Anchor notes (6.5-7.0.1). Reproduces
/// the stored seeds of 7 corpus areas exactly.
pub fn perimeter_buffer(dx: f64, dy: f64) -> f64 {
    0.25 * dx.max(dy) - 0.0001
}

impl fmt::Display for LegacyMeshSettings {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        writeln!(f, "area {:?}", self.area)?;
        writeln!(
            f,
            "  spacing dx {} ({:?}), dy {} ({:?}); shift {:?}, {:?}",
            self.spacing_dx.value,
            self.spacing_dx.source,
            self.spacing_dy.value,
            self.spacing_dy.source,
            self.shift_dx,
            self.shift_dy
        )?;
        writeln!(
            f,
            "  min face length ratio {} ({:?})",
            self.min_face_length_ratio.value, self.min_face_length_ratio.source
        )?;
        for b in &self.breaklines {
            writeln!(
                f,
                "  breakline {:?}: {} pts; near {} ({:?}), far {} ({:?}), repeats {} ({:?}), protection {} ({:?})",
                b.name,
                b.points.len(),
                b.near_spacing.value,
                b.near_spacing.source,
                b.far_spacing.value,
                b.far_spacing.source,
                b.near_repeats.value,
                b.near_repeats.source,
                b.protection_radius.value,
                b.protection_radius.source
            )?;
        }
        for r in &self.refinement_regions {
            writeln!(
                f,
                "  refinement region {:?}: {} pts; spacing {} x {}",
                r.name,
                r.polygon.len(),
                r.spacing_dx,
                r.spacing_dy
            )?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn region_from_input_joins_parts_like_ras_mapper() {
        let r = RefinementRegionInput {
            index: 0,
            attributes: serde_json::from_str(r#"{"Name": "r", "Spacing dx": 5.0}"#).unwrap(),
            points: vec![
                [0.0, 0.0],
                [1.0, 0.0],
                [1.0, 1.0],
                [0.0, 0.0],
                [5.0, 5.0],
                [6.0, 5.0],
                [6.0, 6.0],
                [5.0, 5.0],
            ],
            parts: vec![[0, 4], [4, 4]],
        };
        // RAS Mapper 7.0.1 holds the row as one ring: every stored point in
        // order, reversed because the ring is counter-clockwise, and closed.
        let s = region_from_input(&r, 20.0);
        assert!(s.parts.is_empty());
        let mut joined = r.points.clone();
        joined.reverse();
        joined.push(joined[0]);
        assert_eq!(s.polygon, joined);
        assert_eq!(s.rings().len(), 1);
        assert_eq!((s.spacing_dx, s.far_spacing), (5.0, 20.0));
        // A clockwise closed single ring is kept as stored.
        let cw = vec![[0.0, 0.0], [0.0, 1.0], [1.0, 1.0], [1.0, 0.0], [0.0, 0.0]];
        assert_eq!(rasmapper_region_ring(&cw), cw);
    }

    use super::*;

    const AREA: &str = "Storage Area=A,,
Storage Area Is2D=-1
Storage Area Point Generation Data=,,50,
Storage Area 2D Points= 0
2D Face Area Laminar Depth=0.2
BreakLine Name=B
BreakLine CellSize Min=0
BreakLine CellSize Max=120
BreakLine Polyline= 2
               0               0              10              10
";

    #[test]
    fn defaults_and_explicit_values() {
        let g = gtext::parse(AREA).unwrap();
        let bl: Vec<&TextBreakline> = g.breaklines.iter().collect();
        let s = LegacyMeshSettings::from_text(&g.areas[0], &bl, None).unwrap();
        assert_eq!(s.spacing_dx, Setting::new(50.0, Source::Text));
        assert_eq!(s.spacing_dy, Setting::new(50.0, Source::Default));
        assert_eq!(s.min_face_length_ratio, Setting::new(0.05, Source::Default));
        let b = &s.breaklines[0];
        assert_eq!(b.near_spacing, Setting::new(50.0, Source::Default));
        assert_eq!(b.far_spacing, Setting::new(120.0, Source::Text));
        assert_eq!(b.near_repeats, Setting::new(0, Source::Default));
        assert!(!b.protection_radius.value);
        assert_eq!(s.perimeter_buffer(), 12.4999);

        let t = AREA.replace(
            "2D Face Area Laminar Depth=0.2",
            "2D Face Min Length Ratio=0.1",
        );
        let g = gtext::parse(&t).unwrap();
        let s = LegacyMeshSettings::from_text(&g.areas[0], &[], None).unwrap();
        assert_eq!(s.min_face_length_ratio, Setting::new(0.1, Source::Text));
    }

    /// The parts of a row are not trusted: one that does not fit is left out.
    #[test]
    fn parts_that_do_not_fit_are_left_out() {
        for bad in [[0, 6], [6, 0], [-1, 2], [i64::MAX, 1], [1, i64::MAX]] {
            assert_eq!(parts_of(&[bad, [1, 4]], 5), [(1, 4)], "{bad:?}");
        }
    }

    #[test]
    fn typed_errors() {
        let t = AREA.replace(",,50,", ",,,");
        let g = gtext::parse(&t).unwrap();
        assert!(matches!(
            LegacyMeshSettings::from_text(&g.areas[0], &[], None),
            Err(SettingsError::MissingSpacing { .. })
        ));
        let t = AREA.replace(
            "BreakLine CellSize Min=0",
            "BreakLine CellSize Min=0\nBreakLine Near Repeats=-2",
        );
        let g = gtext::parse(&t).unwrap();
        let bl: Vec<&TextBreakline> = g.breaklines.iter().collect();
        assert!(matches!(
            LegacyMeshSettings::from_text(&g.areas[0], &bl, None),
            Err(SettingsError::BadValue { .. })
        ));
        let t = AREA.replace(
            "2D Face Area Laminar Depth=0.2",
            "2D Face Min Length Ratio=abc",
        );
        let g = gtext::parse(&t).unwrap();
        assert!(LegacyMeshSettings::from_text(&g.areas[0], &[], None).is_err());
    }

    #[test]
    fn effective_min_face_length_ratio_widens_f32_and_clamps() {
        // Default 0.05 widens through f32 to 0.05000000074505806 (> 0.05_f64).
        let d = effective_min_face_length_ratio(DEFAULT_MIN_FACE_LENGTH_RATIO);
        assert_eq!(d.to_bits(), (0.05_f32 as f64).to_bits());
        assert!(d > 0.05_f64);

        // Interior values widen through f32.
        assert_eq!(
            effective_min_face_length_ratio(0.10).to_bits(),
            (0.10_f32 as f64).to_bits()
        );
        assert_eq!(
            effective_min_face_length_ratio(0.15).to_bits(),
            (0.15_f32 as f64).to_bits()
        );
        // 0.25 is exact in both f32 and f64.
        assert_eq!(
            effective_min_face_length_ratio(0.25).to_bits(),
            0.25_f64.to_bits()
        );

        // Below 0.05 (including 0.0, sentinel -1.0, and NaN) clamps to 0.05_f64.
        for low in [-1.0, 0.0, 0.0025, 0.049, f64::NAN, f64::NEG_INFINITY] {
            assert_eq!(
                effective_min_face_length_ratio(low).to_bits(),
                0.05_f64.to_bits(),
                "low={low}"
            );
        }
        // Above 0.25 clamps to 0.25_f64.
        for high in [0.2501, 0.5, 1.0] {
            assert_eq!(
                effective_min_face_length_ratio(high).to_bits(),
                0.25_f64.to_bits(),
                "high={high}"
            );
        }
        // +Inf is non-finite and falls back to the lower bound.
        assert_eq!(
            effective_min_face_length_ratio(f64::INFINITY).to_bits(),
            0.05_f64.to_bits()
        );
    }
}
