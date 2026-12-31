//! HEC-RAS 7.x geometry HDF export of 2D flow area meshes.
//!
//! The layout written here follows HEC-RAS 7.0.1 output and RAS Mapper 7.0.1's
//! own mesh writer: dataset names, element types, column
//! counts, the `Row`/`Column`/`Can Plot` attributes, the 64 KiB chunk rule, gzip
//! level 1 and unlimited maximum extents. See `docs/hdf-writer.md`.
//!
//! This module is dependency-free: it describes what to write (dataset specs,
//! `Attributes` rows, area group statistics and the geometry-text lock key).
//! The reader (pure Rust, `ras-commander-fast-hdf`) lives behind the `hdf`
//! cargo feature; the HDF5 writer (HDF5 C library) behind `hdf5`, which implies `hdf`.

use crate::geom::{self, Point};
use crate::table_layout::LayoutTables;
use crate::topology::MeshTopology;

pub mod cli;
#[cfg(feature = "hdf5")]
pub mod h5;
#[cfg(feature = "hdf5")]
mod pzip;
#[cfg(feature = "hdf")]
pub mod reader;
#[cfg(feature = "hdf5")]
pub mod writer;

/// A source geometry feature or dataset that could not be loaded.
#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize)]
pub struct SkippedFeature {
    pub group: String,
    pub dataset: String,
    pub row: Option<usize>,
    pub name: Option<String>,
    pub reason: String,
}

impl std::fmt::Display for SkippedFeature {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}/{}", self.group, self.dataset)?;
        if let Some(row) = self.row {
            write!(f, " row {row}")?;
        }
        if let Some(name) = &self.name {
            write!(f, " ({name})")?;
        }
        write!(f, ": {}", self.reason)
    }
}

/// Root `File Type` that HEC-RAS 7.0.1 writes, also in geometry `.g##.hdf` files.
pub const FILE_TYPE: &str = "HEC-RAS Results";
/// Root `File Version` of the targeted HEC-RAS 7.0.1 release (format target, not provenance).
pub const TARGET_FILE_VERSION: &str = "HEC-RAS 7.0.1 June 2026";

/// Root `File Version` of the targeted HEC-RAS 7.0.2 release (format target, not provenance).
pub const TARGET_FILE_VERSION_702: &str = "HEC-RAS 7.0.2 October 2026";

/// Quiet NaN bit pattern written by .NET (`Single.NaN`, `0xFFC0_0000`) for unset
/// `f32` fields (`Shift dx`, `Shift dy`, `Spacing dx`, `Spacing dy`) in the
/// packed 71-byte `Geometry/2D Flow Areas/Attributes` row.
pub const HEC_F32_NAN: f32 = f32::from_bits(0xFFC0_0000);
/// Root attribute naming this writer, so files are never mistaken for HEC-RAS output.
pub const WRITER_ATTR: &str = "ras-commander-fast-mesh Writer";
pub const WRITER_ID: &str = concat!("ras-commander-fast-mesh ", env!("CARGO_PKG_VERSION"));
/// HEC-RAS stores 2D flow area names in a 16-byte field.
pub const MAX_AREA_NAME: usize = 16;
pub const BASE: &str = "Geometry/2D Flow Areas";

/// RAS Mapper's HDF write-buffer size in bytes.
pub const CHUNK_BYTES: usize = 65536;

/// Chunk rows used by RAS Mapper: `65536 / element size / columns`, capped at the
/// row count when that is known up front (`known_rows > 0`). Ragged value tables are
/// created before their length is known, so their chunks are not capped.
pub fn chunk_rows(elem_size: usize, cols: usize, known_rows: usize) -> usize {
    let mut rows = (CHUNK_BYTES / elem_size.max(1)) / cols.max(1);
    if known_rows > 0 && rows > known_rows {
        rows = known_rows;
    }
    rows.max(1)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Elem {
    I32,
    F32,
    F64,
}

impl Elem {
    pub fn size(self) -> usize {
        match self {
            Elem::F64 => 8,
            _ => 4,
        }
    }
}

/// One per-area mesh dataset as RAS Mapper writes it.
#[derive(Debug, Clone, PartialEq)]
pub struct DatasetSpec {
    pub name: &'static str,
    pub elem: Elem,
    /// Value columns; 1 means a one-dimensional dataset.
    pub cols: usize,
    pub row_name: &'static str,
    pub columns: Vec<&'static str>,
    /// Ragged value table (chunk rows not capped by the row count).
    pub ragged: bool,
}

pub const FP_ORIENTATION_COLUMN: &str = "Orientation: '1' means face points toward this facepoint, '-1' means face points away from this facepoint";

/// The 16 mesh datasets in RAS Mapper's write order. `cells_width` is the
/// `Cells FacePoint Indexes` column count.
pub fn mesh_datasets(cells_width: usize) -> Vec<DatasetSpec> {
    let d = |name, elem, cols, row_name, columns: &[&'static str], ragged| DatasetSpec {
        name,
        elem,
        cols,
        row_name,
        columns: columns.to_vec(),
        ragged,
    };
    use Elem::*;
    vec![
        d("Perimeter", F64, 2, "Points", &["X", "Y"], false),
        d(
            "Cells Center Coordinate",
            F64,
            2,
            "Cell",
            &["X", "Y"],
            false,
        ),
        d(
            "Cells Face and Orientation Info",
            I32,
            2,
            "Cell",
            &["Starting Index", "Count"],
            false,
        ),
        d(
            "Cells Face and Orientation Values",
            I32,
            2,
            "row",
            &["Face Index", "Orientation"],
            true,
        ),
        d(
            "Cells FacePoint Indexes",
            I32,
            cells_width,
            "Cell",
            &["Face Point Indexes"],
            false,
        ),
        d(
            "Faces FacePoint Indexes",
            I32,
            2,
            "Face",
            &["Face Point A", "Face Point B"],
            false,
        ),
        d(
            "Faces Cell Indexes",
            I32,
            2,
            "Face",
            &["Cell 0", "Cell 1"],
            false,
        ),
        d(
            "Faces NormalUnitVector and Length",
            F32,
            3,
            "Face",
            &["X Component", "Y Component", "Face Length"],
            false,
        ),
        d(
            "Faces Perimeter Info",
            I32,
            2,
            "Face",
            &["Start Index", "Count"],
            false,
        ),
        d("Faces Perimeter Values", F64, 2, "row", &["X", "Y"], true),
        d(
            "FacePoints Coordinate",
            F64,
            2,
            "Face Point",
            &["X", "Y"],
            false,
        ),
        d(
            "FacePoints Cell Info",
            I32,
            2,
            "Face Point",
            &["Starting Index", "Count"],
            false,
        ),
        d(
            "FacePoints Cell Index Values",
            I32,
            1,
            "row",
            &["Cell Index"],
            true,
        ),
        d(
            "FacePoints Is Perimeter",
            I32,
            1,
            "Face Point",
            &["Is On Perimeter"],
            false,
        ),
        d(
            "FacePoints Face and Orientation Info",
            I32,
            2,
            "Face Point",
            &["Start Index", "Count"],
            false,
        ),
        d(
            "FacePoints Face and Orientation Values",
            I32,
            2,
            "row",
            &["Face Index", FP_ORIENTATION_COLUMN],
            true,
        ),
    ]
}

/// `Cells FacePoint Indexes` width: RAS Mapper uses at least 3 columns.
pub fn cells_width(t: &LayoutTables) -> usize {
    t.cells_facepoint_indexes
        .iter()
        .map(Vec::len)
        .max()
        .unwrap_or(0)
        .max(3)
}

/// Dataset values, flattened row-major, ready to write.
#[derive(Debug, Clone, PartialEq)]
pub enum Values {
    I32(Vec<i32>),
    F32(Vec<f32>),
    F64(Vec<f64>),
}

fn flat2<T: Copy, const N: usize>(rows: &[[T; N]]) -> Vec<T> {
    rows.iter().flat_map(|r| r.iter().copied()).collect()
}

/// Flattened values for each spec in [`mesh_datasets`] order, with row counts.
pub fn mesh_values(
    m: &MeshTopology,
    t: &LayoutTables,
    perimeter: &[Point],
) -> Vec<(usize, Values)> {
    let w = cells_width(t);
    let mut cfp = Vec::with_capacity(t.cells_facepoint_indexes.len() * w);
    for row in &t.cells_facepoint_indexes {
        cfp.extend_from_slice(row);
        if row.len() < w {
            cfp.resize(cfp.len() + (w - row.len()), -1);
        }
    }
    let fpo = &t.facepoints_face_orientation;
    vec![
        (perimeter.len(), Values::F64(flat2(perimeter))),
        (
            t.cells_center_coordinate.len(),
            Values::F64(flat2(&t.cells_center_coordinate)),
        ),
        (
            t.cells_face_orientation.info.len(),
            Values::I32(flat2(&t.cells_face_orientation.info)),
        ),
        (
            t.cells_face_orientation.values.len(),
            Values::I32(flat2(&t.cells_face_orientation.values)),
        ),
        (t.cells_facepoint_indexes.len(), Values::I32(cfp)),
        (
            t.faces_facepoint_indexes.len(),
            Values::I32(flat2(&t.faces_facepoint_indexes)),
        ),
        (
            t.faces_cell_indexes.len(),
            Values::I32(flat2(&t.faces_cell_indexes)),
        ),
        (
            t.faces_normal_length.len(),
            Values::F32(flat2(&t.faces_normal_length)),
        ),
        (
            t.faces_perimeter.info.len(),
            Values::I32(flat2(&t.faces_perimeter.info)),
        ),
        (
            t.faces_perimeter.values.len(),
            Values::F64(flat2(&t.faces_perimeter.values)),
        ),
        (m.facepoints.len(), Values::F64(flat2(&m.facepoints))),
        (
            t.facepoints_cells.info.len(),
            Values::I32(flat2(&t.facepoints_cells.info)),
        ),
        (
            t.facepoints_cells.values.len(),
            Values::I32(t.facepoints_cells.values.clone()),
        ),
        (
            t.facepoints_is_perimeter.len(),
            Values::I32(t.facepoints_is_perimeter.clone()),
        ),
        (fpo.info.len(), Values::I32(flat2(&fpo.info))),
        (fpo.values.len(), Values::I32(flat2(&fpo.values))),
    ]
}

/// Settings stored in the `Geometry/2D Flow Areas/Attributes` row (7.0.1 layout).
/// NaN marks "not set", as HEC-RAS stores it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AreaSettings {
    pub mann: f32,
    pub multiple_face_mann_n: bool,
    pub composite_lc: bool,
    pub cell_vol_tol: f32,
    pub cell_min_area_fraction: f32,
    pub face_profile_tol: f32,
    pub face_area_tol: f32,
    pub face_conv_ratio: f32,
    pub laminar_depth: f32,
    pub min_face_length_ratio: f32,
    pub spacing_dx: f32,
    pub spacing_dy: f32,
    pub shift_dx: f32,
    pub shift_dy: f32,
}

impl Default for AreaSettings {
    /// Values HEC-RAS 7.0.1 wrote for areas that left these at their defaults.
    fn default() -> Self {
        Self {
            mann: 0.06,
            multiple_face_mann_n: false,
            composite_lc: false,
            cell_vol_tol: 0.01,
            cell_min_area_fraction: 0.01,
            face_profile_tol: 0.01,
            face_area_tol: 0.01,
            face_conv_ratio: 0.02,
            laminar_depth: 0.2,
            min_face_length_ratio: 0.05,
            spacing_dx: HEC_F32_NAN,
            spacing_dy: HEC_F32_NAN,
            shift_dx: HEC_F32_NAN,
            shift_dy: HEC_F32_NAN,
        }
    }
}

impl AreaSettings {
    /// Settings from a reference fixture's `Attributes` row (missing fields keep defaults).
    pub fn from_fixture(a: &crate::fixture::AreaAttributes) -> Self {
        let d = Self::default();
        let f = |v: Option<f64>, dflt: f32| v.map_or(dflt, |x| x as f32);
        let nan = |v: Option<f64>| v.map_or(HEC_F32_NAN, |x| x as f32);
        Self {
            mann: f(a.mann, d.mann),
            cell_vol_tol: f(a.cell_vol_tol, d.cell_vol_tol),
            cell_min_area_fraction: f(a.cell_min_area_fraction, d.cell_min_area_fraction),
            face_profile_tol: f(a.face_profile_tol, d.face_profile_tol),
            face_area_tol: f(a.face_area_tol, d.face_area_tol),
            face_conv_ratio: f(a.face_conv_ratio, d.face_conv_ratio),
            laminar_depth: f(a.laminar_depth, d.laminar_depth),
            min_face_length_ratio: f(a.min_face_length_ratio, d.min_face_length_ratio),
            spacing_dx: nan(a.spacing_dx),
            spacing_dy: nan(a.spacing_dy),
            shift_dx: nan(a.shift_dx),
            shift_dy: nan(a.shift_dy),
            ..d
        }
    }
}

/// HEC-RAS 7.0.1 `Attributes` compound members, in file order (packed, 71 bytes).
pub const ATTRIBUTE_FIELDS: [(&str, AttrField); 17] = [
    ("Name", AttrField::Name),
    ("Locked", AttrField::U8),
    ("Mann", AttrField::F32),
    ("Multiple Face Mann n", AttrField::U8),
    ("Composite LC", AttrField::U8),
    ("Cell Vol Tol", AttrField::F32),
    ("Cell Min Area Fraction", AttrField::F32),
    ("Face Profile Tol", AttrField::F32),
    ("Face Area Tol", AttrField::F32),
    ("Face Conv Ratio", AttrField::F32),
    ("Laminar Depth", AttrField::F32),
    ("Min Face Length Ratio", AttrField::F32),
    ("Spacing dx", AttrField::F32),
    ("Spacing dy", AttrField::F32),
    ("Shift dx", AttrField::F32),
    ("Shift dy", AttrField::F32),
    ("Cell Count", AttrField::I32),
];

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AttrField {
    /// 16-byte NULLTERM ASCII name.
    Name,
    U8,
    F32,
    I32,
}

impl AttrField {
    pub fn size(self) -> usize {
        match self {
            AttrField::Name => MAX_AREA_NAME,
            AttrField::U8 => 1,
            _ => 4,
        }
    }
}

/// One `Attributes` row.
#[derive(Debug, Clone, PartialEq)]
pub struct AttributesRow {
    pub name: String,
    pub locked: bool,
    pub cell_count: i32,
    pub settings: AreaSettings,
}

impl AttributesRow {
    /// Packed little-endian bytes in [`ATTRIBUTE_FIELDS`] order.
    pub fn to_bytes(&self) -> Vec<u8> {
        let s = &self.settings;
        let mut b = Vec::with_capacity(71);
        let mut name = [0u8; MAX_AREA_NAME];
        let n = self.name.len().min(MAX_AREA_NAME);
        name[..n].copy_from_slice(&self.name.as_bytes()[..n]);
        b.extend_from_slice(&name);
        b.push(self.locked as u8);
        b.extend_from_slice(&s.mann.to_le_bytes());
        b.push(s.multiple_face_mann_n as u8);
        b.push(s.composite_lc as u8);
        for v in [
            s.cell_vol_tol,
            s.cell_min_area_fraction,
            s.face_profile_tol,
            s.face_area_tol,
            s.face_conv_ratio,
            s.laminar_depth,
            s.min_face_length_ratio,
            s.spacing_dx,
            s.spacing_dy,
            s.shift_dx,
            s.shift_dy,
        ] {
            b.extend_from_slice(&v.to_le_bytes());
        }
        b.extend_from_slice(&self.cell_count.to_le_bytes());
        b
    }
}

/// Per-area group attributes RAS Mapper writes.
#[derive(Debug, Clone, PartialEq)]
pub struct AreaGroupStats {
    /// Perimeter bounding box: min x, max x, min y, max y.
    pub extents: [f64; 4],
    pub cell_maximum_index: i32,
    pub cell_maximum_size: f32,
    pub cell_minimum_size: f32,
    pub cell_average_size: f32,
}

/// Cell polygon (ring including face intermediate points) of a real cell.
pub fn cell_polygon(m: &MeshTopology, t: &LayoutTables, cell: usize) -> Vec<Point> {
    let mut pts = Vec::new();
    for &[fi, orient] in t.cells_face_orientation.row(cell) {
        let mut poly = m.face_polyline(fi as usize);
        if orient < 0 {
            poly.reverse();
        }
        poly.pop();
        pts.extend(poly);
    }
    pts
}

/// Area statistics as HEC-RAS computes them: sizes are full cell polygon areas
/// (faces with intermediate points included); extents are the perimeter bounds.
/// Verified against HEC-RAS 7.0.1 output for BaldEagle g06/g10 areas.
pub fn area_stats(m: &MeshTopology, t: &LayoutTables, perimeter: &[Point]) -> AreaGroupStats {
    let mut ext = [
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
    ];
    for p in perimeter.iter().chain(if perimeter.is_empty() {
        m.facepoints.iter()
    } else {
        [].iter()
    }) {
        ext[0] = ext[0].min(p[0]);
        ext[1] = ext[1].max(p[0]);
        ext[2] = ext[2].min(p[1]);
        ext[3] = ext[3].max(p[1]);
    }
    // Per-cell polygon areas are independent: computed in parallel (with a
    // reusable scratch buffer per thread range), then summed and min/max'd in
    // exact ascending cell order so `sum` keeps its floating-point addition order.
    let n_real = m.n_real_cells();
    let areas: Vec<f64> = crate::par::map_ranges(n_real, 8192, |range| {
        let mut out = Vec::with_capacity(range.len());
        let mut pts: Vec<Point> = Vec::with_capacity(16);
        for c in range {
            pts.clear();
            for &[fi, orient] in t.cells_face_orientation.row(c) {
                let f = &m.faces[fi as usize];
                if orient >= 0 {
                    pts.push(m.facepoints[f.a as usize]);
                    pts.extend_from_slice(&f.interior);
                } else {
                    pts.push(m.facepoints[f.b as usize]);
                    pts.extend(f.interior.iter().rev().copied());
                }
            }
            out.push(geom::signed_area(&pts).abs());
        }
        out
    })
    .into_iter()
    .flatten()
    .collect();
    let (mut sum, mut min, mut max, mut imax) = (0.0f64, f64::INFINITY, f64::NEG_INFINITY, -1i32);
    for (c, a) in areas.into_iter().enumerate() {
        sum += a;
        if a < min {
            min = a;
        }
        if a > max {
            max = a;
            imax = c as i32;
        }
    }
    let n = n_real.max(1) as f64;
    AreaGroupStats {
        extents: ext,
        cell_maximum_index: imax,
        cell_maximum_size: if max.is_finite() { max as f32 } else { 0.0 },
        cell_minimum_size: if min.is_finite() { min as f32 } else { 0.0 },
        cell_average_size: (sum / n) as f32,
    }
}

/// One 2D flow area to export.
#[derive(Debug, Clone)]
pub struct AreaExport {
    pub name: String,
    pub mesh: MeshTopology,
    /// Area perimeter, counter-clockwise (per-area `Perimeter` dataset).
    pub perimeter: Vec<Point>,
    /// Seed points (`Cell Points`); defaults to the real cell centers.
    pub seeds: Option<Vec<Point>>,
    pub settings: AreaSettings,
    /// The effective `Min Face Length Ratio` the mesh was actually built with
    /// (`settings::effective_min_face_length_ratio` applied once to the authored
    /// ratio by the pipeline). Written verbatim as the per-area group attribute;
    /// `None` derives it from `settings.min_face_length_ratio`. Carried as `f64`
    /// because the clamped floor (exact `0.05_f64`) is not representable through
    /// the `f32` settings field.
    pub effective_min_face_length_ratio: Option<f64>,
    /// Set `Attributes.Locked` so HEC-RAS 7.0.1 keeps this mesh instead of rebuilding it.
    pub locked: bool,
    /// Area group `Data Date` (DSS style, e.g. `20Nov2026 21:41:45`).
    pub data_date: String,
    /// Numbering details the topology cannot carry (HEC-RAS's facepoint-fan
    /// starts for a `legacy_701` mesh); `None` uses the default rules.
    pub layout: Option<crate::table_layout::LayoutHints>,
}

#[derive(Debug, Clone, PartialEq)]
pub enum ExportError {
    InvalidName(String),
    Topology(String),
    Input(String),
    Io(String),
    Hdf5(String),
    Verify(String),
}

impl std::fmt::Display for ExportError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            ExportError::InvalidName(s) => write!(f, "invalid area name: {s}"),
            ExportError::Topology(s) => write!(f, "topology: {s}"),
            ExportError::Input(s) => write!(f, "input: {s}"),
            ExportError::Io(s) => write!(f, "io: {s}"),
            ExportError::Hdf5(s) => write!(f, "hdf5: {s}"),
            ExportError::Verify(s) => write!(f, "verification failed: {s}"),
        }
    }
}

impl std::error::Error for ExportError {}

impl AreaExport {
    pub fn validate(&self) -> Result<(), ExportError> {
        let n = &self.name;
        if n.is_empty()
            || n.len() > MAX_AREA_NAME
            || !n.is_ascii()
            || n.contains('/')
            || n.trim() != n
        {
            return Err(ExportError::InvalidName(format!(
                "{n:?} (1-{MAX_AREA_NAME} ASCII characters, no '/', no surrounding spaces)"
            )));
        }
        if self.perimeter.len() < 3 {
            return Err(ExportError::Input(format!(
                "{n}: perimeter has {} points",
                self.perimeter.len()
            )));
        }
        if let Some(s) = &self.seeds
            && s.len() != self.mesh.n_real_cells()
        {
            return Err(ExportError::Input(format!(
                "{n}: {} seeds for {} real cells",
                s.len(),
                self.mesh.n_real_cells()
            )));
        }
        let finite = |p: &Point| p[0].is_finite() && p[1].is_finite();
        if !self.mesh.facepoints.iter().all(finite)
            || !self.mesh.centers.iter().all(finite)
            || !self.perimeter.iter().all(finite)
        {
            return Err(ExportError::Input(format!("{n}: non-finite coordinate")));
        }
        Ok(())
    }

    /// The `Min Face Length Ratio` group attribute value: the carried effective
    /// ratio verbatim when present, else derived from the authored settings.
    pub fn effective_ratio(&self) -> f64 {
        self.effective_min_face_length_ratio.unwrap_or_else(|| {
            crate::settings::effective_min_face_length_ratio(
                self.settings.min_face_length_ratio as f64,
            )
        })
    }

    pub fn seed_points(&self) -> &[Point] {
        self.seeds.as_deref().unwrap_or(&self.mesh.centers)
    }

    pub fn attributes_row(&self) -> AttributesRow {
        AttributesRow {
            name: self.name.clone(),
            locked: self.locked,
            cell_count: self.mesh.n_real_cells() as i32,
            settings: self.settings,
        }
    }
}

const MONTHS: [&str; 12] = [
    "Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec",
];

/// Format seconds since the Unix epoch (UTC) as a HEC DSS date-time, `ddMmmyyyy HH:MM:SS`.
pub fn dss_datetime(unix_seconds: i64) -> String {
    let days = unix_seconds.div_euclid(86_400);
    let secs = unix_seconds.rem_euclid(86_400);
    // Civil-from-days (Howard Hinnant's algorithm).
    let z = days + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z - era * 146_097;
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    let y = yoe + era * 400 + if m <= 2 { 1 } else { 0 };
    format!(
        "{:02}{}{:04} {:02}:{:02}:{:02}",
        d,
        MONTHS[(m - 1) as usize],
        y,
        secs / 3600,
        (secs / 60) % 60,
        secs % 60
    )
}

/// Whether an area `Data Date` holds a complete DSS date-time stamp
/// (`ddMmmyyyy HH:MM:SS` with a case-insensitive English month abbreviation,
/// a day of the month, and each clock component in range).
///
/// HEC-RAS's `DSSDate.ParseExact("ddMMMyyyy HH:mm:ss", InvariantCulture)`:
/// exactly 18 characters with a space at index 9. Older files use an
/// all-caps month (`27MAR2025`), and a day past the month's last day throws.
pub fn valid_data_date(value: Option<&str>) -> bool {
    let Some(v) = value else { return false };
    if v.len() != 18 || !v.is_ascii() {
        return false;
    }
    let b = v.as_bytes();
    if b[9] != b' ' || b[12] != b':' || b[15] != b':' {
        return false;
    }
    let num = |range: std::ops::Range<usize>| -> Option<u32> {
        b[range.clone()].iter().all(u8::is_ascii_digit).then(|| {
            b[range]
                .iter()
                .fold(0u32, |a, c| a * 10 + u32::from(c - b'0'))
        })
    };
    let (Some(day), Some(year), Some(hh), Some(mm), Some(ss)) =
        (num(0..2), num(5..9), num(10..12), num(13..15), num(16..18))
    else {
        return false;
    };
    let mon = v[2..5].to_ascii_lowercase();
    let leap = year % 4 == 0 && (year % 100 != 0 || year % 400 == 0);
    let last = match mon.as_str() {
        "jan" | "mar" | "may" | "jul" | "aug" | "oct" | "dec" => 31,
        "apr" | "jun" | "sep" | "nov" => 30,
        "feb" => 28 + u32::from(leap),
        _ => return false,
    };
    year > 0 && (1..=last).contains(&day) && hh <= 23 && mm <= 59 && ss <= 59
}

/// Current UTC time as a DSS date-time.
pub fn dss_now() -> String {
    let s = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map_or(0, |d| d.as_secs() as i64);
    dss_datetime(s)
}

/// The value of a `2D Locked=` key: `-1` (what HEC-RAS writes), `1` or `true` is
/// locked, `0` or `false` is not. `None` for anything else, a blank included.
/// The same values as `ras-preprocess` reads.
pub(crate) fn parse_locked(value: &str) -> Option<bool> {
    match value.trim().to_ascii_lowercase().as_str() {
        "-1" | "1" | "true" => Some(true),
        "0" | "false" => Some(false),
        _ => None,
    }
}

/// Whether setting an area's lock to `locked` replaces this line of its block:
/// every `2D Locked=` line, except one that already says unlocked when that is
/// what is asked for.
pub(crate) fn replaces_lock_line(line: &str, locked: bool) -> bool {
    line.strip_prefix("2D Locked=")
        .is_some_and(|v| locked || parse_locked(v) != Some(false))
}

/// Set the `2D Locked=` key of a 2D flow area in HEC-RAS geometry text.
///
/// HEC-RAS 7.0.1 `Ras.exe` reads `2D Locked=` from the storage-area block, right
/// after `2D Composite LC=`. `-1` means locked; booleans in this block use -1/0.
/// When unlocking, the key is removed; a `2D Locked=0` is left as it is. Returns
/// the new text, or an error if the area is missing or not 2D. Line endings of
/// the input are preserved.
pub fn set_locked_in_geometry_text(
    text: &str,
    area: &str,
    locked: bool,
) -> Result<String, ExportError> {
    let nl = if text.contains("\r\n") { "\r\n" } else { "\n" };
    let lines: Vec<&str> = text.split_inclusive('\n').collect();
    let key = |l: &str| l.trim_end_matches(['\r', '\n']).to_string();
    let start = lines
        .iter()
        .position(|l| {
            let l = key(l);
            l.strip_prefix("Storage Area=")
                .and_then(|r| r.split(',').next())
                .is_some_and(|n| n.trim() == area)
        })
        .ok_or_else(|| {
            ExportError::Input(format!("storage area {area:?} not found in geometry text"))
        })?;
    let end = (start + 1..lines.len())
        .find(|&i| {
            let l = key(lines[i]);
            l.starts_with("Storage Area=")
                || l.starts_with("Connection=")
                || l.starts_with("River Reach=")
                || l.starts_with("BreakLine Name=")
                || l.starts_with("LCMann Time=")
                || l.starts_with("Chan Stop Cuts=")
                || l.starts_with("Use User Specified Reach Order=")
        })
        .unwrap_or(lines.len());
    let block = &lines[start..end];
    if !block
        .iter()
        .any(|l| key(l).trim() == "Storage Area Is2D=-1")
    {
        return Err(ExportError::Input(format!(
            "storage area {area:?} is not a 2D flow area"
        )));
    }
    let mut out: Vec<String> = lines[..start].iter().map(|s| s.to_string()).collect();
    let mut body: Vec<String> = block
        .iter()
        .filter(|l| !replaces_lock_line(&key(l), locked))
        .map(|s| s.to_string())
        .collect();
    if locked {
        // Insert after the last 2D settings key HEC-RAS writes before it.
        let anchors = [
            "2D Composite LC=",
            "2D Multiple Face Mann n=",
            "2D Face Area Laminar Depth=",
            "2D Face Min Length Ratio=",
            "2D Face Area Elevation Conveyance Ratio=",
            "2D Face Area Elevation Profile Filter Tolerance=",
            "2D Face Profile Filter Tolerance=",
            "2D Cell Minimum Area Fraction=",
            "2D Cell Volume Filter Tolerance=",
            "Storage Area Mannings=",
        ];
        let at = anchors
            .iter()
            .find_map(|a| body.iter().rposition(|l| key(l).starts_with(a)))
            .map(|i| i + 1)
            // Without an anchor, append before the block's trailing blank lines:
            // a blank line ends the block for HEC-RAS's reader.
            .unwrap_or_else(|| {
                body.iter()
                    .rposition(|l| !key(l).trim().is_empty())
                    .map_or(body.len(), |i| i + 1)
            });
        body.insert(at, format!("2D Locked=-1{nl}"));
    }
    out.extend(body);
    out.extend(lines[end..].iter().map(|s| s.to_string()));
    Ok(out.concat())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::table_layout;
    use crate::topology::tests::grid2x2;

    #[test]
    fn chunk_rule_matches_hec() {
        // Observed in HEC-RAS 7.0.1 output (BaldEagle g10 Upstream2D).
        assert_eq!(chunk_rows(8, 2, 5679), 4096); // Cells Center Coordinate
        assert_eq!(chunk_rows(4, 5, 5679), 3276); // Cells FacePoint Indexes
        assert_eq!(chunk_rows(4, 3, 10937), 5461); // Faces NormalUnitVector and Length
        assert_eq!(chunk_rows(4, 2, 5608), 5608); // FacePoints Cell Info
        assert_eq!(chunk_rows(4, 1, 0), 16384); // FacePoints Cell Index Values
        assert_eq!(chunk_rows(8, 2, 0), 4096); // Faces Perimeter Values (72 rows)
        assert_eq!(chunk_rows(8, 2, 78), 78); // Perimeter
    }

    #[test]
    fn attributes_row_is_packed_71_bytes() {
        let total: usize = ATTRIBUTE_FIELDS.iter().map(|(_, f)| f.size()).sum();
        assert_eq!(total, 71);
        let row = AttributesRow {
            name: "Upstream2D".into(),
            locked: true,
            cell_count: 5330,
            settings: AreaSettings::default(),
        };
        let b = row.to_bytes();
        assert_eq!(b.len(), 71);
        assert_eq!(&b[..10], b"Upstream2D");
        assert_eq!(b[16], 1);
        assert_eq!(i32::from_le_bytes(b[67..71].try_into().unwrap()), 5330);
    }

    #[test]
    fn dss_dates() {
        assert_eq!(dss_datetime(0), "01Jan1970 00:00:00");
        // 2026-11-20 21:41:45 UTC
        assert_eq!(dss_datetime(1_795_210_905), "20Nov2026 21:41:45");
    }

    #[test]
    fn stats_and_values_on_grid() {
        let m = grid2x2();
        let t = table_layout::derive(&m).unwrap();
        let per = vec![[0.0, 0.0], [2.0, 0.0], [2.0, 2.0], [0.0, 2.0]];
        let s = area_stats(&m, &t, &per);
        assert_eq!(s.extents, [0.0, 2.0, 0.0, 2.0]);
        assert_eq!(s.cell_average_size, 1.0);
        assert_eq!((s.cell_minimum_size, s.cell_maximum_size), (1.0, 1.0));
        let specs = mesh_datasets(cells_width(&t));
        let vals = mesh_values(&m, &t, &per);
        assert_eq!(specs.len(), vals.len());
        assert_eq!(cells_width(&t), 4);
        for (spec, (rows, v)) in specs.iter().zip(&vals) {
            let n = match v {
                Values::I32(x) => x.len(),
                Values::F32(x) => x.len(),
                Values::F64(x) => x.len(),
            };
            assert_eq!(n, rows * spec.cols, "{}", spec.name);
        }
    }

    const GEOM: &str = "Storage Area=Upstream2D      ,1,2\nStorage Area Is2D=-1\nStorage Area Mannings=0.06\n2D Face Area Laminar Depth=0.2\n2D Composite LC=0\nLCMann Time=x\nStorage Area=Other,1,2\nStorage Area Is2D=0\n";

    #[test]
    fn lock_key_round_trip() {
        let locked = set_locked_in_geometry_text(GEOM, "Upstream2D", true).unwrap();
        assert!(locked.contains("2D Composite LC=0\n2D Locked=-1\nLCMann Time=x"));
        let again = set_locked_in_geometry_text(&locked, "Upstream2D", true).unwrap();
        assert_eq!(again, locked);
        assert_eq!(
            set_locked_in_geometry_text(&locked, "Upstream2D", false).unwrap(),
            GEOM
        );
        assert!(set_locked_in_geometry_text(GEOM, "Other", true).is_err());
        assert!(set_locked_in_geometry_text(GEOM, "Missing", true).is_err());
        let crlf = GEOM.replace('\n', "\r\n");
        assert!(
            set_locked_in_geometry_text(&crlf, "Upstream2D", true)
                .unwrap()
                .contains("2D Locked=-1\r\n")
        );
    }

    #[test]
    fn an_authored_unlocked_key_is_kept_and_a_locking_one_is_removed() {
        for (value, locked) in [
            ("-1", Some(true)),
            (" 1 ", Some(true)),
            ("True", Some(true)),
            ("0", Some(false)),
            (" false", Some(false)),
            ("", None),
            ("2", None),
            ("yes", None),
        ] {
            assert_eq!(parse_locked(value), locked, "{value:?}");
            let with = |v: &str| {
                GEOM.replace(
                    "2D Composite LC=0\n",
                    &format!("2D Composite LC=0\n2D Locked={v}\n"),
                )
            };
            let text = with(value);
            let unlocked = set_locked_in_geometry_text(&text, "Upstream2D", false).unwrap();
            let kept = locked == Some(false);
            assert_eq!(
                unlocked,
                if kept { text.as_str() } else { GEOM },
                "{value:?}"
            );
            let set = set_locked_in_geometry_text(&text, "Upstream2D", true).unwrap();
            assert_eq!(set, with("-1"), "{value:?}");
        }
    }

    #[test]
    fn hec_f32_nan_matches_dotnet_negative_qnan() {
        assert_eq!(HEC_F32_NAN.to_bits(), 0xFFC0_0000);
        let d = AreaSettings::default();
        assert_eq!(d.shift_dx.to_bits(), 0xFFC0_0000);
        assert_eq!(d.shift_dy.to_bits(), 0xFFC0_0000);
        assert_eq!(d.spacing_dx.to_bits(), 0xFFC0_0000);
        assert_eq!(d.spacing_dy.to_bits(), 0xFFC0_0000);
        assert_eq!(TARGET_FILE_VERSION, "HEC-RAS 7.0.1 June 2026");
        assert_eq!(TARGET_FILE_VERSION_702, "HEC-RAS 7.0.2 October 2026");
    }
}
