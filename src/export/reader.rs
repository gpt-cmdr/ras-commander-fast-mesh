//! Read a 2D flow area mesh back from a HEC-RAS geometry HDF (feature `hdf`).
//!
//! Works on files written by HEC-RAS and by the `hdf5`-feature writer. The result
//! converts into a [`ReferenceFixture`] so the conformance harness can score it.
//!
//! Reads go through CLB's pure-Rust, read-only HEC-RAS HDF engine,
//! [`ras_commander_fast_hdf`] (which decodes HDF5 with the pure-Rust
//! `hdf5-reader` crate). Feature reads also inspect link metadata via HDF5
//! to distinguish absent names from unsupported links.
//! Numeric datasets must be stored as the element type read here or as a type
//! that widens to it without loss; anything else is refused.

#[cfg(feature = "hdf5")]
use super::h5::{self, Location};
use super::{AreaSettings, AttributesRow, BASE, ExportError, SkippedFeature};
use crate::fixture::{AreaAttributes, MesherInputs, Provenance, ReferenceFixture, SCHEMA_V2};
use crate::geom::Point;
use crate::table_layout::{LayoutTables, Ragged};
#[cfg(feature = "hdf5")]
use ras_commander_fast_hdf::hdf::metadata::TypedAttribute;
use ras_commander_fast_hdf::hdf::metadata::{CompoundTable, MetadataValue};
use ras_commander_fast_hdf::hdf::{
    AttributeType, DEFAULT_READ_MAX_BYTES, NumericValues, ReadOnlyHdfSession,
};
use std::path::Path;

// --- The fast-hdf session, as the few reads fast-mesh needs ----------------------

/// A read-only session over one geometry HDF.
pub(crate) struct Hdf {
    s: ReadOnlyHdfSession,
    path: String,
}

/// A numeric dataset: its stored shape and its values, flattened row-major.
pub(crate) struct Array<T> {
    pub(crate) shape: Vec<usize>,
    pub(crate) values: Vec<T>,
}

/// Element types fast-mesh reads, with the stored types that widen to each
/// exactly (the same values HDF5's own conversion gives). Narrowing or
/// int/float-changing conversions are refused.
pub(crate) trait Elem: Sized {
    const NAME: &'static str;
    fn from_values(v: NumericValues) -> Result<Vec<Self>, NumericValues>;
}

impl Elem for f64 {
    const NAME: &'static str = "f64";
    fn from_values(v: NumericValues) -> Result<Vec<Self>, NumericValues> {
        match v {
            NumericValues::F64(x) => Ok(x),
            NumericValues::F32(x) => Ok(x.into_iter().map(f64::from).collect()),
            other => Err(other),
        }
    }
}

impl Elem for f32 {
    const NAME: &'static str = "f32";
    fn from_values(v: NumericValues) -> Result<Vec<Self>, NumericValues> {
        match v {
            NumericValues::F32(x) => Ok(x),
            other => Err(other),
        }
    }
}

impl Elem for i32 {
    const NAME: &'static str = "i32";
    fn from_values(v: NumericValues) -> Result<Vec<Self>, NumericValues> {
        match v {
            NumericValues::I32(x) => Ok(x),
            NumericValues::I16(x) => Ok(x.into_iter().map(i32::from).collect()),
            NumericValues::I8(x) => Ok(x.into_iter().map(i32::from).collect()),
            NumericValues::U16(x) => Ok(x.into_iter().map(i32::from).collect()),
            NumericValues::U8(x) => Ok(x.into_iter().map(i32::from).collect()),
            other => Err(other),
        }
    }
}

fn kind_name(v: &NumericValues) -> &'static str {
    match v {
        NumericValues::I8(_) => "i8",
        NumericValues::I16(_) => "i16",
        NumericValues::I32(_) => "i32",
        NumericValues::I64(_) => "i64",
        NumericValues::U8(_) => "u8",
        NumericValues::U16(_) => "u16",
        NumericValues::U32(_) => "u32",
        NumericValues::U64(_) => "u64",
        NumericValues::F32(_) => "f32",
        NumericValues::F64(_) => "f64",
        _ => "another numeric type",
    }
}

fn join(group: &str, name: &str) -> String {
    let g = group.trim_end_matches('/');
    if g.is_empty() {
        format!("/{name}")
    } else {
        format!("{g}/{name}")
    }
}

/// HDF fixed strings as fast-mesh has always read them: up to the first NUL,
/// trailing whitespace removed.
fn fixed(s: &str) -> String {
    s.split('\0').next().unwrap_or("").trim_end().to_string()
}

impl Hdf {
    pub(crate) fn open(path: &Path) -> Result<Self, ExportError> {
        let p = path.display().to_string();
        let s =
            ReadOnlyHdfSession::open(path).map_err(|e| ExportError::Hdf5(format!("{p}: {e}")))?;
        Ok(Self { s, path: p })
    }

    /// Open a read-only session that decompresses independent HDF5 chunks in
    /// parallel across `crate::par::threads()` workers (`chunk_cache_bytes = 0`
    /// bypasses the chunk cache for one-shot full-dataset reads; with
    /// `FAST_MESH_THREADS=1`, decompression stays single-threaded).
    pub(crate) fn open_parallel(path: &Path) -> Result<Self, ExportError> {
        let p = path.display().to_string();
        let nt = crate::par::threads().clamp(1, 1024);
        let s = ReadOnlyHdfSession::with_cache_options(path, nt, nt > 1, 0, 1)
            .map_err(|e| ExportError::Hdf5(format!("{p}: {e}")))?;
        Ok(Self { s, path: p })
    }

    fn err(&self, what: &str, e: impl std::fmt::Display) -> ExportError {
        ExportError::Hdf5(format!("{} {what}: {e}", self.path))
    }

    /// Whether every component of `path` exists (groups, then a group or dataset).
    #[cfg(feature = "hdf5")]
    pub(crate) fn exists(&self, path: &str) -> Result<bool, ExportError> {
        let parts: Vec<&str> = path.split('/').filter(|s| !s.is_empty()).collect();
        let mut at = String::from("/");
        for (i, part) in parts.iter().enumerate() {
            let m = self.s.group_members(&at).map_err(|e| self.err(&at, e))?;
            let last = i + 1 == parts.len();
            if m.groups.iter().any(|g| g == part) {
                at = join(&at, part);
            } else {
                return Ok(last && m.datasets.iter().any(|d| d == part));
            }
        }
        Ok(!parts.is_empty())
    }

    pub(crate) fn numeric<T: Elem>(&self, path: &str) -> Result<Array<T>, ExportError> {
        let a = self
            .s
            .read_numeric(path, None)
            .map_err(|e| self.err(path, e))?;
        let shape = a.shape.iter().map(|&d| d as usize).collect();
        let values = T::from_values(a.values).map_err(|v| {
            self.err(
                path,
                format!(
                    "stored as {}, which does not widen to {}",
                    kind_name(&v),
                    T::NAME
                ),
            )
        })?;
        Ok(Array { shape, values })
    }

    pub(crate) fn read<T: Elem>(&self, path: &str) -> Result<Vec<T>, ExportError> {
        Ok(self.numeric(path)?.values)
    }

    /// The attribute `name` of group `group` (`/` for the root), if present.
    fn attr(&self, group: &str, name: &str) -> Result<Option<MetadataValue>, ExportError> {
        let attrs = self
            .s
            .typed_group_attributes(group)
            .map_err(|e| self.err(group, e))?;
        Ok(attrs.into_iter().find(|a| a.name == name).map(|a| a.value))
    }

    /// A string attribute (the first element of a string array); `None` when absent.
    pub(crate) fn attr_str(&self, group: &str, name: &str) -> Result<Option<String>, ExportError> {
        match self.attr(group, name)? {
            None => Ok(None),
            Some(MetadataValue::Strings(v)) => {
                Ok(Some(v.first().map_or_else(String::new, |s| fixed(s))))
            }
            Some(other) => Err(self.err(
                &format!("{group} attribute {name}"),
                format!("not a readable string ({other:?})"),
            )),
        }
    }

    /// A numeric attribute as f64 values; `None` when absent.
    pub(crate) fn attr_f64s(
        &self,
        group: &str,
        name: &str,
    ) -> Result<Option<Vec<f64>>, ExportError> {
        match self.attr(group, name)? {
            None => Ok(None),
            Some(MetadataValue::Float(v)) => Ok(Some(v)),
            Some(other) => Err(self.err(
                &format!("{group} attribute {name}"),
                format!("not a floating-point attribute ({other:?})"),
            )),
        }
    }

    #[cfg(feature = "hdf5")]
    pub(crate) fn dataset_attributes(
        &self,
        path: &str,
    ) -> Result<Vec<TypedAttribute>, ExportError> {
        let attrs = self
            .s
            .typed_dataset_attributes(path, DEFAULT_READ_MAX_BYTES)
            .map_err(|e| self.err(path, e))?;
        let capability = attrs.capability().clone();
        attrs
            .into_value()
            .ok_or_else(|| self.err(path, format!("{capability:?}")))
    }

    pub(crate) fn compound(&self, path: &str) -> Result<Table, ExportError> {
        let t = self
            .s
            .simple_compound(path, DEFAULT_READ_MAX_BYTES)
            .map_err(|e| self.err(path, e))?;
        Table::new(t).map_err(|e| self.err(path, e))
    }
}

/// One column of a compound table.
enum Column {
    Str(Vec<String>),
    Num(Vec<f64>),
    /// A member type fast-mesh does not read (as before: neither string nor number).
    Other,
}

/// A one-dimensional compound table, by column.
pub(crate) struct Table {
    rows: usize,
    fields: Vec<(String, Column)>,
}

impl Table {
    fn new(t: CompoundTable) -> Result<Self, String> {
        if t.shape.len() != 1 {
            return Err(format!(
                "compound dataset has shape {:?}; a one-dimensional table is expected",
                t.shape
            ));
        }
        let rows = t.shape[0] as usize;
        let mut fields = Vec::with_capacity(t.columns.len());
        for c in t.columns {
            let readable = matches!(
                c.attribute_type,
                AttributeType::Int { .. }
                    | AttributeType::Float { .. }
                    | AttributeType::FixedString { .. }
            );
            let col = match c.value {
                MetadataValue::Strings(v) => Column::Str(v.iter().map(|s| fixed(s)).collect()),
                MetadataValue::Float(v) => Column::Num(v),
                MetadataValue::Signed(v) => Column::Num(v.into_iter().map(|x| x as f64).collect()),
                MetadataValue::Unsigned(v) => {
                    Column::Num(v.into_iter().map(|x| x as f64).collect())
                }
                // A string or number member the engine cannot prove is refused, not dropped.
                v if readable => {
                    return Err(format!("member {:?}: {:?}", c.name, v.capability()));
                }
                _ => Column::Other,
            };
            fields.push((c.name, col));
        }
        for (name, col) in &fields {
            let n = match col {
                Column::Str(v) => v.len(),
                Column::Num(v) => v.len(),
                Column::Other => rows,
            };
            if n != rows {
                return Err(format!("member {name:?}: {n} values for {rows} rows"));
            }
        }
        Ok(Self { rows, fields })
    }

    fn column(&self, name: &str) -> Option<&Column> {
        self.fields.iter().find(|(n, _)| n == name).map(|(_, c)| c)
    }

    pub(crate) fn str(&self, row: usize, name: &str) -> Option<String> {
        match self.column(name)? {
            Column::Str(v) => v.get(row).cloned(),
            _ => None,
        }
    }

    pub(crate) fn num(&self, row: usize, name: &str) -> Option<f64> {
        match self.column(name)? {
            Column::Num(v) => v.get(row).copied(),
            _ => None,
        }
    }
}

// --- Areas ------------------------------------------------------------------------

/// One area as stored in the file.
#[derive(Debug, Clone)]
pub struct ReadArea {
    pub name: String,
    pub file_version: String,
    pub units_system: String,
    pub cell_count: usize,
    pub locked: bool,
    pub attributes: AreaAttributes,
    pub data_date: String,
    pub version: String,
    pub extents: Vec<f64>,
    pub facepoints_coordinate: Vec<Point>,
    /// `Cells FacePoint Indexes` rows at stored width (padding kept).
    pub cells_facepoint_indexes: Vec<Vec<i32>>,
    pub tables: LayoutTables,
    pub perimeter: Vec<Point>,
    pub seed_points: Vec<Point>,
    pub polygon_points: Vec<Point>,
}

fn points(v: Vec<f64>) -> Vec<Point> {
    v.as_chunks::<2>().0.to_vec()
}

fn pairs(v: Vec<i32>) -> Vec<[i32; 2]> {
    v.as_chunks::<2>().0.to_vec()
}

/// Area names in `Geometry/2D Flow Areas/Attributes` row order.
pub fn area_names(path: &Path) -> Result<Vec<String>, ExportError> {
    let f = Hdf::open(path)?;
    let t = f.compound(&join(BASE, "Attributes"))?;
    Ok((0..t.rows)
        .map(|r| t.str(r, "Name").unwrap_or_default().trim().to_string())
        .collect())
}

/// Read area `name` from `path`.
pub fn read_area(path: &Path, name: &str) -> Result<ReadArea, ExportError> {
    let f = Hdf::open_parallel(path)?;
    let attrs = f.compound(&join(BASE, "Attributes"))?;
    let k = (0..attrs.rows)
        .find(|&r| attrs.str(r, "Name").is_some_and(|n| n.trim() == name))
        .ok_or_else(|| ExportError::Input(format!("area {name:?} not in {}", path.display())))?;
    let num = |key: &str| attrs.num(k, key).filter(|v| v.is_finite());
    let attributes = AreaAttributes {
        name: name.to_string(),
        mann: num("Mann"),
        cell_vol_tol: num("Cell Vol Tol"),
        cell_min_area_fraction: num("Cell Min Area Fraction"),
        face_profile_tol: num("Face Profile Tol"),
        face_area_tol: num("Face Area Tol"),
        face_conv_ratio: num("Face Conv Ratio"),
        laminar_depth: num("Laminar Depth"),
        min_face_length_ratio: num("Min Face Length Ratio"),
        spacing_dx: num("Spacing dx"),
        spacing_dy: num("Spacing dy"),
        shift_dx: num("Shift dx"),
        shift_dy: num("Shift dy"),
        cell_count: num("Cell Count").map(|v| v as i64),
    };
    let cell_count = attributes.cell_count.unwrap_or(0).max(0) as usize;
    let locked = attrs.num(k, "Locked").unwrap_or(0.0) != 0.0;

    let slice = |info: &str, pts: &str, cols: usize| -> Result<Vec<Point>, ExportError> {
        let i: Vec<i32> = f.read(&join(BASE, info))?;
        let p = points(f.read(&join(BASE, pts))?);
        let (s, n) = (i[k * cols].max(0) as usize, i[k * cols + 1].max(0) as usize);
        p.get(s..s + n)
            .map(<[Point]>::to_vec)
            .ok_or_else(|| ExportError::Input(format!("{info} row {k} out of range")))
    };
    let seed_points = slice("Cell Info", "Cell Points", 2)?;
    let polygon_points = slice("Polygon Info", "Polygon Points", 4)?;

    let g = join(BASE, name);
    let ds = |n: &str| join(&g, n);
    let cfp_ds = f.numeric::<i32>(&ds("Cells FacePoint Indexes"))?;
    let w = cfp_ds.shape.get(1).copied().unwrap_or(1).max(1);
    let cfp: Vec<Vec<i32>> = cfp_ds.values.chunks_exact(w).map(<[i32]>::to_vec).collect();
    let fnl: Vec<f32> = f.read(&ds("Faces NormalUnitVector and Length"))?;
    let ragged_i2 = |info: &str, vals: &str| -> Result<Ragged<[i32; 2]>, ExportError> {
        Ok(Ragged {
            info: pairs(f.read(&ds(info))?),
            values: pairs(f.read(&ds(vals))?),
        })
    };
    let tables = LayoutTables {
        n_real_cells: cell_count,
        cells_facepoint_indexes: cfp
            .iter()
            .map(|r| r.iter().copied().take_while(|&v| v >= 0).collect())
            .collect(),
        cells_center_coordinate: points(f.read(&ds("Cells Center Coordinate"))?),
        cells_face_orientation: ragged_i2(
            "Cells Face and Orientation Info",
            "Cells Face and Orientation Values",
        )?,
        faces_facepoint_indexes: pairs(f.read(&ds("Faces FacePoint Indexes"))?),
        faces_cell_indexes: pairs(f.read(&ds("Faces Cell Indexes"))?),
        faces_normal_length: fnl.as_chunks::<3>().0.to_vec(),
        faces_perimeter: Ragged {
            info: pairs(f.read(&ds("Faces Perimeter Info"))?),
            values: points(f.read(&ds("Faces Perimeter Values"))?),
        },
        facepoints_is_perimeter: f.read(&ds("FacePoints Is Perimeter"))?,
        facepoints_cells: Ragged {
            info: pairs(f.read(&ds("FacePoints Cell Info"))?),
            values: f.read(&ds("FacePoints Cell Index Values"))?,
        },
        facepoints_face_orientation: ragged_i2(
            "FacePoints Face and Orientation Info",
            "FacePoints Face and Orientation Values",
        )?,
    };
    Ok(ReadArea {
        name: name.to_string(),
        file_version: f.attr_str("/", "File Version")?.unwrap_or_default(),
        units_system: f.attr_str("/", "Units System")?.unwrap_or_default(),
        cell_count,
        locked,
        attributes,
        data_date: f.attr_str(&g, "Data Date")?.unwrap_or_default(),
        version: f.attr_str(&g, "Version")?.unwrap_or_default(),
        extents: f.attr_f64s(&g, "Extents")?.unwrap_or_default(),
        facepoints_coordinate: points(f.read(&ds("FacePoints Coordinate"))?),
        cells_facepoint_indexes: cfp,
        tables,
        perimeter: points(f.read(&ds("Perimeter"))?),
        seed_points,
        polygon_points,
    })
}

/// Minimal area metadata returned by [`read_area_for_check`] after verifying
/// every dataset that [`read_area`] decodes.
#[cfg(feature = "hdf5")]
#[derive(Debug, Clone)]
pub(crate) struct AreaCheckInfo {
    pub(crate) file_version: String,
    pub(crate) cell_count: usize,
    pub(crate) locked: bool,
    pub(crate) attributes: AreaAttributes,
    pub(crate) perimeter: Vec<Point>,
}

/// Read an area's metadata and perimeter while validating every mesh dataset
/// that [`read_area`] reads, without allocating per-cell `Vec<i32>` rows or
/// cloning intermediate point/pair vectors.
#[cfg(feature = "hdf5")]
pub(crate) fn read_area_for_check(path: &Path, name: &str) -> Result<AreaCheckInfo, ExportError> {
    let f = Hdf::open_parallel(path)?;
    let attrs = f.compound(&join(BASE, "Attributes"))?;
    let k = (0..attrs.rows)
        .find(|&r| attrs.str(r, "Name").is_some_and(|n| n.trim() == name))
        .ok_or_else(|| ExportError::Input(format!("area {name:?} not in {}", path.display())))?;
    let num = |key: &str| attrs.num(k, key).filter(|v| v.is_finite());
    let attributes = AreaAttributes {
        name: name.to_string(),
        mann: num("Mann"),
        cell_vol_tol: num("Cell Vol Tol"),
        cell_min_area_fraction: num("Cell Min Area Fraction"),
        face_profile_tol: num("Face Profile Tol"),
        face_area_tol: num("Face Area Tol"),
        face_conv_ratio: num("Face Conv Ratio"),
        laminar_depth: num("Laminar Depth"),
        min_face_length_ratio: num("Min Face Length Ratio"),
        spacing_dx: num("Spacing dx"),
        spacing_dy: num("Spacing dy"),
        shift_dx: num("Shift dx"),
        shift_dy: num("Shift dy"),
        cell_count: num("Cell Count").map(|v| v as i64),
    };
    let cell_count = attributes.cell_count.unwrap_or(0).max(0) as usize;
    let locked = attrs.num(k, "Locked").unwrap_or(0.0) != 0.0;

    let check_slice = |info: &str, pts: &str, cols: usize| -> Result<(), ExportError> {
        let i: Vec<i32> = f.read(&join(BASE, info))?;
        let raw: Vec<f64> = f.read(&join(BASE, pts))?;
        let p = raw.as_chunks::<2>().0;
        let (s, n) = (i[k * cols].max(0) as usize, i[k * cols + 1].max(0) as usize);
        if p.get(s..s + n).is_none() {
            return Err(ExportError::Input(format!("{info} row {k} out of range")));
        }
        Ok(())
    };
    check_slice("Cell Info", "Cell Points", 2)?;
    check_slice("Polygon Info", "Polygon Points", 4)?;

    let g = join(BASE, name);
    let ds = |n: &str| join(&g, n);
    let _ = f.numeric::<i32>(&ds("Cells FacePoint Indexes"))?;
    let _ = f.read::<f32>(&ds("Faces NormalUnitVector and Length"))?;
    let _ = f.read::<f64>(&ds("Cells Center Coordinate"))?;
    let _ = f.read::<i32>(&ds("Cells Face and Orientation Info"))?;
    let _ = f.read::<i32>(&ds("Cells Face and Orientation Values"))?;
    let _ = f.read::<i32>(&ds("Faces FacePoint Indexes"))?;
    let _ = f.read::<i32>(&ds("Faces Cell Indexes"))?;
    let _ = f.read::<i32>(&ds("Faces Perimeter Info"))?;
    let _ = f.read::<f64>(&ds("Faces Perimeter Values"))?;
    let _ = f.read::<i32>(&ds("FacePoints Is Perimeter"))?;
    let _ = f.read::<i32>(&ds("FacePoints Cell Info"))?;
    let _ = f.read::<i32>(&ds("FacePoints Cell Index Values"))?;
    let _ = f.read::<i32>(&ds("FacePoints Face and Orientation Info"))?;
    let _ = f.read::<i32>(&ds("FacePoints Face and Orientation Values"))?;
    let file_version = f.attr_str("/", "File Version")?.unwrap_or_default();
    let _ = f.attr_str("/", "Units System")?;
    let _ = f.attr_str(&g, "Data Date")?;
    let _ = f.attr_str(&g, "Version")?;
    let _ = f.attr_f64s(&g, "Extents")?;
    let _ = f.read::<f64>(&ds("FacePoints Coordinate"))?;
    let perimeter = points(f.read(&ds("Perimeter"))?);
    Ok(AreaCheckInfo {
        file_version,
        cell_count,
        locked,
        attributes,
        perimeter,
    })
}

/// Verify every written table and attribute of area `area.name` in `path`
/// against `area` and `want` using parallel chunk decompression, checking
/// `Cells FacePoint Indexes` in parallel on the flat decoded slice and
/// comparing all fixed-width tables without intermediate vector copies.
///
/// Exactness: reads the exact same datasets/attributes in the exact same order
/// as [`read_area`] (so any HDF read error precedes verification mismatches)
/// and checks every field in the exact same precedence order as `verify_area`.
#[cfg(feature = "hdf5")]
pub(crate) fn verify_area_against(
    path: &Path,
    area: &super::AreaExport,
    want: &LayoutTables,
) -> Result<super::writer::ReadBack, ExportError> {
    let name = &area.name;
    let f = Hdf::open_parallel(path)?;
    let attrs = f.compound(&join(BASE, "Attributes"))?;
    let k = (0..attrs.rows)
        .find(|&r| attrs.str(r, "Name").is_some_and(|n| n.trim() == name))
        .ok_or_else(|| ExportError::Input(format!("area {name:?} not in {}", path.display())))?;
    let cell_count = attrs
        .num(k, "Cell Count")
        .filter(|v| v.is_finite())
        .map_or(0, |v| v as i64)
        .max(0) as usize;
    let locked = attrs.num(k, "Locked").unwrap_or(0.0) != 0.0;

    let read_slice_check = |info: &str,
                            pts: &str,
                            cols: usize,
                            expected: Option<&[Point]>|
     -> Result<bool, ExportError> {
        let i: Vec<i32> = f.read(&join(BASE, info))?;
        let raw: Vec<f64> = f.read(&join(BASE, pts))?;
        let p = raw.as_chunks::<2>().0;
        let (s, n) = (i[k * cols].max(0) as usize, i[k * cols + 1].max(0) as usize);
        let slice = p
            .get(s..s + n)
            .ok_or_else(|| ExportError::Input(format!("{info} row {k} out of range")))?;
        Ok(expected.is_none_or(|exp| slice == exp))
    };
    let seed_ok = read_slice_check("Cell Info", "Cell Points", 2, Some(area.seed_points()))?;
    let _ = read_slice_check("Polygon Info", "Polygon Points", 4, None)?;

    let g = join(BASE, name);
    let ds = |n: &str| join(&g, n);
    let cfp_ok = {
        let cfp_ds = f.numeric::<i32>(&ds("Cells FacePoint Indexes"))?;
        let got_w = cfp_ds.shape.get(1).copied().unwrap_or(1).max(1);
        let n_rows = cfp_ds.values.len() / got_w;
        let w = super::cells_width(want);
        (n_rows == 0 || got_w == w)
            && n_rows == want.cells_facepoint_indexes.len()
            && crate::par::map_ranges(n_rows, 8192, |range| {
                for i in range {
                    let row = &cfp_ds.values[i * w..(i + 1) * w];
                    let r = &want.cells_facepoint_indexes[i];
                    if r.len() > w
                        || row[..r.len()] != r[..]
                        || row[r.len()..].iter().any(|&v| v != -1)
                    {
                        return false;
                    }
                }
                true
            })
            .into_iter()
            .all(|ok| ok)
    };
    let fnl_ok = {
        let v: Vec<f32> = f.read(&ds("Faces NormalUnitVector and Length"))?;
        v.as_chunks::<3>().0 == want.faces_normal_length.as_slice()
    };
    let ccc_ok = {
        let v: Vec<f64> = f.read(&ds("Cells Center Coordinate"))?;
        v.as_chunks::<2>().0 == want.cells_center_coordinate.as_slice()
    };
    let cfo_ok = {
        let info: Vec<i32> = f.read(&ds("Cells Face and Orientation Info"))?;
        let vals: Vec<i32> = f.read(&ds("Cells Face and Orientation Values"))?;
        info.as_chunks::<2>().0 == want.cells_face_orientation.info.as_slice()
            && vals.as_chunks::<2>().0 == want.cells_face_orientation.values.as_slice()
    };
    let ffp_ok = {
        let v: Vec<i32> = f.read(&ds("Faces FacePoint Indexes"))?;
        v.as_chunks::<2>().0 == want.faces_facepoint_indexes.as_slice()
    };
    let fci_ok = {
        let v: Vec<i32> = f.read(&ds("Faces Cell Indexes"))?;
        v.as_chunks::<2>().0 == want.faces_cell_indexes.as_slice()
    };
    let fper_ok = {
        let info: Vec<i32> = f.read(&ds("Faces Perimeter Info"))?;
        let vals: Vec<f64> = f.read(&ds("Faces Perimeter Values"))?;
        info.as_chunks::<2>().0 == want.faces_perimeter.info.as_slice()
            && vals.as_chunks::<2>().0 == want.faces_perimeter.values.as_slice()
    };
    let fp_isp_ok = {
        let v: Vec<i32> = f.read(&ds("FacePoints Is Perimeter"))?;
        v == want.facepoints_is_perimeter
    };
    let fpc_ok = {
        let info: Vec<i32> = f.read(&ds("FacePoints Cell Info"))?;
        let vals: Vec<i32> = f.read(&ds("FacePoints Cell Index Values"))?;
        info.as_chunks::<2>().0 == want.facepoints_cells.info.as_slice()
            && vals == want.facepoints_cells.values
    };
    let fpfo_ok = {
        let info: Vec<i32> = f.read(&ds("FacePoints Face and Orientation Info"))?;
        let vals: Vec<i32> = f.read(&ds("FacePoints Face and Orientation Values"))?;
        info.as_chunks::<2>().0 == want.facepoints_face_orientation.info.as_slice()
            && vals.as_chunks::<2>().0 == want.facepoints_face_orientation.values.as_slice()
    };
    let file_version = f.attr_str("/", "File Version")?.unwrap_or_default();
    let units_system = f.attr_str("/", "Units System")?.unwrap_or_default();
    let data_date = f.attr_str(&g, "Data Date")?.unwrap_or_default();
    let _ = f.attr_str(&g, "Version")?;
    let _ = f.attr_f64s(&g, "Extents")?;
    let fp_coord_ok = {
        let v: Vec<f64> = f.read(&ds("FacePoints Coordinate"))?;
        v.as_chunks::<2>().0 == area.mesh.facepoints.as_slice()
    };
    let perim_ok = {
        let v: Vec<f64> = f.read(&ds("Perimeter"))?;
        v.as_chunks::<2>().0 == area.perimeter.as_slice()
    };

    let checks = [
        (
            "Attributes Cell Count",
            cell_count == area.mesh.n_real_cells(),
        ),
        ("Attributes Locked", locked == area.locked),
        ("FacePoints Coordinate", fp_coord_ok),
        ("Cells FacePoint Indexes", cfp_ok),
        ("Cells Center Coordinate", ccc_ok),
        ("Cells Face and Orientation", cfo_ok),
        ("Faces FacePoint Indexes", ffp_ok),
        ("Faces Cell Indexes", fci_ok),
        ("Faces NormalUnitVector and Length", fnl_ok),
        ("Faces Perimeter", fper_ok),
        ("FacePoints Is Perimeter", fp_isp_ok),
        ("FacePoints Cell", fpc_ok),
        ("FacePoints Face and Orientation", fpfo_ok),
        ("Perimeter", perim_ok),
        ("Cell Points", seed_ok),
        ("Data Date", data_date == area.data_date),
    ];
    for (what, ok) in checks {
        if !ok {
            return Err(ExportError::Verify(format!("{name}: {what}")));
        }
    }
    Ok(super::writer::ReadBack {
        name: name.to_string(),
        cell_count,
        locked,
        file_version,
        units_system,
    })
}

impl ReadArea {
    /// Convert to a schema-v2 reference fixture (provenance records the source file).
    pub fn to_fixture(&self, source_file: &str, source_sha256: &str) -> ReferenceFixture {
        let t = &self.tables;
        ReferenceFixture {
            schema: SCHEMA_V2.to_string(),
            provenance: Provenance {
                source_file: source_file.to_string(),
                source_sha256: source_sha256.to_string(),
                file_version: self.file_version.clone(),
                units_system: self.units_system.clone(),
                area: self.name.clone(),
            },
            cell_count: self.cell_count,
            facepoints_coordinate: self.facepoints_coordinate.clone(),
            cells_center_coordinate: t.cells_center_coordinate.clone(),
            cells_facepoint_indexes: self.cells_facepoint_indexes.clone(),
            cells_face_and_orientation_info: t.cells_face_orientation.info.clone(),
            cells_face_and_orientation_values: t.cells_face_orientation.values.clone(),
            faces_facepoint_indexes: t.faces_facepoint_indexes.clone(),
            faces_cell_indexes: t.faces_cell_indexes.clone(),
            faces_normal_unit_vector_and_length: t.faces_normal_length.clone(),
            faces_perimeter_info: t.faces_perimeter.info.clone(),
            faces_perimeter_values: t.faces_perimeter.values.clone(),
            facepoints_is_perimeter: t.facepoints_is_perimeter.clone(),
            facepoints_cell_info: t.facepoints_cells.info.clone(),
            facepoints_cell_index_values: t.facepoints_cells.values.clone(),
            facepoints_face_and_orientation_info: t.facepoints_face_orientation.info.clone(),
            facepoints_face_and_orientation_values: t.facepoints_face_orientation.values.clone(),
            inputs: Some(MesherInputs {
                attributes: self.attributes.clone(),
                area_group_attributes: serde_json::Map::new(),
                seed_points: self.seed_points.clone(),
                perimeter: self.perimeter.clone(),
                polygon_points: self.polygon_points.clone(),
                polygon_parts: Vec::new(),
                breaklines_in_file: 0,
                breaklines: Vec::new(),
                other_breaklines: Vec::new(),
                geometry_text: None,
                refinement_regions: Vec::new(),
                structures: Vec::new(),
            }),
        }
    }
}

// --- Shared area tables (replace mode) ----------------------------------------------

/// The shared `Geometry/2D Flow Areas` tables of a source file, one entry per
/// `Attributes` row: the row itself, its `Cell Points` slice (seeds) and its
/// `Polygon Points` slice. Replace mode carries them into the copy.
#[derive(Debug, Clone, PartialEq)]
pub struct SharedTables {
    pub rows: Vec<AttributesRow>,
    pub seeds: Vec<Vec<Point>>,
    pub polygons: Vec<Vec<Point>>,
}

/// Read [`SharedTables`] from `source`.
pub fn read_shared_tables(source: &Path) -> Result<SharedTables, ExportError> {
    let f = Hdf::open(source)?;
    let table = f.compound(&join(BASE, "Attributes"))?;
    let cell_info: Vec<i32> = f.read(&join(BASE, "Cell Info"))?;
    let cell_points: Vec<f64> = f.read(&join(BASE, "Cell Points"))?;
    let poly_info: Vec<i32> = f.read(&join(BASE, "Polygon Info"))?;
    let poly_points: Vec<f64> = f.read(&join(BASE, "Polygon Points"))?;
    let mut rows = Vec::with_capacity(table.rows);
    let mut seeds = Vec::with_capacity(table.rows);
    let mut polygons = Vec::with_capacity(table.rows);
    let d = AreaSettings::default();
    for r in 0..table.rows {
        let name = table.str(r, "Name").unwrap_or_default().trim().to_string();
        let g = |k: &str, dflt: f32| table.num(r, k).map_or(dflt, |v| v as f32);
        let settings = AreaSettings {
            mann: g("Mann", d.mann),
            multiple_face_mann_n: g("Multiple Face Mann n", 0.0) != 0.0,
            composite_lc: g("Composite LC", 0.0) != 0.0,
            cell_vol_tol: g("Cell Vol Tol", d.cell_vol_tol),
            cell_min_area_fraction: g("Cell Min Area Fraction", d.cell_min_area_fraction),
            face_profile_tol: g("Face Profile Tol", d.face_profile_tol),
            face_area_tol: g("Face Area Tol", d.face_area_tol),
            face_conv_ratio: g("Face Conv Ratio", d.face_conv_ratio),
            laminar_depth: g("Laminar Depth", d.laminar_depth),
            min_face_length_ratio: g("Min Face Length Ratio", d.min_face_length_ratio),
            spacing_dx: g("Spacing dx", super::HEC_F32_NAN),
            spacing_dy: g("Spacing dy", super::HEC_F32_NAN),
            shift_dx: g("Shift dx", super::HEC_F32_NAN),
            shift_dy: g("Shift dy", super::HEC_F32_NAN),
        };
        rows.push(AttributesRow {
            locked: g("Locked", 0.0) != 0.0,
            cell_count: g("Cell Count", 0.0) as i32,
            name,
            settings,
        });
        let slice = |info: &[i32], cols: usize, pts: &[f64]| -> Result<Vec<Point>, ExportError> {
            let (s, n) = (info.get(r * cols).copied(), info.get(r * cols + 1).copied());
            let (s, n) = match (s, n) {
                (Some(s), Some(n)) if s >= 0 && n >= 0 => (s as usize, n as usize),
                _ => {
                    return Err(ExportError::Input(format!(
                        "source table row {r} malformed"
                    )));
                }
            };
            pts.get(2 * s..2 * (s + n))
                .map(|v| v.as_chunks::<2>().0.to_vec())
                .ok_or_else(|| ExportError::Input(format!("source table row {r} out of range")))
        };
        seeds.push(slice(&cell_info, 2, &cell_points)?);
        polygons.push(slice(&poly_info, 4, &poly_points)?);
    }
    Ok(SharedTables {
        rows,
        seeds,
        polygons,
    })
}

// --- Root attributes and feature tables ---------------------------------------------

/// One row of a geometry-HDF feature table: the `Attributes` row and its
/// `<kind> Info` / `<kind> Parts` / `<kind> Points` slices.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct FeatureRow {
    /// Row in the table.
    pub index: usize,
    /// String fields trimmed; numeric fields as numbers (non-finite as null).
    pub attributes: serde_json::Map<String, serde_json::Value>,
    pub points: Vec<Point>,
    /// `(start, count)` of each part relative to `points`; one part when the file has none.
    pub parts: Vec<[i64; 2]>,
}

/// The file's root `Projection` attribute (WKT; empty when absent).
pub fn read_projection(path: &Path) -> Result<String, ExportError> {
    Ok(Hdf::open(path)?
        .attr_str("/", "Projection")?
        .unwrap_or_default())
}

/// The file's root `Units System` attribute (empty when absent).
pub fn read_units_system(path: &Path) -> Result<String, ExportError> {
    Ok(Hdf::open(path)?
        .attr_str("/", "Units System")?
        .unwrap_or_default())
}

/// A two-dimensional `[n, width]` dataset, flattened. Anything else (another
/// rank, or a different tuple width, which would leave trailing values
/// unpaired) is an input error.
#[cfg(feature = "hdf5")]
fn read_tuples<T: Elem>(
    f: &Hdf,
    ds: &str,
    width: usize,
    what: &str,
) -> Result<Vec<T>, ExportError> {
    let a = f.numeric::<T>(ds)?;
    if a.shape.len() != 2
        || a.shape[1] != width
        || a.shape[0].checked_mul(width) != Some(a.values.len())
    {
        return Err(ExportError::Input(format!(
            "{what}: shape {:?}, expected [n, {width}]",
            a.shape
        )));
    }
    Ok(a.values)
}

/// A feature `Points` dataset as plan coordinates. HEC-RAS 6.6 can store a
/// refinement region's `Polygon Points` three wide, its `Column` attribute
/// naming the columns `X`, `Y`, `Z` (WC.g04: Z is NaN or 0; no 7.0.1 or
/// other 6.x file in the corpus has it). The mesher is planar, so Z is not
/// read. Any other width, or a third column not declared as `Z`, is refused.
#[cfg(feature = "hdf5")]
fn read_feature_points(f: &Hdf, ds: &str, what: &str) -> Result<Vec<Point>, ExportError> {
    let a = f.numeric::<f64>(ds)?;
    match a.shape.as_slice() {
        [n, 2] if n.checked_mul(2) == Some(a.values.len()) => Ok(points(a.values)),
        [n, 3] if n.checked_mul(3) == Some(a.values.len()) && columns_are_xyz(f, ds)? => Ok(a
            .values
            .as_chunks::<3>()
            .0
            .iter()
            .map(|&[x, y, _z]| [x, y])
            .collect()),
        shape => Err(ExportError::Input(format!(
            "{what}: shape {shape:?}, expected [n, 2] (or [n, 3] with a Column attribute X, Y, Z)"
        ))),
    }
}

/// True when the dataset's `Column` attribute is exactly `X`, `Y`, `Z`.
#[cfg(feature = "hdf5")]
fn columns_are_xyz(f: &Hdf, ds: &str) -> Result<bool, ExportError> {
    Ok(f.dataset_attributes(ds)?.iter().any(|a| {
        a.name == "Column"
            && matches!(&a.value, MetadataValue::Strings(v)
                if v.iter().map(|s| fixed(s)).eq(["X", "Y", "Z"]))
    }))
}

/// The readable rows and any omissions from one geometry HDF feature table.
#[derive(Debug, Default)]
pub struct FeatureReadReport {
    pub rows: Option<Vec<FeatureRow>>,
    pub skipped: Vec<SkippedFeature>,
}

/// Read a feature table without allowing any partial result.
pub fn read_features(
    path: &Path,
    group: &str,
    kind: &str,
) -> Result<Option<Vec<FeatureRow>>, ExportError> {
    let report = read_features_report(path, group, kind)?;
    if let Some(skip) = report.skipped.first() {
        let row = skip.row.map_or(String::new(), |row| format!(" row {row}"));
        return Err(ExportError::Input(format!(
            "{} {}/{dataset}{row}: {reason}",
            path.display(),
            skip.group,
            dataset = skip.dataset,
            reason = skip.reason,
        )));
    }
    Ok(report.rows)
}

#[cfg(not(feature = "hdf5"))]
pub fn read_features_report(
    _path: &Path,
    _group: &str,
    _kind: &str,
) -> Result<FeatureReadReport, ExportError> {
    Err(ExportError::Input(
        "strict HDF feature link inspection requires the hdf5 feature".into(),
    ))
}

#[cfg(feature = "hdf5")]
fn feature_group(file: &h5::File, path: &str) -> h5::Result<Option<h5::Group>> {
    let mut group = file.group("/")?;
    let mut prefix = String::new();
    for part in path.split('/').filter(|part| !part.is_empty()) {
        prefix = join(&prefix, part);
        match group.hard_link_exists(part) {
            Ok(false) => return Ok(None),
            Ok(true) => {}
            Err(e) => return Err(h5::H5Error(format!("{prefix}: {e}"))),
        }
        group = group
            .group(part)
            .map_err(|e| h5::H5Error(format!("{prefix}: {e}")))?;
    }
    Ok(Some(group))
}

#[cfg(feature = "hdf5")]
fn feature_dataset<T>(
    group: &h5::Group,
    name: &str,
    read: impl FnOnce() -> Result<T, ExportError>,
) -> Option<Result<T, ExportError>> {
    match group.hard_link_exists(name) {
        Ok(false) => None,
        Ok(true) => Some(read()),
        Err(e) => Some(Err(ExportError::Hdf5(e.to_string()))),
    }
}

/// Exact root File Version values observed in the geometry corpus, the
/// reference fixture provenance (6.2.0 and 6.3 Beta 2), the LWI expanded
/// corpus (6.3.1, 6.4.1, 6.5; see `docs/profiles.md`), and our writer.
#[cfg(feature = "hdf5")]
const QUALIFIED_SOURCE_FILE_VERSIONS: &[&str] = &[
    "HEC-RAS 6.2.0 March 2022",
    "HEC-RAS 6.3 Beta 2 Development",
    "HEC-RAS 6.3.1 September 2022",
    "HEC-RAS 6.4 June 2023",
    "HEC-RAS 6.4.1 June 2023",
    "HEC-RAS 6.5 February 2024",
    "HEC-RAS 6.6 September 2024",
    "HEC-RAS 6.7 Beta 5 Development",
    super::TARGET_FILE_VERSION,
    super::TARGET_FILE_VERSION_702,
];

#[cfg(feature = "hdf5")]
fn check_source_string(
    hdf: &Hdf,
    group: &str,
    name: &str,
    required: bool,
    expected: &str,
    valid: impl FnOnce(&str) -> bool,
) -> Result<(), ExportError> {
    let value = hdf.attr(group, name)?;
    match value {
        None if !required => Ok(()),
        Some(MetadataValue::Strings(values)) if values.len() == 1 && valid(&fixed(&values[0])) => {
            Ok(())
        }
        other => Err(hdf.err(
            &format!("{group} attribute {name}"),
            format!("expected {expected}, found {other:?}"),
        )),
    }
}

/// Validate the calendar and clock in a HEC/DSS timestamp.
#[cfg(feature = "hdf5")]
fn valid_data_date(value: &str) -> bool {
    if value.len() != 18 || !value.is_ascii() {
        return false;
    }
    let bytes = value.as_bytes();
    if bytes[9] != b' ' || bytes[12] != b':' || bytes[15] != b':' {
        return false;
    }
    let Some(month) = super::MONTHS
        .iter()
        .position(|month| month.eq_ignore_ascii_case(&value[2..5]))
    else {
        return false;
    };
    let parse = |start, end| {
        let part: &str = &value[start..end];
        part.bytes()
            .all(|byte| byte.is_ascii_digit())
            .then(|| part.parse::<u32>().ok())
            .flatten()
    };
    let (Some(day), Some(year), Some(hour), Some(minute), Some(second)) = (
        parse(0, 2),
        parse(5, 9),
        parse(10, 12),
        parse(13, 15),
        parse(16, 18),
    ) else {
        return false;
    };
    let leap = year.is_multiple_of(4) && (!year.is_multiple_of(100) || year.is_multiple_of(400));
    let days = [
        31,
        28 + u32::from(leap),
        31,
        30,
        31,
        30,
        31,
        31,
        30,
        31,
        30,
        31,
    ];
    year > 0 && (1..=days[month]).contains(&day) && hour < 24 && minute < 60 && second < 60
}

// Source geometry metadata policy (also in docs/profiles.md).
//
// | Source field | Use and validation |
// | --- | --- |
// | File Type, File Version, area Name, area Version | Layout and area selection. Known values and an unambiguous selected row. |
// | Units System | Meshing and output units. Exact HEC strings and agreement with the run. |
// | Mann, cell/face tolerances, laminar depth, spacing, shifts, flags | Area/table settings. Finite domain values, with HEC zero spacing and unset shift conventions. |
// | Cell Count | Stored real-cell count. Consistent with real and ghost face rows when available. |
// | Per-area cell sizes and Extents | Derived geometry metadata. Ordered sizes; bounds enclose stored area and in-area features. The writer recomputes them. |
// | Area Data Date | Stored date is read for diagnostics; the writer stamps a fresh DSS date. |
// | Projection | CRS syntax and semantics checked for qualification. The original text is copied without transforming coordinates. |
// | Geometry-level Extents and opaque replace-mode attributes | Preserved in replace mode. The mesher uses per-area data and does not interpret these attributes. |
#[cfg(feature = "hdf5")]
fn validate_area_metadata(
    hdf: &Hdf,
    table: &Table,
    row: usize,
    area: &str,
    area_group: &h5::Group,
) -> Result<(), ExportError> {
    let group = join(BASE, area);
    for key in [
        "Locked",
        "Multiple Face Mann n",
        "Composite LC",
        "Mann",
        "Cell Vol Tol",
        "Cell Min Area Fraction",
        "Face Profile Tol",
        "Face Area Tol",
        "Face Conv Ratio",
        "Laminar Depth",
        "Min Face Length Ratio",
        "Cell Count",
        "Spacing dx",
        "Spacing dy",
        "Shift dx",
        "Shift dy",
    ] {
        if table.column(key).is_none() {
            continue;
        }
        if !table.num(row, key).is_some_and(|value| match key {
            "Locked" | "Multiple Face Mann n" | "Composite LC" => matches!(value, 0.0 | 1.0),
            "Shift dx" | "Shift dy" => !value.is_infinite(), // NaN is HEC's unset shift.
            "Cell Min Area Fraction" | "Min Face Length Ratio" | "Face Conv Ratio" => {
                (0.0..=1.0).contains(&value)
            }
            "Cell Count" => (0.0..=f64::from(i32::MAX)).contains(&value) && value.fract() == 0.0,
            _ => value.is_finite() && value >= 0.0,
        }) {
            return Err(hdf.err(
                &group,
                format!("invalid 2D area Attributes value for {key}"),
            ));
        }
    }
    let mut sizes = Vec::new();
    for key in [
        "Cell Minimum Size",
        "Cell Average Size",
        "Cell Maximum Size",
    ] {
        if let Some(value) = hdf.attr_f64s(&group, key)? {
            let [size] = value.as_slice() else {
                return Err(hdf.err(&group, format!("invalid {key}: expected a scalar")));
            };
            if !size.is_finite() || *size < 0.0 {
                return Err(hdf.err(
                    &group,
                    format!("invalid {key}: expected a finite nonnegative value"),
                ));
            }
            sizes.push(*size);
        }
    }
    if sizes.windows(2).any(|pair| pair[0] > pair[1]) {
        return Err(hdf.err(
            &group,
            "Cell Minimum Size, Cell Average Size and Cell Maximum Size are out of order",
        ));
    }
    let area_table = |name: &str| {
        area_group
            .hard_link_exists(name)
            .map_err(|e| hdf.err(&group, e))
    };
    if let Some(count) = table.num(row, "Cell Count")
        && area_table("Cells Face and Orientation Info")?
    {
        let path = join(&group, "Cells Face and Orientation Info");
        let faces = read_tuples::<i32>(hdf, &path, 2, &path)?;
        // HEC stores real cells first and appends single-face ghost cells.
        let real = count as usize;
        let rows = faces.as_chunks::<2>().0;
        if real > rows.len()
            || rows[..real].iter().any(|entry| entry[1] < 3)
            || rows[real..].iter().any(|entry| entry[1] != 1)
        {
            return Err(hdf.err(&group, "Cell Count disagrees with real and ghost face rows"));
        }
    }
    if let Some(value) = hdf.attr_f64s(&group, "Extents")? {
        let [xmin, xmax, ymin, ymax] = value.as_slice() else {
            return Err(hdf.err(&group, "invalid Extents: expected four bounds"));
        };
        if !value.iter().all(|coord| coord.is_finite()) || xmin > xmax || ymin > ymax {
            return Err(hdf.err(&group, "invalid Extents: expected ordered finite bounds"));
        }
        // Source features are global and can legitimately cross an area boundary.
        // The clipped geometry is represented by the area's stored facepoints.
        const TOL: f64 = 1e-4;
        for dataset in [
            "Perimeter",
            "FacePoints Coordinate",
            "Faces Perimeter Values",
        ] {
            if area_table(dataset)? {
                let path = join(&group, dataset);
                let coords = hdf.numeric::<f64>(&path)?;
                if dataset == "Faces Perimeter Values" && coords.shape == [0, 0] {
                    continue; // HEC emits this for meshes without intermediate face points.
                }
                if !matches!(coords.shape.as_slice(), [n, 2] if n.checked_mul(2) == Some(coords.values.len()))
                {
                    return Err(hdf.err(&path, "expected [n, 2] coordinates"));
                }
                if coords.values.as_chunks::<2>().0.iter().any(|&[x, y]| {
                    !(xmin - TOL..=xmax + TOL).contains(&x)
                        || !(ymin - TOL..=ymax + TOL).contains(&y)
                }) {
                    return Err(
                        hdf.err(&group, format!("Extents exclude coordinates in {dataset}"))
                    );
                }
            }
        }
        let bound_area = (xmax - xmin) * (ymax - ymin);
        if bound_area > 0.0
            && sizes
                .last()
                .is_some_and(|&size| size > bound_area * (1.0 + TOL))
        {
            return Err(hdf.err(&group, "Cell Maximum Size (or the largest available size) exceeds the area enclosed by Extents"));
        }
    }
    check_source_string(hdf, &group, "Version", false, "area version 1.0", |v| {
        v == "1.0"
    })?;
    check_source_string(
        hdf,
        &group,
        "Data Date",
        false,
        "DSS date and time",
        valid_data_date,
    )
}

/// Validate the source geometry envelope and the selected 2D area roster.
#[cfg(feature = "hdf5")]
pub(crate) fn validate_source_geometry(path: &Path, areas: &[&str]) -> Result<(), ExportError> {
    let f = Hdf::open(path)?;
    let links = h5::File::open(path, false).map_err(|e| f.err("/Geometry", e))?;
    let group = |name: &str| {
        feature_group(&links, name)
            .map_err(|e| f.err(name, e))?
            .ok_or_else(|| f.err(name, "missing required group"))
    };
    group("/Geometry")?;
    let flow_areas = group(BASE)?;
    check_source_string(
        &f,
        "/",
        "File Type",
        true,
        "a HEC-RAS geometry file type",
        |v| matches!(v, super::FILE_TYPE | "HEC-RAS Geometry"),
    )?;
    let version = f.attr("/", "File Version")?;
    if !matches!(&version, Some(MetadataValue::Strings(values))
        if values.len() == 1 && QUALIFIED_SOURCE_FILE_VERSIONS.contains(&fixed(&values[0]).as_str()))
    {
        return Err(f.err(
            "/ attribute File Version",
            format!(
                "the exact profile does not support {version:?}. Supported File Version values: {}",
                QUALIFIED_SOURCE_FILE_VERSIONS.join(", "),
            ),
        ));
    }
    check_source_string(
        &f,
        "/",
        "Units System",
        true,
        "US Customary or SI Units",
        |v| crate::pipeline::Units::from_hdf_name(v).is_some(),
    )?;
    check_source_string(
        &f,
        "/",
        "Projection",
        false,
        "a WKT coordinate system",
        crate::pipeline::projection::is_valid_source_wkt,
    )?;
    if !flow_areas
        .hard_link_exists("Attributes")
        .map_err(|e| f.err(BASE, e))?
    {
        return Err(f.err(BASE, "missing 2D flow area Attributes"));
    }
    let table = f.compound(&join(BASE, "Attributes"))?;
    if table.rows == 0 {
        return Err(f.err(BASE, "no 2D flow area rows"));
    }
    for name in areas {
        let mut matching = (0..table.rows).filter(|&row| {
            table
                .str(row, "Name")
                .is_some_and(|stored| stored.trim() == *name)
        });
        let (Some(row), None) = (matching.next(), matching.next()) else {
            return Err(f.err(
                BASE,
                format!("expected exactly one 2D flow area row for {name:?}"),
            ));
        };
        let area_group = group(&join(BASE, name))?;
        validate_area_metadata(&f, &table, row, name, &area_group)?;
    }
    Ok(())
}

#[cfg(feature = "hdf5")]
pub(crate) fn source_projection_warning(path: &Path) -> Result<Option<String>, ExportError> {
    let f = Hdf::open(path)?;
    let declared_units = f
        .attr_str("/", "Units System")?
        .and_then(|s| crate::pipeline::Units::from_hdf_name(&s));
    let projection = f.attr_str("/", "Projection")?;
    Ok(declared_units
        .zip(projection)
        .and_then(|(units, wkt)| crate::pipeline::projection::unit_warning(&wkt, units)))
}

/// Validate that nonempty indexed ranges partition the corresponding array.
#[cfg(feature = "hdf5")]
fn check_feature_coverage(
    ranges: impl Iterator<Item = (i32, i32)>,
    len: usize,
) -> Result<(), String> {
    let mut spans = Vec::new();
    for (start, count) in ranges {
        if count == 0 {
            continue;
        }
        let (Ok(start), Ok(count)) = (usize::try_from(start), usize::try_from(count)) else {
            return Err("negative feature offset or count".to_string());
        };
        let end = start.saturating_add(count);
        if end > len {
            return Err(format!(
                "feature range [{start}, {end}) exceeds array length {len}"
            ));
        }
        spans.push((start, end));
    }
    spans.sort_unstable();
    let mut end = 0;
    for (start, next) in spans {
        if start != end {
            return Err(format!(
                "feature ranges have a gap or overlap at index {end} (next start {start})"
            ));
        }
        end = next;
    }
    if end != len {
        return Err(format!("orphaned entries in range [{end}, {len})"));
    }
    Ok(())
}

/// Read every usable row and record incomplete datasets or malformed rows.
/// A group with no feature-table datasets is absent. The Structures group
/// can hold unrelated data without containing a Centerline table.
#[cfg(feature = "hdf5")]
pub fn read_features_report(
    path: &Path,
    group: &str,
    kind: &str,
) -> Result<FeatureReadReport, ExportError> {
    let f = Hdf::open(path)?;
    let mut report = FeatureReadReport::default();
    let issue = |dataset: &str, row, name, reason| SkippedFeature {
        group: group.to_string(),
        dataset: dataset.to_string(),
        row,
        name,
        reason,
    };
    let links = h5::File::open(path, false).map_err(|e| f.err(group, e))?;
    let feature_group = match feature_group(&links, group) {
        Ok(None) => return Ok(report),
        Ok(Some(group)) => group,
        Err(e) => {
            report.skipped.push(issue(group, None, None, e.to_string()));
            return Ok(report);
        }
    };
    let info_name = format!("{kind} Info");
    let parts_name = format!("{kind} Parts");
    let points_name = format!("{kind} Points");
    let at = |name: &str| format!("{} {group}/{name}", path.display());
    let attrs = feature_dataset(&feature_group, "Attributes", || {
        f.compound(&join(group, "Attributes"))
    });
    let info = feature_dataset(&feature_group, &info_name, || {
        read_tuples::<i32>(&f, &join(group, &info_name), 4, &at(&info_name))
    });
    let pts = feature_dataset(&feature_group, &points_name, || {
        read_feature_points(&f, &join(group, &points_name), &at(&points_name))
    });
    let parts = feature_dataset(&feature_group, &parts_name, || {
        read_tuples::<i32>(&f, &join(group, &parts_name), 2, &at(&parts_name)).map(pairs)
    });
    if attrs.is_none() && info.is_none() && pts.is_none() && parts.is_none() {
        return Ok(report);
    }

    // A present table must carry all mandatory datasets, even with zero rows.
    let empty = attrs
        .as_ref()
        .is_some_and(|a| matches!(a, Ok(t) if t.rows == 0))
        && info
            .as_ref()
            .is_some_and(|v| matches!(v, Ok(v) if v.is_empty()))
        && pts
            .as_ref()
            .is_some_and(|v| matches!(v, Ok(v) if v.is_empty()))
        && parts
            .as_ref()
            .is_none_or(|v| matches!(v, Ok(v) if v.is_empty()));
    if empty {
        report.rows = Some(Vec::new());
        return Ok(report);
    }

    let (attrs, missing_attrs) = checked_feature_dataset(attrs);
    let (info, missing_info) = checked_feature_dataset(info);
    let (pts, missing_pts) = checked_feature_dataset(pts);
    let (parts, broken_parts) = match parts {
        None => (Some(Vec::new()), None),
        Some(result) => checked_feature_dataset(Some(result)),
    };
    let feature_name = |table: &Table, row: usize| {
        ["Name", "Connection", "Node Name"]
            .into_iter()
            .find_map(|key| table.str(row, key).filter(|s| !s.trim().is_empty()))
    };
    for (dataset, omission) in [
        ("Attributes", missing_attrs),
        (&info_name, missing_info),
        (&points_name, missing_pts),
        (&parts_name, broken_parts.clone()),
    ] {
        if let Some(reason) = omission {
            // Info and Points affect the entire table. A bad Parts dataset
            // affects only rows referencing it, so those are reported below.
            if dataset == parts_name && attrs.is_some() && info.is_some() && pts.is_some() {
                continue;
            }
            if let Some(table) = attrs.as_ref().filter(|t| t.rows > 0) {
                for row in 0..table.rows {
                    report.skipped.push(issue(
                        dataset,
                        Some(row),
                        feature_name(table, row),
                        reason.clone(),
                    ));
                }
            } else {
                report.skipped.push(issue(dataset, None, None, reason));
            }
        }
    }
    let (Some(attrs), Some(info), Some(pts)) = (attrs, info, pts) else {
        return Ok(report);
    };

    let mut rows = Vec::with_capacity(attrs.rows);
    for k in 0..attrs.rows {
        let parse = || -> Result<FeatureRow, (&str, String)> {
            let bad = |dataset| (dataset, "slice out of range".to_string());
            let row = info
                .get(4 * k..4 * k + 4)
                .ok_or_else(|| (info_name.as_str(), "missing geometry info row".to_string()))?;
            let (p0, pn, q0, qn) = (row[0], row[1], row[2], row[3]);
            if pn < 0 || qn < 0 || (pn > 0 && p0 < 0) || (qn > 0 && q0 < 0) {
                return Err((info_name.as_str(), "negative offset or count".to_string()));
            }
            let (p0, pn, q0, qn) = (p0 as usize, pn as usize, q0 as usize, qn as usize);
            let line = if pn == 0 {
                &[]
            } else {
                pts.get(p0..p0 + pn)
                    .ok_or_else(|| bad(points_name.as_str()))?
            };
            let row_parts = match &parts {
                _ if qn == 0 => &[],
                Some(parts) => parts
                    .get(q0..q0 + qn)
                    .ok_or_else(|| (parts_name.as_str(), "parts out of range".to_string()))?,
                None => {
                    return Err((
                        parts_name.as_str(),
                        broken_parts
                            .as_ref()
                            .expect("no Parts array implies a dataset error")
                            .clone(),
                    ));
                }
            };
            if !row_parts.is_empty() {
                check_feature_coverage(
                    row_parts.iter().map(|&[start, count]| (start, count)),
                    line.len(),
                )
                .map_err(|reason| (parts_name.as_str(), reason))?;
            }
            let mut ranges = Vec::with_capacity(row_parts.len());
            for &[s, c] in row_parts {
                if s < 0 || c < 0 || (s as usize) + (c as usize) > line.len() {
                    return Err((
                        parts_name.as_str(),
                        "part coordinates out of range".to_string(),
                    ));
                }
                ranges.push([s as i64, c as i64]);
            }
            if ranges.is_empty() {
                ranges.push([0, line.len() as i64]);
            }
            if line.iter().any(|p| !p[0].is_finite() || !p[1].is_finite()) {
                return Err((points_name.as_str(), "non-finite coordinate".to_string()));
            }
            // HEC legitimately stores geometry-less structure rows, and
            // HEC-RAS 7.0.1 writes a text breakline with no vertices
            // (`BreakLine Polyline= 0`) as a zero-count row. HEC keeps
            // single-point breaklines, including single-point parts, and
            // uses them when numbering line crossings.
            let required = match kind {
                "Polygon" => 3,
                "Polyline" if line.len() == 1 => 1,
                _ => 2,
            };
            if (kind == "Polygon" || !line.is_empty()) && !distinct_vertices(line, required) {
                return Err((
                    points_name.as_str(),
                    format!("fewer than {required} distinct feature vertices"),
                ));
            }

            let name_key = if kind == "Centerline" { "Type" } else { "Name" };
            if attrs.str(k, name_key).is_none_or(|name| name.is_empty()) {
                return Err(("Attributes", format!("missing or invalid {name_key:?}")));
            }
            let numeric_keys: &[&str] = if kind == "Polygon" {
                &[
                    "Spacing dx",
                    "Spacing dy",
                    "Perimeter Spacing",
                    "Near Spacing Repeats",
                    "Far Spacing",
                    "Protection Radius",
                ]
            } else {
                &[
                    "Cell Spacing Near",
                    "Cell Spacing Far",
                    "Near Repeats",
                    "Protection Radius",
                ]
            };
            for key in numeric_keys {
                // NaN is an observed HEC sentinel for a missing setting.
                if attrs
                    .column(key)
                    .is_some_and(|col| !matches!(col, Column::Num(_)))
                {
                    return Err(("Attributes", format!("invalid numeric field {key:?}")));
                }
            }
            let mut map = serde_json::Map::new();
            for (name, col) in &attrs.fields {
                let v = match col {
                    Column::Str(v) => v[k].trim().to_string().into(),
                    Column::Num(v) => serde_json::Number::from_f64(v[k])
                        .map_or(serde_json::Value::Null, serde_json::Value::Number),
                    Column::Other => serde_json::Value::Null,
                };
                map.insert(name.clone(), v);
            }
            Ok(FeatureRow {
                index: k,
                attributes: map,
                points: line.to_vec(),
                parts: ranges,
            })
        };
        match parse() {
            Ok(row) => rows.push(row),
            Err((dataset, reason)) => {
                report
                    .skipped
                    .push(issue(dataset, Some(k), feature_name(&attrs, k), reason))
            }
        }
    }
    if let Some(reason) = broken_parts
        && !report.skipped.iter().any(|s| s.dataset == parts_name)
    {
        report.skipped.push(issue(&parts_name, None, None, reason));
    }
    for row in attrs.rows..info.len() / 4 {
        report.skipped.push(issue(
            "Attributes",
            Some(row),
            None,
            "missing attribute row for geometry info row".to_string(),
        ));
    }
    for (dataset, offset, len) in [
        (&points_name, 0, Some(pts.len())),
        (&parts_name, 2, parts.as_ref().map(Vec::len)),
    ] {
        if !report.skipped.iter().any(|skip| skip.dataset == *dataset)
            && let Some(len) = len
            && let Err(reason) = check_feature_coverage(
                info.as_chunks::<4>()
                    .0
                    .iter()
                    .map(|row| (row[offset], row[offset + 1])),
                len,
            )
        {
            report.skipped.push(issue(dataset, None, None, reason));
        }
    }
    report.rows = Some(rows);
    Ok(report)
}

/// A feature only needs the first two or three distinct vertices checked.
#[cfg(feature = "hdf5")]
fn distinct_vertices(line: &[Point], required: usize) -> bool {
    let Some(first) = line.first() else {
        return false;
    };
    if required == 1 {
        return true;
    }
    let Some(second) = line.iter().skip(1).find(|point| *point != first) else {
        return false;
    };
    required == 2 || line.iter().any(|point| point != first && point != second)
}

#[cfg(feature = "hdf5")]
fn checked_feature_dataset<T>(read: Option<Result<T, ExportError>>) -> (Option<T>, Option<String>) {
    match read {
        Some(Ok(data)) => (Some(data), None),
        Some(Err(e)) => (None, Some(e.to_string())),
        None => (None, Some("missing dataset".to_string())),
    }
}

#[cfg(all(test, feature = "hdf5"))]
mod tests {
    use super::*;
    use crate::export::h5::{File, Location, Member, Num, compound_type};
    use std::path::PathBuf;

    const GROUP: &str = "Geometry/2D Flow Area Break Lines";

    /// A one-row breakline table with the given `Polyline` datasets.
    fn table(
        name: &str,
        info: &[i32],
        points: (&[f64], [usize; 2]),
        parts: Option<&[i32]>,
    ) -> PathBuf {
        let p = std::env::temp_dir().join(format!("fm-reader-{name}-{}.hdf", std::process::id()));
        let _ = std::fs::remove_file(&p);
        let f = File::create_new(&p).unwrap();
        f.require_group("Geometry").unwrap();
        let g = f.require_group(GROUP).unwrap();
        let t = compound_type(&[("Name", Member::Str(16)), ("X", Member::Num(Num::F32))]).unwrap();
        let mut row = vec![0u8; 20];
        row[..2].copy_from_slice(b"bl");
        g.write_compound("Attributes", &t, 1, &row).unwrap();
        g.write_numeric("Polyline Info", info, &[info.len() / 4, 4], 1)
            .unwrap();
        g.write_numeric("Polyline Points", points.0, &points.1, 1)
            .unwrap();
        if let Some(q) = parts {
            g.write_numeric("Polyline Parts", q, &[q.len() / 2, 2], 1)
                .unwrap();
        }
        drop(g);
        drop(f);
        p
    }

    #[test]
    fn feature_rows_read_and_reject_bad_shapes() {
        let pts = [0.0, 0.0, 1.0, 0.0, 2.0, 1.0];
        let ok = table("ok", &[0, 3, 0, 1], (&pts, [3, 2]), Some(&[0, 3]));
        let rows = read_features(&ok, GROUP, "Polyline").unwrap().unwrap();
        assert_eq!(rows.len(), 1);
        assert_eq!(rows[0].points.len(), 3);
        assert_eq!(rows[0].parts, vec![[0, 3]]);
        assert_eq!(rows[0].attributes["Name"], "bl");
        assert_eq!(rows[0].attributes["X"], 0.0);
        // Without a Parts dataset the row is one part.
        let np = table("noparts", &[0, 3, 0, 0], (&pts, [3, 2]), None);
        assert_eq!(
            read_features(&np, GROUP, "Polyline").unwrap().unwrap()[0].parts,
            vec![[0, 3]]
        );
        // A table that is not there reads as absent.
        assert_eq!(
            read_features(&np, "Geometry/Structures", "Centerline").unwrap(),
            None
        );
        // Points stored three wide would leave values unpaired: refused.
        let wide = table("wide", &[0, 2, 0, 0], (&pts, [2, 3]), None);
        let e = read_features(&wide, GROUP, "Polyline").unwrap_err();
        assert!(e.to_string().contains("expected [n, 2]"), "{e}");
        // A corrupt part count is refused before anything is sized by it.
        let huge = table("huge", &[0, 3, 0, i32::MAX], (&pts, [3, 2]), Some(&[0, 3]));
        let e = read_features(&huge, GROUP, "Polyline").unwrap_err();
        assert!(e.to_string().contains("parts out of range"), "{e}");
        for p in [ok, np, wide, huge] {
            let _ = std::fs::remove_file(p);
        }
    }

    /// HEC-RAS 6.6 (LWI WC.g04) stores refinement-region `Polygon Points`
    /// three wide with `Column` = X, Y, Z: read as X, Y. Without that
    /// declaration a third column is refused.
    #[test]
    fn polygon_points_with_a_declared_z_column_read_as_plan_coordinates() {
        const REGIONS: &str = "Geometry/2D Flow Area Refinement Regions";
        let xyz = [
            0.0,
            0.0,
            f64::NAN,
            10.0,
            0.0,
            0.0,
            10.0,
            10.0,
            f64::NAN,
            0.0,
            10.0,
            f64::NAN,
        ];
        let write = |tag: &str, columns: Option<&[&str]>| {
            let p = std::env::temp_dir()
                .join(format!("fm-reader-xyz-{tag}-{}.hdf", std::process::id()));
            let _ = std::fs::remove_file(&p);
            let f = File::create_new(&p).unwrap();
            f.require_group("Geometry").unwrap();
            let g = f.require_group(REGIONS).unwrap();
            let t = compound_type(&[
                ("Name", Member::Str(8)),
                ("Spacing dx", Member::Num(Num::F32)),
            ])
            .unwrap();
            let mut row = vec![0u8; 12];
            row[..2].copy_from_slice(b"rr");
            row[8..].copy_from_slice(&25f32.to_le_bytes());
            g.write_compound("Attributes", &t, 1, &row).unwrap();
            g.write_numeric("Polygon Info", &[0i32, 4, 0, 1], &[1, 4], 1)
                .unwrap();
            g.write_numeric("Polygon Parts", &[0i32, 4], &[1, 2], 1)
                .unwrap();
            let ds = g.write_numeric("Polygon Points", &xyz, &[4, 3], 1).unwrap();
            if let Some(c) = columns {
                ds.attr_str_array("Column", c).unwrap();
                ds.attr_str("Row", "Points").unwrap();
            }
            drop(ds);
            drop(g);
            drop(f);
            p
        };
        let ok = write("ok", Some(&["X", "Y", "Z"]));
        let rows = read_features(&ok, REGIONS, "Polygon").unwrap().unwrap();
        assert_eq!(
            rows[0].points,
            vec![[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]]
        );
        assert_eq!(rows[0].parts, vec![[0, 4]]);
        assert_eq!(rows[0].attributes["Spacing dx"], 25.0);
        for (tag, columns) in [("none", None), ("xym", Some(&["X", "Y", "M"][..]))] {
            let bad = write(tag, columns);
            let e = read_features(&bad, REGIONS, "Polygon").unwrap_err();
            assert!(e.to_string().contains("expected [n, 2]"), "{tag}: {e}");
            let _ = std::fs::remove_file(bad);
        }
        let _ = std::fs::remove_file(ok);
    }

    /// The source layouts fast-mesh reads are the same in the HEC-RAS 6.3.1,
    /// 6.4.1 and 6.5 files of the LWI corpus (see `docs/profiles.md`): those
    /// File Version strings qualify; others are still refused.
    #[test]
    fn lwi_6x_file_versions_qualify_as_exact_sources() {
        use crate::export::writer::{StandaloneOptions, write_standalone};
        use crate::export::{AreaExport, AreaSettings};
        use crate::topology::MeshTopology;
        let fps = vec![[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]];
        let mesh = MeshTopology::from_cells(fps.clone(), vec![vec![0, 1, 2, 3]], vec![[5.0, 5.0]])
            .unwrap();
        let area = AreaExport {
            name: "V".into(),
            mesh,
            perimeter: fps,
            seeds: None,
            settings: AreaSettings {
                spacing_dx: 10.0,
                spacing_dy: 10.0,
                ..AreaSettings::default()
            },
            effective_min_face_length_ratio: None,
            locked: true,
            data_date: "23Nov2026 00:00:00".into(),
            layout: None,
        };
        let p = std::env::temp_dir().join(format!("fm-reader-ver-{}.hdf", std::process::id()));
        let _ = std::fs::remove_file(&p);
        write_standalone(
            &p,
            std::slice::from_ref(&area),
            &StandaloneOptions::default(),
        )
        .unwrap();
        let set = |v: &str| {
            let f = File::open(&p, true).unwrap();
            f.attr_str("File Version", v).unwrap();
        };
        for v in [
            "HEC-RAS 6.3.1 September 2022",
            "HEC-RAS 6.4.1 June 2023",
            "HEC-RAS 6.5 February 2024",
        ] {
            set(v);
            validate_source_geometry(&p, &["V"]).unwrap_or_else(|e| panic!("{v}: {e}"));
        }
        set("HEC-RAS 6.5.1 Development");
        let e = validate_source_geometry(&p, &["V"]).unwrap_err();
        assert!(e.to_string().contains("does not support"), "{e}");
        let _ = std::fs::remove_file(p);
    }

    #[test]
    fn feature_reports_name_skipped_rows_and_salvage_the_valid_rows() {
        let p = std::env::temp_dir().join(format!("fm-reader-partial-{}.hdf", std::process::id()));
        let _ = std::fs::remove_file(&p);
        let pts = [0.0_f64, 0.0, 1.0, 1.0];
        let write = |info: Option<&[i32]>, bad_parts: bool| {
            let f = File::create_new(&p).unwrap();
            f.require_group("Geometry").unwrap();
            let g = f.require_group(GROUP).unwrap();
            let t = compound_type(&[("Name", Member::Str(8))]).unwrap();
            g.write_compound("Attributes", &t, 2, b"good\0\0\0\0missing\0")
                .unwrap();
            g.write_numeric("Polyline Points", &pts, &[2, 2], 1)
                .unwrap();
            if let Some(info) = info {
                g.write_numeric("Polyline Info", info, &[1, 4], 1).unwrap();
            }
            if bad_parts {
                g.write_numeric("Polyline Parts", &[0_i32, 1, 2], &[1, 3], 1)
                    .unwrap();
            }
        };

        write(None, false);
        let report = read_features_report(&p, GROUP, "Polyline").unwrap();
        assert!(report.rows.unwrap_or_default().is_empty());
        assert_eq!(report.skipped.len(), 2);
        let skipped = &report.skipped[1];
        assert_eq!(skipped.dataset, "Polyline Info");
        assert_eq!(skipped.row, Some(1));
        assert_eq!(skipped.name.as_deref(), Some("missing"));
        assert!(read_features(&p, GROUP, "Polyline").is_err());
        std::fs::remove_file(&p).unwrap();

        // Only the second Info row is missing. The first never references
        // Parts, so it can still be used even when Parts itself is malformed.
        write(Some(&[0, 2, 0, 0]), true);
        let report = read_features_report(&p, GROUP, "Polyline").unwrap();
        assert_eq!(report.rows.unwrap().len(), 1);
        assert_eq!(report.skipped.len(), 2);
        assert_eq!(report.skipped[0].row, Some(1));
        assert_eq!(report.skipped[0].dataset, "Polyline Info");
        assert_eq!(report.skipped[1].row, None);
        assert_eq!(report.skipped[1].dataset, "Polyline Parts");
        std::fs::remove_file(&p).unwrap();
    }

    /// HEC-RAS 7.0.1 writes a text breakline with no vertices (`BreakLine
    /// Polyline= 0`) as a zero-count `Polyline Info` row with a `[0, 0]` part
    /// (DMF4's Road 162-164). The row is read, not skipped; an empty polygon is not.
    #[test]
    fn zero_vertex_breakline_rows_are_read() {
        let p = std::env::temp_dir().join(format!("fm-reader-empty-{}.hdf", std::process::id()));
        let _ = std::fs::remove_file(&p);
        {
            let f = File::create_new(&p).unwrap();
            f.require_group("Geometry").unwrap();
            let g = f.require_group(GROUP).unwrap();
            let t = compound_type(&[("Name", Member::Str(8))]).unwrap();
            g.write_compound(
                "Attributes",
                &t,
                3,
                b"a\0\0\0\0\0\0\0empty\0\0\0b\0\0\0\0\0\0\0",
            )
            .unwrap();
            g.write_numeric(
                "Polyline Info",
                &[0_i32, 2, 0, 1, 2, 0, 1, 1, 2, 2, 2, 1],
                &[3, 4],
                1,
            )
            .unwrap();
            g.write_numeric("Polyline Parts", &[0_i32, 2, 0, 0, 0, 2], &[3, 2], 1)
                .unwrap();
            g.write_numeric(
                "Polyline Points",
                &[0.0_f64, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 1.0],
                &[4, 2],
                1,
            )
            .unwrap();
        }
        let report = read_features_report(&p, GROUP, "Polyline").unwrap();
        assert!(report.skipped.is_empty(), "{:?}", report.skipped);
        let rows = report.rows.unwrap();
        assert_eq!(rows.len(), 3);
        assert_eq!(rows[1].attributes["Name"], "empty");
        assert!(rows[1].points.is_empty());
        assert_eq!(rows[2].points, vec![[0.0, 1.0], [1.0, 1.0]]);
        // The same rows as polygons: the empty one is refused.
        let report = read_features_report(&p, GROUP, "Polygon").unwrap();
        assert!(report.skipped.iter().any(|s| s.row == Some(1)));
        let _ = std::fs::remove_file(p);
    }

    #[test]
    fn narrowing_reads_are_refused() {
        let p = std::env::temp_dir().join(format!("fm-reader-narrow-{}.hdf", std::process::id()));
        let _ = std::fs::remove_file(&p);
        {
            let f = File::create_new(&p).unwrap();
            let g = f.require_group("G").unwrap();
            g.write_numeric("D", &[1.5f64, 2.5], &[2], 1).unwrap();
            g.write_numeric("S", &[1.5f32, 2.5], &[2], 1).unwrap();
        }
        let f = Hdf::open(&p).unwrap();
        assert_eq!(f.read::<f64>("G/S").unwrap(), vec![1.5, 2.5]);
        let e = f.read::<f32>("G/D").err().unwrap();
        assert!(e.to_string().contains("does not widen to f32"), "{e}");
        assert!(f.read::<i32>("G/S").is_err());
        assert!(f.exists("G/D").unwrap());
        assert!(!f.exists("G/X").unwrap());
        assert!(!f.exists("H/D").unwrap());
        drop(f);
        let _ = std::fs::remove_file(p);
    }

    #[test]
    fn parallel_read_area_for_check_and_verify_match_read_area() {
        use crate::export::writer::{StandaloneOptions, write_standalone};
        use crate::export::{AreaExport, AreaSettings};
        use crate::table_layout;
        use crate::topology::MeshTopology;
        let k = 20u32;
        let mut fps = Vec::new();
        for j in 0..=k {
            for i in 0..=k {
                fps.push([i as f64 * 10.0, j as f64 * 10.0]);
            }
        }
        let mut cells = Vec::new();
        let mut centers = Vec::new();
        for j in 0..k {
            for i in 0..k {
                let p = j * (k + 1) + i;
                cells.push(vec![p, p + 1, p + k + 2, p + k + 1]);
                centers.push([i as f64 * 10.0 + 5.0, j as f64 * 10.0 + 5.0]);
            }
        }
        let mesh = MeshTopology::from_cells(fps, cells, centers).unwrap();
        let tables = table_layout::derive(&mesh).unwrap();
        let per = vec![
            [0.0, 0.0],
            [k as f64 * 10.0, 0.0],
            [k as f64 * 10.0, k as f64 * 10.0],
            [0.0, k as f64 * 10.0],
        ];
        let area = AreaExport {
            name: "CheckArea".into(),
            mesh,
            perimeter: per,
            seeds: None,
            settings: AreaSettings::default(),
            effective_min_face_length_ratio: None,
            locked: true,
            data_date: "23Nov2026 00:00:00".into(),
            layout: None,
        };
        let p = std::env::temp_dir().join(format!("fm-reader-par-{}.hdf", std::process::id()));
        let _ = std::fs::remove_file(&p);
        write_standalone(
            &p,
            std::slice::from_ref(&area),
            &StandaloneOptions::default(),
        )
        .unwrap();
        let full1 = crate::par::with_threads(1, || read_area(&p, "CheckArea").unwrap());
        let full4 = crate::par::with_threads(4, || read_area(&p, "CheckArea").unwrap());
        assert_eq!(full1.facepoints_coordinate, full4.facepoints_coordinate);
        assert_eq!(full1.tables, full4.tables);
        let chk = crate::par::with_threads(4, || read_area_for_check(&p, "CheckArea").unwrap());
        assert_eq!(chk.file_version, full1.file_version);
        assert_eq!(chk.cell_count, full1.cell_count);
        assert_eq!(chk.locked, full1.locked);
        assert_eq!(
            format!("{:?}", chk.attributes),
            format!("{:?}", full1.attributes)
        );
        assert_eq!(chk.perimeter, full1.perimeter);
        let rb = crate::par::with_threads(4, || verify_area_against(&p, &area, &tables).unwrap());
        assert_eq!(rb.cell_count, area.mesh.n_real_cells());
        assert_eq!(rb.locked, area.locked);
        // Mismatch check reports exact field name.
        let mut wrong = area.clone();
        wrong.locked = false;
        let err = verify_area_against(&p, &wrong, &tables).unwrap_err();
        assert!(err.to_string().contains("Attributes Locked"), "{err}");
        let _ = std::fs::remove_file(&p);
    }
}
