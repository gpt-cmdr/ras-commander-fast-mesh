//! HEC-RAS 7.x geometry HDF writer (feature `hdf5`).
//!
//! Two modes, both staged: data is written to a temporary sibling of the
//! destination, read back and verified, then renamed into place. Source files
//! are opened read-only (or only copied) and never modified.
//!
//! - [`write_standalone`]: a new file holding only the 2D flow area mesh groups.
//! - [`replace_area_in_copy`]: a copy of an existing geometry `.g##.hdf` with one
//!   area's mesh replaced; every other group is copied unchanged.

use super::h5::{self, File, Location, Member, Num};
use super::reader;
use super::{
    ATTRIBUTE_FIELDS, AreaExport, AreaGroupStats, AttrField, AttributesRow, BASE, ExportError,
    FILE_TYPE, TARGET_FILE_VERSION, WRITER_ATTR, WRITER_ID, area_stats, cells_width, chunk_rows,
    mesh_datasets,
};
use crate::geom::Point;
use crate::table_layout::{self, LayoutTables};
use std::path::{Path, PathBuf};

impl From<h5::H5Error> for ExportError {
    fn from(e: h5::H5Error) -> Self {
        ExportError::Hdf5(e.0)
    }
}

#[derive(Debug, Clone, Default)]
pub struct StandaloneOptions {
    pub si_units: bool,
    /// WKT written to the root `Projection` attribute when given.
    pub projection: Option<String>,
    /// Replace an existing destination (otherwise it is an error).
    pub overwrite: bool,
    /// Optional root `File Version` override (defaults to [`TARGET_FILE_VERSION`]).
    pub file_version: Option<String>,
}

/// What was written, for reports.
#[derive(Debug, Clone)]
pub struct WriteReport {
    pub path: PathBuf,
    pub areas: Vec<AreaSummary>,
    pub hdf5_version: (u32, u32, u32),
}

#[derive(Debug, Clone)]
pub struct AreaSummary {
    pub name: String,
    pub real_cells: usize,
    pub ghost_cells: usize,
    pub faces: usize,
    pub facepoints: usize,
    pub locked: bool,
    pub stats: AreaGroupStats,
    /// The writer's own read-back of the area from the file it published (the
    /// file renamed to `dest`), for callers that would read the same values again.
    pub read_back: Option<ReadBack>,
}

/// The values `verify_area` read back from the written file.
#[derive(Debug, Clone, PartialEq)]
pub struct ReadBack {
    pub name: String,
    pub cell_count: usize,
    pub locked: bool,
    pub file_version: String,
    pub units_system: String,
}

enum TablesRef<'a> {
    Borrowed(&'a LayoutTables),
    Owned(Box<LayoutTables>),
}

impl TablesRef<'_> {
    fn as_ref(&self) -> &LayoutTables {
        match self {
            TablesRef::Borrowed(t) => t,
            TablesRef::Owned(t) => t,
        }
    }
}

struct Prepared<'a> {
    area: &'a AreaExport,
    tables: TablesRef<'a>,
    stats: AreaGroupStats,
}

fn prepare_with<'a>(
    area: &'a AreaExport,
    precomputed: Option<&'a LayoutTables>,
) -> Result<Prepared<'a>, ExportError> {
    area.validate()?;
    let tables = match precomputed {
        Some(t) => TablesRef::Borrowed(t),
        None => TablesRef::Owned(Box::new(
            table_layout::derive_with(&area.mesh, area.layout.as_ref())
                .map_err(|e| ExportError::Topology(e.to_string()))?,
        )),
    };
    let stats = area_stats(&area.mesh, tables.as_ref(), &area.perimeter);
    Ok(Prepared {
        area,
        tables,
        stats,
    })
}

fn summary(p: &Prepared, read_back: Option<ReadBack>) -> AreaSummary {
    AreaSummary {
        name: p.area.name.clone(),
        real_cells: p.area.mesh.n_real_cells(),
        ghost_cells: p.area.mesh.n_ghost_cells(),
        faces: p.area.mesh.faces.len(),
        facepoints: p.area.mesh.facepoints.len(),
        locked: p.area.locked,
        stats: p.stats.clone(),
        read_back,
    }
}

enum SliceValues<'a> {
    I32(&'a [i32]),
    F32(&'a [f32]),
    F64(&'a [f64]),
}

fn write_area_group(file: &File, p: &Prepared) -> Result<(), ExportError> {
    let path = format!("{BASE}/{}", p.area.name);
    if file.exists(&path)? {
        file.unlink(&path)?;
    }
    let g = file.create_group(&path)?;
    // Attribute set and order of RAS Mapper 7.0.1's mesh writer.
    g.attr_str("Version", "1.0")?;
    g.attr_str("Data Date", &p.area.data_date)?;
    g.attr_num_array("Extents", &p.stats.extents)?;
    g.attr_num("Min Face Length Ratio", p.area.effective_ratio())?;
    g.attr_num("Cell Maximum Index", p.stats.cell_maximum_index)?;
    g.attr_num("Cell Maximum Size", p.stats.cell_maximum_size)?;
    g.attr_num("Cell Minimum Size", p.stats.cell_minimum_size)?;
    g.attr_num("Cell Average Size", p.stats.cell_average_size)?;

    let t = p.tables.as_ref();
    let w = cells_width(t);
    let specs = mesh_datasets(w);
    debug_assert_eq!(specs.len(), 16);
    let write_slice = |spec: &super::DatasetSpec,
                       rows: usize,
                       vals: SliceValues<'_>|
     -> Result<(), ExportError> {
        let shape: Vec<usize> = if spec.cols == 1 {
            vec![rows]
        } else {
            vec![rows, spec.cols]
        };
        let known = if spec.ragged { 0 } else { rows };
        let chunk = chunk_rows(spec.elem.size(), spec.cols, known);
        let ds = match vals {
            SliceValues::I32(v) => g.write_numeric(spec.name, v, &shape, chunk)?,
            SliceValues::F32(v) => g.write_numeric(spec.name, v, &shape, chunk)?,
            SliceValues::F64(v) => g.write_numeric(spec.name, v, &shape, chunk)?,
        };
        ds.attr_str("Row", spec.row_name)?;
        ds.attr_str_array("Column", &spec.columns)?;
        ds.attr_str("Can Plot", "False")?;
        Ok(())
    };

    // Write the 16 datasets in exact `mesh_datasets` order directly from
    // contiguous `&[[T; N]]::as_flattened()` slices (zero copy for 15 datasets);
    // only the padded `Cells FacePoint Indexes` table allocates a temporary flat
    // buffer (filled in parallel in exact cell-index order and dropped right
    // after writing).
    write_slice(
        &specs[0],
        p.area.perimeter.len(),
        SliceValues::F64(p.area.perimeter.as_flattened()),
    )?;
    write_slice(
        &specs[1],
        t.cells_center_coordinate.len(),
        SliceValues::F64(t.cells_center_coordinate.as_flattened()),
    )?;
    write_slice(
        &specs[2],
        t.cells_face_orientation.info.len(),
        SliceValues::I32(t.cells_face_orientation.info.as_flattened()),
    )?;
    write_slice(
        &specs[3],
        t.cells_face_orientation.values.len(),
        SliceValues::I32(t.cells_face_orientation.values.as_flattened()),
    )?;
    {
        let n = t.cells_facepoint_indexes.len();
        let chunks: Vec<Vec<i32>> = crate::par::map_ranges(n, 8192, |range| {
            let mut out = vec![-1i32; range.len() * w];
            for (idx, ci) in range.enumerate() {
                let row = &t.cells_facepoint_indexes[ci];
                out[idx * w..idx * w + row.len()].copy_from_slice(row);
            }
            out
        });
        let cfp: Vec<i32> = if chunks.len() == 1 {
            chunks.into_iter().next().unwrap_or_default()
        } else {
            let mut flat = Vec::with_capacity(n * w);
            for ch in chunks {
                flat.extend_from_slice(&ch);
            }
            flat
        };
        write_slice(&specs[4], n, SliceValues::I32(&cfp))?;
    }
    write_slice(
        &specs[5],
        t.faces_facepoint_indexes.len(),
        SliceValues::I32(t.faces_facepoint_indexes.as_flattened()),
    )?;
    write_slice(
        &specs[6],
        t.faces_cell_indexes.len(),
        SliceValues::I32(t.faces_cell_indexes.as_flattened()),
    )?;
    write_slice(
        &specs[7],
        t.faces_normal_length.len(),
        SliceValues::F32(t.faces_normal_length.as_flattened()),
    )?;
    write_slice(
        &specs[8],
        t.faces_perimeter.info.len(),
        SliceValues::I32(t.faces_perimeter.info.as_flattened()),
    )?;
    write_slice(
        &specs[9],
        t.faces_perimeter.values.len(),
        SliceValues::F64(t.faces_perimeter.values.as_flattened()),
    )?;
    write_slice(
        &specs[10],
        p.area.mesh.facepoints.len(),
        SliceValues::F64(p.area.mesh.facepoints.as_flattened()),
    )?;
    write_slice(
        &specs[11],
        t.facepoints_cells.info.len(),
        SliceValues::I32(t.facepoints_cells.info.as_flattened()),
    )?;
    write_slice(
        &specs[12],
        t.facepoints_cells.values.len(),
        SliceValues::I32(&t.facepoints_cells.values),
    )?;
    write_slice(
        &specs[13],
        t.facepoints_is_perimeter.len(),
        SliceValues::I32(&t.facepoints_is_perimeter),
    )?;
    write_slice(
        &specs[14],
        t.facepoints_face_orientation.info.len(),
        SliceValues::I32(t.facepoints_face_orientation.info.as_flattened()),
    )?;
    write_slice(
        &specs[15],
        t.facepoints_face_orientation.values.len(),
        SliceValues::I32(t.facepoints_face_orientation.values.as_flattened()),
    )?;
    Ok(())
}

fn attributes_type() -> Result<h5::Type, ExportError> {
    let members: Vec<(&str, Member)> = ATTRIBUTE_FIELDS
        .iter()
        .map(|(n, f)| {
            (
                *n,
                match f {
                    AttrField::Name => Member::Str(f.size()),
                    AttrField::U8 => Member::Num(Num::U8),
                    AttrField::F32 => Member::Num(Num::F32),
                    AttrField::I32 => Member::Num(Num::I32),
                },
            )
        })
        .collect();
    Ok(h5::compound_type(&members)?)
}

/// Per-area inputs for the shared `Geometry/2D Flow Areas` tables.
struct SharedArea {
    row: AttributesRow,
    seeds: Vec<Point>,
    /// Stored clockwise, as HEC-RAS writes `Polygon Points` (reverse of `Perimeter`).
    polygon: Vec<Point>,
}

fn write_shared_tables(file: &File, areas: &[SharedArea]) -> Result<(), ExportError> {
    let base = file.require_group(BASE)?;
    for name in [
        "Attributes",
        "Cell Info",
        "Cell Points",
        "Polygon Info",
        "Polygon Parts",
        "Polygon Points",
    ] {
        if base.exists(name)? {
            base.unlink(name)?;
        }
    }
    let t = attributes_type()?;
    let bytes: Vec<u8> = areas.iter().flat_map(|a| a.row.to_bytes()).collect();
    base.write_compound("Attributes", &t, areas.len(), &bytes)?;

    let n = areas.len();
    let mut cell_info = Vec::with_capacity(n * 2);
    let mut cell_points = Vec::with_capacity(areas.iter().map(|a| a.seeds.len() * 2).sum());
    let mut poly_info = Vec::with_capacity(n * 4);
    let mut poly_parts = Vec::with_capacity(n * 2);
    let mut poly_points = Vec::with_capacity(areas.iter().map(|a| a.polygon.len() * 2).sum());
    for (k, a) in areas.iter().enumerate() {
        cell_info.extend([(cell_points.len() / 2) as i32, a.seeds.len() as i32]);
        cell_points.extend_from_slice(a.seeds.as_flattened());
        poly_info.extend([
            (poly_points.len() / 2) as i32,
            a.polygon.len() as i32,
            k as i32,
            1,
        ]);
        poly_parts.extend([0, a.polygon.len() as i32]);
        poly_points.extend_from_slice(a.polygon.as_flattened());
    }
    let ci = base.write_numeric_fixed("Cell Info", &cell_info, &[n, 2])?;
    ci.attr_str_array("Column", &["Point Starting Index", "Point Count"])?;
    ci.attr_str("Feature Type", "MultiPoint")?;
    ci.attr_str("Row", "Feature")?;
    let cp = base.write_numeric_fixed("Cell Points", &cell_points, &[cell_points.len() / 2, 2])?;
    cp.attr_str_array("Column", &["X", "Y"])?;
    cp.attr_str("Row", "Points")?;
    let pi = base.write_numeric_fixed("Polygon Info", &poly_info, &[n, 4])?;
    pi.attr_str_array(
        "Column",
        &[
            "Point Starting Index",
            "Point Count",
            "Part Starting Index",
            "Part Count",
        ],
    )?;
    pi.attr_str("Feature Type", "Polygon")?;
    pi.attr_str("Row", "Feature")?;
    let pp = base.write_numeric_fixed("Polygon Parts", &poly_parts, &[n, 2])?;
    pp.attr_str_array("Column", &["Point Starting Index", "Point Count"])?;
    pp.attr_str("Row", "Part")?;
    let pts =
        base.write_numeric_fixed("Polygon Points", &poly_points, &[poly_points.len() / 2, 2])?;
    pts.attr_str_array("Column", &["X", "Y"])?;
    pts.attr_str("Row", "Points")?;
    Ok(())
}

fn temp_sibling(dest: &Path) -> Result<PathBuf, ExportError> {
    let name = dest
        .file_name()
        .ok_or_else(|| ExportError::Io(format!("{}: no file name", dest.display())))?;
    let tmp = format!(".{}.fm-tmp-{}", name.to_string_lossy(), std::process::id());
    Ok(dest.with_file_name(tmp))
}

fn check_dest(dest: &Path, overwrite: bool) -> Result<(), ExportError> {
    if dest.exists() && !overwrite {
        return Err(ExportError::Io(format!(
            "{} exists (pass overwrite to replace it)",
            dest.display()
        )));
    }
    if let Some(parent) = dest.parent().filter(|p| !p.as_os_str().is_empty())
        && !parent.is_dir()
    {
        return Err(ExportError::Io(format!(
            "{}: directory does not exist",
            parent.display()
        )));
    }
    Ok(())
}

/// Run `body` against a staged temporary file, then verify and rename it to `dest`.
fn staged<F, V>(dest: &Path, tmp: &Path, body: F, verify: V) -> Result<(), ExportError>
where
    F: FnOnce(&Path) -> Result<(), ExportError>,
    V: FnOnce(&Path) -> Result<(), ExportError>,
{
    let result = body(tmp).and_then(|_| verify(tmp)).and_then(|_| {
        std::fs::rename(tmp, dest)
            .map_err(|e| ExportError::Io(format!("rename to {}: {e}", dest.display())))
    });
    if result.is_err() {
        let _ = std::fs::remove_file(tmp);
    }
    result
}

/// Verify a written area against what was meant to be written. Everything is
/// compared exactly (the same f32/f64 values round-trip bit for bit).
fn verify_area(path: &Path, p: &Prepared) -> Result<ReadBack, ExportError> {
    reader::verify_area_against(path, p.area, p.tables.as_ref())
}

fn shared_for(p: &Prepared) -> SharedArea {
    let mut polygon = p.area.perimeter.clone();
    polygon.reverse();
    SharedArea {
        row: p.area.attributes_row(),
        seeds: p.area.seed_points().to_vec(),
        polygon,
    }
}

/// Write a new HDF file containing only the given 2D flow area meshes.
pub fn write_standalone(
    dest: &Path,
    areas: &[AreaExport],
    opts: &StandaloneOptions,
) -> Result<WriteReport, ExportError> {
    let refs: Vec<&AreaExport> = areas.iter().collect();
    let none = vec![None; areas.len()];
    write_standalone_with_tables(dest, &refs, &none, opts)
}

/// [`write_standalone`], reusing precomputed `LayoutTables` (for example from
/// `validate::validate_with_layout`) when provided so `table_layout::derive_with`
/// is not run a second time.
pub(crate) fn write_standalone_with_tables(
    dest: &Path,
    areas: &[&AreaExport],
    tables: &[Option<&LayoutTables>],
    opts: &StandaloneOptions,
) -> Result<WriteReport, ExportError> {
    if areas.is_empty() {
        return Err(ExportError::Input("no areas to export".into()));
    }
    let mut seen = std::collections::HashSet::new();
    for a in areas {
        if !seen.insert(a.name.as_str()) {
            return Err(ExportError::Input(format!(
                "duplicate area name {:?}",
                a.name
            )));
        }
    }
    check_dest(dest, opts.overwrite)?;
    let prepared: Vec<Prepared> = areas
        .iter()
        .enumerate()
        .map(|(i, a)| prepare_with(a, tables.get(i).copied().flatten()))
        .collect::<Result<_, _>>()?;
    let tmp = temp_sibling(dest)?;
    let _ = std::fs::remove_file(&tmp);
    let mut backs: Vec<ReadBack> = Vec::with_capacity(prepared.len());
    staged(
        dest,
        &tmp,
        |tmp| {
            let f = File::create_new(tmp)?;
            f.attr_str("File Type", FILE_TYPE)?;
            f.attr_str(
                "File Version",
                opts.file_version.as_deref().unwrap_or(TARGET_FILE_VERSION),
            )?;
            if let Some(wkt) = &opts.projection {
                f.attr_str("Projection", wkt)?;
            }
            f.attr_str(
                "Units System",
                if opts.si_units {
                    "SI Units"
                } else {
                    "US Customary"
                },
            )?;
            f.attr_str(WRITER_ATTR, WRITER_ID)?;
            let geom = f.create_group("Geometry")?;
            let mut ext = [
                f64::INFINITY,
                f64::NEG_INFINITY,
                f64::INFINITY,
                f64::NEG_INFINITY,
            ];
            for p in &prepared {
                let e = p.stats.extents;
                ext = [
                    ext[0].min(e[0]),
                    ext[1].max(e[1]),
                    ext[2].min(e[2]),
                    ext[3].max(e[3]),
                ];
            }
            geom.attr_num_array("Extents", &ext)?;
            geom.attr_str("SI Units", if opts.si_units { "True" } else { "False" })?;
            let shared: Vec<SharedArea> = prepared.iter().map(shared_for).collect();
            write_shared_tables(&f, &shared)?;
            for p in &prepared {
                write_area_group(&f, p)?;
            }
            f.flush()?;
            Ok(())
        },
        |tmp| {
            for p in &prepared {
                backs.push(verify_area(tmp, p)?);
            }
            Ok(())
        },
    )?;
    Ok(WriteReport {
        path: dest.to_path_buf(),
        areas: prepared
            .iter()
            .zip(backs)
            .map(|(p, b)| summary(p, Some(b)))
            .collect(),
        hdf5_version: h5::library_version(),
    })
}

fn same_file(a: &Path, b: &Path) -> bool {
    match (a.canonicalize(), b.canonicalize()) {
        (Ok(x), Ok(y)) => x == y,
        _ => false,
    }
}

/// Replace area `parts[0].name` in a copy of `source` with `parts[0]` and add
/// `parts[1..]` as new 2D flow areas (the parts of a mesh split at holes or
/// into disjoint pieces). Every part writes its own perimeter to the shared
/// `Polygon Info`/`Parts`/`Points` tables, the replaced area included, so the
/// shared polygon always matches the written mesh, as in a standalone file;
/// the offsets of every area are rebuilt. Intermediate copies are removed,
/// also on failure.
pub fn replace_parts_in_copy(
    source: &Path,
    dest: &Path,
    parts: &[AreaExport],
    overwrite: bool,
) -> Result<WriteReport, ExportError> {
    if parts.is_empty() {
        return Err(ExportError::Input("no areas to export".into()));
    }
    let steps = parts.len();
    let temp = |k: usize| -> PathBuf {
        let mut s = dest.as_os_str().to_owned();
        s.push(format!(".part{k}.tmp"));
        PathBuf::from(s)
    };
    let mut cur = source.to_path_buf();
    let mut summaries = Vec::new();
    let mut last = None;
    for (k, area) in parts.iter().enumerate() {
        let next = if k + 1 == steps {
            dest.to_path_buf()
        } else {
            temp(k)
        };
        let result = replace_or_add_area_in_copy(
            &cur,
            &next,
            area,
            overwrite || k + 1 < steps,
            false,
            k > 0,
        );
        if k > 0 {
            let _ = std::fs::remove_file(&cur);
        }
        let rep = match result {
            Ok(r) => r,
            Err(e) => {
                if k + 1 < steps {
                    let _ = std::fs::remove_file(&next);
                }
                return Err(e);
            }
        };
        summaries.extend(rep.areas.clone());
        cur = next;
        last = Some(rep);
    }
    let mut rep = last.ok_or_else(|| ExportError::Input("no areas to export".into()))?;
    rep.areas = summaries;
    Ok(rep)
}

/// Copy `source` (an existing geometry `.g##.hdf`) to `dest`, replacing the mesh
/// of `area.name`. Other groups and datasets are copied unchanged; the shared
/// `Attributes` table is rewritten in the HEC-RAS 7.0.1 layout (`Locked`,
/// `Composite LC` and `Min Face Length Ratio` added when the source predates
/// them), keeping every other area's values. `Cell Info`/`Cell Points` are
/// rebuilt with the new seeds for this area. Stale terrain-dependent datasets in
/// the replaced area group are dropped; HEC-RAS recomputes them.
pub fn replace_area_in_copy(
    source: &Path,
    dest: &Path,
    area: &AreaExport,
    overwrite: bool,
) -> Result<WriteReport, ExportError> {
    replace_area_in_copy_with(source, dest, area, overwrite, true)
}

/// [`replace_area_in_copy`], choosing whether the shared `Polygon Points` row
/// keeps the source polygon (`keep_source_polygon`, the text-geometry perimeter)
/// or is rewritten from `area.perimeter` (use when the perimeter changed).
pub fn replace_area_in_copy_with(
    source: &Path,
    dest: &Path,
    area: &AreaExport,
    overwrite: bool,
    keep_source_polygon: bool,
) -> Result<WriteReport, ExportError> {
    replace_or_add_area_in_copy(source, dest, area, overwrite, keep_source_polygon, false)
}

/// [`replace_area_in_copy_with`], or, with `add_missing`, add `area` as a new
/// 2D flow area (a new `Attributes` row, polygon, seeds and area group) when
/// the source has no area of that name. Used for the further parts of a mesh
/// split into several 2D areas.
pub fn replace_or_add_area_in_copy(
    source: &Path,
    dest: &Path,
    area: &AreaExport,
    overwrite: bool,
    keep_source_polygon: bool,
    add_missing: bool,
) -> Result<WriteReport, ExportError> {
    replace_or_add_area_in_copy_with_tables(
        source,
        dest,
        area,
        None,
        overwrite,
        keep_source_polygon,
        add_missing,
    )
}

/// [`replace_or_add_area_in_copy`], reusing precomputed `LayoutTables` when
/// provided so `table_layout::derive_with` is not run a second time.
pub(crate) fn replace_or_add_area_in_copy_with_tables(
    source: &Path,
    dest: &Path,
    area: &AreaExport,
    tables: Option<&LayoutTables>,
    overwrite: bool,
    keep_source_polygon: bool,
    add_missing: bool,
) -> Result<WriteReport, ExportError> {
    if !source.is_file() {
        return Err(ExportError::Io(format!("{}: not a file", source.display())));
    }
    if same_file(source, dest) {
        return Err(ExportError::Io(
            "destination is the source file; refusing to modify a source in place".into(),
        ));
    }
    check_dest(dest, overwrite)?;
    let p = prepare_with(area, tables)?;

    // Read the source's shared tables (read-only, pure-Rust reader).
    let reader::SharedTables {
        rows,
        seeds,
        polygons,
    } = reader::read_shared_tables(source)?;
    let found = rows.iter().position(|r| r.name == area.name);
    if found.is_none() && !add_missing {
        return Err(ExportError::Input(format!(
            "area {:?} not in {}",
            area.name,
            source.display()
        )));
    }
    let k = found.unwrap_or(rows.len());
    let mut shared: Vec<SharedArea> = rows
        .into_iter()
        .zip(seeds)
        .zip(polygons)
        .map(|((row, seeds), polygon)| SharedArea {
            row,
            seeds,
            polygon,
        })
        .collect();
    // Keep the source polygon (the text-geometry perimeter); replace the target row.
    let mut target = shared_for(&p);
    if k == shared.len() {
        // A new area (a further part of a split mesh): its own perimeter.
        shared.push(target);
    } else {
        if keep_source_polygon {
            target.polygon = std::mem::take(&mut shared[k].polygon);
        }
        shared[k] = target;
    }

    let tmp = temp_sibling(dest)?;
    let _ = std::fs::remove_file(&tmp);
    let mut back: Option<ReadBack> = None;
    staged(
        dest,
        &tmp,
        |tmp| {
            std::fs::copy(source, tmp)
                .map_err(|e| ExportError::Io(format!("copy {}: {e}", source.display())))?;
            // The copy inherits a read-only source's permissions; HDF5 could not
            // open it for writing.
            crate::pipeline::fsx::make_writable(tmp)
                .map_err(|e| ExportError::Io(format!("make {} writable: {e}", tmp.display())))?;
            let f = File::open(tmp, true)?;
            f.attr_str(WRITER_ATTR, WRITER_ID)?;
            write_shared_tables(&f, &shared)?;
            write_area_group(&f, &p)?;
            f.flush()?;
            Ok(())
        },
        |tmp| {
            back = Some(verify_area(tmp, &p)?);
            Ok(())
        },
    )?;
    Ok(WriteReport {
        path: dest.to_path_buf(),
        areas: vec![summary(&p, back)],
        hdf5_version: h5::library_version(),
    })
}
