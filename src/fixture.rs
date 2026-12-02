//! JSON reference fixtures extracted from HEC-RAS geometry HDF files by
//! `tools/export_reference_fixture.py`. Field names mirror HDF dataset names.
//! Fixtures are retained outside the repository; see `docs/hdf-schema-inventory.md`.
//!
//! Schema v2 adds optional [`MesherInputs`] (seed points, perimeter, area
//! attributes and breaklines) used by the legacy mesher. Schema v3 adds the raw
//! `.g##` text blocks of the area and its breaklines ([`GeometryTextBlocks`])
//! and refinement regions. Schema v4 adds the `Geometry/Structures` centerlines
//! touching the area ([`StructureInput`]). v1-v3 fixtures still load.

use crate::geom::Point;
use crate::table_layout::{LayoutTables, Ragged};
use crate::topology::{Face, MeshTopology, TopologyError};
use serde::Deserialize;

#[derive(Debug, Clone, Deserialize)]
pub struct Provenance {
    pub source_file: String,
    pub source_sha256: String,
    pub file_version: String,
    pub units_system: String,
    pub area: String,
}

/// `Geometry/2D Flow Areas/Attributes` row. NaN values are exported as `null`.
#[derive(Debug, Clone, Default, Deserialize)]
pub struct AreaAttributes {
    #[serde(rename = "Name", default)]
    pub name: String,
    #[serde(rename = "Mann", default)]
    pub mann: Option<f64>,
    #[serde(rename = "Cell Vol Tol", default)]
    pub cell_vol_tol: Option<f64>,
    #[serde(rename = "Cell Min Area Fraction", default)]
    pub cell_min_area_fraction: Option<f64>,
    #[serde(rename = "Face Profile Tol", default)]
    pub face_profile_tol: Option<f64>,
    #[serde(rename = "Face Area Tol", default)]
    pub face_area_tol: Option<f64>,
    #[serde(rename = "Face Conv Ratio", default)]
    pub face_conv_ratio: Option<f64>,
    #[serde(rename = "Laminar Depth", default)]
    pub laminar_depth: Option<f64>,
    /// Present in HEC-RAS 6.6+ geometry HDFs (including every 7.0.1 rebuild).
    #[serde(rename = "Min Face Length Ratio", default)]
    pub min_face_length_ratio: Option<f64>,
    #[serde(rename = "Spacing dx", default)]
    pub spacing_dx: Option<f64>,
    #[serde(rename = "Spacing dy", default)]
    pub spacing_dy: Option<f64>,
    #[serde(rename = "Shift dx", default)]
    pub shift_dx: Option<f64>,
    #[serde(rename = "Shift dy", default)]
    pub shift_dy: Option<f64>,
    #[serde(rename = "Cell Count", default)]
    pub cell_count: Option<i64>,
}

/// `Geometry/2D Flow Area Break Lines/Attributes` row.
#[derive(Debug, Clone, Default, Deserialize)]
pub struct BreaklineAttributes {
    #[serde(rename = "Name", default)]
    pub name: String,
    #[serde(rename = "Cell Spacing Near", default)]
    pub cell_spacing_near: Option<f64>,
    #[serde(rename = "Cell Spacing Far", default)]
    pub cell_spacing_far: Option<f64>,
    #[serde(rename = "Near Repeats", default)]
    pub near_repeats: Option<i64>,
    #[serde(rename = "Protection Radius", default)]
    pub protection_radius: Option<i64>,
}

#[derive(Debug, Clone, Deserialize)]
pub struct Breakline {
    /// Row in the file's breakline table.
    pub index: usize,
    pub attributes: BreaklineAttributes,
    pub points: Vec<Point>,
    /// `Polyline Parts` rows (start, count) relative to `points`.
    #[serde(default)]
    pub parts: Vec<[i64; 2]>,
}

/// Raw plain-text geometry lines carried by a schema-v3 fixture.
#[derive(Debug, Clone, Deserialize)]
pub struct GeometryTextBlocks {
    pub source_file: String,
    pub source_sha256: String,
    /// The area's `Storage Area=` block (empty when the text has no such area).
    #[serde(default)]
    pub area_block: Vec<String>,
    /// Every `BreakLine Name=` block of the file.
    #[serde(default)]
    pub breakline_blocks: Vec<Vec<String>>,
}

/// `Geometry/2D Flow Area Refinement Regions` row touching the area.
#[derive(Debug, Clone, Deserialize)]
pub struct RefinementRegionInput {
    pub index: usize,
    /// Attribute row as exported (`Name`, `Spacing dx`, ..., `Protection Radius`).
    pub attributes: serde_json::Map<String, serde_json::Value>,
    pub points: Vec<Point>,
    #[serde(default)]
    pub parts: Vec<[i64; 2]>,
}

/// Mesher inputs as HEC-RAS stored them for one area (fixture schema v2-v4).
#[derive(Debug, Clone, Deserialize)]
pub struct MesherInputs {
    pub attributes: AreaAttributes,
    /// Per-area group attributes (cell size statistics, extents, dates).
    #[serde(default)]
    pub area_group_attributes: serde_json::Map<String, serde_json::Value>,
    /// `Cell Info`/`Cell Points` slice: one seed per real cell, in cell order.
    pub seed_points: Vec<Point>,
    /// Per-area `Perimeter` dataset (counter-clockwise in the reference corpus).
    pub perimeter: Vec<Point>,
    /// `Polygon Info`/`Polygon Points` slice as stored (clockwise in the corpus).
    #[serde(default)]
    pub polygon_points: Vec<Point>,
    #[serde(default)]
    pub polygon_parts: Vec<[i64; 2]>,
    /// Breaklines in the whole file, and those that touch this area.
    #[serde(default)]
    pub breaklines_in_file: usize,
    #[serde(default)]
    pub breaklines: Vec<Breakline>,
    /// Schema v5: the file's other breaklines (not touching this area).
    /// `Ras.exe` passes every breakline of the geometry to the mesher, in table
    /// order, and that order decides how HEC labels line crossings (see
    /// `legacy::construction::Lines`). Empty in older fixtures, which then enforce only
    /// `breaklines`.
    #[serde(default)]
    pub other_breaklines: Vec<Breakline>,
    /// Schema v3.
    #[serde(default)]
    pub geometry_text: Option<GeometryTextBlocks>,
    /// Schema v3.
    #[serde(default)]
    pub refinement_regions: Vec<RefinementRegionInput>,
    /// Schema v4: `Geometry/Structures` centerlines touching the area (SA/2D
    /// connections, lateral and inline structures). RAS Mapper enforces them
    /// like breaklines.
    #[serde(default)]
    pub structures: Vec<StructureInput>,
}

/// `Geometry/Structures` row touching the area (schema v4).
#[derive(Debug, Clone, Deserialize)]
pub struct StructureInput {
    pub index: usize,
    /// Attribute row as exported (`Type`, `Connection`, `Cell Spacing Near`, ...).
    pub attributes: serde_json::Map<String, serde_json::Value>,
    pub points: Vec<Point>,
    #[serde(default)]
    pub parts: Vec<[i64; 2]>,
}

#[derive(Debug, Clone, Deserialize)]
pub struct ReferenceFixture {
    pub schema: String,
    pub provenance: Provenance,
    pub cell_count: usize,
    pub facepoints_coordinate: Vec<Point>,
    pub cells_center_coordinate: Vec<Point>,
    pub cells_facepoint_indexes: Vec<Vec<i32>>,
    pub cells_face_and_orientation_info: Vec<[i32; 2]>,
    pub cells_face_and_orientation_values: Vec<[i32; 2]>,
    pub faces_facepoint_indexes: Vec<[i32; 2]>,
    pub faces_cell_indexes: Vec<[i32; 2]>,
    pub faces_normal_unit_vector_and_length: Vec<[f32; 3]>,
    pub faces_perimeter_info: Vec<[i32; 2]>,
    pub faces_perimeter_values: Vec<Point>,
    pub facepoints_is_perimeter: Vec<i32>,
    pub facepoints_cell_info: Vec<[i32; 2]>,
    pub facepoints_cell_index_values: Vec<i32>,
    pub facepoints_face_and_orientation_info: Vec<[i32; 2]>,
    pub facepoints_face_and_orientation_values: Vec<[i32; 2]>,
    /// Present in schema v2 fixtures.
    #[serde(default)]
    pub inputs: Option<MesherInputs>,
}

pub const SCHEMA_V1: &str = "ras-commander-fast-mesh/reference-fixture/v1";
pub const SCHEMA_V2: &str = "ras-commander-fast-mesh/reference-fixture/v2";
pub const SCHEMA_V3: &str = "ras-commander-fast-mesh/reference-fixture/v3";
pub const SCHEMA_V4: &str = "ras-commander-fast-mesh/reference-fixture/v4";
/// Schema written by the current exporter.
pub const SCHEMA_V5: &str = "ras-commander-fast-mesh/reference-fixture/v5";
pub const SCHEMA: &str = SCHEMA_V5;

fn idx(what: &'static str, row: usize, v: i32, limit: usize) -> Result<u32, TopologyError> {
    if v < 0 || v as usize >= limit {
        return Err(TopologyError::IndexOutOfRange {
            what,
            row,
            index: v as i64,
            limit,
        });
    }
    Ok(v as u32)
}

impl ReferenceFixture {
    pub fn from_json(text: &str) -> Result<Self, String> {
        let f: Self = serde_json::from_str(text).map_err(|e| e.to_string())?;
        if ![SCHEMA_V1, SCHEMA_V2, SCHEMA_V3, SCHEMA_V4, SCHEMA_V5].contains(&f.schema.as_str()) {
            return Err(format!("unsupported fixture schema {:?}", f.schema));
        }
        if f.cell_count > f.cells_facepoint_indexes.len()
            || f.cell_count > f.cells_center_coordinate.len()
        {
            return Err("cell_count exceeds cell tables".into());
        }
        if f.schema == SCHEMA_V1 && f.inputs.is_some() {
            return Err("v1 fixture must not carry inputs".into());
        }
        if let Some(inp) = &f.inputs
            && inp.seed_points.len() != f.cell_count
        {
            return Err(format!(
                "{} seed points for {} real cells",
                inp.seed_points.len(),
                f.cell_count
            ));
        }
        Ok(f)
    }

    /// Real cell rings with -1 padding removed.
    pub fn real_cells(&self) -> Result<Vec<Vec<u32>>, TopologyError> {
        let n_fp = self.facepoints_coordinate.len();
        self.cells_facepoint_indexes[..self.cell_count]
            .iter()
            .enumerate()
            .map(|(ci, row)| {
                row.iter()
                    .take_while(|&&v| v >= 0)
                    .map(|&v| idx("cell facepoint", ci, v, n_fp))
                    .collect()
            })
            .collect()
    }

    /// Topology adopting HEC-RAS's own face numbering.
    pub fn topology_with_hec_faces(&self) -> Result<MeshTopology, TopologyError> {
        let n_fp = self.facepoints_coordinate.len();
        let n_total = self.cells_center_coordinate.len();
        let mut faces = Vec::with_capacity(self.faces_facepoint_indexes.len());
        for (fi, (fp, fc)) in self
            .faces_facepoint_indexes
            .iter()
            .zip(&self.faces_cell_indexes)
            .enumerate()
        {
            let [s, c] =
                *self
                    .faces_perimeter_info
                    .get(fi)
                    .ok_or(TopologyError::LengthMismatch {
                        what: "faces_perimeter_info",
                        expected: self.faces_facepoint_indexes.len(),
                        found: self.faces_perimeter_info.len(),
                    })?;
            let (s, c) = (s.max(0) as usize, c.max(0) as usize);
            let interior = self
                .faces_perimeter_values
                .get(s..s + c)
                .ok_or(TopologyError::IndexOutOfRange {
                    what: "faces_perimeter_values",
                    row: fi,
                    index: (s + c) as i64,
                    limit: self.faces_perimeter_values.len(),
                })?
                .to_vec();
            faces.push(Face {
                a: idx("face facepoint", fi, fp[0], n_fp)?,
                b: idx("face facepoint", fi, fp[1], n_fp)?,
                cell0: idx("face cell", fi, fc[0], n_total)?,
                cell1: idx("face cell", fi, fc[1], n_total)?,
                interior,
            });
        }
        MeshTopology::from_faces(
            self.facepoints_coordinate.clone(),
            self.real_cells()?,
            self.cells_center_coordinate[..self.cell_count].to_vec(),
            faces,
        )
    }

    /// Topology rebuilt from cell rings only (our own face numbering).
    pub fn topology_from_rings(&self) -> Result<MeshTopology, TopologyError> {
        MeshTopology::from_cells(
            self.facepoints_coordinate.clone(),
            self.real_cells()?,
            self.cells_center_coordinate[..self.cell_count].to_vec(),
        )
    }

    /// HEC-RAS-written tables in the same in-memory shape as [`LayoutTables`].
    pub fn hec_tables(&self) -> LayoutTables {
        LayoutTables {
            n_real_cells: self.cell_count,
            cells_facepoint_indexes: self.cells_facepoint_indexes.clone(),
            cells_center_coordinate: self.cells_center_coordinate.clone(),
            cells_face_orientation: Ragged {
                info: self.cells_face_and_orientation_info.clone(),
                values: self.cells_face_and_orientation_values.clone(),
            },
            faces_facepoint_indexes: self.faces_facepoint_indexes.clone(),
            faces_cell_indexes: self.faces_cell_indexes.clone(),
            faces_normal_length: self.faces_normal_unit_vector_and_length.clone(),
            faces_perimeter: Ragged {
                info: self.faces_perimeter_info.clone(),
                values: self.faces_perimeter_values.clone(),
            },
            facepoints_is_perimeter: self.facepoints_is_perimeter.clone(),
            facepoints_cells: Ragged {
                info: self.facepoints_cell_info.clone(),
                values: self.facepoints_cell_index_values.clone(),
            },
            facepoints_face_orientation: Ragged {
                info: self.facepoints_face_and_orientation_info.clone(),
                values: self.facepoints_face_and_orientation_values.clone(),
            },
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const TABLES: &str = r#""cell_count":1,"facepoints_coordinate":[[0,0],[1,0],[0,1]],
        "cells_center_coordinate":[[0.3,0.3]],"cells_facepoint_indexes":[[0,1,2]],
        "cells_face_and_orientation_info":[],"cells_face_and_orientation_values":[],
        "faces_facepoint_indexes":[],"faces_cell_indexes":[],
        "faces_normal_unit_vector_and_length":[],"faces_perimeter_info":[],
        "faces_perimeter_values":[],"facepoints_is_perimeter":[],"facepoints_cell_info":[],
        "facepoints_cell_index_values":[],"facepoints_face_and_orientation_info":[],
        "facepoints_face_and_orientation_values":[]"#;
    const PROV: &str = r#""provenance":{"source_file":"x","source_sha256":"0","file_version":"v",
        "units_system":"US Customary","area":"a"}"#;

    #[test]
    fn reads_v1_and_v2() {
        let v1 = format!(r#"{{"schema":"{SCHEMA_V1}",{PROV},{TABLES}}}"#);
        assert!(ReferenceFixture::from_json(&v1).unwrap().inputs.is_none());
        let inputs = r#""inputs":{"attributes":{"Name":"a","Spacing dx":50.0,"Shift dx":null,
            "Cell Count":1},"seed_points":[[0.3,0.3]],"perimeter":[[0,0],[1,0],[0,1]],
            "breaklines":[{"index":0,"attributes":{"Name":"b","Near Repeats":0},
            "points":[[0,0],[1,1]],"parts":[[0,2]]}]}"#;
        let v2 = format!(r#"{{"schema":"{SCHEMA_V2}",{PROV},{TABLES},{inputs}}}"#);
        let f = ReferenceFixture::from_json(&v2).unwrap();
        let inp = f.inputs.unwrap();
        assert_eq!(inp.attributes.spacing_dx, Some(50.0));
        assert_eq!(inp.attributes.shift_dx, None);
        assert_eq!(inp.breaklines[0].points.len(), 2);
        let bad = v2.replace("[[0.3,0.3]],\"perimeter\"", "[],\"perimeter\"");
        assert!(ReferenceFixture::from_json(&bad).is_err());

        let v3 = format!(r#"{{"schema":"{SCHEMA_V3}",{PROV},{TABLES},{inputs}}}"#).replace(
            "\"breaklines\":[",
            r#""geometry_text":{"source_file":"x.g01","source_sha256":"0",
               "area_block":["Storage Area=a,,"],"breakline_blocks":[["BreakLine Name=b"]]},
               "refinement_regions":[{"index":0,"attributes":{"Name":"r","Spacing dx":10.0},
               "points":[[0,0],[1,0],[0,1]]}],"breaklines":["#,
        );
        let inp = ReferenceFixture::from_json(&v3).unwrap().inputs.unwrap();
        assert_eq!(inp.geometry_text.unwrap().area_block.len(), 1);
        assert_eq!(inp.refinement_regions[0].points.len(), 3);
    }
}
