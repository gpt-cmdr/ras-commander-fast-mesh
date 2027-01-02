//! Load the cost model's inputs from a HEC-RAS geometry or plan-result HDF (feature `hdf`).

use super::{CostMesh, Hydraulics, Tables};
use crate::export::reader::{self, Hdf, join};
use crate::export::{BASE, ExportError};
use std::path::Path;

const SERIES: &str =
    "Results/Unsteady/Output/Output Blocks/Base Output/Unsteady Time Series/2D Flow Areas";

const SUMMARY: &str =
    "Results/Unsteady/Output/Output Blocks/Base Output/Summary Output/2D Flow Areas";

/// The area called `wanted`, or the only one of the file.
pub fn pick_area(path: &Path, wanted: Option<&str>) -> Result<String, String> {
    if let Some(a) = wanted {
        return Ok(a.to_string());
    }
    let mut names = reader::area_names(path).map_err(|e| e.to_string())?;
    if names.len() != 1 {
        return Err(format!(
            "{} has areas {names:?}: choose one with --area",
            path.display()
        ));
    }
    Ok(names.remove(0))
}

/// One 2D flow area, open for reading saved states.
pub struct Area {
    file: Hdf,
    name: String,
    pub mesh: CostMesh,
}

/// Elevation comes first and the value second; face tables go on with the wetted perimeter and
/// the roughness, so the stored width decides where a row starts.
fn decode(what: &str, info: &[i32], shape: &[usize], values: &[f64]) -> Result<Tables, String> {
    let width = match shape {
        [_, w] if *w >= 2 => *w,
        _ => return Err(format!("{what} Values has shape {shape:?}")),
    };
    let at = |v: i32| usize::try_from(v).map_err(|_| format!("{what} Info holds {v}"));
    let info = info.as_chunks::<2>().0;
    Ok(Tables {
        start: info.iter().map(|r| at(r[0])).collect::<Result<_, _>>()?,
        count: info.iter().map(|r| at(r[1])).collect::<Result<_, _>>()?,
        z: values.chunks_exact(width).map(|r| r[0]).collect(),
        v: values.chunks_exact(width).map(|r| r[1]).collect(),
    })
}

fn tables(f: &Hdf, group: &str, what: &str) -> Result<Tables, ExportError> {
    let info: Vec<i32> = f.read(&join(group, &format!("{what} Info")))?;
    let rows = f.numeric::<f64>(&join(group, &format!("{what} Values")))?;
    decode(what, &info, &rows.shape, &rows.values).map_err(ExportError::Input)
}

impl Area {
    pub fn open(path: &Path, name: &str) -> Result<Self, ExportError> {
        let file = Hdf::open_parallel(path)?;
        let attrs = file.compound(&join(BASE, "Attributes"))?;
        let n_cells = (0..)
            .map_while(|r| attrs.str(r, "Name").map(|n| (r, n)))
            .find(|(_, n)| n.trim() == name)
            .and_then(|(r, _)| attrs.num(r, "Cell Count"))
            .ok_or_else(|| ExportError::Input(format!("area {name:?} not in {}", path.display())))?
            as usize;
        let g = join(BASE, name);
        let points: Vec<f64> = file.read(&join(&g, "FacePoints Coordinate"))?;
        let points = points.as_chunks::<2>().0;
        let ends: Vec<i32> = file.read(&join(&g, "Faces FacePoint Indexes"))?;
        let cells: Vec<i32> = file.read(&join(&g, "Faces Cell Indexes"))?;
        let centers: Vec<f64> = file.read(&join(&g, "Cells Center Coordinate"))?;
        let point = |i: i32| {
            usize::try_from(i)
                .ok()
                .and_then(|i| points.get(i))
                .copied()
                .ok_or_else(|| ExportError::Input(format!("face point {i} does not exist")))
        };
        let mesh = CostMesh {
            n_cells,
            centers: centers.as_chunks::<2>().0.to_vec(),
            face_cells: cells
                .as_chunks::<2>()
                .0
                .iter()
                .map(|c| c.map(i64::from))
                .collect(),
            face_ends: ends
                .as_chunks::<2>()
                .0
                .iter()
                .map(|e| Ok([point(e[0])?, point(e[1])?]))
                .collect::<Result<_, ExportError>>()?,
        };
        Ok(Self {
            file,
            name: name.to_string(),
            mesh,
        })
    }

    /// The property tables. A geometry whose tables were never computed has none.
    pub fn hydraulics(&self, path: &Path) -> Result<Hydraulics, ExportError> {
        let g = join(BASE, &self.name);
        let units = reader::read_units_system(path)?;
        let gravity = match units.trim() {
            "US Customary" => 32.174,
            "SI" | "SI Units" => 9.806_65,
            other => return Err(ExportError::Input(format!("units system {other:?}"))),
        };
        let mut cell_volume = tables(&self.file, &g, "Cells Volume Elevation")?;
        // Ghost cells follow the real ones and have no table.
        cell_volume.start.truncate(self.mesh.n_cells);
        cell_volume.count.truncate(self.mesh.n_cells);
        Ok(Hydraulics {
            cell_volume,
            cell_bed: self.file.read(&join(&g, "Cells Minimum Elevation"))?,
            cell_surface: self.file.read(&join(&g, "Cells Surface Area"))?,
            face_area: tables(&self.file, &g, "Faces Area Elevation")?,
            face_crest: self.file.read(&join(&g, "Faces Minimum Elevation"))?,
            gravity,
        })
    }

    /// Vertices of the area's perimeter.
    pub fn perimeter(&self) -> Result<Vec<[f64; 2]>, ExportError> {
        let p: Vec<f64> = self
            .file
            .read(&join(&join(BASE, &self.name), "Perimeter"))?;
        Ok(p.as_chunks::<2>().0.to_vec())
    }

    /// Highest water level of each cell over all steps of the run.
    pub fn max_stage(&self) -> Result<Vec<f64>, ExportError> {
        let g = join(SUMMARY, &self.name);
        self.file
            .row(&join(&g, "Maximum Water Surface"), 0, self.mesh.n_cells)
    }

    /// Water surface of the cells and velocity of the faces at output row `row`.
    pub fn state(&self, row: usize) -> Result<(Vec<f64>, Vec<f64>), ExportError> {
        let g = join(SERIES, &self.name);
        Ok((
            self.file
                .row(&join(&g, "Water Surface"), row, self.mesh.n_cells)?,
            self.file
                .row(&join(&g, "Face Velocity"), row, self.mesh.face_cells.len())?,
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn face_tables_are_read_at_their_stored_width() {
        // two faces of two rows: elevation, area, wetted perimeter, roughness
        let v = [
            1.0, 0.0, 0.0, 0.06, 2.0, 10.0, 12.0, 0.06, //
            5.0, 0.0, 0.0, 0.03, 6.0, 20.0, 22.0, 0.03,
        ];
        let t = decode("Faces Area Elevation", &[0, 2, 2, 2], &[4, 4], &v).unwrap();
        assert_eq!(t.z, [1.0, 2.0, 5.0, 6.0]);
        assert_eq!(t.v, [0.0, 10.0, 0.0, 20.0]);
        assert_eq!(t.look(1, 5.5, 0.0), (10.0, 20.0));
        let cells = decode(
            "Cells Volume Elevation",
            &[0, 2],
            &[2, 2],
            &[1.0, 0.0, 2.0, 7.0],
        );
        assert_eq!(cells.unwrap().v, [0.0, 7.0]);
        assert!(decode("x", &[], &[4], &v).is_err());
    }
}
