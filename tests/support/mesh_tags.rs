use std::fmt::Write;
use std::path::PathBuf;

use ras_commander_fast_mesh::geom::Point;
use ras_commander_fast_mesh::pipeline::{MeshRequest, Mode, Output, Profile};

pub const BOX: &[Point] = &[[0., 0.], [200., 0.], [200., 120.], [0., 120.]];

pub fn area(name: &str, ring: &[Point], dx: u32, dy: u32) -> String {
    let mut text = format!(
        "Storage Area={name},0,0\nStorage Area Surface Line= {}\n",
        ring.len()
    );
    for [x, y] in ring {
        writeln!(text, "{x:>16}{y:>16}").unwrap();
    }
    writeln!(
        text,
        "Storage Area Is2D=-1\nStorage Area Point Generation Data=,,{dx},{dy}\n"
    )
    .unwrap();
    text
}

pub fn line(name: &str, a: Point, b: Point, spacing: u32) -> String {
    format!(
        "BreakLine Name={name}\nBreakLine CellSize Min={spacing}\nBreakLine Polyline= 2\n{:>16}{:>16}{:>16}{:>16}\n\n",
        a[0], a[1], b[0], b[1]
    )
}

pub fn request(path: impl Into<PathBuf>) -> MeshRequest {
    let mut req = MeshRequest::new(path.into(), Output::DryRun);
    req.mode = Mode::FaceCentric;
    req.profile = Some(Profile::Rascmdr7x);
    req
}
