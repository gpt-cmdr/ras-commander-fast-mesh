//! `lts-cost`: rank the cells that set the price of a local-time-stepping run.

use super::{CostMesh, SLIVER_SHARE, Shape, median, ranked, repair_curve, shape, work};
use crate::contract::{CliError, ErrorCode};
use crate::face_centric::{self, FaceCentricInput};
use crate::fixture::ReferenceFixture;
use serde_json::{Value, json};
use std::path::Path;

pub const USAGE: &str = "  ras-commander-fast-mesh lts-cost <geometry.hdf | plan-result.hdf | fixture.json | face-centric-input.json>
      [--area <name>] [--rows <i>[,<i>...]] [--l-max <n>] [--cfl <f>] [--worst <n>] [--json <report.json>]
      [--limits <limits.csv>]
      what the mesh costs a local-time-stepping (LTS) solver and which cells set the price.
      Without --rows: from the mesh alone, as if the water were equally deep everywhere.
      --limits writes h_e and the step limits of every cell.
      With --rows (output rows of a plan result): from the stored tables and water levels.
      HDF input needs the `hdf` feature. The numbers are predictions, not a run; see
      docs/lts-mesh-cost.md";

/// Schema of the `--json` report.
pub const SCHEMA: &str = "fast-mesh-lts-cost/v1";
/// Numbers of worst cells taken out for the repair curve.
const CURVE: [usize; 7] = [0, 1, 5, 20, 50, 100, 500];

struct Options {
    area: Option<String>,
    rows: Vec<usize>,
    l_max: u32,
    cfl: f64,
    worst: usize,
    json: Option<String>,
    limits: Option<String>,
}

fn options(rest: &[String]) -> Result<Options, CliError> {
    let mut o = Options {
        area: None,
        rows: Vec::new(),
        l_max: 5,
        cfl: 0.7,
        worst: 20,
        json: None,
        limits: None,
    };
    let mut it = rest.iter();
    while let Some(flag) = it.next() {
        let v = it
            .next()
            .ok_or_else(|| CliError::usage(format!("{flag} needs a value")))?;
        let bad = || CliError::usage(format!("{flag}: invalid value {v:?}"));
        match flag.as_str() {
            "--area" => o.area = Some(v.clone()),
            "--rows" => {
                o.rows = v
                    .split(',')
                    .map(|r| r.trim().parse().map_err(|_| bad()))
                    .collect::<Result<_, _>>()?;
            }
            "--l-max" => {
                o.l_max = v.parse().ok().filter(|&l| l <= 30).ok_or_else(bad)?;
            }
            "--cfl" => {
                o.cfl = v
                    .parse()
                    .ok()
                    .filter(|&c: &f64| c > 0.0 && c <= 1.0)
                    .ok_or_else(bad)?;
            }
            "--worst" => o.worst = v.parse().map_err(|_| bad())?,
            "--json" => o.json = Some(v.clone()),
            "--limits" => o.limits = Some(v.clone()),
            _ => {
                return Err(CliError::usage(format!("unknown option {flag:?}\n{USAGE}")));
            }
        }
    }
    Ok(o)
}

/// Report on one set of step limits (or of `h_e`, which stands in for them at equal depth).
fn section(mesh: &CostMesh, s: &Shape, limits: &[f64], o: &Options, cfl: f64) -> Option<Value> {
    let order = ranked(limits);
    let as_built = work(limits, cfl, o.l_max)?;
    let curve: Vec<Value> = repair_curve(limits, &order, &CURVE, cfl, o.l_max)
        .into_iter()
        .filter(|(k, _)| *k < order.len())
        .map(|(k, w)| {
            json!({"cells_removed": k, "base_step": w.base_step_s,
                "work": w.lts, "work_over_ideal": w.lts / w.ideal})
        })
        .collect();
    let worst: Vec<Value> = order
        .iter()
        .take(o.worst)
        .map(|&c| {
            json!({"cell": c, "limit": limits[c], "h_e": s.h_e[c], "area": s.area[c],
                "sides": s.sides[c], "x": mesh.centers[c][0], "y": mesh.centers[c][1]})
        })
        .collect();
    Some(json!({
        "active_cells": as_built.active_cells,
        "base_step": as_built.base_step_s,
        "smallest_limit": order.first().map(|&c| limits[c]),
        "median_limit": median(limits),
        "work_lts": as_built.lts,
        "work_ideal": as_built.ideal,
        "work_global_step": as_built.global,
        "lts_over_ideal": as_built.lts / as_built.ideal,
        "global_over_ideal": as_built.global / as_built.ideal,
        "repair_curve": curve,
        "worst_cells": worst,
    }))
}

fn print_section(title: &str, v: &Value) {
    let f = |k: &str| v[k].as_f64().unwrap_or(f64::NAN);
    println!("{title}");
    println!(
        "  cells {}  smallest {:.4}  median {:.4}",
        v["active_cells"],
        f("smallest_limit"),
        f("median_limit")
    );
    println!(
        "  work over ideal: LTS {:.2}  one step for all {:.1}",
        f("lts_over_ideal"),
        f("global_over_ideal")
    );
    let curve: Vec<String> = v["repair_curve"]
        .as_array()
        .into_iter()
        .flatten()
        .map(|c| {
            format!(
                "{}: {:.2}",
                c["cells_removed"],
                c["work_over_ideal"].as_f64().unwrap_or(f64::NAN)
            )
        })
        .collect();
    println!(
        "  if the worst n cells limited nobody (n: work over ideal)  {}",
        curve.join("  ")
    );
    for c in v["worst_cells"].as_array().into_iter().flatten() {
        println!(
            "    cell {:>8}  limit {:>10.4}  h_e {:>9.3}  area {:>12.1}  sides {}  at {:.1} {:.1}",
            c["cell"],
            c["limit"].as_f64().unwrap_or(f64::NAN),
            c["h_e"].as_f64().unwrap_or(f64::NAN),
            c["area"].as_f64().unwrap_or(f64::NAN),
            c["sides"],
            c["x"].as_f64().unwrap_or(f64::NAN),
            c["y"].as_f64().unwrap_or(f64::NAN),
        );
    }
}

fn mesh_from_json(path: &str) -> Result<CostMesh, String> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?;
    let head: Value = serde_json::from_str(&text).map_err(|e| format!("{path}: {e}"))?;
    if head["schema"]
        .as_str()
        .is_some_and(|s| s.starts_with("face-centric-input"))
    {
        let input = FaceCentricInput::from_json(&text).map_err(|e| format!("{path}: {e}"))?;
        let m = face_centric::generate(&input).map_err(|e| format!("{path}: {e}"))?;
        return Ok((&m.topology).into());
    }
    let fx = ReferenceFixture::from_json(&text).map_err(|e| format!("{path}: {e}"))?;
    let m = fx
        .topology_with_hec_faces()
        .or_else(|_| fx.topology_from_rings())
        .map_err(|e| format!("{path}: {e}"))?;
    Ok((&m).into())
}

type States = Vec<(usize, Vec<f64>)>;

/// The mesh, its shape and the step limits of each asked row.
#[cfg(feature = "hdf")]
fn from_hdf(path: &str, o: &Options) -> Result<(String, CostMesh, Shape, States), String> {
    use crate::export::reader;
    let p = Path::new(path);
    let name = match &o.area {
        Some(a) => a.clone(),
        None => {
            let mut names = reader::area_names(p).map_err(|e| e.to_string())?;
            if names.len() != 1 {
                return Err(format!(
                    "{path} has areas {names:?}: choose one with --area"
                ));
            }
            names.remove(0)
        }
    };
    let area = super::hdf::Area::open(p, &name).map_err(|e| e.to_string())?;
    let s = shape(&area.mesh)?;
    let mut states = Vec::new();
    if !o.rows.is_empty() {
        let hyd = area.hydraulics(p).map_err(|e| e.to_string())?;
        for &r in &o.rows {
            let (stage, velocity) = area.state(r).map_err(|e| e.to_string())?;
            states.push((
                r,
                super::step_limits(&area.mesh, &s, &hyd, &stage, &velocity)?,
            ));
        }
    }
    Ok((name, area.mesh, s, states))
}

fn lts_cost(path: &str, rest: &[String]) -> Result<bool, CliError> {
    let o = options(rest)?;
    let is_json = Path::new(path)
        .extension()
        .is_some_and(|e| e.eq_ignore_ascii_case("json"));
    let input = |e: String| CliError::new(ErrorCode::Input, e);
    let (name, mesh, s, states) = if is_json {
        if !o.rows.is_empty() || o.area.is_some() {
            return Err(CliError::usage("--rows and --area need an HDF input"));
        }
        let mesh = mesh_from_json(path).map_err(input)?;
        let s = shape(&mesh).map_err(input)?;
        (String::new(), mesh, s, States::new())
    } else {
        #[cfg(feature = "hdf")]
        {
            from_hdf(path, &o).map_err(input)?
        }
        #[cfg(not(feature = "hdf"))]
        return Err(CliError::new(
            ErrorCode::Unsupported,
            "lts-cost reads HDF files only when built with the `hdf` feature",
        ));
    };
    let slivers = super::slivers(&s, SLIVER_SHARE);
    let by_shape = section(&mesh, &s, &s.h_e, &o, 1.0)
        .ok_or_else(|| input("the mesh has no two cells side by side".into()))?;
    if !name.is_empty() {
        println!("{name}");
    }
    print_section("by shape (h_e, length units):", &by_shape);
    println!(
        "  slivers (h_e under {SLIVER_SHARE} of the median): {}",
        slivers.len()
    );
    let mut rows = Vec::new();
    for (r, limits) in &states {
        match section(&mesh, &s, limits, &o, o.cfl) {
            Some(mut v) => {
                print_section(&format!("row {r} (step limits, s):"), &v);
                v["row"] = json!(r);
                rows.push(v);
            }
            None => println!("row {r}: no water to move"),
        }
    }
    if let Some(out) = &o.limits {
        let mut t = String::from("cell,h_e");
        for (r, _) in &states {
            t.push_str(&format!(",limit_s_row{r}"));
        }
        for c in 0..mesh.n_cells {
            t.push_str(&format!("\n{c},{}", s.h_e[c]));
            for (_, l) in &states {
                t.push_str(&format!(",{}", l[c]));
            }
        }
        t.push('\n');
        std::fs::write(out, t).map_err(|e| CliError::new(ErrorCode::Io, format!("{out}: {e}")))?;
    }
    if let Some(out) = &o.json {
        let report = json!({
            "schema": SCHEMA, "input": path, "area": name, "cells": mesh.n_cells,
            "l_max": o.l_max, "cfl": o.cfl, "sliver_share": SLIVER_SHARE,
            "sliver_cells": slivers, "by_shape": by_shape, "rows": rows,
            "note": "predicted cell updates; no solver was run",
        });
        std::fs::write(out, format!("{report:#}\n"))
            .map_err(|e| CliError::new(ErrorCode::Io, format!("{out}: {e}")))?;
    }
    Ok(true)
}

/// Handle `args` when they name this subcommand.
pub fn run(args: &[String]) -> Option<Result<bool, CliError>> {
    match args {
        [cmd, h, ..] if cmd == "lts-cost" && (h == "--help" || h == "-h") => {
            println!("{USAGE}");
            Some(Ok(true))
        }
        [cmd, path, rest @ ..] if cmd == "lts-cost" => Some(lts_cost(path, rest)),
        [cmd] if cmd == "lts-cost" => Some(Err(CliError::usage(USAGE))),
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn args(a: &[&str]) -> Vec<String> {
        a.iter().map(|s| s.to_string()).collect()
    }

    #[test]
    fn help_is_not_a_file_name() {
        for h in ["--help", "-h"] {
            assert!(matches!(run(&args(&["lts-cost", h])), Some(Ok(true))));
        }
        assert!(run(&args(&["mesh", "--help"])).is_none());
    }

    #[test]
    fn the_smallest_limit_is_reported_without_a_cell_list() {
        // Two squares side by side.
        let mesh = CostMesh {
            n_cells: 2,
            centers: vec![[0.5, 0.5], [1.5, 0.5]],
            face_cells: vec![[0, 1], [0, -1], [0, -1], [0, -1], [1, -1], [1, -1], [1, -1]],
            face_ends: vec![
                [[1.0, 0.0], [1.0, 1.0]],
                [[0.0, 0.0], [1.0, 0.0]],
                [[1.0, 1.0], [0.0, 1.0]],
                [[0.0, 1.0], [0.0, 0.0]],
                [[1.0, 0.0], [2.0, 0.0]],
                [[2.0, 0.0], [2.0, 1.0]],
                [[2.0, 1.0], [1.0, 1.0]],
            ],
        };
        let s = shape(&mesh).unwrap();
        let o = options(&args(&["--worst", "0"])).unwrap();
        let v = section(&mesh, &s, &[3.0, 2.0], &o, 1.0).unwrap();
        assert_eq!(v["worst_cells"], json!([]));
        assert_eq!(v["smallest_limit"], 2.0);
    }
}
