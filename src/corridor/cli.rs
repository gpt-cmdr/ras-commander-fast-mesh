//! `corridor`: geometry text with fine seeds where a coarse run holds water.

use crate::contract::CliError;

pub const USAGE: &str = "  ras-commander-fast-mesh corridor <coarse-result.hdf> --coarse <geometry.g##> --fine <geometry.g##>
      --out-geom <new.g##> [--area <name>] [--min-depth <d>] [--rings <n>] [--json <report.json>]
      [--overwrite]
      seeds for a mesh that is fine only where water collects: those of --fine in the cells whose
      mean depth at the crest of the coarse run is over --min-depth (default 0.35 ft or 0.1 m),
      with --rings rings around them (default 0), and those of --coarse elsewhere. Both geometries
      hold the same 2D area. The new text is the coarse one with these seeds; mesh it with
      `mesh <new.g##> --seeds stored --repair --repair-midpoint-rounds 10 --repair-max-iterations 20`.
      Needs the `hdf` feature; see docs/corridor-mesh.md";

/// Schema of the `--json` report.
pub const SCHEMA: &str = "fast-mesh-corridor/v1";

/// Handle `args` when they name this subcommand.
pub fn run(args: &[String]) -> Option<Result<bool, CliError>> {
    match args {
        [cmd, h, ..] if cmd == "corridor" && (h == "--help" || h == "-h") => {
            println!("{USAGE}");
            Some(Ok(true))
        }
        [cmd, path, rest @ ..] if cmd == "corridor" => Some(corridor(path, rest)),
        [cmd] if cmd == "corridor" => Some(Err(CliError::usage(USAGE))),
        _ => None,
    }
}

#[cfg(not(feature = "hdf"))]
fn corridor(_: &str, _: &[String]) -> Result<bool, CliError> {
    Err(CliError::new(
        crate::contract::ErrorCode::Unsupported,
        "corridor reads a plan result only when built with the `hdf` feature",
    ))
}

#[cfg(feature = "hdf")]
use with_hdf::corridor;

#[cfg(feature = "hdf")]
mod with_hdf {
    use super::{SCHEMA, USAGE};
    use crate::contract::{CliError, ErrorCode};
    use crate::gtext::{self, TextArea};
    use crate::lts_cost::hdf;
    use crate::pipeline::fsx;
    use crate::pipeline::publish::{self, Move};
    use crate::pipeline::text::{self, AreaTextEdit};
    use serde_json::json;
    use std::path::Path;

    /// Default of `--min-depth`, by unit system.
    const MIN_DEPTH_FT: f64 = 0.35;
    const MIN_DEPTH_M: f64 = 0.1;

    #[derive(Default)]
    struct Options {
        coarse: Option<String>,
        fine: Option<String>,
        out: Option<String>,
        area: Option<String>,
        min_depth: Option<f64>,
        rings: usize,
        json: Option<String>,
        overwrite: bool,
    }

    fn options(rest: &[String]) -> Result<Options, CliError> {
        let mut o = Options::default();
        let mut it = rest.iter();
        while let Some(flag) = it.next() {
            if flag == "--overwrite" {
                o.overwrite = true;
                continue;
            }
            let v = it
                .next()
                .ok_or_else(|| CliError::usage(format!("{flag} needs a value")))?;
            let bad = || CliError::usage(format!("{flag}: invalid value {v:?}"));
            match flag.as_str() {
                "--coarse" => o.coarse = Some(v.clone()),
                "--fine" => o.fine = Some(v.clone()),
                "--out-geom" => o.out = Some(v.clone()),
                "--area" => o.area = Some(v.clone()),
                "--min-depth" => {
                    let d = v.parse().ok().filter(|d: &f64| d.is_finite() && *d >= 0.0);
                    o.min_depth = Some(d.ok_or_else(bad)?);
                }
                "--rings" => o.rings = v.parse().ok().filter(|&n| n <= 100).ok_or_else(bad)?,
                "--json" => o.json = Some(v.clone()),
                _ => {
                    return Err(CliError::usage(format!("unknown option {flag:?}\n{USAGE}")));
                }
            }
        }
        Ok(o)
    }

    fn input(e: impl std::fmt::Display) -> CliError {
        CliError::new(ErrorCode::Input, e.to_string())
    }

    /// The text of a geometry file and its 2D area `name`.
    fn read_area(path: &str, name: &str) -> Result<(String, TextArea), CliError> {
        let bytes = std::fs::read(path)
            .map_err(|e| CliError::new(ErrorCode::Io, format!("{path}: {e}")))?;
        let t = text::decode(&bytes);
        let g = gtext::parse(&t)
            .map_err(|e| CliError::new(ErrorCode::GeometryText, format!("{path}: {e}")))?;
        let a = g
            .area(name)
            .filter(|a| !a.seeds.is_empty())
            .ok_or_else(|| input(format!("{path} has no 2D area {name:?} with seeds")))?;
        Ok((t, a.clone()))
    }

    /// No output may replace an input or another output, or an old file without `--overwrite`.
    fn check_outputs(out: &[&str], inputs: &[&str], overwrite: bool) -> Result<(), CliError> {
        for (i, o) in out.iter().enumerate() {
            for other in inputs.iter().chain(&out[..i]) {
                if fsx::same_path(Path::new(o), Path::new(other))? {
                    return Err(CliError::usage(format!(
                        "the output {o} is also {other}, an input or another output"
                    )));
                }
            }
            if Path::new(o).is_dir() {
                return Err(CliError::usage(format!("the output {o} is a folder")));
            }
            if !overwrite && Path::new(o).exists() {
                return Err(CliError::new(
                    ErrorCode::Io,
                    format!("{o} exists (use --overwrite)"),
                ));
            }
        }
        Ok(())
    }

    /// Write every file or none.
    fn write_all(files: &[(&str, Vec<u8>)], overwrite: bool) -> Result<(), CliError> {
        let mut moves = Vec::new();
        let done = (|| {
            for (dest, bytes) in files {
                let dest = Path::new(dest).to_path_buf();
                let staged = fsx::sibling(&dest, "tmp")?;
                moves.push(Move { staged, dest });
                let staged = &moves[moves.len() - 1].staged;
                std::fs::write(staged, bytes).map_err(|e| fsx::io_err(staged, e))?;
            }
            publish::publish(&moves, overwrite)
        })();
        for m in &moves {
            let _ = std::fs::remove_file(&m.staged);
        }
        Ok(done?)
    }

    pub(super) fn corridor(path: &str, rest: &[String]) -> Result<bool, CliError> {
        let o = options(rest)?;
        let need = |v: &Option<String>, f: &str| {
            v.clone()
                .ok_or_else(|| CliError::usage(format!("corridor needs {f}\n{USAGE}")))
        };
        let (coarse, fine) = (need(&o.coarse, "--coarse")?, need(&o.fine, "--fine")?);
        let out = need(&o.out, "--out-geom")?;
        let outputs: Vec<&str> = [Some(&out), o.json.as_ref()]
            .into_iter()
            .flatten()
            .map(String::as_str)
            .collect();
        check_outputs(&outputs, &[path, &coarse, &fine], o.overwrite)?;
        let p = Path::new(path);
        let name = hdf::pick_area(p, o.area.as_deref()).map_err(input)?;
        let area = hdf::Area::open(p, &name).map_err(input)?;
        let hyd = area.hydraulics(p).map_err(input)?;
        let stage = area.max_stage().map_err(input)?;
        let (old, from) = read_area(&coarse, &name)?;
        let (_, to) = read_area(&fine, &name)?;

        let m = &area.mesh;
        let side: Vec<f64> = (0..m.n_cells)
            .map(|c| {
                hyd.cell_surface
                    .get(c)
                    .copied()
                    .unwrap_or(0.0)
                    .max(0.0)
                    .sqrt()
            })
            .collect();
        // The text must be the one the run was made with: a seed is the centre of its cell.
        let off = crate::corridor::off_center(m, &side, &from.seeds).map_err(input)?;
        if from.seeds.len() != m.n_cells || off > 0 {
            return Err(input(format!(
                "{coarse} is not the geometry of {path}: {} seeds for {} cells, {off} not at a \
                 cell centre of their own",
                from.seeds.len(),
                m.n_cells
            )));
        }
        let run = area.perimeter().map_err(input)?;
        for (other, file) in [(&run, path), (&to.perimeter, fine.as_str())] {
            if !crate::corridor::same_perimeter(&from.perimeter, other) {
                return Err(input(format!(
                    "{coarse} and {file} have different perimeters for {name:?}"
                )));
            }
        }

        let feet = hyd.gravity > 20.0;
        let min_depth = o
            .min_depth
            .unwrap_or(if feet { MIN_DEPTH_FT } else { MIN_DEPTH_M });
        let depth = crate::corridor::mean_depth(&hyd, &stage);
        let inside = crate::corridor::corridor(m, &depth, min_depth, o.rings);
        let cells = inside.iter().filter(|&&i| i).count();
        if cells == 0 {
            return Err(input(format!(
                "no cell of the coarse run has a mean depth over {min_depth}"
            )));
        }
        let r = crate::corridor::merge(m, &side, &inside, &from.seeds, &to.seeds).map_err(input)?;
        if r.fine == 0 {
            return Err(input(format!("{fine} has no seed inside the corridor")));
        }
        let plan = |keep: bool| -> f64 {
            (inside.iter().zip(&hyd.cell_surface))
                .filter(|(i, _)| **i || keep)
                .map(|(_, a)| a)
                .sum()
        };
        let share = plan(false) / plan(true);

        let edit = [AreaTextEdit {
            area: name.clone(),
            seeds: text::round_points(&r.seeds)?,
            perimeter: None,
            // HEC-RAS keeps the old mesh of a locked area.
            locked: false,
            min_face_length_ratio: None,
            points_perimeter_time: None,
            clone_of: None,
            insert_after: None,
            create: None,
        }];
        let new = text::apply(&old, &edit)?;
        text::verify(&old, &new, &edit)?;
        let unit = if feet { "ft" } else { "m" };
        let report = json!({
            "schema": SCHEMA, "result": path, "coarse": coarse, "fine": fine, "out": out,
            "area": name, "min_mean_depth": min_depth, "length_unit": unit, "rings": o.rings,
            "coarse_cells": m.n_cells, "corridor_cells": cells, "corridor_area_share": share,
            "seeds": r.seeds.len(), "seeds_coarse": r.coarse, "seeds_fine": r.fine,
            "seeds_dropped_at_seam": r.seam, "seeds_of_fine_mesh": to.seeds.len(),
        });
        let mut files = vec![(out.as_str(), text::encode(&new))];
        if let Some(j) = &o.json {
            files.push((j, format!("{report:#}\n").into_bytes()));
        }
        write_all(&files, o.overwrite)?;
        println!(
            "{name}: {cells} of {} coarse cells are deeper than {min_depth} {unit} ({:.1} % of the area)",
            m.n_cells,
            100.0 * share
        );
        println!(
            "  seeds {}: {} coarse, {} fine; {} dropped at the seam (the fine mesh has {})",
            r.seeds.len(),
            r.coarse,
            r.fine,
            r.seam,
            to.seeds.len()
        );
        println!(
            "  next: ras-commander-fast-mesh mesh {out} --seeds stored --repair \
             --repair-midpoint-rounds 10 --repair-max-iterations 20 ..."
        );
        Ok(true)
    }

    #[cfg(test)]
    mod tests {
        use super::*;

        #[test]
        fn outputs_replace_no_input_and_are_written_together() {
            let d = std::env::temp_dir().join(format!("fm-corridor-{}", std::process::id()));
            std::fs::create_dir_all(&d).unwrap();
            let at = |n: &str| d.join(n).display().to_string();
            let (a, g, j) = (at("in.g01"), at("new.g01"), at("new.json"));
            std::fs::write(&a, "input").unwrap();
            assert!(check_outputs(&[&g, &j], &[&a], false).is_ok());
            assert!(check_outputs(&[&g, &a], &[&a], true).is_err());
            assert!(check_outputs(&[&g, &g], &[&a], true).is_err());
            let folder = d.display().to_string();
            assert!(check_outputs(&[&g, &folder], &[&a], true).is_err());
            // A report that cannot be written leaves no geometry behind.
            let nowhere = at("none/new.json");
            let files = |j: &str| [(g.clone(), b"g".to_vec()), (j.to_string(), b"{}".to_vec())];
            let write = |f: &[(String, Vec<u8>)], over| {
                let f: Vec<_> = f.iter().map(|(p, b)| (p.as_str(), b.clone())).collect();
                write_all(&f, over)
            };
            assert!(write(&files(&nowhere), false).is_err());
            assert_eq!(std::fs::read_dir(&d).unwrap().count(), 1);
            write(&files(&j), false).unwrap();
            assert!(check_outputs(&[&g, &j], &[&a], false).is_err());
            assert!(write(&files(&j), false).is_err());
            write(&files(&j), true).unwrap();
            assert_eq!(std::fs::read(&a).unwrap(), b"input");
            assert_eq!(std::fs::read_dir(&d).unwrap().count(), 3);
            std::fs::remove_dir_all(&d).unwrap();
        }

        #[test]
        fn options_are_checked() {
            let f = |a: &[&str]| options(&a.iter().map(|s| s.to_string()).collect::<Vec<_>>());
            let o = f(&["--min-depth", "0.5", "--overwrite", "--rings", "2"]).unwrap();
            assert_eq!((o.min_depth, o.rings, o.overwrite), (Some(0.5), 2, true));
            for bad in [
                &["--min-depth", "-1"][..],
                &["--min-depth", "nan"],
                &["--rings", "x"],
                &["--fine"],
                &["--other", "1"],
            ] {
                assert!(f(bad).is_err(), "{bad:?}");
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn only_its_own_command_is_taken() {
        let args = |a: &[&str]| a.iter().map(|s| s.to_string()).collect::<Vec<_>>();
        assert!(matches!(
            run(&args(&["corridor", "--help"])),
            Some(Ok(true))
        ));
        assert!(matches!(run(&args(&["corridor"])), Some(Err(_))));
        assert!(run(&args(&["mesh", "x"])).is_none());
    }
}
