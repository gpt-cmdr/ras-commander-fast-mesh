//! `mesh` subcommand.

use super::{Conceptual, HdfMode, MeshRequest, Mode, Output, Profile, SeedSource, Units};
use crate::contract::{CliError, ErrorCode};
use crate::legacy::seeds::SeedRules;
use std::path::PathBuf;

pub const USAGE: &str =
    "  ras-commander-fast-mesh mesh <geometry.g##> (--out-dir <new project dir> |
      --out-geom <file.g##> [--out-hdf <file.g##.hdf>] [--manifest <file.json>] |
      --out-hdf <file.mesh.hdf> [--manifest <file.json>] | --dry-run)
      [--profile hec701-exact|hec702-exact|ras2025-exact|hec701-fast|ras2025-fast|rascmdr-7x]
      [--area <name>]... [--mode legacy_701|legacy_702|face_centric] [--conceptual [<area>=]<input.json>]...
      [--region-type triangle_paver] [--create-area] [--tags <file>]
      [--seeds generated|stored] [--seed-rules ras701|v6fit] [--no-enforce-breaklines]
      [--numbering rasexe|rasmapper] [--source-hdf <g##.hdf>]
      [--hdf auto|replace|standalone] [--data-date <ddMmmyyyy HH:MM:SS>] [--si | --us]
      [--lock | --no-lock] [--force] [--overwrite]
      [--repair [--repair-max-iterations <n>] [--repair-seed-budget <n>]
       [--repair-midpoint-rounds <n>] [--repair-polygon-budget <n>]]
      available: hec701-exact (default with legacy_701), hec702-exact (default with legacy_702), ras2025-exact (default with face_centric),
      rascmdr-7x (face_centric; RAS2025-type mesh for HEC-RAS 7.x, not an official equivalent;
      derives from geometry and reads mesh tags in breakline/refinement-region names.
      --tags <file> selects a sidecar. By default, reads the adjacent <geometry>.fastmesh.json
      if present. --conceptual is unavailable with this profile. See docs/mesh-tags.md).
      planned: hec701-fast, ras2025-fast. See docs/profiles.md for equivalence controls.
      mesh 2D flow areas of a HEC-RAS geometry (default: every 2D area) and write a NEW
      project copy (--out-dir) or new geometry text + HDF files; inputs are never modified.
      legacy_701 (default) meshes generated (default) or stored seeds with the area's text
      settings and HEC-RAS 7.0.1's line enforcement: facepoints snap to the breaklines (text),
      refinement-region boundaries and structure centerlines (source .g##.hdf); seeds follow
      RAS Mapper 7.0.1 (--seed-rules v6fit: rules fitted to HEC-RAS 6.x seeds);
      --no-enforce-breaklines turns enforcement off. --numbering rasmapper (legacy_701)
      builds RAS Mapper's in-memory mesh, as RAS Commander's GeomMesh.generate saves it,
      instead of the mesh Ras.exe compiles from the written text (default rasexe); with
      --repair the HDF then holds the mesh of the unrounded seeds. face_centric meshes a conceptual-mesh JSON
      per area (--conceptual) or, for every area without one, a conceptual mesh derived from the
      7.x geometry (perimeter, cell size, breaklines, refinement regions and SA/2D connection
      lines; fast-mesh's own mapping, RAS2025 has none; --region-type, default triangle_paver,
      the only one implemented), written next to the manifest as <geometry>.<area>.conceptual.json,
      and replaces the area's perimeter with the mesh boundary. --conceptual also takes a native
      RAS2025 project (*.ras, with one geometry) or geometry (*.h5): its conceptual mesh is read
      directly (hdf5 feature). --create-area creates a named --conceptual area that is not in the
      geometry text (for example a blank 7.0.1 geometry) instead of failing. The mesh is validated and nothing is written on
      validation errors unless --force. The geometry HDF is a copy of the source .g##.hdf with
      the areas replaced (default when it exists) or a standalone 2D-only file; the text gets
      the seed points (legacy_701: the seeds meshed, HEC-RAS 7.0.1's numbering included;
      face_centric: the cell centers). HEC-RAS keeps the mesh of a locked area and rebuilds an
      unlocked one from its seeds. By default legacy_701 keeps each area's authored `2D Locked=`
      (no key: not locked) in the text and the HDF, and face_centric locks, because HEC-RAS
      cannot rebuild its mesh; --lock and --no-lock set it for every meshed area.
      Without a source .g##.hdf (cold build), breaklines and SA/2D connections come from the
      text. Refinement regions are not in it; they shape generated seeds only, so --seeds stored
      does not need them. A standalone file has no land cover, soils, infiltration or sediment
      associations: name those layers when compiling the mesh (ras-preprocess build-hdf
      --land-cover, --infiltration) or in RAS Mapper. A warning says what applies to the run.
      Writes <geometry>.fast-mesh.json, a run manifest with input/output hashes.
      --dry-run meshes and validates only and prints the manifest (no hdf5 feature needed).
      --repair (legacy_701) applies RAS Commander's seed and perimeter repairs until the mesh
      is complete: duplicate and outside seeds are dropped, the seed of a cell HEC-RAS would
      reject (FacePerimeterConnectionError, CellMinFaceError) is removed within a budget
      (default 64), cells above 8 faces get face-midpoint seeds (at most 5 rounds) and
      near-duplicate perimeter vertices are removed. After those GeomMesh.generate tiers,
      cells whose polygon is not simple lose their seed (RAS Commander's separate post-compile
      GeomMeshRepair.plan_compiled_polygon_seed_removal; at most --repair-polygon-budget,
      default 32; 0 reproduces GeomMesh.generate alone). Every decision is in the manifest's
      per-area `repair` section (docs/mesh-repair.md). Default iterations 8.";

/// Parse a shared --profile selection for mesh-generation commands.
pub fn select_profile(selection: &mut Option<Profile>, name: &str) -> Result<(), String> {
    if selection.is_some() {
        return Err("--profile may only be specified once".into());
    }
    let profile = Profile::ALL
        .into_iter()
        .find(|profile| profile.as_str() == name)
        .ok_or_else(|| format!("unknown profile {name:?}; see mesh --help"))?;
    if !profile.available() {
        return Err(format!("profile {name:?} is not implemented"));
    }
    *selection = Some(profile);
    Ok(())
}

fn parse(path: &str, rest: &[String], command: Vec<String>) -> Result<MeshRequest, String> {
    let mut req = MeshRequest::new(path, Output::DryRun);
    req.command = command;
    let (mut out_dir, mut out_geom, mut out_hdf, mut dry, mut seeds_given) =
        (None, None, None, false, false);
    let mut seed_rules_given = false;
    let mut mode_given = false;
    let mut mode_is_702_alias = false;
    let mut numbering_given = false;
    let mut it = rest.iter();
    while let Some(flag) = it.next() {
        let mut val = || {
            it.next()
                .cloned()
                .ok_or_else(|| format!("{flag} needs a value"))
        };
        match flag.as_str() {
            "--out-dir" => out_dir = Some(PathBuf::from(val()?)),
            "--out-geom" => out_geom = Some(PathBuf::from(val()?)),
            "--out-hdf" => out_hdf = Some(PathBuf::from(val()?)),
            "--manifest" => req.manifest = Some(PathBuf::from(val()?)),
            "--dry-run" => dry = true,
            "--area" => req.areas.push(val()?),
            "--profile" => {
                select_profile(&mut req.profile, &val()?)?;
            }
            "--mode" => {
                mode_given = true;
                mode_is_702_alias = false;
                req.mode = match val()?.as_str() {
                    "legacy_701" | "legacy" => Mode::Legacy701,
                    "legacy_702" => {
                        mode_is_702_alias = true;
                        Mode::Legacy701
                    }
                    "face_centric" => Mode::FaceCentric,
                    other => {
                        return Err(format!(
                            "--mode must be legacy_701, legacy_702, or face_centric, not {other:?}"
                        ));
                    }
                }
            }
            "--conceptual" => {
                let v = val()?;
                // `<area>=<path>`; the area part is matched against the text later.
                let c = match v.split_once('=') {
                    Some((a, p)) if !a.is_empty() && !p.is_empty() => Conceptual {
                        area: Some(a.to_string()),
                        path: PathBuf::from(p),
                    },
                    _ => Conceptual {
                        area: None,
                        path: PathBuf::from(&v),
                    },
                };
                req.conceptual.push(c);
            }
            "--region-type" => req.region_type = Some(val()?),
            "--tags" => req.tags = Some(PathBuf::from(val()?)),
            "--create-area" => req.create_areas = true,
            "--seeds" => {
                seeds_given = true;
                req.seeds = match val()?.as_str() {
                    "generated" => SeedSource::Generated,
                    "stored" => SeedSource::Stored,
                    other => {
                        return Err(format!(
                            "--seeds must be generated or stored, not {other:?}"
                        ));
                    }
                }
            }
            "--enforce-breaklines" => req.enforce_breaklines = true,
            "--no-enforce-breaklines" => req.enforce_breaklines = false,
            "--seed-rules" => {
                req.seed_rules = match val()?.as_str() {
                    "ras701" => SeedRules::Ras701,
                    "v6fit" => SeedRules::V6Fit,
                    other => {
                        return Err(format!(
                            "--seed-rules must be ras701 or v6fit, not {other:?}"
                        ));
                    }
                };
                seed_rules_given = true;
            }
            "--numbering" => {
                req.numbering = match val()?.as_str() {
                    "rasexe" => crate::legacy::TargetHost::RasExe,
                    "rasmapper" => crate::legacy::TargetHost::RasMapper,
                    other => {
                        return Err(format!(
                            "--numbering must be rasexe or rasmapper, not {other:?}"
                        ));
                    }
                };
                numbering_given = true;
            }
            "--source-hdf" => req.source_hdf = Some(PathBuf::from(val()?)),
            "--hdf" => {
                req.hdf_mode = match val()?.as_str() {
                    "auto" => HdfMode::Auto,
                    "replace" => HdfMode::Replace,
                    "standalone" => HdfMode::Standalone,
                    other => {
                        return Err(format!(
                            "--hdf must be auto, replace or standalone, not {other:?}"
                        ));
                    }
                }
            }
            "--si" => req.units = Some(Units::Si),
            "--us" => req.units = Some(Units::UsCustomary),
            "--lock" | "--no-lock" => {
                let lock = flag.as_str() == "--lock";
                if req.lock.is_some_and(|given| given != lock) {
                    return Err("give --lock or --no-lock, not both".into());
                }
                req.lock = Some(lock);
            }
            "--force" => req.force = true,
            "--repair" => {
                req.repair
                    .get_or_insert_with(super::repair::RepairOptions::default);
            }
            "--repair-max-iterations"
            | "--repair-seed-budget"
            | "--repair-midpoint-rounds"
            | "--repair-polygon-budget" => {
                let n: usize = val()?
                    .parse()
                    .map_err(|_| format!("{flag} takes a non-negative integer"))?;
                let r = req
                    .repair
                    .get_or_insert_with(super::repair::RepairOptions::default);
                match flag.as_str() {
                    "--repair-max-iterations" if n == 0 => {
                        return Err("--repair-max-iterations must be at least 1".into());
                    }
                    "--repair-max-iterations" => r.max_iterations = n,
                    "--repair-seed-budget" => r.seed_removal_budget = n,
                    "--repair-polygon-budget" if n > 32 => {
                        return Err(
                            "--repair-polygon-budget is at most 32 (RAS Commander's maximum)"
                                .into(),
                        );
                    }
                    "--repair-polygon-budget" => r.polygon_removal_budget = n,
                    _ => r.max_midpoint_rounds = n,
                }
            }
            "--data-date" => {
                let d = val()?;
                let d = d.trim();
                if d.is_empty() {
                    return Err("--data-date must not be empty".into());
                }
                req.data_date = Some(d.to_string());
            }
            "--overwrite" => req.overwrite = true,
            other => return Err(format!("unknown option {other:?}\n{USAGE}")),
        }
    }
    if let Some(profile) = req.profile {
        if mode_given && req.mode != profile.mode() {
            return Err(format!(
                "--profile {} requires --mode {}",
                profile.as_str(),
                profile.mode().as_str()
            ));
        }
        if mode_is_702_alias && profile != Profile::Hec702Exact {
            return Err(format!(
                "--mode legacy_702 conflicts with --profile {}",
                profile.as_str()
            ));
        }
        req.mode = profile.mode();
    } else if mode_is_702_alias {
        req.profile = Some(Profile::Hec702Exact);
    }
    if req.mode == Mode::FaceCentric && seeds_given {
        return Err("--seeds applies to --mode legacy_701".into());
    }
    if numbering_given && req.mode == Mode::FaceCentric {
        return Err("--numbering applies to --mode legacy_701".into());
    }
    if seed_rules_given && (req.mode == Mode::FaceCentric || req.seeds == SeedSource::Stored) {
        return Err("--seed-rules applies to generated legacy_701 seeds".into());
    }
    // A conceptual input whose "area" part is really a path (for example `C:` drive
    // prefixes never contain '=', but other names might) is resolved in the pipeline.
    req.output = match (dry, out_dir, out_geom, out_hdf) {
        (true, None, None, None) => Output::DryRun,
        (false, Some(d), None, None) => {
            if req.manifest.is_some() {
                return Err("--manifest goes with --out-geom or --out-hdf, not --out-dir".into());
            }
            if req.overwrite {
                return Err(
                    "--overwrite does not apply to --out-dir (always a new directory)".into(),
                );
            }
            Output::ProjectCopy(d)
        }
        (false, Some(_), None, Some(_)) => {
            return Err("--out-hdf goes with --out-geom or standalone, not --out-dir".into());
        }
        (false, None, Some(g), hdf_opt) => {
            let hdf = hdf_opt.unwrap_or_else(|| {
                let mut s = g.as_os_str().to_owned();
                s.push(".hdf");
                PathBuf::from(s)
            });
            Output::Paths { geom: g, hdf }
        }
        (false, None, None, Some(hdf)) => Output::HdfOnly { hdf },
        _ => {
            return Err(format!(
                "give exactly one of --out-dir, --out-geom, standalone --out-hdf, or --dry-run\n{USAGE}"
            ));
        }
    };
    req.check_profile().map_err(|e| e.to_string())?;
    Ok(req)
}

/// Run `mesh`; `None` when `args` is another command. Errors are typed
/// ([`CliError`]): command-line problems are `usage`, pipeline failures keep
/// their [`super::PipelineError`] kind.
pub fn run(args: &[String]) -> Option<Result<bool, CliError>> {
    match args {
        [cmd] if cmd == "mesh" => Some(Err(CliError::usage(format!(
            "mesh needs a geometry file
{USAGE}"
        )))),
        [cmd, h, ..] if cmd == "mesh" && (h == "--help" || h == "-h") => {
            println!("{USAGE}");
            Some(Ok(true))
        }
        [cmd, path, rest @ ..] if cmd == "mesh" => Some((|| {
            let req = parse(path, rest, args.to_vec()).map_err(CliError::usage)?;
            let m = super::run(&req)?;
            for warning in m["input_warnings"].as_array().into_iter().flatten() {
                eprintln!(
                    "warning: {}",
                    warning["message"].as_str().unwrap_or_default()
                );
            }
            if req.output == Output::DryRun {
                println!(
                    "{}",
                    serde_json::to_string_pretty(&m)
                        .map_err(|e| CliError::new(ErrorCode::Internal, e.to_string()))?
                );
            } else {
                println!("{}", m["label"].as_str().expect("manifest label"));
                for a in m["areas"].as_array().into_iter().flatten() {
                    println!(
                        "  {} [{}]: {} cells, {} faces, validation errors {} warnings {}",
                        a["name"].as_str().unwrap_or("?"),
                        a["mode"].as_str().unwrap_or("?"),
                        a["mesh"]["real_cells"],
                        a["mesh"]["faces"],
                        a["validation"]["errors"],
                        a["validation"]["warnings"],
                    );
                }
                for w in m["warnings"].as_array().into_iter().flatten() {
                    eprintln!("warning: {}", w.as_str().unwrap_or_default());
                }
                println!(
                    "wrote {} and {} ({} mode)\nmanifest {}",
                    m["outputs"]["geometry_text"]["path"]
                        .as_str()
                        .unwrap_or("?"),
                    m["outputs"]["geometry_hdf"]["path"].as_str().unwrap_or("?"),
                    m["hdf"]["mode"].as_str().unwrap_or("?"),
                    m["outputs"]["manifest"].as_str().unwrap_or("?"),
                );
            }
            Ok(m["validation_passed"].as_bool().unwrap_or(false))
        })()),
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn args(s: &str) -> Vec<String> {
        s.split_whitespace().map(String::from).collect()
    }

    #[test]
    fn mesh_help_is_not_a_geometry_path() {
        assert_eq!(run(&args("mesh --help")), Some(Ok(true)));
        assert_eq!(run(&args("mesh -h")), Some(Ok(true)));
        assert!(matches!(run(&args("mesh")), Some(Err(e)) if e.code == ErrorCode::Usage));
        assert!(
            matches!(run(&args("mesh a.g01 --bogus")), Some(Err(e)) if e.code == ErrorCode::Usage)
        );
        assert_eq!(run(&args("validate x.json")), None);
    }

    #[test]
    fn repair_flags() {
        let r = parse("a.g01", &args("--dry-run"), vec![]).unwrap();
        assert!(r.repair.is_none(), "off by default");
        let r = parse("a.g01", &args("--dry-run --repair"), vec![]).unwrap();
        assert_eq!(
            r.repair,
            Some(super::super::repair::RepairOptions::default())
        );
        let r = parse(
            "a.g01",
            &args("--dry-run --repair-seed-budget 0 --repair-max-iterations 3 --repair-midpoint-rounds 2"),
            vec![],
        )
        .unwrap();
        let o = r.repair.unwrap();
        assert_eq!(
            (
                o.seed_removal_budget,
                o.max_iterations,
                o.max_midpoint_rounds
            ),
            (0, 3, 2)
        );
        assert!(
            parse(
                "a.g01",
                &args("--dry-run --repair-max-iterations 0"),
                vec![]
            )
            .is_err()
        );
        assert!(parse("a.g01", &args("--dry-run --repair-seed-budget x"), vec![]).is_err());
        let r = parse(
            "a.g01",
            &args("--dry-run --repair-polygon-budget 0"),
            vec![],
        )
        .unwrap();
        assert_eq!(r.repair.unwrap().polygon_removal_budget, 0);
        let r = parse("a.g01", &args("--dry-run --repair"), vec![]).unwrap();
        assert_eq!(r.repair.unwrap().polygon_removal_budget, 32);
        assert!(
            parse(
                "a.g01",
                &args("--dry-run --repair-polygon-budget 33"),
                vec![]
            )
            .is_err()
        );
    }

    #[test]
    fn enforcement_and_seed_rules() {
        let r = parse("a.g01", &args("--dry-run --seeds stored"), vec![]).unwrap();
        assert!(r.enforce_breaklines, "on by default, stored seeds too");
        assert_eq!(r.seed_rules, SeedRules::Ras701);
        let r = parse("a.g01", &args("--dry-run --no-enforce-breaklines"), vec![]).unwrap();
        assert!(!r.enforce_breaklines);
        let r = parse("a.g01", &args("--dry-run --numbering rasmapper"), vec![]).unwrap();
        assert_eq!(r.numbering, crate::legacy::TargetHost::RasMapper);
        let r = parse("a.g01", &args("--dry-run"), vec![]).unwrap();
        assert_eq!(r.numbering, crate::legacy::TargetHost::RasExe);
        assert!(parse("a.g01", &args("--dry-run --numbering x"), vec![]).is_err());
        let r = parse("a.g01", &args("--dry-run --seed-rules v6fit"), vec![]).unwrap();
        assert_eq!(r.seed_rules, SeedRules::V6Fit);
        assert!(parse("a.g01", &args("--dry-run --seed-rules x"), vec![]).is_err());
        assert!(
            parse(
                "a.g01",
                &args("--dry-run --seeds stored --seed-rules v6fit"),
                vec![]
            )
            .is_err()
        );
    }

    #[test]
    fn parses_outputs_and_options() {
        let r = parse(
            "a.g01",
            &args("--out-dir new --area A --area B --seeds stored --no-lock"),
            vec![],
        )
        .unwrap();
        assert_eq!(r.output, Output::ProjectCopy("new".into()));
        assert_eq!(r.areas, ["A", "B"]);
        assert_eq!(r.seeds, SeedSource::Stored);
        assert_eq!(r.lock, Some(false));
        let r = parse("a.g01", &args("--dry-run --lock"), vec![]).unwrap();
        assert_eq!(r.lock, Some(true));
        assert_eq!(super::super::manifest_base(&r)["lock"], true);
        let r = parse("a.g01", &args("--out-geom o.g01"), vec![]).unwrap();
        assert_eq!(r.lock, None);
        assert!(super::super::manifest_base(&r)["lock"].is_null());
        assert_eq!(
            r.output,
            Output::Paths {
                geom: "o.g01".into(),
                hdf: "o.g01.hdf".into()
            }
        );
        let r = parse(
            "a.g01",
            &args("--dry-run --mode face_centric --conceptual A=x.json"),
            vec![],
        )
        .unwrap();
        assert_eq!(r.conceptual[0].area.as_deref(), Some("A"));
        assert_eq!(r.output, Output::DryRun);
    }

    #[test]
    fn profile_selection_and_manifest() {
        for (flags, expected) in [
            ("--dry-run", Profile::Hec701Exact),
            ("--dry-run --mode face_centric", Profile::Ras2025Exact),
            ("--dry-run --profile ras2025-exact", Profile::Ras2025Exact),
            (
                "--dry-run --profile hec701-exact --mode legacy",
                Profile::Hec701Exact,
            ),
        ] {
            let req = parse("a.g01", &args(flags), vec![]).unwrap();
            assert_eq!(req.mode, expected.mode());
            let manifest = super::super::manifest_base(&req);
            assert_eq!(manifest["profile"], expected.as_str());
            assert_eq!(manifest["label"], expected.label());
            assert_eq!(manifest["official_equivalent"], true);
        }
        for profile in Profile::ALL.into_iter().filter(|p| !p.available()) {
            let flags = format!("--dry-run --profile {}", profile.as_str());
            let error = parse("a.g01", &args(&flags), vec![]).unwrap_err();
            assert!(error.contains("is not implemented"));
        }
        for flags in [
            "--dry-run --profile unknown",
            "--dry-run --profile hec701-exact --profile ras2025-exact",
            "--dry-run --profile ras2025-exact --mode legacy_701",
            "--dry-run --mode legacy_701 --profile ras2025-exact",
        ] {
            assert!(parse("a.g01", &args(flags), vec![]).is_err(), "{flags}");
        }
    }

    #[test]
    fn legacy_region_type_is_rejected_or_qualified() {
        let controls = "--dry-run --region-type triangle_paver";
        let implicit = parse("a.g01", &args(controls), vec![]).unwrap();
        let manifest = super::super::manifest_base(&implicit);
        assert_eq!(manifest["official_equivalent"], false);
        assert_eq!(
            manifest["equivalence_reasons"][0],
            "face-centric-controls-in-legacy"
        );
        let explicit = format!("{controls} --profile hec701-exact");
        assert!(
            parse("a.g01", &args(&explicit), vec![])
                .unwrap_err()
                .contains("--region-type")
        );
    }

    #[test]
    fn supported_legacy_controls_keep_equivalence() {
        for controls in [
            "--seeds generated --seed-rules ras701 --numbering rasmapper --si",
            "--seeds stored --enforce-breaklines --numbering rasexe --us --no-lock",
        ] {
            for profile in ["", "--profile hec701-exact"] {
                let flags = format!("--dry-run {profile} {controls}");
                let request = parse("a.g01", &args(&flags), vec![]).unwrap();
                let manifest = super::super::manifest_base(&request);
                assert_eq!(manifest["official_equivalent"], true, "{flags}");
                assert!(manifest.get("equivalence_reasons").is_none(), "{flags}");
            }
        }
    }

    #[test]
    fn rejects_bad_combinations() {
        for bad in [
            "",
            "--out-dir a --out-geom b",
            "--out-dir a --overwrite",
            "--out-dir a --out-hdf b",
            "--dry-run --mode face_centric --seeds stored",
            "--dry-run --mode nope",
            "--dry-run --lock --no-lock",
            "--dry-run --no-lock --lock",
            "--dry-run --bogus",
        ] {
            assert!(parse("a.g01", &args(bad), vec![]).is_err(), "{bad}");
        }
    }

    #[test]
    fn hec702_profile_legacy_702_alias_hdf_only_and_data_date() {
        let r = parse(
            "a.g01",
            &[
                "--out-hdf".to_string(),
                "mesh.hdf".to_string(),
                "--profile".to_string(),
                "hec702-exact".to_string(),
                "--seeds".to_string(),
                "stored".to_string(),
                "--data-date".to_string(),
                "01Dec2026 12:00:00".to_string(),
            ],
            vec![],
        )
        .unwrap();
        assert_eq!(
            r.output,
            Output::HdfOnly {
                hdf: "mesh.hdf".into()
            }
        );
        assert_eq!(r.resolved_profile(), Profile::Hec702Exact);
        assert_eq!(r.mode, Mode::Legacy701);
        assert_eq!(r.seeds, SeedSource::Stored);
        assert_eq!(r.data_date.as_deref(), Some("01Dec2026 12:00:00"));
        // Malformed DSS timestamps are rejected at the shared pipeline boundary.
        for bad_date in [
            "01Dec2026_12:00:00",
            "30Feb2026 12:00:00",
            "01Dec2026 24:00:00",
            "1Dec2026 12:00:00",
            "01Foo2026 12:00:00",
        ] {
            let err = parse(
                "a.g01",
                &[
                    "--dry-run".to_string(),
                    "--data-date".to_string(),
                    bad_date.to_string(),
                ],
                vec![],
            )
            .unwrap_err();
            assert!(err.contains("--data-date"), "{bad_date}: {err}");
        }

        // --mode legacy_702 selects Profile::Hec702Exact on Mode::Legacy701.
        let r2 = parse("a.g01", &args("--dry-run --mode legacy_702"), vec![]).unwrap();
        assert_eq!(r2.resolved_profile(), Profile::Hec702Exact);
        assert_eq!(r2.mode, Mode::Legacy701);

        // Conflicting --mode legacy_702 with --profile hec701-exact is rejected.
        assert!(
            parse(
                "a.g01",
                &args("--dry-run --mode legacy_702 --profile hec701-exact"),
                vec![],
            )
            .is_err()
        );
        // --dry-run cannot combine with --out-hdf.
        assert!(parse("a.g01", &args("--dry-run --out-hdf m.hdf"), vec![]).is_err());
        // Empty --data-date is rejected.
        assert!(
            parse(
                "a.g01",
                &[
                    "--dry-run".to_string(),
                    "--data-date".to_string(),
                    "   ".to_string(),
                ],
                vec![],
            )
            .is_err()
        );
    }
}
