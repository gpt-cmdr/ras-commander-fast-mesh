#[path = "support/mesh_tags.rs"]
mod support;

use ras_commander_fast_mesh::face_centric::FaceCentricInput;
use ras_commander_fast_mesh::gtext;
use ras_commander_fast_mesh::pipeline::{
    self, Conceptual, PipelineError, Profile, lines::SourceFeatures,
};
use std::path::{Path, PathBuf};
use std::process::Command;
use support::{BOX, area, line, request};

struct Fixture(PathBuf);

impl Fixture {
    fn new(name: &str) -> Self {
        let dir = std::env::temp_dir().join(format!("fm-sidecar-{}-{name}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        Self(dir)
    }

    fn write(&self, name: &str, data: impl AsRef<[u8]>) -> PathBuf {
        let file = self.0.join(name);
        std::fs::write(&file, data).unwrap();
        file
    }

    fn geom(&self, data: &str) -> PathBuf {
        self.write("model.g01", format!("Geom Title=synthetic\n{data}"))
    }

    fn sidecar(&self, entries: &str) -> PathBuf {
        self.write(
            "model.g01.fastmesh.json",
            format!(r#"{{"schema":"fast-mesh-tags/v0",{entries}}}"#),
        )
    }
}

impl Drop for Fixture {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

fn derive(data: &str, path: &Path) -> pipeline::MeshedArea {
    let g = gtext::parse(data).unwrap();
    let src = SourceFeatures::unavailable("no HDF");
    let mut results = pipeline::mesh_geometry(&g, &request(path), &src).unwrap();
    assert_eq!(results.len(), 1);
    let result = results.pop().unwrap();
    assert_eq!(
        result.validation.error_count(),
        0,
        "{:?}",
        result.validation.counts
    );
    result
}

#[test]
fn conceptual_input_cannot_bypass_an_explicit_sidecar() {
    let f = Fixture::new("conceptual");
    let data = area("Box", BOX, 20, 20);
    let path = f.geom(&data);
    let baseline = derive(&data, &path);
    let derived = f.write("input.json", &baseline.derived_conceptual.unwrap().bytes);
    let mut req = request(path);
    req.conceptual.push(Conceptual {
        area: None,
        path: derived,
    });
    let g = gtext::parse(&data).unwrap();
    let src = SourceFeatures::unavailable("no HDF");
    // The conceptual file is valid and independently meshable.
    let mut exact = req.clone();
    exact.profile = Some(Profile::Ras2025Exact);
    assert!(pipeline::mesh_geometry(&g, &exact, &src).is_ok());
    req.tags = Some(f.0.join("missing.json"));
    assert!(matches!(
        pipeline::mesh_geometry(&g, &req, &src),
        Err(PipelineError::Usage(message)) if message.contains("--conceptual")
    ));
    let help = Command::new(env!("CARGO_BIN_EXE_ras-commander-fast-mesh"))
        .args(["mesh", "--help"])
        .output()
        .unwrap();
    let help = format!(
        "{}{}",
        String::from_utf8_lossy(&help.stdout),
        String::from_utf8_lossy(&help.stderr)
    );
    assert!(
        help.contains("--tags <file>") && help.contains("adjacent <geometry>.fastmesh.json"),
        "{help}"
    );
}

#[test]
fn sidecar_matches_only_effective_features_across_selected_areas() {
    let f = Fixture::new("selection");
    let east = [[300., 0.], [500., 0.], [500., 120.], [300., 120.]];
    let data = area("West", BOX, 20, 20)
        + &area("East", &east, 20, 20)
        + &line("Road", [330., 60.], [470., 60.], 20);
    let path = f.geom(&data);
    let mut req = request(path);
    req.areas = vec!["West".into()];
    let g = gtext::parse(&data).unwrap();
    let src = SourceFeatures::unavailable("no HDF");
    for (section, name, tag) in [
        ("breaklines", "Road", "[hg ds=10]"),
        ("areas", "East", "[tri dx=10]"),
    ] {
        f.sidecar(&format!(r#""{section}":{{"{name}":"{tag}"}}"#));
        assert!(matches!(
            pipeline::mesh_geometry(&g, &req, &src),
            Err(PipelineError::Input(m)) if m.contains("sidecar-unknown-name") && m.contains(name)
        ));
    }
    f.sidecar(r#""breaklines":{"Road":"[hg ds=10]"},"areas":{"West":"[tri dx=15]"}"#);
    req.areas.clear();
    let meshes = pipeline::mesh_geometry(&g, &req, &src).unwrap();
    assert_eq!(meshes.len(), 2);
    let parsed: Vec<_> = meshes
        .iter()
        .map(|m| {
            assert_eq!(m.validation.error_count(), 0, "{:?}", m.validation.counts);
            let audit = &m.info["derivation"]["tags"];
            assert_eq!(audit["rejected"], serde_json::json!([]));
            assert_eq!(audit["parsed"].as_array().unwrap().len(), 1);
            assert_eq!(audit["parsed"][0]["source"], "sidecar");
            audit["parsed"][0]["name"].as_str().unwrap()
        })
        .collect();
    assert_eq!(parsed, ["West", "Road"]);
}

#[test]
fn sidecar_override_can_repair_or_clear_an_invalid_embedded_tag() {
    let f = Fixture::new("override");
    let name = "Road [old] [hg ds=broken]";
    let data = area("Box", BOX, 20, 20) + &line(name, [20., 60.], [180., 60.], 20);
    let path = f.geom(&data);
    for (tag, spacing) in [("[hg ds=10]", 10.), ("", 20.)] {
        let sidecar = f.sidecar(&format!(r#""breaklines":{{"{name}":"{tag}"}}"#));
        let mesh = derive(&data, &path);
        let audit = &mesh.info["derivation"]["tags"];
        assert_eq!(audit["sidecar"]["path"], sidecar.to_str().unwrap());
        assert_eq!(audit["ignored_brackets"][0]["text"], "[old]");
        assert_eq!(audit["rejected"], serde_json::json!([]));
        let parsed = audit["parsed"].as_array().unwrap();
        if tag.is_empty() {
            assert!(parsed.is_empty());
        } else {
            assert_eq!(parsed.len(), 1);
            assert_eq!(parsed[0]["source"], "sidecar");
            assert_eq!(parsed[0]["tag"], tag);
        }
        let bytes = mesh.derived_conceptual.unwrap().bytes;
        let input = FaceCentricInput::from_json(std::str::from_utf8(&bytes).unwrap()).unwrap();
        let arc = input.arcs.iter().find(|a| a.from != a.to).unwrap();
        assert_eq!(arc.spacing, Some(spacing));
        assert_eq!(arc.follow_exactly.unwrap_or(false), !tag.is_empty());
    }
}

#[test]
fn sidecar_rejects_literal_duplicates_and_trim_collisions() {
    let f = Fixture::new("duplicates");
    let data = area("Box", BOX, 20, 20) + &line("Road", [20., 60.], [180., 60.], 20);
    let path = f.geom(&data);
    let g = gtext::parse(&data).unwrap();
    let src = SourceFeatures::unavailable("no HDF");
    for (first, second) in [("Road", "Road"), ("Road ", " Road")] {
        f.sidecar(&format!(
            r#""breaklines":{{"{first}":"[hg ds=10]","{second}":"[hg ds=15]"}}"#
        ));
        let result = pipeline::mesh_geometry(&g, &request(&path), &src);
        assert!(matches!(
            result,
            Err(PipelineError::Input(m)) if m.contains("sidecar-duplicate-name")
                && m.contains("breaklines")
                && m.contains(&format!("{first:?}"))
                && m.contains(&format!("{second:?}"))
        ));
    }
}

#[cfg(not(feature = "hdf"))]
#[test]
fn untagged_equality_depends_on_both_profiles_accepting_source_features() {
    let f = Fixture::new("source-scope");
    let path = f.geom(&area("Box", BOX, 20, 20));
    let unreadable = f.write("model.g01.hdf", b"synthetic unreadable HDF");
    let mut req = request(path);
    req.source_hdf = Some(unreadable);
    let tags = pipeline::dry_run(&req).unwrap();
    assert_eq!(tags["official_equivalent"], false);
    assert_eq!(
        tags["areas"][0]["derivation"]["tags"]["parsed"],
        serde_json::json!([])
    );
    req.profile = Some(Profile::Ras2025Exact);
    assert!(matches!(
        pipeline::dry_run(&req),
        Err(PipelineError::Usage(m)) if m.contains("requires reading the supplied source geometry HDF")
    ));
}

#[test]
fn sidecar_root_must_be_an_object() {
    let f = Fixture::new("array-root");
    let data = area("Box", BOX, 20, 20) + &line("Road", [20., 60.], [180., 60.], 20);
    let path = f.geom(&data);
    f.write(
        "model.g01.fastmesh.json",
        r#"["fast-mesh-tags/v0",{"Road":"[hg]"}, {}, {}]"#,
    );
    let g = gtext::parse(&data).unwrap();
    let src = SourceFeatures::unavailable("no HDF");
    let result = pipeline::mesh_geometry(&g, &request(path), &src);
    assert!(matches!(result, Err(PipelineError::Input(m)) if m.contains("sidecar-schema")));
}

#[cfg(feature = "hdf5")]
#[test]
fn overwrite_cannot_replace_an_explicit_or_adjacent_sidecar() {
    use pipeline::{Output, Units};
    let f = Fixture::new("protected-sidecar");
    let data = area("Box", BOX, 20, 20);
    let path = f.geom(&data);
    let mut req = request(&path);
    let hdf = f.0.join("out.g01.hdf");
    req.output = Output::HdfOnly { hdf: hdf.clone() };
    req.units = Some(Units::Si);
    req.overwrite = true;
    let payload = br#"{"schema":"fast-mesh-tags/v0","areas":{"Box":"[tri dx=20]"}}"#;
    for (name, explicit) in [("tag-input.json", true), ("model.g01.fastmesh.json", false)] {
        let tags = f.write(name, payload);
        req.tags = explicit.then(|| tags.clone());
        req.manifest = Some(tags.clone());
        let result = pipeline::run(&req);
        assert!(
            matches!(&result, Err(e) if e.to_string().contains("output would overwrite an input")),
            "{result:?}"
        );
        assert_eq!(std::fs::read(tags).unwrap(), payload);
        assert!(!hdf.exists());
    }

    let manifest = f.write("existing-output.json", b"old output");
    req.manifest = Some(manifest.clone());
    let derived = derive(&data, &path).derived_conceptual.unwrap();
    let tags = f.write(&derived.file_name, payload);
    req.tags = Some(tags.clone());
    let result = pipeline::run(&req);
    assert!(
        matches!(&result, Err(e) if e.to_string().contains("output would overwrite an input")),
        "{result:?}"
    );
    assert_eq!(std::fs::read(&tags).unwrap(), payload);
    assert_eq!(std::fs::read(&manifest).unwrap(), b"old output");
    assert!(!hdf.exists());

    std::fs::remove_file(tags).unwrap();
    req.tags = None;
    pipeline::run(&req).unwrap();
    assert!(hdf.is_file());
    assert_ne!(std::fs::read(manifest).unwrap(), b"old output");
}
