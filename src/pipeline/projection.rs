//! The coordinate system a standalone geometry HDF declares.
//!
//! HEC-RAS 7.0.1 writes the project's projection as WKT into the geometry
//! HDF's root `Projection` attribute. Replace mode copies the source file and
//! so keeps the attribute. A standalone file is new, so the pipeline looks for
//! the projection in this order and writes the first one found:
//!
//! 1. the source geometry HDF's root `Projection` attribute (when a source HDF
//!    exists but `--hdf standalone` was asked for);
//! 2. the project's RAS Mapper file `<stem>.rasmap` next to the geometry, whose
//!    `<RASProjectionFilename Filename="…">` names an ESRI `.prj` WKT file
//!    (relative paths are relative to the `.rasmap`).
//!
//! When neither gives one, the file has no `Projection` attribute, as before,
//! and the manifest says so. A `.rasmap` that names a projection file which
//! is missing or is not WKT gives no projection and a warning: HEC-RAS opens
//! such projects (HEC's example projects name projection files they do not
//! ship).

use super::PipelineError;
use super::fsx;
use super::text;
use serde_json::{Value, json};
use std::path::{Path, PathBuf};

/// A projection found for the output.
#[derive(Debug, Clone, PartialEq)]
pub struct Projection {
    pub wkt: String,
    /// `"source_hdf"` or `"rasmap"`.
    pub source: &'static str,
    /// The file the WKT was read from (the HDF, or the `.prj`).
    pub path: PathBuf,
    /// The `.rasmap` that named the `.prj` (`rasmap` source only).
    pub rasmap: Option<PathBuf>,
}

impl Projection {
    pub fn manifest(p: Option<&Projection>, written: bool) -> Value {
        match p {
            None => json!({"written": false, "source": Value::Null}),
            Some(p) => json!({
                "written": written,
                "source": p.source,
                "path": p.path.display().to_string(),
                "rasmap": p.rasmap.as_ref().map(|r| r.display().to_string()),
                "sha256": fsx::sha256_bytes(p.wkt.as_bytes()),
                "name": wkt_name(&p.wkt),
            }),
        }
    }
}

/// WKT root keywords HEC-RAS and GDAL write (WKT1 and WKT2).
const WKT_ROOTS: &[&str] = &[
    "PROJCS[",
    "GEOGCS[",
    "GEOCCS[",
    "COMPD_CS[",
    "LOCAL_CS[",
    "PROJCRS[",
    "GEOGCRS[",
    "GEODCRS[",
    "COMPOUNDCRS[",
    "BOUNDCRS[",
    "ENGCRS[",
];

/// True when `s` starts with a WKT coordinate-system keyword.
pub fn looks_like_wkt(s: &str) -> bool {
    let t = s.trim_start().to_ascii_uppercase();
    WKT_ROOTS.iter().any(|r| t.starts_with(r))
}

/// Parse a source CRS for qualification. Output still uses the original WKT.
#[cfg(feature = "hdf5")]
pub(crate) fn is_valid_source_wkt(wkt: &str) -> bool {
    let wkt = wkt.trim();
    if !looks_like_wkt(wkt) || !wkt.ends_with(']') {
        return false;
    }
    let mut depth = 0;
    let mut quoted = false;
    for (index, byte) in wkt.bytes().enumerate() {
        if byte == b'"' {
            quoted = !quoted;
        } else if !quoted {
            match byte {
                b'[' => depth += 1,
                b']' => {
                    depth -= 1;
                    if depth == 0 && index + 1 != wkt.len() {
                        return false;
                    }
                }
                _ => {}
            }
        }
    }
    depth == 0
        && !quoted
        && (wkt_name(wkt).is_some_and(|name| !name.trim().is_empty())
            || wkt.to_ascii_uppercase().starts_with("BOUNDCRS[SOURCECRS["))
        && proj_wkt::parse_crs(wkt).is_ok()
}

/// The projected horizontal axis unit, in metres per coordinate unit.
#[cfg(feature = "hdf5")]
pub(crate) fn unit_warning(wkt: &str, units: super::Units) -> Option<String> {
    let crs = proj_wkt::parse_crs(wkt).ok()?;
    let factor = crs.as_projected()?.linear_unit_to_meter();
    let expected: &[f64] = match units {
        super::Units::UsCustomary => &[0.3048, 1200.0 / 3937.0],
        super::Units::Si => &[1.0],
    };
    (!expected.iter().any(|value| (factor - value).abs() <= 1e-9)).then(|| {
        format!(
            "Projection horizontal axis unit ({factor:.12} metres per unit) disagrees with Units System {:?}; the source WKT is preserved without a coordinate unit conversion",
            units.hdf_name()
        )
    })
}

/// The quoted name after the root keyword (`PROJCS["NAD83 / …"` gives `NAD83 / …`).
pub fn wkt_name(wkt: &str) -> Option<String> {
    let open = wkt.find('[')?;
    let rest = wkt[open + 1..].trim_start().strip_prefix('"')?;
    Some(rest[..rest.find('"')?].to_string())
}

/// The `Filename` of the first `<RASProjectionFilename …/>` element.
pub fn rasmap_projection_filename(xml: &str) -> Option<String> {
    let at = xml.find("<RASProjectionFilename")?;
    let tag = &xml[at..];
    attribute(&tag[..tag.find('>')?], "Filename")
}

/// The names of the classification layers of a `.rasmap`, in file order: land
/// cover, soils, infiltration and the like all have `Type="LandCoverLayer"`.
/// The file does not say which geometry uses which of them.
#[cfg(any(feature = "hdf5", test))]
pub(crate) fn rasmap_classification_layers(xml: &str) -> Vec<String> {
    let tags = xml.split("<Layer").skip(1);
    tags.filter(|t| t.starts_with(|c: char| c.is_ascii_whitespace()))
        .filter_map(start_tag)
        .filter(|tag| attribute(tag, "Type").as_deref() == Some("LandCoverLayer"))
        .filter_map(|tag| attribute(tag, "Name"))
        .collect()
}

/// `xml` up to the `>` that ends its start tag; quoted values can contain one.
#[cfg(any(feature = "hdf5", test))]
fn start_tag(xml: &str) -> Option<&str> {
    let mut quote = None;
    let end = xml.find(|c: char| {
        match quote {
            Some(q) if q == c => quote = None,
            None if c == '"' || c == '\'' => quote = Some(c),
            _ => {}
        }
        quote.is_none() && c == '>'
    })?;
    Some(&xml[..end])
}

/// The value of `name="…"` in an XML start tag; `None` if absent or blank.
fn attribute(tag: &str, name: &str) -> Option<String> {
    let key = format!("{name}=");
    let at = tag.match_indices(&key).map(|(at, _)| at).find(|&at| {
        // Not the end of a longer name, as in `ShortName=`.
        tag[..at]
            .chars()
            .next_back()
            .is_none_or(char::is_whitespace)
    })?;
    let v = tag[at + key.len()..].trim_start();
    let q = v.chars().next().filter(|c| *c == '"' || *c == '\'')?;
    let v = &v[1..];
    let s = &v[..v.find(q)?];
    let s = s
        .replace("&amp;", "&")
        .replace("&quot;", "\"")
        .replace("&apos;", "'")
        .replace("&lt;", "<")
        .replace("&gt;", ">");
    (!s.trim().is_empty()).then(|| s.trim().to_string())
}

/// The folder of the geometry.
fn folder(geometry: &Path) -> PathBuf {
    match geometry.parent() {
        Some(d) if !d.as_os_str().is_empty() => d.to_path_buf(),
        _ => PathBuf::from("."),
    }
}

/// The geometry's project `.rasmap` (`<stem>.rasmap` next to it), if any.
pub(crate) fn project_rasmap(geometry: &Path) -> Option<PathBuf> {
    let stem = geometry.file_stem()?.to_string_lossy().into_owned();
    let mut maps: Vec<PathBuf> = std::fs::read_dir(folder(geometry))
        .ok()?
        .flatten()
        .map(|e| e.path())
        .filter(|p| {
            p.extension()
                .is_some_and(|x| x.eq_ignore_ascii_case("rasmap"))
                && p.file_stem()
                    .is_some_and(|s| s.to_string_lossy().eq_ignore_ascii_case(&stem))
        })
        .collect();
    maps.sort();
    maps.into_iter().next()
}

/// The projection named by the geometry's project `.rasmap`, if any.
pub fn from_rasmap(geometry: &Path) -> Result<Resolved, PipelineError> {
    let Some(rasmap) = project_rasmap(geometry) else {
        return Ok(Resolved::default());
    };
    let bytes = std::fs::read(&rasmap).map_err(|e| fsx::io_err(&rasmap, e))?;
    let Some(name) = rasmap_projection_filename(&text::decode(&bytes)) else {
        return Ok(Resolved::default());
    };
    // RAS Mapper writes Windows separators; accept either on any host.
    let rel: PathBuf = name.split(['\\', '/']).filter(|c| !c.is_empty()).collect();
    let prj = if Path::new(&name).is_absolute() || name.starts_with("\\\\") {
        PathBuf::from(&name)
    } else {
        folder(geometry).join(rel.strip_prefix(".").unwrap_or(&rel))
    };
    let unusable = |why: String| Resolved {
        projection: None,
        #[cfg(feature = "hdf5")]
        invalid_wkt: false,
        warning: Some(format!(
            "{why}; the standalone geometry HDF has no Projection attribute"
        )),
    };
    let raw = match std::fs::read(&prj) {
        Ok(b) => b,
        Err(e) => {
            return Ok(unusable(format!(
                "{} names projection file {name:?}, which cannot be read ({}: {e})",
                rasmap.display(),
                prj.display()
            )));
        }
    };
    let wkt = text::decode(&raw).trim().to_string();
    #[cfg(feature = "hdf5")]
    let valid = is_valid_source_wkt(&wkt);
    #[cfg(not(feature = "hdf5"))]
    let valid = looks_like_wkt(&wkt);
    if !valid {
        return Ok(Resolved {
            #[cfg(feature = "hdf5")]
            invalid_wkt: true,
            ..unusable(format!(
                "{}: the projection file named by {} does not describe a supported WKT coordinate system",
                prj.display(),
                rasmap.display()
            ))
        });
    }
    Ok(Resolved {
        projection: Some(Projection {
            wkt,
            source: "rasmap",
            path: prj,
            rasmap: Some(rasmap),
        }),
        warning: None,
        #[cfg(feature = "hdf5")]
        invalid_wkt: false,
    })
}

/// A projection found for the output, or none, with a warning when a source
/// named one that could not be used.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Resolved {
    pub projection: Option<Projection>,
    pub warning: Option<String>,
    #[cfg(feature = "hdf5")]
    pub(crate) invalid_wkt: bool,
}

/// The projection for a standalone output: the source HDF's, else the
/// project `.rasmap`'s (see the module docs).
pub fn resolve(
    geometry: &Path,
    source_hdf_projection: Option<(String, PathBuf)>,
) -> Result<Resolved, PipelineError> {
    if let Some((wkt, path)) = source_hdf_projection
        && !wkt.trim().is_empty()
    {
        return Ok(Resolved {
            projection: Some(Projection {
                wkt,
                source: "source_hdf",
                path,
                rasmap: None,
            }),
            warning: None,
            #[cfg(feature = "hdf5")]
            invalid_wkt: false,
        });
    }
    from_rasmap(geometry)
}

#[cfg(test)]
mod tests {
    use super::*;

    const WKT: &str = r#"PROJCS["NAD83 / Texas South Central (ftUS)",GEOGCS["GCS_North_American_1983",DATUM["D_North_American_1983",SPHEROID["GRS_1980",6378137.0,298.257222101]],PRIMEM["Greenwich",0.0],UNIT["Degree",0.0174532925199433]],PROJECTION["Lambert_Conformal_Conic"],PARAMETER["False_Easting",1968500.0],PARAMETER["False_Northing",13123333.333],PARAMETER["Central_Meridian",-99.0],PARAMETER["Standard_Parallel_1",30.2833333333333],PARAMETER["Standard_Parallel_2",28.3833333333333],PARAMETER["Latitude_Of_Origin",27.8333333333333],UNIT["US survey foot",0.304800609601219]]"#;

    #[test]
    fn rasmap_filename_parsed() {
        let x = r#"<RASMapper><RASProjectionFilename Filename=".\Cummins2D.projection.prj" /><Features>"#;
        assert_eq!(
            rasmap_projection_filename(x).as_deref(),
            Some(r".\Cummins2D.projection.prj")
        );
        assert_eq!(rasmap_projection_filename("<RASMapper/>"), None);
        assert_eq!(
            rasmap_projection_filename(r#"<RASProjectionFilename Filename="" />"#),
            None
        );
        assert_eq!(
            rasmap_projection_filename(r#"<RASProjectionFilename Filename='a &amp; b.prj'/>"#)
                .as_deref(),
            Some("a & b.prj")
        );
    }

    #[test]
    fn classification_layers_are_listed_by_name() {
        let x = r#"<RASMapper><Geometries>
            <Layer Name="Geo" Type="RASGeometry" Filename=".\P.g01.hdf">
              <Layer Type="RasLandCoverRegions" Checked="True" /></Layer></Geometries>
            <MapLayers>
              <Layer Name="Land &amp; Cover" Type="LandCoverLayer" Filename=".\lc.hdf">
                <Layer Name="Classification Polygons" Type="LandCoverClassificationLayer" /></Layer>
              <Layer Type='LandCoverLayer' ShortName="no" Name='Soils'></Layer>
              <Layer Name="" Type="LandCoverLayer" />
            </MapLayers></RASMapper>"#;
        assert_eq!(rasmap_classification_layers(x), ["Land & Cover", "Soils"]);
        assert!(rasmap_classification_layers("<RASMapper/><Layer ").is_empty());
        // Any XML whitespace after the element name, and `>` in a quoted value.
        let x = "<Layer\nName=\"NLCD\"\r\n\tType=\"LandCoverLayer\" />\
            <Layer\tName='Depth > 5\"' Type='LandCoverLayer'></Layer>\
            <Layers Name=\"no\" Type=\"LandCoverLayer\" />\
            <Layer Type=\"LandCoverLayer\" Filename=\"a>b\" Name=\"Soils\"/>";
        let names = ["NLCD", "Depth > 5\"", "Soils"];
        assert_eq!(rasmap_classification_layers(x), names);
    }

    #[test]
    fn wkt_detection_and_name() {
        assert!(looks_like_wkt(WKT));
        assert!(looks_like_wkt(" projcrs[\"x\"]"));
        assert!(!looks_like_wkt("Proj Title=Muncie"));
        assert_eq!(
            wkt_name(WKT).as_deref(),
            Some("NAD83 / Texas South Central (ftUS)")
        );
    }

    fn tmpdir(tag: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!(
            "fast-mesh-proj-{tag}-{}-{:?}",
            std::process::id(),
            std::thread::current().id()
        ));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        d
    }

    #[test]
    fn resolves_from_rasmap_then_source_hdf_wins() {
        let d = tmpdir("ok");
        std::fs::write(d.join("P.g01"), "Geom Title=x\n").unwrap();
        std::fs::write(
            d.join("p.rasmap"),
            r#"<RASMapper><RASProjectionFilename Filename=".\gis\P.prj" /></RASMapper>"#,
        )
        .unwrap();
        std::fs::create_dir_all(d.join("gis")).unwrap();
        std::fs::write(d.join("gis").join("P.prj"), format!("{WKT}\r\n")).unwrap();
        let r = resolve(&d.join("P.g01"), None).unwrap();
        assert_eq!(r.warning, None);
        let p = r.projection.unwrap();
        assert_eq!(p.source, "rasmap");
        assert_eq!(p.wkt, WKT);
        let h = resolve(
            &d.join("P.g01"),
            Some(("GEOGCS[\"x\"]".into(), d.join("P.g01.hdf"))),
        )
        .unwrap()
        .projection
        .unwrap();
        assert_eq!(h.source, "source_hdf");
        // An empty source attribute falls through to the rasmap.
        let e = resolve(&d.join("P.g01"), Some((" ".into(), d.join("P.g01.hdf"))))
            .unwrap()
            .projection
            .unwrap();
        assert_eq!(e.source, "rasmap");
        let _ = std::fs::remove_dir_all(&d);
    }

    #[test]
    fn missing_or_bad_projection_file_warns() {
        let d = tmpdir("bad");
        std::fs::write(d.join("P.g01"), "").unwrap();
        std::fs::write(
            d.join("P.rasmap"),
            r#"<RASProjectionFilename Filename="missing.prj" />"#,
        )
        .unwrap();
        let r = resolve(&d.join("P.g01"), None).unwrap();
        assert!(r.projection.is_none());
        assert!(r.warning.unwrap().contains("cannot be read"));
        std::fs::write(d.join("missing.prj"), "not a projection").unwrap();
        let r = resolve(&d.join("P.g01"), None).unwrap();
        assert!(r.projection.is_none());
        assert!(r.warning.unwrap().contains("WKT coordinate system"));
        // Another project's rasmap is not consulted.
        let _ = std::fs::remove_file(d.join("P.rasmap"));
        std::fs::write(
            d.join("Other.rasmap"),
            r#"<RASProjectionFilename Filename="missing.prj" />"#,
        )
        .unwrap();
        assert_eq!(
            resolve(&d.join("P.g01"), None).unwrap(),
            Resolved::default()
        );
        let _ = std::fs::remove_dir_all(&d);
    }
}
