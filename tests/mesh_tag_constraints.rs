#[path = "support/mesh_tags.rs"]
mod support;

use ras_commander_fast_mesh::face_centric::{FaceCentricInput, RegionType};
use ras_commander_fast_mesh::geom::Point;
use ras_commander_fast_mesh::gtext;
use ras_commander_fast_mesh::pipeline::{self, MeshedArea, PipelineError, lines::SourceFeatures};
use serde_json::Value;
use support::{BOX, area, line, request};

fn mesh(data: &str) -> Result<MeshedArea, PipelineError> {
    let g = gtext::parse(data).unwrap();
    let src = SourceFeatures::unavailable("no HDF");
    let mut areas = pipeline::mesh_geometry(&g, &request("synthetic.g01"), &src)?;
    assert_eq!(areas.len(), 1);
    let area = areas.pop().unwrap();
    assert_eq!(
        area.validation.error_count(),
        0,
        "{:?}",
        area.validation.counts
    );
    Ok(area)
}

fn input(area: &MeshedArea) -> FaceCentricInput {
    let bytes = &area.derived_conceptual.as_ref().unwrap().bytes;
    FaceCentricInput::from_json(std::str::from_utf8(bytes).unwrap()).unwrap()
}

fn audit(area: &MeshedArea) -> &Value {
    &area.info["derivation"]["tags"]
}

fn bank(name: &str, x: [f64; 2], y: f64) -> String {
    line(name, [x[0], y], [x[1], y], 20)
}

fn channel() -> String {
    bank("South [ch:A dl=10 nt=4]", [20., 180.], 45.) + &bank("North [ch:A]", [20., 180.], 85.)
}

fn count_surface_faces(area: &MeshedArea, test: impl Fn(Point) -> bool) -> usize {
    let mesh = &area.export.mesh;
    mesh.faces
        .iter()
        .filter(|face| {
            test(mesh.facepoints[face.a as usize]) && test(mesh.facepoints[face.b as usize])
        })
        .count()
}

#[test]
fn parallel_channel_ends_stay_disjoint() {
    let data = area("Box", BOX, 20, 20)
        + &bank("Main south [ch:M dl=20 nt=4]", [10., 190.], 25.)
        + &bank("Main north [ch:M]", [10., 190.], 55.)
        + &bank("Side south [ch:T dl=20 nt=2]", [30., 170.], 59.)
        + &bank("Side north [ch:T]", [30., 170.], 64.);
    let m = mesh(&data).unwrap();
    let t = audit(&m);
    assert_eq!(t["parsed"].as_array().unwrap().len(), 4);
    assert_eq!(t["rejected"], serde_json::json!([]));
    assert_eq!(t["junction_patches"], serde_json::json!([]));
    for channel in t["channels"].as_array().unwrap() {
        assert_eq!(channel["junction_ends"], 0, "{t}");
        assert_eq!(channel["quad_regions"], 1, "{t}");
    }
    assert!(count_surface_faces(&m, |[x, y]| y == 64. && (30. ..=170.).contains(&x)) > 0);
}

#[test]
fn tagged_line_precedes_coincident_and_partly_overlapping_survey_lines() {
    let box_text = area("Box", BOX, 20, 20);
    let divide = "Divide [div ds=5]";
    let tagged = bank(divide, [30., 170.], 60.);
    let alone = mesh(&(box_text.clone() + &tagged)).unwrap();
    let coincident =
        mesh(&(box_text.clone() + &bank("Survey", [30., 170.], 60.) + &tagged)).unwrap();
    assert_eq!(coincident.export.mesh, alone.export.mesh);
    assert_eq!(
        coincident.info["derivation"]["merged_lines"][0]["name"],
        "Survey"
    );
    assert!(
        coincident.info["derivation"]["merged_lines"][0]["onto"]
            .as_str()
            .unwrap()
            .contains(divide)
    );
    let partial = mesh(&(box_text + &bank("Survey", [10., 100.], 60.) + &tagged)).unwrap();
    assert_eq!(partial.info["derivation"]["fix"]["duplicate_pieces"], 1);
    assert!(count_surface_faces(&partial, |[x, y]| y == 60. && (30. ..=100.).contains(&x)) >= 10);
    let concept = input(&partial);
    assert!(concept.arcs.iter().any(|a| {
        let endpoints =
            [a.from, a.to].map(|id| concept.nodes.iter().find(|n| n.id == id).unwrap().x);
        (endpoints == [30., 100.] || endpoints == [100., 30.])
            && a.spacing == Some(5.)
            && a.follow_exactly == Some(true)
    }));
    for m in [coincident, partial] {
        let t = audit(&m);
        assert_eq!(t["parsed"][0]["name"], divide);
        assert_eq!(t["rejected"], serde_json::json!([]));
        assert!(
            input(&m)
                .arcs
                .iter()
                .any(|a| a.spacing == Some(5.) && a.follow_exactly == Some(true))
        );
    }
}

#[test]
fn coincident_tagged_spacing_conflicts_are_typed() {
    let data = area("Box", BOX, 20, 20)
        + &bank("Divide [div ds=5]", [30., 170.], 60.)
        + &bank("Levee [hg ds=10]", [30., 170.], 60.);
    assert!(matches!(
        mesh(&data),
        Err(PipelineError::Input(m)) if m.contains("tag-conflict") && m.contains("Divide") && m.contains("Levee")
    ));
}

#[test]
fn dangling_tagged_divide_survives_in_a_triangle_patch() {
    let base = area("Box", BOX, 20, 20) + &channel();
    for (tag, a, b) in [
        ("Divide [div ds=5]", [100., 25.], [100., 65.]),
        ("High ground [hg ds=5]", [80., 55.], [120., 55.]),
    ] {
        let m = mesh(&(base.clone() + &line(tag, a, b, 20))).unwrap();
        let t = audit(&m);
        assert_eq!(t["parsed"][2]["name"], tag);
        assert_eq!(t["rejected"], serde_json::json!([]));
        assert_eq!(t["channels"][0]["quad_regions"], 0);
        assert_eq!(t["junction_patches"][0]["rule"], 3);
        assert!(
            input(&m)
                .arcs
                .iter()
                .any(|a| a.spacing == Some(5.) && a.follow_exactly == Some(true))
        );
        assert!(
            count_surface_faces(&m, |[x, y]| {
                if a[0] == b[0] {
                    x == a[0] && (45. ..=65.).contains(&y)
                } else {
                    y == a[1] && (80. ..=120.).contains(&x)
                }
            }) >= 4
        );
    }
}

#[test]
fn wholly_internal_untagged_spur_is_audited_and_pruned() {
    let data = area("Box", BOX, 20, 20) + &channel() + &line("Survey", [80., 55.], [120., 55.], 20);
    let m = mesh(&data).unwrap();
    let t = audit(&m);
    assert_eq!(t["parsed"].as_array().unwrap().len(), 2);
    assert_eq!(t["rejected"][0]["length"], 40.);
    assert_eq!(t["channels"][0]["quad_regions"], 1);
    assert_eq!(t["junction_patches"], serde_json::json!([]));
    assert_eq!(m.validation.count("line_dropped"), 1);
    assert!(m.warnings.iter().any(|w| w.contains("\"Survey\"")));
}

#[test]
fn strip_rejects_a_collapsed_centerline() {
    let name = "Levee [hg ds=10 rep=1 w=15]";
    let data = area("Box", BOX, 20, 20) + &line(name, [30., 20.], [30., 20.], 20);
    assert!(matches!(
        mesh(&data),
        Err(PipelineError::Input(m)) if m.contains("strip-offset-invalid") && m.contains(name)
    ));
}

#[test]
fn strip_rejects_notches_across_offsets_and_end_caps() {
    let across_offset = [
        [0., 0.],
        [200., 0.],
        [200., 120.],
        [120., 120.],
        [120., 60.],
        [80., 60.],
        [80., 120.],
        [0., 120.],
    ];
    let across_cap = [
        [0., 0.],
        [200., 0.],
        [200., 120.],
        [0., 120.],
        [0., 34.],
        [50., 34.],
        [50., 31.],
        [0., 31.],
    ];
    let name = "Levee [hg ds=10 rep=1 w=15]";
    for (ring, y) in [(&across_offset, 50.), (&across_cap, 30.)] {
        let data = area("Box", ring, 20, 20) + &bank(name, [30., 170.], y);
        assert!(matches!(
            mesh(&data),
            Err(PipelineError::Input(m)) if m.contains("strip-offset-invalid") && m.contains(name)
        ));
    }
}

#[test]
fn area_cartesian_tag_uses_dx_for_both_defaults() {
    let data = area("Box", BOX, 20, 10);
    let g = gtext::parse(&data).unwrap();
    let dir = std::env::temp_dir().join(format!("fm-area-cart-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let tags = dir.join("tags.json");
    std::fs::write(
        &tags,
        r#"{"schema":"fast-mesh-tags/v0","areas":{"Box":"[cart]"}}"#,
    )
    .unwrap();
    let mut req = request(dir.join("synthetic.g01"));
    req.tags = Some(tags);
    let result = pipeline::mesh_geometry(&g, &req, &SourceFeatures::unavailable("no HDF"));
    std::fs::remove_dir_all(&dir).unwrap();
    let areas = result.unwrap();
    let m = &areas[0];
    assert_eq!(m.validation.error_count(), 0, "{:?}", m.validation.counts);
    let concept = input(m);
    let region = &concept.regions[0];
    assert_eq!(region.kind, RegionType::Cartesian);
    assert_eq!((region.dx, region.dy), (Some(20.), Some(20.)));
    let t = audit(m);
    assert_eq!(t["parsed"][0]["source"], "sidecar");
    assert_eq!(
        t["parsed"][0]["effect"],
        "Cart { dx: 20.0, dy: 20.0, rot: 0.0 }"
    );
    assert_eq!(t["rejected"], serde_json::json!([]));
}

#[test]
fn tag_defaults_use_area_cell_size_when_near_spacing_is_unset() {
    let data = area("Box", BOX, 20, 10)
        + &bank("Authored [div]", [30., 170.], 40.)
        + &line("Default [hg]", [30., 170.], [30., 90.], 0);
    let m = mesh(&data).unwrap();
    let t = audit(&m);
    assert_eq!(t["parsed"][0]["effect"], "constant FollowExactly arc at 20");
    assert_eq!(t["parsed"][1]["effect"], "constant FollowExactly arc at 10");
    assert_eq!(t["rejected"], serde_json::json!([]));
}

#[test]
fn count_is_shared_by_the_pieces_of_a_split_channel_end() {
    let data = area("Box", BOX, 20, 20)
        + &bank("South [ch:A dl=10 nt=3]", [40., 170.], 40.)
        + &bank("North [ch:A]", [40., 170.], 64.)
        + &bank("Approach", [10., 40.], 52.);
    let m = mesh(&data).unwrap();
    let c = input(&m);
    let x_at = |id| c.nodes.iter().find(|node| node.id == id).unwrap().x;
    let mut counts: Vec<_> = c
        .arcs
        .iter()
        .filter(|a| x_at(a.from) == 40. && x_at(a.to) == 40.)
        .map(|a| a.count)
        .collect();
    counts.sort();
    assert_eq!(counts, [Some(1), Some(2)]);
    assert_eq!(
        count_surface_faces(&m, |[x, y]| x == 40. && (40. ..=64.).contains(&y)),
        3
    );
}

#[test]
fn split_ends_of_a_short_wide_channel_stay_adjustable() {
    // The ends are longer than the banks, so they become the quad's
    // along-channel sides, which must reach equal face counts.
    let data = area("Box", BOX, 20, 20)
        + &bank("South [ch:A dl=10 nt=1]", [80., 100.], 20.)
        + &bank("North [ch:A]", [80., 100.], 100.)
        + &bank("West", [10., 80.], 60.)
        + &bank("East low", [100., 190.], 40.)
        + &bank("East high", [100., 190.], 80.);
    let m = mesh(&data).unwrap();
    assert_eq!(audit(&m)["channels"][0]["quad_regions"], 1, "{}", audit(&m));
    let west = count_surface_faces(&m, |[x, y]| x == 80. && (20. ..=100.).contains(&y));
    let east = count_surface_faces(&m, |[x, y]| x == 100. && (20. ..=100.).contains(&y));
    assert_eq!(west, east);
}

#[test]
fn adjustable_split_ends_reach_a_neighbouring_quad_across_a_divider() {
    // An ordinary line divides the channel into two quads. Only the east
    // end is split, so the west quad alone would keep fixed counts while
    // the east quad needs adjustable ones; they share the dividing arc.
    let data = area("Box", BOX, 20, 20)
        + &bank("South [ch:A dl=10 nt=1]", [80., 100.], 20.)
        + &bank("North [ch:A]", [80., 100.], 100.)
        + &line("Divider", [90., 10.], [90., 110.], 20)
        + &bank("East low", [100., 190.], 40.)
        + &bank("East high", [100., 190.], 80.);
    let m = mesh(&data).unwrap();
    assert_eq!(audit(&m)["channels"][0]["quad_regions"], 2, "{}", audit(&m));
    let at = |x: f64| count_surface_faces(&m, |[px, py]| px == x && (20. ..=100.).contains(&py));
    assert_eq!(at(80.), at(90.));
    assert_eq!(at(90.), at(100.));
}

#[test]
fn split_ends_and_dividers_mesh_in_small_corridors() {
    // Sweep corridor lengths, divider placements, end splits and cross
    // counts; every combination must mesh with matched quad sides.
    let splits: [&[f64]; 4] = [&[], &[50.], &[40., 80.], &[30., 60., 90.]];
    for length in [20., 40., 100.] {
        let (x0, x1) = (80., 80. + length);
        for dividers in [&[][..], &[0.5][..], &[0.3, 0.7][..]] {
            for west in splits {
                for east in splits {
                    for nt in [1, 2, 4] {
                        let mut data = area("Box", BOX, 20, 20)
                            + &bank(&format!("South [ch:A dl=10 nt={nt}]"), [x0, x1], 20.)
                            + &bank("North [ch:A]", [x0, x1], 100.);
                        for (i, f) in dividers.iter().enumerate() {
                            let x = (x0 + f * length).round();
                            data += &line(&format!("Divider {i}"), [x, 10.], [x, 110.], 20);
                        }
                        for (i, &y) in west.iter().enumerate() {
                            data += &bank(&format!("West {i}"), [10., x0], y);
                        }
                        for (i, &y) in east.iter().enumerate() {
                            data += &bank(&format!("East {i}"), [x1, 190.], y);
                        }
                        let case = format!(
                            "length={length} dividers={dividers:?} west={west:?} east={east:?} nt={nt}"
                        );
                        let m = mesh(&data).unwrap_or_else(|e| panic!("{case}: {e:?}"));
                        assert_eq!(
                            audit(&m)["channels"][0]["quad_regions"],
                            dividers.len() + 1,
                            "{case}: {}",
                            audit(&m)
                        );
                    }
                }
            }
        }
    }
}

#[test]
fn sparse_samples_do_not_merge_a_survey_into_a_bent_tagged_arc() {
    let data = area("Box", BOX, 20, 20)
        + &bank("Survey", [20., 180.], 80.)
        + "BreakLine Name=Divide [div ds=5]\nBreakLine CellSize Min=20\nBreakLine Polyline= 5\n";
    let mut data = data;
    for [x, y] in [[20, 80], [60, 100], [100, 80], [140, 100], [180, 80]] {
        use std::fmt::Write;
        write!(data, "{x:>16}{y:>16}").unwrap();
    }
    data.push_str("\n\n");
    let m = mesh(&data).unwrap();
    assert!(count_surface_faces(&m, |[x, y]| y == 80. && (20. ..=180.).contains(&x)) > 0);
    assert_eq!(m.info["derivation"]["merged_lines"], serde_json::json!([]));
}

#[test]
fn strip_offsets_cannot_replace_an_unrelated_tagged_line() {
    let data = area("Box", BOX, 20, 20)
        + &bank("Divide [div ds=5]", [30., 170.], 75.)
        + &bank("Levee [hg ds=10 rep=1 w=15]", [30., 170.], 60.);
    assert!(matches!(
        mesh(&data),
        Err(PipelineError::Input(m)) if m.contains("tag-conflict") && m.contains("Divide") && m.contains("Levee")
    ));
}
