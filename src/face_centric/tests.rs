//! End-to-end tests: generated meshes must validate without errors.

use super::*;
use crate::validate::{self, ValidationOptions};

fn parse(text: &str) -> FaceCentricInput {
    FaceCentricInput::from_json(text).unwrap()
}

fn check(m: &FaceCentricMesh) {
    let r = validate::validate(&m.topology, &ValidationOptions::default());
    assert_eq!(r.error_count(), 0, "{:?}", r.findings);
    assert_eq!(r.count("center_outside_cell"), 0, "{:?}", r.findings);
    assert_eq!(r.count("non_convex_cell"), 0, "{:?}", r.findings);
    assert_eq!(m.quality.centers_outside, 0);
    crate::table_layout::derive(&m.topology).unwrap();
}

fn area_sum(m: &FaceCentricMesh) -> f64 {
    (0..m.topology.n_real_cells())
        .map(|c| geom::signed_area(&m.topology.ring_points(c)))
        .sum()
}

const SQUARE: &str = r#"{
  "schema": "face-centric-input/v0",
  "options": {"default_spacing": 10.0},
  "nodes": [{"id": 1, "x": 0, "y": 0}],
  "arcs": [{"id": 1, "from": 1, "to": 1, "vertices": [[100, 0], [100, 100], [0, 100]]}]
}"#;

#[test]
fn square_triangular_region() {
    let m = generate(&parse(SQUARE)).unwrap();
    check(&m);
    assert!((area_sum(&m) - 10_000.0).abs() < 1e-6);
    // Faces along the arc are exactly the discretized arc chords: 40 perimeter faces.
    assert_eq!(m.topology.n_ghost_cells(), 40);
    assert_eq!(m.quality.triangles, m.quality.cells);
    assert!(
        m.quality.triangle_min_angle_deg.min > 20.0,
        "{:?}",
        m.quality
    );
    assert!(m.quality.growth_ratio.max < 3.0, "{:?}", m.quality);
}

#[test]
fn ras2025_qualified_paving_and_effective_controls() {
    let mut input = parse(include_str!(
        "../../examples/face_centric/ras2025/tri_square.json"
    ));
    let legacy = generate(&input).unwrap();
    assert!(
        legacy
            .equivalence_reasons
            .contains(&"ras2025-legacy-arc-rules")
    );

    input.options.arc_rules = input::ArcRules::Ras2025;
    for recipe in ["", "Default()"] {
        input.options.recipe = recipe.into();
        let mesh = generate(&input).unwrap();
        assert_eq!(mesh.stats.ras_paved_regions, 1);
        assert!(
            mesh.equivalence_reasons.is_empty(),
            "{:?}",
            mesh.equivalence_reasons
        );
    }

    input.options.recipe = "Orthogonalize(3)".into();
    input.options.center_rule = input::CenterRule::Orthogonal;
    input.options.fix_conceptual = true;
    input.options.fix_tolerance = Some(0.001);
    input.options.merge_triangles = true;
    let mesh = generate(&input).unwrap();
    for reason in [
        "ras2025-custom-recipe",
        "ras2025-center-override",
        "ras2025-conceptual-repair",
        "ras2025-triangle-merge-override",
    ] {
        assert!(
            mesh.equivalence_reasons.contains(&reason),
            "{:?}",
            mesh.equivalence_reasons
        );
    }
}

#[test]
fn ras2025_fallback_paving_and_default_recipe_are_reported() {
    for source in [
        include_str!("../../examples/face_centric/square_hole.json"),
        include_str!("../../examples/face_centric/graded_breakline.json"),
    ] {
        let mut input = parse(source);
        input.options.recipe = "Default()".into();
        let mesh = generate(&input).unwrap();
        assert_eq!(mesh.stats.ras_paved_regions, 0);
        assert!(mesh.stats.front_seeds > 0);
        assert!(
            mesh.equivalence_reasons
                .contains(&"ras2025-triangular-fallback")
        );
        assert!(
            mesh.equivalence_reasons
                .contains(&"ras2025-default-recipe-fallback")
        );
    }
}

#[test]
fn deterministic_and_translation_tolerant() {
    let a = generate(&parse(SQUARE)).unwrap();
    let b = generate(&parse(SQUARE)).unwrap();
    assert_eq!(a.topology, b.topology);
    let far = SQUARE
        .replace(r#""x": 0, "y": 0"#, r#""x": 2000000, "y": 300000"#)
        .replace(
            "[[100, 0], [100, 100], [0, 100]]",
            "[[2000100, 300000], [2000100, 300100], [2000000, 300100]]",
        );
    let c = generate(&parse(&far)).unwrap();
    check(&c);
    assert_eq!(c.topology.cells, a.topology.cells);
    assert_eq!(c.topology.facepoints[0], [2_000_000.0, 300_000.0]);
}

#[test]
fn hole_and_internal_arc() {
    let text = r#"{
      "schema": "face-centric-input/v0",
      "options": {"default_spacing": 10.0},
      "nodes": [{"id": 1, "x": 0, "y": 0}, {"id": 2, "x": 40, "y": 40},
                {"id": 3, "x": 10, "y": 80}, {"id": 4, "x": 40, "y": 85}],
      "arcs": [
        {"id": 1, "from": 1, "to": 1, "vertices": [[100, 0], [100, 100], [0, 100]]},
        {"id": 2, "from": 2, "to": 2, "vertices": [[60, 40], [60, 60], [40, 60]], "spacing": 5},
        {"id": 3, "from": 3, "to": 4, "spacing": 5}
      ],
      "regions": [{"name": "island", "seed": [50, 50], "type": "hole"}]
    }"#;
    let m = generate(&parse(text)).unwrap();
    check(&m);
    assert!((area_sum(&m) - (10_000.0 - 400.0)).abs() < 1e-6);
    let r = validate::validate(&m.topology, &ValidationOptions::default());
    assert_eq!(r.count("holes"), 1);
    // The internal arc's chords are faces between two real cells.
    let fp = &m.topology.facepoints;
    let on_internal = m.topology.faces.iter().filter(|f| {
        let (a, b) = (fp[f.a as usize], fp[f.b as usize]);
        let on = |p: Point| {
            (p[1] - (80.0 + (p[0] - 10.0) / 6.0)).abs() < 1e-9 && (10.0..=40.0).contains(&p[0])
        };
        on(a) && on(b) && !m.topology.is_ghost(f.cell1)
    });
    assert_eq!(on_internal.count(), 6); // length 30.4 / 5 -> 6 faces
    assert_eq!(m.regions.iter().filter(|r| r.kind == "hole").count(), 1);
}

#[test]
fn cartesian_region_with_transition() {
    let text = r#"{
      "schema": "face-centric-input/v0",
      "options": {"default_spacing": 10.0},
      "nodes": [{"id": 1, "x": 0, "y": 0}, {"id": 2, "x": 100, "y": 0},
                {"id": 3, "x": 100, "y": 100}, {"id": 4, "x": 0, "y": 100},
                {"id": 5, "x": 200, "y": 0}, {"id": 6, "x": 200, "y": 100}],
      "arcs": [
        {"id": 1, "from": 1, "to": 2}, {"id": 2, "from": 2, "to": 3},
        {"id": 3, "from": 3, "to": 4}, {"id": 4, "from": 4, "to": 1},
        {"id": 5, "from": 2, "to": 5, "spacing": 20}, {"id": 6, "from": 5, "to": 6, "spacing": 20},
        {"id": 7, "from": 6, "to": 3, "spacing": 20}
      ],
      "regions": [
        {"seed": [50, 50], "type": "cartesian", "dx": 10, "dy": 5, "rotation_deg": 20, "origin": [50, 50]},
        {"seed": [150, 50], "type": "triangular"}
      ]
    }"#;
    let m = generate(&parse(text)).unwrap();
    check(&m);
    assert!((area_sum(&m) - 20_000.0).abs() < 1e-6);
    assert!(m.stats.cartesian_quads > 50, "{:?}", m.stats);
    let structured = m
        .cell_kind
        .iter()
        .filter(|k| **k == CellKind::Structured)
        .count();
    assert_eq!(structured, m.stats.cartesian_quads);
    // Structured cells are rectangles 10 x 5, orthogonal by construction.
    for (c, k) in m.cell_kind.iter().enumerate() {
        if *k == CellKind::Structured {
            let a = geom::signed_area(&m.topology.ring_points(c));
            assert!((a - 50.0).abs() < 1e-6);
        }
    }
}

#[test]
fn quad_channel_region() {
    // Curved channel: bank arcs with 12 and 9 faces; the along count is the
    // local harmonic mean of the bank counts (about 10.3), ends 3 faces.
    let text = r#"{
      "schema": "face-centric-input/v0",
      "options": {"default_spacing": 10.0},
      "nodes": [{"id": 1, "x": 0, "y": 0}, {"id": 2, "x": 120, "y": 0},
                {"id": 3, "x": 120, "y": 30}, {"id": 4, "x": 0, "y": 30}],
      "arcs": [
        {"id": 1, "from": 1, "to": 2, "vertices": [[60, -10]]},
        {"id": 2, "from": 2, "to": 3, "count": 3},
        {"id": 3, "from": 3, "to": 4, "vertices": [[60, 20]], "spacing": 14},
        {"id": 4, "from": 4, "to": 1, "count": 3}
      ],
      "regions": [{"seed": [60, 10], "type": "quad"}]
    }"#;
    let m = generate(&parse(text)).unwrap();
    check(&m);
    assert_eq!(m.stats.quad_region_cells, 30, "{:?}", m.stats);
    assert_eq!(m.quality.triangles, 0);
    assert!(m.stats.count_adjustments >= 1);
    assert_eq!(m.stats.quad_harmonic_counts, 1);
}

#[test]
fn quad_corners_from_smallest_angles() {
    // Six arcs; the four 90-degree corners are chosen, the two straight joints are not.
    let text = r#"{
      "schema": "face-centric-input/v0",
      "options": {"default_spacing": 10.0},
      "nodes": [{"id": 1, "x": 0, "y": 0}, {"id": 2, "x": 50, "y": 0}, {"id": 3, "x": 100, "y": 0},
                {"id": 4, "x": 100, "y": 30}, {"id": 5, "x": 40, "y": 30}, {"id": 6, "x": 0, "y": 30}],
      "arcs": [
        {"id": 1, "from": 1, "to": 2}, {"id": 2, "from": 2, "to": 3}, {"id": 3, "from": 3, "to": 4},
        {"id": 4, "from": 4, "to": 5}, {"id": 5, "from": 5, "to": 6}, {"id": 6, "from": 6, "to": 1}
      ],
      "regions": [{"seed": [50, 15], "type": "quad"}]
    }"#;
    let m = generate(&parse(text)).unwrap();
    check(&m);
    assert_eq!(m.stats.quad_region_cells, 30); // 10 x 3
    assert_eq!(m.quality.triangles, 0);
    assert_eq!(m.stats.ras_quad_patches, 0);
    assert!(m.equivalence_reasons.contains(&"ras2025-quad-fallback"));
}

#[test]
fn centroid_center_rule() {
    let text = SQUARE.replace(
        r#""default_spacing": 10.0"#,
        r#""default_spacing": 10.0, "center_rule": "centroid""#,
    );
    let m = generate(&parse(&text)).unwrap();
    check(&m);
    let ring = m.topology.ring_points(0);
    let c = [
        (ring[0][0] + ring[1][0] + ring[2][0]) / 3.0,
        (ring[0][1] + ring[1][1] + ring[2][1]) / 3.0,
    ];
    assert!(geom::distance(c, m.topology.centers[0]) < 1e-9);
}

#[test]
fn merged_triangles_are_convex_quads() {
    let text = SQUARE.replace(
        r#""default_spacing": 10.0"#,
        r#""default_spacing": 10.0, "merge_triangles": true, "merge_threshold": 0.6"#,
    );
    let m = generate(&parse(&text)).unwrap();
    check(&m);
    assert!(m.stats.merged_pairs > 0);
    assert!(m.quality.sides.get(&4).copied().unwrap_or(0) == m.stats.merged_pairs);
    assert!((area_sum(&m) - 10_000.0).abs() < 1e-6);
}

#[test]
fn typed_errors() {
    let crossing = r#"{"schema":"face-centric-input/v0","options":{"default_spacing":1},
      "nodes":[{"id":1,"x":0,"y":0},{"id":2,"x":2,"y":2},{"id":3,"x":0,"y":2},{"id":4,"x":2,"y":0}],
      "arcs":[{"id":1,"from":1,"to":2},{"id":2,"from":3,"to":4}]}"#;
    assert!(matches!(
        generate(&parse(crossing)),
        Err(FcError::ArcIntersection { arc_a: 1, arc_b: 2 })
    ));
    let on_arc = SQUARE.replace(
        r#""arcs""#,
        r#""regions":[{"seed":[0,50],"type":"triangular"}],"arcs""#,
    );
    assert!(matches!(
        generate(&parse(&on_arc)),
        Err(FcError::SeedOnArc { .. })
    ));
    let twice = SQUARE.replace(
        r#""arcs""#,
        r#""regions":[{"seed":[10,50],"type":"triangular"},{"seed":[20,50],"type":"hole"}],"arcs""#,
    );
    assert!(matches!(
        generate(&parse(&twice)),
        Err(FcError::DuplicateAssignment {
            first: 0,
            second: 1
        })
    ));
    let all_hole = SQUARE.replace(
        r#""arcs""#,
        r#""regions":[{"seed":[10,50],"type":"hole"}],"arcs""#,
    );
    assert!(matches!(
        generate(&parse(&all_hole)),
        Err(FcError::NoMeshedRegion)
    ));
    let budget = SQUARE.replace(
        r#""default_spacing": 10.0"#,
        r#""default_spacing": 10.0, "max_points": 100"#,
    );
    assert!(matches!(
        generate(&parse(&budget)),
        Err(FcError::Budget { .. })
    ));
    let open = r#"{"schema":"face-centric-input/v0","options":{"default_spacing":1},
      "nodes":[{"id":1,"x":0,"y":0},{"id":2,"x":2,"y":2}],
      "arcs":[{"id":1,"from":1,"to":2}]}"#;
    assert!(matches!(
        generate(&parse(open)),
        Err(FcError::HangingArc { arc: 1 })
    ));
    let isolated = SQUARE.replace(
        r#"{"id": 1, "x": 0, "y": 0}"#,
        r#"{"id": 1, "x": 0, "y": 0}, {"id": 7, "x": 50, "y": 50}"#,
    );
    assert!(matches!(
        generate(&parse(&isolated)),
        Err(FcError::IsolatedNode { node: 7 })
    ));
    let dup = r#"{"schema":"face-centric-input/v0","options":{"default_spacing":1},
      "nodes":[{"id":1,"x":0,"y":0},{"id":2,"x":0,"y":0}],
      "arcs":[{"id":1,"from":1,"to":2}]}"#;
    assert!(matches!(
        generate(&parse(dup)),
        Err(FcError::DuplicateNodePosition {
            node_a: 1,
            node_b: 2
        })
    ));
}

#[test]
fn examples_generate_and_validate() {
    let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("examples/face_centric");
    let mut n = 0;
    for entry in std::fs::read_dir(&dir).unwrap() {
        let path = entry.unwrap().path();
        if path.extension().is_some_and(|e| e == "json") {
            let text = std::fs::read_to_string(&path).unwrap();
            let m = generate(&parse(&text)).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
            check(&m);
            n += 1;
        }
    }
    assert!(n >= 2);
}

/// Every recipe operation keeps the example meshes valid, area-preserving
/// and deterministic; an invalid recipe is a typed input error.
#[test]
fn recipes_keep_meshes_valid() {
    let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("examples/face_centric");
    let recipe = "SwapEdges(), Smooth(3), SmoothAngles(2), MergeFaces(0.7), RemoveFaces(0.1), \
                  Orthogonalize(2), LimitGrowth(1.5)";
    for name in ["square_hole.json", "floodplain_channel.json"] {
        let text = std::fs::read_to_string(dir.join(name)).unwrap();
        let base = generate(&parse(&text)).unwrap();
        let mut input = parse(&text);
        input.options.recipe = recipe.into();
        let m = generate(&input).unwrap_or_else(|e| panic!("{name}: {e}"));
        check(&m);
        assert!((area_sum(&m) - area_sum(&base)).abs() < 1e-6 * area_sum(&base));
        assert!(m.stats.recipe.smoothed_moves > 0, "{name}");
        assert!(m.quality.cells <= base.quality.cells);
        let again = generate(&input).unwrap();
        assert_eq!(again.topology, m.topology);
    }
    let text = std::fs::read_to_string(dir.join("square_hole.json")).unwrap();
    let mut input = parse(&text);
    input.options.recipe = "Smooth(x)".into();
    assert!(matches!(generate(&input), Err(FcError::InvalidInput(_))));
}

/// Deterministic pseudo-random inputs: generation must return a typed result
/// (never panic), never an internal error, and valid meshes on success.
#[test]
fn random_inputs_never_panic() {
    let mut state: u64 = 0x9E37_79B9_7F4A_7C15;
    let mut rnd = move || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state >> 11) as f64 / (1u64 << 53) as f64
    };
    let (mut ok, mut typed) = (0, 0);
    // FC_RANDOM_CASES raises the case count for local stress runs.
    let cases: usize = std::env::var("FC_RANDOM_CASES")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(150);
    for case in 0..cases {
        let n_nodes = 3 + (rnd() * 6.0) as usize;
        let coords: Vec<(f64, f64)> = (0..n_nodes)
            .map(|_| (rnd() * 100.0, rnd() * 100.0))
            .collect();
        let mut used = vec![false; n_nodes];
        used[0] = true;
        let mut arcs = vec![format!(
            r#"{{"id":1,"from":1,"to":1,"vertices":[[{:.3},{:.3}],[{:.3},{:.3}],[{:.3},{:.3}]]}}"#,
            100.0 + rnd() * 50.0,
            -rnd() * 50.0,
            100.0 + rnd() * 50.0,
            100.0 + rnd() * 50.0,
            -rnd() * 50.0,
            100.0 + rnd() * 50.0
        )];
        for k in 0..(rnd() * 5.0) as usize {
            let (a, b) = (
                (rnd() * n_nodes as f64) as usize,
                (rnd() * n_nodes as f64) as usize,
            );
            used[a] = true;
            used[b] = true;
            arcs.push(format!(
                r#"{{"id":{},"from":{},"to":{},"vertices":[[{:.3},{:.3}]],"bias":{:.2}}}"#,
                k + 2,
                a + 1,
                b + 1,
                rnd() * 100.0,
                rnd() * 100.0,
                0.5 + rnd()
            ));
        }
        let nodes: Vec<String> = (0..n_nodes)
            .filter(|&i| used[i])
            .map(|i| {
                format!(
                    r#"{{"id":{},"x":{:.3},"y":{:.3}}}"#,
                    i + 1,
                    coords[i].0,
                    coords[i].1
                )
            })
            .collect();
        let kinds = ["triangular", "hole", "cartesian", "quad"];
        let kind = kinds[(rnd() * 4.0) as usize % 4];
        let extra = if kind == "cartesian" {
            r#","dx":7,"rotation_deg":13"#
        } else {
            ""
        };
        let text = format!(
            r#"{{"schema":"face-centric-input/v0","options":{{"default_spacing":{:.2},"merge_triangles":{}}},
               "nodes":[{}],"arcs":[{}],
               "regions":[{{"seed":[{:.3},{:.3}],"type":"{kind}"{extra}}}]}}"#,
            8.0 + rnd() * 20.0,
            case % 2 == 0,
            nodes.join(","),
            arcs.join(","),
            rnd() * 100.0,
            rnd() * 100.0
        );
        let input = match FaceCentricInput::from_json(&text) {
            Ok(i) => i,
            Err(_) => {
                typed += 1;
                continue;
            }
        };
        match generate(&input) {
            Ok(m) => {
                check(&m);
                ok += 1;
            }
            Err(FcError::Internal(e)) => panic!("case {case}: internal error {e}\n{text}"),
            Err(_) => typed += 1,
        }
    }
    assert!(ok > 10 && typed > 10, "ok {ok} typed {typed}");
}

/// A dense circular perimeter and a dense curved breakline: faces follow both
/// as polylines and the 7.x tables carry the intermediate points.
#[test]
fn multipoint_faces_follow_arcs() {
    let circle: Vec<String> = (1..64)
        .map(|k| {
            let t = std::f64::consts::TAU * k as f64 / 64.0;
            format!("[{:.6}, {:.6}]", 100.0 * t.cos(), 100.0 * t.sin())
        })
        .collect();
    let wave: Vec<String> = (1..40)
        .map(|k| {
            let x = -60.0 + 3.0 * k as f64;
            format!("[{x:.6}, {:.6}]", 8.0 * (x / 15.0).sin())
        })
        .collect();
    let text = format!(
        r#"{{"schema": "face-centric-input/v0", "options": {{"default_spacing": 15.0}},
        "nodes": [{{"id": 1, "x": 100, "y": 0}}, {{"id": 2, "x": -60, "y": {y0:.6}}}, {{"id": 3, "x": 60, "y": {y1:.6}}}],
        "arcs": [{{"id": 1, "from": 1, "to": 1, "vertices": [{c}]}},
                 {{"id": 2, "from": 2, "to": 3, "spacing": 12, "vertices": [{w}]}}]}}"#,
        y0 = 8.0 * (-4.0f64).sin(),
        y1 = 8.0 * 4.0f64.sin(),
        c = circle.join(", "),
        w = wave.join(", ")
    );
    let m = generate(&parse(&text)).unwrap();
    check(&m);
    assert!(m.stats.curved_faces > 40, "{:?}", m.stats);
    assert_eq!(m.stats.curved_faces, m.quality.curved_faces);
    // Every intermediate point is an input arc vertex.
    let t = crate::table_layout::derive(&m.topology).unwrap();
    let n_pts: usize = m.topology.faces.iter().map(|f| f.interior.len()).sum();
    assert_eq!(t.faces_perimeter.values.len(), n_pts);
    // Ghost centers of curved perimeter faces lie on the circle (polyline midpoint).
    for (fi, f) in m.topology.faces.iter().enumerate() {
        if m.topology.is_ghost(f.cell1) && !f.interior.is_empty() {
            let g = t.cells_center_coordinate[f.cell1 as usize];
            let r = (g[0] * g[0] + g[1] * g[1]).sqrt();
            assert!(
                (r - 100.0).abs() < 0.5,
                "face {fi}: ghost center radius {r}"
            );
        }
    }
    // Following off: straight chords only.
    let straight = generate(&parse(&text.replace(
        r#""from": 1, "to": 1,"#,
        r#""from": 1, "to": 1, "follow_exactly": false,"#,
    )))
    .unwrap();
    check(&straight);
    assert!(straight.stats.curved_faces < m.stats.curved_faces);
}

/// Uniform-size triangular region: the RAS2025 paver gives near-equilateral
/// triangles with faces close to the target size, 938 cells like RAS2025.
#[test]
fn uniform_triangular_region_is_a_lattice() {
    let m = generate(&parse(include_str!(
        "../../examples/face_centric/ras2025/tri_square.json"
    )))
    .unwrap();
    check(&m);
    assert_eq!(m.stats.ras_paved_regions, 1, "{:?}", m.stats);
    assert_eq!(m.quality.cells, 938);
    let q = &m.quality;
    assert!((q.face_length.mean - 50.0).abs() < 2.5, "{q:?}");
    assert!(q.triangle_min_angle_deg.mean > 55.0, "{q:?}");
    // 1e6 ft^2 / equilateral area of side 50 = 924 triangles before boundary effects.
    assert!((900..=980).contains(&q.cells), "{}", q.cells);
}

/// The seed lattice is aligned with the arc at the topmost node that has the
/// longest faces: in a 1000 x 730 rectangle that is the top arc (50 ft faces
/// over 48.67 ft), so lattice rows are horizontal and pass through its
/// facepoints (RAS2025 reference t_rect_730 shows the same lattice).
/// Equilateral apexes stand on the other arcs.
#[test]
fn lattice_follows_anchor_arc() {
    let text = r#"{"schema": "face-centric-input/v0", "options": {"default_spacing": 50.0},
      "nodes": [{"id": 1, "x": 0, "y": 0}, {"id": 2, "x": 1000, "y": 0},
                {"id": 3, "x": 1000, "y": 730}, {"id": 4, "x": 0, "y": 730}],
      "arcs": [{"id": 1, "from": 1, "to": 2}, {"id": 2, "from": 2, "to": 3},
               {"id": 3, "from": 3, "to": 4}, {"id": 4, "from": 4, "to": 1}],
      "regions": [{"seed": [500, 365], "type": "triangular", "max_size": 50}]}"#;
    let m = generate(&parse(text)).unwrap();
    check(&m);
    assert_eq!(m.stats.ras_paved_regions, 1, "{:?}", m.stats);
    // Facepoints on an equilateral lattice of side 50 through (x0, y0) with
    // rows along x (horizontal) or along y (vertical).
    let count = |horizontal: bool, x0: f64, y0: f64| {
        let dy = 50.0 * 3f64.sqrt() / 2.0;
        m.topology
            .facepoints
            .iter()
            .filter(|p| {
                let (u, v) = if horizontal {
                    (p[0] - x0, p[1] - y0)
                } else {
                    (p[1] - y0, p[0] - x0)
                };
                let j = v / dy;
                let jr = j.round();
                let k = (u - if (jr as i64).rem_euclid(2) == 1 {
                    25.0
                } else {
                    0.0
                }) / 50.0;
                p[1] > 1e-6
                    && p[1] < 730.0 - 1e-6
                    && (j - jr).abs() < 1e-9
                    && (k - k.round()).abs() < 1e-9
            })
            .count()
    };
    let (h, v) = (count(true, 1000.0, 730.0), count(false, 0.0, 0.0));
    // The paver reproduces RAS2025's raw paving (251 of 314 on the lattice).
    assert!(h > 230 && h > 4 * v, "horizontal {h}, vertical {v}");
}

/// Facepoints of `m` on the equilateral lattice of side `h` with vertical
/// columns through `(0, 0)` (rows along y), strictly inside `0 < x, y < size`.
fn vertical_lattice_points(m: &FaceCentricMesh, h: f64, size: [f64; 2]) -> usize {
    let dx = h * 3f64.sqrt() / 2.0;
    m.topology
        .facepoints
        .iter()
        .filter(|p| {
            let i = (p[0] / dx).round();
            let shift = if (i as i64).rem_euclid(2) == 1 {
                h / 2.0
            } else {
                0.0
            };
            let j = (p[1] - shift) / h;
            p[0] > 1e-6
                && p[1] > 1e-6
                && p[0] < size[0] - 1e-6
                && p[1] < size[1] - 1e-6
                && (p[0] - i * dx).abs() < 1e-9
                && (j - j.round()).abs() < 1e-9
        })
        .count()
}

/// Paving seeds are RAS2025 raw-paving positions and are not smoothed: the
/// 1000 ft square at size 50 keeps its left-arc lattice (RAS2025 raw: 354
/// lattice points of 430 interior facepoints; v2, which smoothed seeds, kept
/// 150).
#[test]
fn paving_seeds_are_not_smoothed() {
    let m = generate(&parse(include_str!(
        "../../examples/face_centric/ras2025/tri_square.json"
    )))
    .unwrap();
    check(&m);
    let n = vertical_lattice_points(&m, 50.0, [1000.0, 1000.0]);
    assert!(n > 330, "{n} lattice points");
}

/// A floodplain under a finer meandering bank is paved by the RAS2025 paver
/// (front from the boundary, graded toward the 25 ft bank).
#[test]
fn graded_floodplain_is_paved() {
    let text = r#"{"schema": "face-centric-input/v0", "options": {"default_spacing": 40.0},
      "nodes": [{"id": 1, "x": 0, "y": 0}, {"id": 2, "x": 2000, "y": 0},
                {"id": 3, "x": 2000, "y": 400}, {"id": 4, "x": 0, "y": 400}],
      "arcs": [{"id": 1, "from": 1, "to": 2}, {"id": 2, "from": 2, "to": 3},
               {"id": 3, "from": 4, "to": 3, "spacing": 25,
                "vertices": [[500, 430], [1000, 400], [1500, 370]]},
               {"id": 4, "from": 4, "to": 1}],
      "regions": [{"seed": [1000, 100], "type": "triangular", "max_size": 40}]}"#;
    let m = generate(&parse(text)).unwrap();
    check(&m);
    assert_eq!(m.stats.ras_paved_regions, 1, "{:?}", m.stats);
    let q = &m.quality;
    assert!(q.triangle_min_angle_deg.min > 25.0, "{q:?}");
    assert!((q.face_length.mean - 36.0).abs() < 5.0, "{q:?}");
}

/// Quad region whose count across changes from 3 to 6: RAS2025's quad patch
/// (v5) with stitched transition triangles and curvilinear interior faces.
#[test]
fn quad_region_transition_and_curved_faces() {
    let text = r#"{
      "schema": "face-centric-input/v0",
      "options": {"default_spacing": 10.0},
      "nodes": [{"id": 1, "x": 0, "y": 0}, {"id": 2, "x": 200, "y": -15},
                {"id": 3, "x": 200, "y": 45}, {"id": 4, "x": 0, "y": 30}],
      "arcs": [
        {"id": 1, "from": 1, "to": 2, "vertices": [[100, -25]]},
        {"id": 2, "from": 2, "to": 3, "count": 6},
        {"id": 3, "from": 3, "to": 4, "vertices": [[100, 45]]},
        {"id": 4, "from": 4, "to": 1, "count": 3}
      ],
      "regions": [{"seed": [100, 10], "type": "quad"}]
    }"#;
    let m = generate(&parse(text)).unwrap();
    check(&m);
    assert_eq!(m.stats.ras_quad_patches, 1, "{:?}", m.stats);
    assert!(m.stats.quad_transition_triangles > 0, "{:?}", m.stats);
    assert_eq!(m.stats.quad_tfi_fallbacks, 0);
    assert_eq!(m.stats.quad_bank_slides, 1);
    assert_eq!(m.quality.triangles, m.stats.quad_transition_triangles);
    assert!(m.stats.curved_faces > 20, "{:?}", m.stats);
    // Straight interior faces with multipoint = 0.
    let flat = generate(&parse(
        &text.replace(r#""type": "quad"}"#, r#""type": "quad", "multipoint": 0}"#),
    ))
    .unwrap();
    check(&flat);
    assert!(flat.stats.curved_faces < m.stats.curved_faces);
    assert!(m.quality.orthogonality_deg.mean < 10.0, "{:?}", m.quality);
}

/// A straight quad channel goes through RAS2025's harmonic map, bank march
/// and quad patch (v5): 80 x 8 quads (RAS2025 `b_str`), the same with its
/// default recipe, and straight banks stay on the bank lines.
#[test]
fn straight_quad_channel_uses_ras2025_patch() {
    let text = r#"{"schema": "face-centric-input/v0", "options": {"growth": 0.2},
      "nodes": [{"id": 1, "x": 0, "y": 0}, {"id": 2, "x": 2000, "y": 0},
                {"id": 3, "x": 2000, "y": 200}, {"id": 4, "x": 0, "y": 200}],
      "arcs": [{"id": 1, "from": 1, "to": 2, "spacing": 25}, {"id": 2, "from": 2, "to": 3, "count": 8},
               {"id": 3, "from": 4, "to": 3, "spacing": 25}, {"id": 4, "from": 4, "to": 1, "count": 8}],
      "regions": [{"seed": [1000, 100], "type": "quad", "corners": [1, 2, 3, 4]}]}"#;
    for recipe in ["", "Default()"] {
        let mut spec = parse(text);
        spec.options.recipe = recipe.into();
        let m = generate(&spec).unwrap();
        check(&m);
        assert_eq!(m.stats.ras_quad_banks, 1, "{:?}", m.stats);
        assert_eq!(m.stats.ras_quad_patches, 1, "{:?}", m.stats);
        assert_eq!(m.topology.cells.len(), 640);
        let on_bank = m
            .topology
            .facepoints
            .iter()
            .filter(|p| p[1] == 0.0 || p[1] == 200.0)
            .count();
        assert_eq!(on_bank, 2 * 81);
    }
}

/// Arcs without spacing or count inherit graded sizes from a sized neighbour,
/// capped by the region size (RAS2025 "Unset" arcs).
#[test]
fn unset_arcs_inherit_graded_sizes() {
    let m = generate(&parse(include_str!(
        "../../examples/face_centric/ras2025/unset_arcs.json"
    )))
    .unwrap();
    check(&m);
    assert_eq!(m.stats.inherited_arcs, 3, "{:?}", m.stats);
    // Faces along x = 1000: graded from about 10 up to the region size 50.
    let t = &m.topology;
    let mut right: Vec<(f64, f64)> = t
        .faces
        .iter()
        .enumerate()
        .filter(|(_, f)| t.is_ghost(f.cell1))
        .filter(|(_, f)| {
            [f.a, f.b]
                .iter()
                .all(|&p| (t.facepoints[p as usize][0] - 1000.0).abs() < 1e-9)
        })
        .map(|(i, f)| {
            let y = t.facepoints[f.a as usize][1].min(t.facepoints[f.b as usize][1]);
            (y, t.face_chord_length(i))
        })
        .collect();
    right.sort_by(|a, b| a.0.total_cmp(&b.0));
    assert!((14..=18).contains(&right.len()), "{right:?}");
    assert!(
        right[0].1 < 13.0 && right[right.len() - 1].1 > 45.0,
        "{right:?}"
    );
    // No reachable size: a typed error.
    let e = generate(&parse(
        r#"{"schema": "face-centric-input/v0",
        "nodes": [{"id": 1, "x": 0, "y": 0}],
        "arcs": [{"id": 1, "from": 1, "to": 1, "vertices": [[10, 0], [10, 10], [0, 10]]}]}"#,
    ))
    .unwrap_err();
    assert!(
        matches!(e, FcError::InvalidArcControl { arc: 1, .. }),
        "{e:?}"
    );
}

/// Along-channel count of a curved quad channel by RAS2025's harmonic-mean
/// rule: a 90 degree annulus sector between radii 400 and 600 with 25 ft bank
/// spacing has banks of 25.1 and 37.7 faces; RAS2025 0.1.0.5048 meshes it with
/// 30 (the harmonic mean, 480 x pi / 2 / 25 = 30.2), on both banks.
#[test]
fn curved_channel_along_count_is_harmonic() {
    let arc = |r: f64| -> Vec<[f64; 2]> {
        (1..64)
            .map(|k| {
                let t = std::f64::consts::PI - std::f64::consts::FRAC_PI_2 * k as f64 / 64.0;
                [r * t.cos(), r * t.sin()]
            })
            .collect()
    };
    let spec = serde_json::json!({
        "schema": "face-centric-input/v0",
        "nodes": [{"id": 1, "x": -400.0, "y": 0.0}, {"id": 2, "x": 0.0, "y": 400.0},
                  {"id": 3, "x": 0.0, "y": 600.0}, {"id": 4, "x": -600.0, "y": 0.0}],
        "arcs": [{"id": 1, "from": 1, "to": 2, "spacing": 25.0, "vertices": arc(400.0)},
                 {"id": 2, "from": 2, "to": 3, "count": 8},
                 {"id": 3, "from": 4, "to": 3, "spacing": 25.0, "vertices": arc(600.0)},
                 {"id": 4, "from": 4, "to": 1, "count": 8}],
        "regions": [{"seed": [-353.6, 353.6], "type": "quad", "corners": [1, 2, 3, 4]}]
    });
    let m = generate(&parse(&spec.to_string())).unwrap();
    check(&m);
    assert_eq!(m.stats.quad_harmonic_counts, 1, "{:?}", m.stats);
    assert_eq!(m.quality.cells, 30 * 8);
}

/// RAS2025's Cartesian boundary band (v5): a rotated grid in a rectangle
/// with unset arcs takes the RAS2025 path, keeps grid quads, and re-places
/// the arc facepoints at grid-line crossings.
#[test]
fn ras2025_cartesian_band_rotated_rectangle() {
    let text = r#"{
      "schema": "face-centric-input/v0",
      "options": {"growth": 0.2},
      "nodes": [{"id": 1, "x": 0, "y": 0}, {"id": 2, "x": 1000, "y": 0},
                {"id": 3, "x": 1000, "y": 800}, {"id": 4, "x": 0, "y": 800}],
      "arcs": [{"id": 1, "from": 1, "to": 2}, {"id": 2, "from": 2, "to": 3},
               {"id": 3, "from": 3, "to": 4}, {"id": 4, "from": 4, "to": 1}],
      "regions": [{"seed": [500, 400], "type": "cartesian", "dx": 40, "dy": 40,
                   "rotation_deg": 30}]
    }"#;
    let m = generate(&parse(text)).unwrap();
    check(&m);
    assert!((area_sum(&m) - 800_000.0).abs() < 1e-6);
    assert_eq!(m.stats.ras_cartesian_regions, 1, "{:?}", m.stats);
    assert_eq!(m.stats.ras_cartesian_failures, 0, "{:?}", m.stats);
    assert!(m.stats.cartesian_quads > 300, "{:?}", m.stats);
    let structured = m
        .cell_kind
        .iter()
        .filter(|k| **k == CellKind::Structured)
        .count();
    assert_eq!(structured, m.stats.cartesian_quads);
}

/// Opt-in "Fix Conceptual Mesh": a square crossed by an overshooting
/// breakline is a typed error by default and meshes with `fix_conceptual`,
/// the overshoots removed as hanging arcs.
#[test]
fn fix_conceptual_is_opt_in() {
    let spec = |fix: bool| {
        serde_json::json!({
            "schema": "face-centric-input/v0",
            "options": {"default_spacing": 20.0, "fix_conceptual": fix},
            "nodes": [{"id": 1, "x": 0.0, "y": 0.0}, {"id": 2, "x": 200.0, "y": 0.0},
                      {"id": 3, "x": 200.0, "y": 200.0}, {"id": 4, "x": 0.0, "y": 200.0},
                      {"id": 5, "x": 100.0, "y": -30.0}, {"id": 6, "x": 100.0, "y": 230.0}],
            "arcs": [{"id": 1, "from": 1, "to": 2}, {"id": 2, "from": 2, "to": 3},
                     {"id": 3, "from": 3, "to": 4}, {"id": 4, "from": 4, "to": 1},
                     {"id": 5, "from": 5, "to": 6}],
            "regions": [{"seed": [50.0, 100.0], "type": "triangular", "max_size": 20.0},
                        {"seed": [150.0, 100.0], "type": "triangular", "max_size": 30.0}]
        })
        .to_string()
    };
    assert!(matches!(
        generate(&parse(&spec(false))),
        Err(FcError::ArcIntersection { .. })
    ));
    let m = generate(&parse(&spec(true))).unwrap();
    check(&m);
    let f = m.stats.fix.as_ref().unwrap();
    assert_eq!((f.crossings, f.hanging_arcs_removed), (2, 2), "{f:?}");
    assert_eq!(m.regions.iter().filter(|r| r.cells > 0).count(), 2);
}

/// An arc drawn out and back beside another one: with it, the chords cross.
/// Such a mesh is still made, as up to 0.2.0, without the arc, and the notes
/// name it.
#[test]
fn a_fold_that_breaks_the_mesh_is_left_out_and_named() {
    let spec = |start: f64| {
        serde_json::json!({
            "schema": "face-centric-input/v0",
            "options": {"default_spacing": 200.0, "arc_rules": "ras2025",
                        "fix_conceptual": true, "fix_tolerance": 1e-4},
            "nodes": [{"id": 1, "x": 0.0, "y": 0.0}, {"id": 2, "x": 1000.0, "y": 0.0},
                      {"id": 3, "x": 1000.0, "y": 1000.0}, {"id": 4, "x": 0.0, "y": 1000.0},
                      {"id": 5, "x": start, "y": 500.0}, {"id": 6, "x": 250.0, "y": 400.0},
                      {"id": 7, "x": 250.0, "y": 600.0}],
            "arcs": [{"id": 1, "from": 1, "to": 2}, {"id": 2, "from": 2, "to": 3},
                     {"id": 3, "from": 3, "to": 4}, {"id": 4, "from": 4, "to": 1},
                     {"id": 5, "from": 5, "to": 5, "vertices": [[800.0, 500.0]]},
                     {"id": 6, "from": 6, "to": 7, "vertices": [[199.999, 500.0]]}],
            "regions": []
        })
        .to_string()
    };
    let input = parse(&spec(200.0));
    let (m, notes) = super::generate_noted(&input).unwrap();
    check(&m);
    assert_eq!(notes.left_out.len(), 1);
    assert_eq!(notes.left_out[0].arc, 5);
    let reason = &notes.left_out[0].reason;
    assert!(reason.contains("the mesh fails with it"), "{reason}");
    // The mesh is the one without the arc. Its size depends on the platform.
    let mut without = input;
    without.arcs.retain(|a| a.id != 5);
    without.nodes.retain(|n| n.id != 5);
    let (without, notes) = super::generate_noted(&without).unwrap();
    assert_eq!(notes.left_out, []);
    assert_eq!(m.topology.facepoints, without.topology.facepoints);
    assert_eq!(
        (m.topology.n_real_cells(), m.topology.faces.len()),
        (
            without.topology.n_real_cells(),
            without.topology.faces.len()
        )
    );
    // Where the other arc's chord passes it, the arc is in the mesh.
    let (m, notes) = super::generate_noted(&parse(&spec(300.0))).unwrap();
    assert_eq!(notes.left_out, []);
    let points = &m.topology.facepoints;
    let along = |p: &&crate::geom::Point| p[1] == 500.0 && (300.0..=800.0).contains(&p[0]);
    assert!(points.iter().filter(along).count() >= 3);
}

/// The segment-tree size search returns the ring search's value bit for bit
/// (mixed face lengths, one long face, points near and far, zero growth).
#[test]
fn size_sources_tree_matches_ring_search() {
    let mut seed = 0xD1B5_4A32_D192_ED03u64;
    let mut rnd = move || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        (seed >> 11) as f64 / (1u64 << 53) as f64
    };
    let mut faces: Vec<(crate::geom::Point, crate::geom::Point, f64)> = Vec::new();
    for _ in 0..3000 {
        let a = [rnd() * 400.0 + 800.0, rnd() * 300.0 + 350.0];
        let t = rnd() * std::f64::consts::TAU;
        let l = 1.0 + rnd() * 3.0;
        let b = [a[0] + l * t.cos(), a[1] + l * t.sin()];
        faces.push((a, b, crate::geom::distance(a, b)));
    }
    let a = [0.0, 0.0];
    let b = [0.0, 200.0];
    faces.push((a, b, 50.0));
    let s = super::SizeSources::new(faces);
    // Zero growth makes the ring search visit every ring: few queries there.
    for (g, n) in [(0.15f32 as f64, 300), (0.3, 300), (0.0, 3)] {
        for _ in 0..n {
            let p = [rnd() * 2400.0 - 200.0, rnd() * 1400.0 - 200.0];
            assert_eq!(
                s.eval(p, g).to_bits(),
                s.eval_rings(p, g).to_bits(),
                "{p:?} {g}"
            );
        }
    }
}
