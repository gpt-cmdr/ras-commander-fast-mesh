//! Threaded runs of the `face_centric` mesher give the same mesh as
//! single-threaded ones (the parallel region paving, per-cell steps and
//! merges must not depend on the thread count).
//!
//! - `pinwheel_cycle_is_thread_independent`: PR #102 review (Neon). The
//!   size function's constrained TIN has a 6-triangle walk cycle around the
//!   centre region, so the centre region's first size query fails from the
//!   cursor sequential paving leaves and succeeds from the start cursor. The
//!   parallel result must not be used there. `main` gives 53 cells.
//! - `random_multi_region_meshes_are_thread_independent`: seeded random
//!   multi-region inputs (jittered grids of triangular regions with mixed
//!   arc sizes, unset and floating arcs, both recipes; and pinwheel variants),
//!   each meshed at 8 threads and at 1 thread; the dumps (or errors) must be
//!   identical.

use ras_commander_fast_mesh::face_centric::{self, FaceCentricInput};
use ras_commander_fast_mesh::par;
use serde_json::{Value, json};
use std::f64::consts::PI;

/// The whole result of one run: the dump, or the error text.
fn run(input: &FaceCentricInput, threads: usize) -> Result<(String, usize, usize), String> {
    par::with_threads(threads, || {
        face_centric::generate(input)
            .map(|m| {
                (
                    m.to_json().to_string(),
                    m.topology.n_real_cells(),
                    m.stats.ras_paved_regions,
                )
            })
            .map_err(|e| e.to_string())
    })
}

#[test]
fn pinwheel_cycle_is_thread_independent() {
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/data/face_centric_pinwheel_cycle.json"
    );
    let text = std::fs::read_to_string(path).expect("pinwheel input");
    let input = FaceCentricInput::from_json(&text).expect("valid input");
    let one = run(&input, 1).expect("meshes on one thread");
    let eight = run(&input, 8).expect("meshes on eight threads");
    assert_eq!(one.1, 53, "main meshes this input to 53 cells");
    assert!(one.2 >= 2, "several regions are paved");
    assert_eq!(
        one.0, eight.0,
        "8-thread dump differs from the 1-thread dump"
    );
}

/// xorshift64* (deterministic, no dependency).
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }
    fn unit(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }
    fn range(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * self.unit()
    }
    fn pick(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }
}

/// A `k` x `k` grid of triangular regions on jittered nodes, every grid edge
/// an arc with a random size rule.
fn grid_input(rng: &mut Rng) -> Value {
    let k = 2 + rng.pick(3);
    let cell = 200.0;
    let jit = 0.22 * cell;
    let n = k + 1;
    let mut pts = vec![[0.0f64; 2]; n * n];
    for j in 0..n {
        for i in 0..n {
            let interior_x = i > 0 && i < k;
            let interior_y = j > 0 && j < k;
            let dx = if interior_x {
                rng.range(-jit, jit)
            } else {
                0.0
            };
            let dy = if interior_y {
                rng.range(-jit, jit)
            } else {
                0.0
            };
            pts[j * n + i] = [i as f64 * cell + dx, j as f64 * cell + dy];
        }
    }
    let nodes: Vec<Value> = pts
        .iter()
        .enumerate()
        .map(|(i, p)| json!({"id": i + 1, "x": p[0], "y": p[1]}))
        .collect();
    let mut arcs = Vec::new();
    let mut add = |a: usize, b: usize, rng: &mut Rng| {
        let id = arcs.len() + 1;
        let mut arc = json!({"id": id, "from": a + 1, "to": b + 1});
        match rng.pick(4) {
            0 => arc["spacing"] = json!(rng.range(cell / 9.0, cell / 3.0)),
            1 => arc["count"] = json!(1 + rng.pick(6)),
            _ => {} // unset: inherited sizes
        }
        if rng.pick(3) == 0 {
            arc["constrain_stretching"] = json!("floating");
        }
        arcs.push(arc);
    };
    for j in 0..n {
        for i in 0..k {
            add(j * n + i, j * n + i + 1, rng);
        }
    }
    for j in 0..k {
        for i in 0..n {
            add(j * n + i, (j + 1) * n + i, rng);
        }
    }
    let mut regions = Vec::new();
    for j in 0..k {
        for i in 0..k {
            let c = [
                j * n + i,
                j * n + i + 1,
                (j + 1) * n + i + 1,
                (j + 1) * n + i,
            ];
            let seed = [
                c.iter().map(|&v| pts[v][0]).sum::<f64>() / 4.0,
                c.iter().map(|&v| pts[v][1]).sum::<f64>() / 4.0,
            ];
            regions.push(json!({
                "name": format!("r{}_{}", i, j),
                "type": "triangular",
                "seed": seed,
                "max_size": rng.range(cell / 8.0, cell / 2.5),
                "growth": rng.range(0.05, 0.6),
            }));
        }
    }
    let recipe = if rng.pick(2) == 0 { "" } else { "Default()" };
    json!({
        "schema": "face-centric-input/v0",
        "name": "random multi-region grid (thread-independence test)",
        "options": {"growth": rng.range(0.1, 0.4), "recipe": recipe, "arc_rules": "ras2025"},
        "nodes": nodes,
        "arcs": arcs,
        "regions": regions,
    })
}

/// A variant of the review's pinwheel (random radii, twist and arc counts).
fn pinwheel_input(rng: &mut Rng) -> Value {
    // Small perturbations of the review geometry keep the 6-triangle walk
    // cycle in the size function TIN (the arc counts stay the review's).
    let r = 100.0 * rng.range(0.95, 1.05);
    let r2 = 40.0 * rng.range(0.9, 1.1);
    let big = 500.0 * rng.range(0.9, 1.1);
    let al = rng.range(-24.0, -16.0) * PI / 180.0;
    let ring = |rad: f64, off: f64| -> Vec<[f64; 2]> {
        (0..3)
            .map(|k| {
                let a = 2.0 * PI * k as f64 / 3.0 + off;
                [rad * a.cos(), rad * a.sin()]
            })
            .collect()
    };
    let (v, u, w) = (ring(r, 0.0), ring(big, al), ring(r2, 0.0));
    let m = [0.5 * (v[0][0] + v[1][0]), 0.5 * (v[0][1] + v[1][1])];
    let c = [0.5 * (w[0][0] + w[1][0]), 0.5 * (w[0][1] + w[1][1])];
    let bend = [0.95 * m[0] + 0.05 * c[0], 0.95 * m[1] + 0.05 * c[1]];
    let pts: Vec<[f64; 2]> = v
        .iter()
        .chain(&u)
        .chain(&w)
        .copied()
        .chain([bend])
        .collect();
    let centroid = |ix: &[usize]| -> [f64; 2] {
        [
            ix.iter().map(|&i| pts[i][0]).sum::<f64>() / ix.len() as f64,
            ix.iter().map(|&i| pts[i][1]).sum::<f64>() / ix.len() as f64,
        ]
    };
    let trap0 = [
        0.55 * v[1][0] + 0.35 * w[1][0] + 0.10 * m[0],
        0.55 * v[1][1] + 0.35 * w[1][1] + 0.10 * m[1],
    ];
    let spec: [(usize, usize, bool); 19] = [
        (3, 4, false),
        (4, 5, false),
        (5, 3, false),
        (0, 1, false),
        (1, 2, false),
        (2, 0, false),
        (0, 3, false),
        (1, 4, false),
        (2, 5, false),
        (1, 3, false),
        (2, 4, false),
        (0, 5, false),
        (0, 9, true),
        (9, 6, true),
        (1, 7, false),
        (2, 8, false),
        (6, 7, false),
        (7, 8, false),
        (8, 6, false),
    ];
    let arcs: Vec<Value> = spec
        .iter()
        .enumerate()
        .map(|(i, &(a, b, floating))| {
            let count = if i >= 12 && !(14..=15).contains(&i) {
                4
            } else {
                1
            };
            let mut arc = json!({"id": i + 1, "from": a + 1, "to": b + 1, "count": count});
            if floating {
                arc["constrain_stretching"] = json!("floating");
            }
            arc
        })
        .collect();
    let tri = |name: &str, seed: [f64; 2], size: f64, growth: f64| json!({"name": name, "type": "triangular", "seed": seed, "max_size": size, "growth": growth});
    let regions = vec![
        tri("pin_B0", centroid(&[3, 4, 1]), 1000.0, 0.0),
        tri("pin_A0", centroid(&[1, 0, 3]), 1000.0, 0.0),
        tri("pin_B1", centroid(&[4, 5, 2]), 1000.0, 0.0),
        tri("pin_A1", centroid(&[2, 1, 4]), 1000.0, 0.0),
        tri("pin_B2", centroid(&[5, 3, 0]), 1000.0, 0.0),
        tri("pin_A2", centroid(&[0, 2, 5]), 1000.0, 0.0),
        tri("trap0", trap0, 200.0 * rng.range(0.9, 1.1), 0.0),
        tri(
            "trap1",
            centroid(&[1, 2, 8, 7]),
            200.0 * rng.range(0.9, 1.1),
            0.0,
        ),
        tri(
            "trap2",
            centroid(&[2, 0, 6, 8]),
            200.0 * rng.range(0.9, 1.1),
            0.0,
        ),
        tri(
            "T_center",
            centroid(&[6, 7, 8]),
            40.0 * rng.range(0.8, 1.2),
            rng.range(0.6, 0.9),
        ),
    ];
    let nodes: Vec<Value> = pts
        .iter()
        .enumerate()
        .map(|(i, p)| json!({"id": i + 1, "x": p[0], "y": p[1]}))
        .collect();
    json!({
        "schema": "face-centric-input/v0",
        "name": "random pinwheel (thread-independence test)",
        "options": {"growth": 0.0},
        "nodes": nodes,
        "arcs": arcs,
        "regions": regions,
    })
}

#[test]
fn random_multi_region_meshes_are_thread_independent() {
    let mut rng = Rng(0x9E37_79B9_7F4A_7C15);
    let (mut meshed, mut multi_paved) = (0usize, 0usize);
    for case in 0..96 {
        let doc = if case % 2 == 1 {
            pinwheel_input(&mut rng)
        } else {
            grid_input(&mut rng)
        };
        let text = doc.to_string();
        let Ok(input) = FaceCentricInput::from_json(&text) else {
            continue; // an input the schema refuses is not a meshing case
        };
        let one = run(&input, 1);
        let eight = run(&input, 8);
        match (&one, &eight) {
            (Ok(a), Ok(b)) => {
                assert_eq!(
                    a.0, b.0,
                    "case {case}: 8-thread dump differs\ninput: {text}"
                );
                meshed += 1;
                if a.2 >= 2 {
                    multi_paved += 1;
                }
            }
            (Err(a), Err(b)) => assert_eq!(a, b, "case {case}: errors differ\ninput: {text}"),
            _ => panic!("case {case}: one run failed: {one:?} vs {eight:?}\ninput: {text}"),
        }
    }
    assert!(meshed >= 48, "only {meshed} random cases meshed");
    assert!(
        multi_paved >= 32,
        "only {multi_paved} cases paved several regions in parallel"
    );
}
