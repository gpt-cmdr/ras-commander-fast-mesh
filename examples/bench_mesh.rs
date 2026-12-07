//! Stage-timing bench for topology build, table derivation, and validation.
//!
//! Generates synthetic N×N quad grids at HEC-RAS-relevant scales and times
//! `MeshTopology::from_cells`, `table_layout::derive`, and
//! `validate::validate`. Unlike `bench_legacy` (which times the full
//! `legacy_701` pipeline on a reference fixture), this isolates the shared
//! topology/validator stages so CPU work on them has a baseline to beat.
//! Deliberately dependency-free (std::time only).
//!
//! Usage: cargo run --release --example bench_mesh [grid_n ...]
//! Default grid sizes: 100 (10k cells), 316 (~100k), 707 (~500k).

use ras_commander_fast_mesh::table_layout;
use ras_commander_fast_mesh::topology::MeshTopology;
use ras_commander_fast_mesh::validate::{self, ValidationOptions};
use std::hint::black_box;
use std::time::{Duration, Instant};

type GridParts = (Vec<[f64; 2]>, Vec<Vec<u32>>, Vec<[f64; 2]>);

/// N×N grid of unit quads on an (N+1)×(N+1) lattice at state-plane-like
/// coordinate magnitudes (so f64 cancellation behaves realistically).
fn grid(n: usize) -> GridParts {
    let (ox, oy) = (2_400_000.0, 650_000.0);
    let w = n + 1;
    let mut fps = Vec::with_capacity(w * w);
    for j in 0..w {
        for i in 0..w {
            fps.push([ox + i as f64 * 50.0, oy + j as f64 * 50.0]);
        }
    }
    let mut cells = Vec::with_capacity(n * n);
    let mut centers = Vec::with_capacity(n * n);
    for j in 0..n {
        for i in 0..n {
            let p = (j * w + i) as u32;
            cells.push(vec![p, p + 1, p + w as u32 + 1, p + w as u32]);
            centers.push([ox + (i as f64 + 0.5) * 50.0, oy + (j as f64 + 0.5) * 50.0]);
        }
    }
    (fps, cells, centers)
}

fn main() {
    let sizes: Vec<usize> = {
        let args: Vec<usize> = std::env::args()
            .skip(1)
            .filter_map(|a| a.parse().ok())
            .collect();
        if args.is_empty() {
            vec![100, 316, 707]
        } else {
            args
        }
    };
    println!(
        "{:>6} {:>10} {:>10} {:>10} | {:>9} {:>9} {:>9} | {:>10} {:>10} {:>10}",
        "n",
        "cells",
        "faces",
        "facepts",
        "build ms",
        "derive ms",
        "valid ms",
        "build k/s",
        "derive k/s",
        "valid k/s"
    );
    for &n in &sizes {
        let (fps, cells, centers) = grid(n);
        let n_cells = cells.len();
        let reps = if n_cells > 200_000 { 3 } else { 5 };

        // Fixture clones are prepared outside the timed interval: at 707
        // the `cells` clone alone copies ~500k inner Vecs, which would
        // otherwise dominate the reported `from_cells` time.
        let mut t_build = Duration::MAX;
        for _ in 0..reps {
            let (f, c, ce) = (fps.clone(), cells.clone(), centers.clone());
            let t = Instant::now();
            let built = MeshTopology::from_cells(f, c, ce).unwrap();
            t_build = t_build.min(t.elapsed());
            black_box(built);
        }
        let mesh = MeshTopology::from_cells(fps, cells, centers).unwrap();
        // Results stay alive until after `elapsed()` so dropping them is
        // not counted in the timed interval either.
        let mut t_derive = Duration::MAX;
        for _ in 0..reps {
            let t = Instant::now();
            let tables = table_layout::derive(&mesh).unwrap();
            t_derive = t_derive.min(t.elapsed());
            black_box(tables);
        }
        let opts = ValidationOptions::default();
        let mut t_valid = Duration::MAX;
        for _ in 0..reps {
            let t = Instant::now();
            let report = validate::validate(&mesh, &opts);
            t_valid = t_valid.min(t.elapsed());
            black_box(report);
        }
        let rate = |d: Duration| n_cells as f64 / d.as_secs_f64() / 1e3;
        println!(
            "{:>6} {:>10} {:>10} {:>10} | {:>9.1} {:>9.1} {:>9.1} | {:>10.0} {:>10.0} {:>10.0}",
            n,
            n_cells,
            mesh.faces.len(),
            mesh.facepoints.len(),
            t_build.as_secs_f64() * 1e3,
            t_derive.as_secs_f64() * 1e3,
            t_valid.as_secs_f64() * 1e3,
            rate(t_build),
            rate(t_derive),
            rate(t_valid),
        );
        // Sanity: synthetic grid must validate clean or timings are meaningless.
        let r = validate::validate(&mesh, &opts);
        assert_eq!(r.error_count(), 0, "grid {n} errors: {:?}", r.findings);
    }
}
