//! Differential harness for the ghost-cell center rules.
//!
//! For every ghost cell of every 2D area in the given reference geometry HDFs,
//! evaluates the binary64 rule and the x87 extended-precision rule
//! ([`GhostCenterRule`]) on the stored face polyline and compares both with the
//! stored `Cells Center Coordinate`, bit for bit.
//!
//! ```text
//! cargo run --release --features hdf --example ghost_center_diff -- REF.g01.hdf [MORE.hdf ...]
//! cargo run --release --features hdf --example ghost_center_diff -- @HDFS.txt
//! ```
//!
//! `@FILE` reads one HDF path per line. Every disagreement between the two
//! rules is printed with the rule the reference sides with and the rule the
//! host model predicts: x87 when 32-bit `Ras.exe` meshes the area in process
//! (up to 5500 seeds, `TargetHost::RasExe`), binary64 otherwise. Exit status:
//! 0 when every disagreement sides with the predicted rule and every stored
//! center is reproduced by at least one rule; 2 when a disagreement contradicts
//! the host model (stop and report); 3 when a stored center matches neither
//! rule (both rules agree with each other but not with the reference);
//! 1 on a read error, including an unreadable @FILE list.

use ras_commander_fast_mesh::export::reader;
use ras_commander_fast_mesh::legacy::TargetHost;
use ras_commander_fast_mesh::legacy::mesh_tin::TinArithmetic;
use ras_commander_fast_mesh::table_layout::{GhostCenterRule, ghost_center_of};
use std::path::PathBuf;

#[derive(Default)]
struct Tally {
    ghosts: usize,
    curved: usize,
    binary64_ref: usize,
    x87_ref: usize,
    disagree: usize,
    disagree_x87_side: usize,
    disagree_binary64_side: usize,
    disagree_neither: usize,
    contradicting: usize,
    neither_rule: usize,
}

impl Tally {
    fn add(&mut self, o: &Tally) {
        self.ghosts += o.ghosts;
        self.curved += o.curved;
        self.binary64_ref += o.binary64_ref;
        self.x87_ref += o.x87_ref;
        self.disagree += o.disagree;
        self.disagree_x87_side += o.disagree_x87_side;
        self.disagree_binary64_side += o.disagree_binary64_side;
        self.disagree_neither += o.disagree_neither;
        self.contradicting += o.contradicting;
        self.neither_rule += o.neither_rule;
    }

    fn line(&self) -> String {
        format!(
            "ghosts {} (curved {}) | binary64==ref {} | x87==ref {} | disagree {} \
             (ref=x87 {}, ref=binary64 {}, neither {}; contradicting the host model {}) | matched by neither rule {}",
            self.ghosts,
            self.curved,
            self.binary64_ref,
            self.x87_ref,
            self.disagree,
            self.disagree_x87_side,
            self.disagree_binary64_side,
            self.disagree_neither,
            self.contradicting,
            self.neither_rule
        )
    }
}

fn bits(p: [f64; 2]) -> String {
    format!("{:016x},{:016x}", p[0].to_bits(), p[1].to_bits())
}

fn main() {
    let mut paths: Vec<PathBuf> = Vec::new();
    for a in std::env::args().skip(1) {
        if let Some(list) = a.strip_prefix('@') {
            let text = match std::fs::read_to_string(list) {
                Ok(text) => text,
                Err(e) => {
                    eprintln!("ERROR list file {list}: {e}");
                    std::process::exit(1);
                }
            };
            paths.extend(
                text.lines()
                    .map(str::trim)
                    .filter(|l| !l.is_empty())
                    .map(PathBuf::from),
            );
        } else {
            paths.push(PathBuf::from(a));
        }
    }
    if paths.is_empty() {
        eprintln!("usage: ghost_center_diff REF.hdf [...] | @LIST.txt");
        std::process::exit(1);
    }
    let mut total = Tally::default();
    let mut read_error = false;
    for path in &paths {
        let names = match reader::area_names(path) {
            Ok(n) => n,
            Err(e) => {
                eprintln!("ERROR {}: {e}", path.display());
                read_error = true;
                continue;
            }
        };
        for name in names {
            let area = match reader::read_area(path, &name) {
                Ok(a) => a,
                Err(e) => {
                    eprintln!("ERROR {} [{name}]: {e}", path.display());
                    read_error = true;
                    continue;
                }
            };
            let t = &area.tables;
            let fpc = &area.facepoints_coordinate;
            let seeds = if area.seed_points.is_empty() {
                t.n_real_cells
            } else {
                area.seed_points.len()
            };
            let predicted_x87 =
                TargetHost::RasExe.tin_arithmetic(seeds) == TinArithmetic::X87Extended;
            let predicted = if predicted_x87 { "x87" } else { "binary64" };
            let mut tally = Tally::default();
            for (fi, cells) in t.faces_cell_indexes.iter().enumerate() {
                let g = cells[1];
                if g < 0 || (g as usize) < t.n_real_cells {
                    continue;
                }
                let g = g as usize;
                let [a, b] = t.faces_facepoint_indexes[fi];
                let interior = t.faces_perimeter.row(fi);
                let mut poly = Vec::with_capacity(interior.len() + 2);
                poly.push(fpc[a as usize]);
                poly.extend_from_slice(interior);
                poly.push(fpc[b as usize]);
                let stored = t.cells_center_coordinate[g];
                let d = ghost_center_of(&poly, GhostCenterRule::Binary64);
                let x = ghost_center_of(&poly, GhostCenterRule::X87Ext64);
                let (d_ok, x_ok) = (bits(d) == bits(stored), bits(x) == bits(stored));
                tally.ghosts += 1;
                tally.curved += !interior.is_empty() as usize;
                tally.binary64_ref += d_ok as usize;
                tally.x87_ref += x_ok as usize;
                if !d_ok && !x_ok {
                    tally.neither_rule += 1;
                }
                if bits(d) == bits(x) {
                    if !d_ok {
                        println!(
                            "NOMATCH {} [{name}] cell {g} face {fi} interior {}: ref {} both rules {}",
                            path.display(),
                            interior.len(),
                            bits(stored),
                            bits(d)
                        );
                    }
                    continue;
                }
                tally.disagree += 1;
                let side = match (x_ok, d_ok) {
                    (true, _) => {
                        tally.disagree_x87_side += 1;
                        "ref=x87"
                    }
                    (_, true) => {
                        tally.disagree_binary64_side += 1;
                        "ref=binary64"
                    }
                    _ => {
                        tally.disagree_neither += 1;
                        "ref=neither"
                    }
                };
                let consistent = if predicted_x87 { x_ok } else { d_ok };
                tally.contradicting += !consistent as usize;
                let verdict = if consistent {
                    "consistent with the host model"
                } else {
                    "CONTRADICTS the host model: stop and report"
                };
                println!(
                    "DISAGREE {} [{name}] seeds {seeds} (predicted {predicted}) cell {g} face {fi} \
                     interior {}: ref {} binary64 {} x87 {} -> {side}; {verdict}",
                    path.display(),
                    interior.len(),
                    bits(stored),
                    bits(d),
                    bits(x)
                );
            }
            println!(
                "{} [{name}] seeds {seeds} (predicted {predicted}): {}",
                path.display(),
                tally.line()
            );
            total.add(&tally);
        }
    }
    println!("TOTAL {} files: {}", paths.len(), total.line());
    if total.contradicting > 0 {
        std::process::exit(2);
    }
    if total.neither_rule > 0 {
        std::process::exit(3);
    }
    if read_error {
        std::process::exit(1);
    }
}
