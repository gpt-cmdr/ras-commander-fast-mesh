//! Subprocess tests for `par::threads()` initialization from `FAST_MESH_THREADS`.

use ras_commander_fast_mesh::par;
use std::process::Command;

#[test]
#[ignore]
fn child_reports_threads() {
    println!("THREADS={}", par::threads());
}

fn run_child(env_val: Option<&str>) -> usize {
    let exe = std::env::current_exe().expect("test binary path");
    let mut cmd = Command::new(exe);
    cmd.args([
        "--exact",
        "child_reports_threads",
        "--ignored",
        "--nocapture",
    ]);
    match env_val {
        Some(v) => {
            cmd.env("FAST_MESH_THREADS", v);
        }
        None => {
            cmd.env_remove("FAST_MESH_THREADS");
        }
    }
    let output = cmd.output().expect("spawn child test process");
    assert!(
        output.status.success(),
        "child failed: status={:?}, stderr={}",
        output.status,
        String::from_utf8_lossy(&output.stderr)
    );
    let stdout = String::from_utf8_lossy(&output.stdout);
    stdout
        .lines()
        .find_map(|line| line.split_once("THREADS=").map(|(_, value)| value))
        .and_then(|v| v.trim().parse::<usize>().ok())
        .unwrap_or_else(|| panic!("missing THREADS=<n> in child stdout: {stdout:?}"))
}

#[test]
fn env_default_and_override_in_subprocess() {
    let avail = std::thread::available_parallelism().map_or(1, |n| n.get());
    let expected_default = avail.clamp(1, par::DEFAULT_MAX_THREADS);

    assert_eq!(run_child(None), expected_default);
    assert_eq!(run_child(Some("")), expected_default);
    assert_eq!(run_child(Some("invalid")), expected_default);
    assert_eq!(run_child(Some("0")), 1);
    assert_eq!(run_child(Some("1")), 1);
    assert_eq!(run_child(Some("2")), 2);
    assert_eq!(run_child(Some("8")), 8);
}
