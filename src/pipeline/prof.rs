//! Stage timers for profiling, printed to stderr when `FAST_MESH_PROFILE` is
//! set. They never change outputs.

use std::sync::OnceLock;
use std::time::Instant;

pub fn enabled() -> bool {
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("FAST_MESH_PROFILE").is_some())
}

pub fn time<T>(label: &str, f: impl FnOnce() -> T) -> T {
    let t = Instant::now();
    let v = f();
    if enabled() {
        eprintln!("[prof] {label}: {:.1} ms", t.elapsed().as_secs_f64() * 1e3);
    }
    v
}

pub struct Timer(&'static str, Instant);

impl Timer {
    pub fn new(label: &'static str) -> Self {
        Timer(label, Instant::now())
    }
}

impl Drop for Timer {
    fn drop(&mut self) {
        if enabled() {
            eprintln!(
                "[prof] {}: {:.1} ms",
                self.0,
                self.1.elapsed().as_secs_f64() * 1e3
            );
        }
    }
}
