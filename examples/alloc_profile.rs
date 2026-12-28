//! Heap profile of one `mesh` command run (docs/performance-legacy-701.md).
//!
//! ```text
//! cargo run --profile profiling --features hdf5 --example alloc_profile -- \
//!     <timeline.json> mesh <geometry.g##> [mesh options...]
//! ```
//!
//! Runs the `mesh` command in this process with a counting global allocator
//! and writes `<timeline.json>`: the number of allocations, reallocations and
//! frees, the bytes requested, the peak live heap, a histogram of allocation
//! sizes, and the live heap sampled every 50 ms (with the `[prof]` stage
//! timers that `FAST_MESH_PROFILE=1` prints, the timeline shows which stage
//! holds the memory). The counters only observe allocations; the mesher's
//! outputs are the same as the `mesh` command's.

use std::alloc::{GlobalAlloc, Layout, System};
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering::Relaxed};
use std::time::Instant;

struct Counting;

static LIVE: AtomicUsize = AtomicUsize::new(0);
static PEAK: AtomicUsize = AtomicUsize::new(0);
static ALLOCS: AtomicU64 = AtomicU64::new(0);
static REALLOCS: AtomicU64 = AtomicU64::new(0);
static FREES: AtomicU64 = AtomicU64::new(0);
static BYTES: AtomicU64 = AtomicU64::new(0);
/// Allocations by size: <=16, <=64, <=256, <=1 KiB, <=16 KiB, <=1 MiB, larger.
static SIZES: [AtomicU64; 7] = [const { AtomicU64::new(0) }; 7];

fn bucket(n: usize) -> usize {
    match n {
        0..=16 => 0,
        17..=64 => 1,
        65..=256 => 2,
        257..=1024 => 3,
        1025..=16384 => 4,
        16385..=1_048_576 => 5,
        _ => 6,
    }
}

fn grow(n: usize) {
    let live = LIVE.fetch_add(n, Relaxed) + n;
    PEAK.fetch_max(live, Relaxed);
}

// SAFETY: every call forwards to `System` with the caller's layout; the
// counters are side effects only.
unsafe impl GlobalAlloc for Counting {
    unsafe fn alloc(&self, l: Layout) -> *mut u8 {
        // SAFETY: forwarded directly to the system allocator with the caller's layout.
        let p = unsafe { System.alloc(l) };
        if !p.is_null() {
            ALLOCS.fetch_add(1, Relaxed);
            BYTES.fetch_add(l.size() as u64, Relaxed);
            SIZES[bucket(l.size())].fetch_add(1, Relaxed);
            grow(l.size());
        }
        p
    }
    unsafe fn alloc_zeroed(&self, l: Layout) -> *mut u8 {
        // SAFETY: forwarded directly to the system allocator with the caller's layout.
        let p = unsafe { System.alloc_zeroed(l) };
        if !p.is_null() {
            ALLOCS.fetch_add(1, Relaxed);
            BYTES.fetch_add(l.size() as u64, Relaxed);
            SIZES[bucket(l.size())].fetch_add(1, Relaxed);
            grow(l.size());
        }
        p
    }
    unsafe fn dealloc(&self, p: *mut u8, l: Layout) {
        // Count the free before the memory can be reused by another thread.
        FREES.fetch_add(1, Relaxed);
        LIVE.fetch_sub(l.size(), Relaxed);
        // SAFETY: caller guarantees `p` was allocated with `l` via this allocator.
        unsafe { System.dealloc(p, l) };
    }
    unsafe fn realloc(&self, p: *mut u8, l: Layout, new: usize) -> *mut u8 {
        // SAFETY: caller guarantees `p` was allocated with `l` via this allocator and `new` is valid.
        let q = unsafe { System.realloc(p, l, new) };
        if !q.is_null() {
            REALLOCS.fetch_add(1, Relaxed);
            if new > l.size() {
                BYTES.fetch_add((new - l.size()) as u64, Relaxed);
                grow(new - l.size());
            } else {
                LIVE.fetch_sub(l.size() - new, Relaxed);
            }
        }
        q
    }
}

#[global_allocator]
static A: Counting = Counting;

fn main() {
    let mut args: Vec<String> = std::env::args().skip(1).collect();
    if args.len() < 2 {
        eprintln!("usage: alloc_profile <timeline.json> mesh <geometry.g##> [options]");
        std::process::exit(2);
    }
    let out = args.remove(0);
    let t0 = Instant::now();
    let done = std::sync::Arc::new(std::sync::atomic::AtomicBool::new(false));
    let d2 = done.clone();
    let sampler = std::thread::spawn(move || {
        let mut s: Vec<(f64, usize)> = Vec::new();
        while !d2.load(Relaxed) {
            s.push((t0.elapsed().as_secs_f64(), LIVE.load(Relaxed)));
            std::thread::sleep(std::time::Duration::from_millis(50));
        }
        s
    });
    let r = ras_commander_fast_mesh::pipeline::cli::run(&args);
    let wall = t0.elapsed().as_secs_f64();
    done.store(true, Relaxed);
    let timeline = sampler.join().unwrap_or_default();
    let code = match &r {
        Some(Ok(true)) => 0,
        Some(Ok(false)) => 1,
        Some(Err(e)) => {
            eprintln!("error: {e}");
            2
        }
        None => {
            eprintln!("not a mesh command");
            2
        }
    };
    let v = serde_json::json!({
        "args": args,
        "exit": code,
        "wall_s": wall,
        "allocations": ALLOCS.load(Relaxed),
        "reallocations": REALLOCS.load(Relaxed),
        "frees": FREES.load(Relaxed),
        "bytes_requested": BYTES.load(Relaxed),
        "peak_live_heap_bytes": PEAK.load(Relaxed),
        "size_histogram": {
            "le_16": SIZES[0].load(Relaxed), "le_64": SIZES[1].load(Relaxed),
            "le_256": SIZES[2].load(Relaxed), "le_1k": SIZES[3].load(Relaxed),
            "le_16k": SIZES[4].load(Relaxed), "le_1m": SIZES[5].load(Relaxed),
            "gt_1m": SIZES[6].load(Relaxed),
        },
        "live_heap_timeline": timeline,
    });
    if let Err(e) = std::fs::write(&out, v.to_string()) {
        eprintln!("{out}: {e}");
    }
    std::process::exit(code);
}
