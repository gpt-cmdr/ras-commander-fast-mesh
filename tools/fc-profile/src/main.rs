//! Profiling harness for the `face_centric` mesher.
//!
//! ```text
//! fc-profile <input.json> [--out <prefix>] [--export none|standalone|into]
//!            [--into <source.g##.hdf>] [--area <name>] [--hdf <out.hdf>]
//!            [--sample] [--sample-ms <n>] [--sample-buf-mb <n>]
//! ```
//!
//! It runs the same library calls as the CLI (`face-centric`, then
//! `face-centric-export` when `--export` is given): read and parse, `generate`,
//! `validate`, `split_parts` and the 7.x HDF write (standalone or replacing an
//! area in a copy of `--into`). Each stage is timed with `Instant`, with the
//! heap peak inside the stage (counting allocator) and the process peak
//! working set. With `--sample`, a second thread samples the main thread's
//! stack (SuspendThread, GetThreadContext, RtlVirtualUnwind) every
//! `--sample-ms` and writes folded stacks (`<prefix>.folded`, root first, with
//! the harness stage as the root frame) for flame graphs. It does not need
//! administrator rights, unlike ETW-based samplers.
//!
//! With `--features dhat-heap`, dhat-rs replaces the counting allocator and
//! writes `dhat-heap.json` in the working directory.
//!
//! The harness only calls the library; it changes no meshing code.

use ras_commander_fast_mesh::export::{
    AreaExport, AreaSettings, dss_now, reader,
    writer::{self, StandaloneOptions},
};
use ras_commander_fast_mesh::face_centric::{self, FaceCentricInput};
use ras_commander_fast_mesh::validate::{self, ValidationOptions};
use serde_json::{Value, json};
use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, AtomicU8, AtomicUsize, Ordering};
use std::time::Instant;

// ---------------------------------------------------------------- allocator

#[cfg(not(feature = "dhat-heap"))]
mod heap {
    use std::alloc::{GlobalAlloc, Layout, System};
    use std::sync::atomic::{AtomicUsize, Ordering};
    pub static CUR: AtomicUsize = AtomicUsize::new(0);
    pub static PEAK: AtomicUsize = AtomicUsize::new(0);
    pub static COUNT: AtomicUsize = AtomicUsize::new(0);
    pub struct Counting;
    unsafe impl GlobalAlloc for Counting {
        unsafe fn alloc(&self, l: Layout) -> *mut u8 {
            let p = unsafe { System.alloc(l) };
            if !p.is_null() {
                let c = CUR.fetch_add(l.size(), Ordering::Relaxed) + l.size();
                PEAK.fetch_max(c, Ordering::Relaxed);
                COUNT.fetch_add(1, Ordering::Relaxed);
            }
            p
        }
        unsafe fn dealloc(&self, p: *mut u8, l: Layout) {
            unsafe { System.dealloc(p, l) };
            CUR.fetch_sub(l.size(), Ordering::Relaxed);
        }
        unsafe fn realloc(&self, p: *mut u8, l: Layout, n: usize) -> *mut u8 {
            let q = unsafe { System.realloc(p, l, n) };
            if !q.is_null() {
                if n >= l.size() {
                    let c = CUR.fetch_add(n - l.size(), Ordering::Relaxed) + (n - l.size());
                    PEAK.fetch_max(c, Ordering::Relaxed);
                } else {
                    CUR.fetch_sub(l.size() - n, Ordering::Relaxed);
                }
                COUNT.fetch_add(1, Ordering::Relaxed);
            }
            q
        }
    }
    pub fn reset_peak() {
        PEAK.store(CUR.load(Ordering::Relaxed), Ordering::Relaxed);
    }
}

#[cfg(not(feature = "dhat-heap"))]
#[global_allocator]
static ALLOC: heap::Counting = heap::Counting;

#[cfg(feature = "dhat-heap")]
#[global_allocator]
static ALLOC: dhat::Alloc = dhat::Alloc;

fn heap_now() -> (usize, usize, usize) {
    #[cfg(not(feature = "dhat-heap"))]
    {
        (
            heap::CUR.load(Ordering::Relaxed),
            heap::PEAK.load(Ordering::Relaxed),
            heap::COUNT.load(Ordering::Relaxed),
        )
    }
    #[cfg(feature = "dhat-heap")]
    {
        (0, 0, 0)
    }
}

fn heap_reset_peak() {
    #[cfg(not(feature = "dhat-heap"))]
    heap::reset_peak();
}

// ---------------------------------------------------------------- Win32

#[allow(non_snake_case)]
mod win {
    use std::ffi::c_void;
    pub type Handle = *mut c_void;

    #[repr(C, align(16))]
    pub struct Context(pub [u8; 1232]);
    pub const CONTEXT_FULL: u32 = 0x0010_000B;
    pub const OFF_FLAGS: usize = 0x30;
    pub const OFF_RSP: usize = 0x98;
    pub const OFF_RIP: usize = 0xF8;
    impl Context {
        pub fn get(&self, off: usize) -> u64 {
            u64::from_le_bytes(self.0[off..off + 8].try_into().unwrap())
        }
        pub fn set(&mut self, off: usize, v: u64) {
            self.0[off..off + 8].copy_from_slice(&v.to_le_bytes());
        }
    }

    #[repr(C)]
    #[derive(Default)]
    pub struct MemCounters {
        pub cb: u32,
        pub page_faults: u32,
        pub peak_working_set: usize,
        pub working_set: usize,
        pub quota_peak_paged: usize,
        pub quota_paged: usize,
        pub quota_peak_nonpaged: usize,
        pub quota_nonpaged: usize,
        pub pagefile: usize,
        pub peak_pagefile: usize,
    }

    #[link(name = "kernel32")]
    unsafe extern "system" {
        pub fn GetCurrentThreadId() -> u32;
        pub fn GetCurrentProcess() -> Handle;
        pub fn OpenThread(access: u32, inherit: i32, id: u32) -> Handle;
        pub fn SuspendThread(h: Handle) -> u32;
        pub fn ResumeThread(h: Handle) -> u32;
        pub fn GetThreadContext(h: Handle, c: *mut Context) -> i32;
        pub fn GetThreadTimes(h: Handle, a: *mut u64, b: *mut u64, k: *mut u64, u: *mut u64)
        -> i32;
        pub fn RtlLookupFunctionEntry(
            pc: u64,
            image_base: *mut u64,
            history: *mut c_void,
        ) -> *mut c_void;
        pub fn RtlVirtualUnwind(
            kind: u32,
            image_base: u64,
            pc: u64,
            entry: *mut c_void,
            ctx: *mut Context,
            handler_data: *mut *mut c_void,
            establisher: *mut u64,
            ctx_ptrs: *mut c_void,
        ) -> *mut c_void;
        pub fn QueryThreadCycleTime(h: Handle, cycles: *mut u64) -> i32;
        pub fn K32GetProcessMemoryInfo(p: Handle, c: *mut MemCounters, cb: u32) -> i32;
        pub fn Sleep(ms: u32);
    }
    #[link(name = "winmm")]
    unsafe extern "system" {
        pub fn timeBeginPeriod(ms: u32) -> u32;
    }

    pub fn mem() -> MemCounters {
        let mut m = MemCounters {
            cb: std::mem::size_of::<MemCounters>() as u32,
            ..Default::default()
        };
        unsafe { K32GetProcessMemoryInfo(GetCurrentProcess(), &mut m, m.cb) };
        m
    }

    /// (kernel + user) CPU time of a thread, in seconds.
    pub fn thread_cpu(h: Handle) -> f64 {
        let (mut a, mut b, mut k, mut u) = (0u64, 0u64, 0u64, 0u64);
        unsafe { GetThreadTimes(h, &mut a, &mut b, &mut k, &mut u) };
        (k + u) as f64 * 1e-7
    }
}

// ---------------------------------------------------------------- sampler

static STAGE: AtomicU8 = AtomicU8::new(0);
static STOP: AtomicBool = AtomicBool::new(false);
static SAMPLES: AtomicUsize = AtomicUsize::new(0);
static DROPPED: AtomicUsize = AtomicUsize::new(0);
const STAGES: [&str; 8] = [
    "idle",
    "read_parse",
    "generate",
    "validate",
    "split_parts",
    "export_write",
    "dump",
    "other",
];
const MAX_DEPTH: usize = 160;

struct SendHandle(win::Handle);
unsafe impl Send for SendHandle {}

/// Sampling loop on its own thread. Records
/// `[stage, depth, cycles, pc0, ret1-1, ...]` into a preallocated buffer and
/// never allocates while the target thread is suspended (it may hold the heap
/// lock). `cycles` is the target thread's CPU cycle count since the previous
/// sample (`QueryThreadCycleTime`), so the profile weights stacks by CPU time
/// even when the host starves either thread.
fn sampler(target: SendHandle, interval_ms: u32, mut buf: Vec<u64>) -> Vec<u64> {
    let h = target.0;
    unsafe { win::timeBeginPeriod(1) };
    let cap = buf.capacity();
    let mut ctx = Box::new(win::Context([0; 1232]));
    let mut last = 0u64;
    unsafe { win::QueryThreadCycleTime(h, &mut last) };
    while !STOP.load(Ordering::Relaxed) {
        unsafe { win::Sleep(interval_ms) };
        let stage = STAGE.load(Ordering::Relaxed);
        if stage == 0 {
            unsafe { win::QueryThreadCycleTime(h, &mut last) };
            continue;
        }
        if buf.len() + MAX_DEPTH + 3 > cap {
            DROPPED.fetch_add(1, Ordering::Relaxed);
            continue;
        }
        unsafe {
            if win::SuspendThread(h) == u32::MAX {
                continue;
            }
            ctx.0.fill(0);
            ctx.0[win::OFF_FLAGS..win::OFF_FLAGS + 4]
                .copy_from_slice(&win::CONTEXT_FULL.to_le_bytes());
            if win::GetThreadContext(h, &mut *ctx) == 0 {
                win::ResumeThread(h);
                continue;
            }
            let mut now = 0u64;
            win::QueryThreadCycleTime(h, &mut now);
            let start = buf.len();
            buf.push(stage as u64);
            buf.push(0);
            buf.push(now.saturating_sub(last));
            last = now;
            let mut depth = 0usize;
            loop {
                let pc = ctx.get(win::OFF_RIP);
                if pc == 0 || depth >= MAX_DEPTH {
                    break;
                }
                buf.push(if depth == 0 { pc } else { pc - 1 });
                depth += 1;
                let mut base = 0u64;
                let fe = win::RtlLookupFunctionEntry(pc, &mut base, std::ptr::null_mut());
                if fe.is_null() {
                    // Leaf function without unwind data: return address at [rsp].
                    let rsp = ctx.get(win::OFF_RSP);
                    if rsp == 0 {
                        break;
                    }
                    let ret = *(rsp as *const u64);
                    ctx.set(win::OFF_RIP, ret);
                    ctx.set(win::OFF_RSP, rsp + 8);
                } else {
                    let mut hd = std::ptr::null_mut();
                    let mut est = 0u64;
                    win::RtlVirtualUnwind(
                        0,
                        base,
                        pc,
                        fe,
                        &mut *ctx,
                        &mut hd,
                        &mut est,
                        std::ptr::null_mut(),
                    );
                }
            }
            win::ResumeThread(h);
            buf[start + 1] = depth as u64;
        }
        SAMPLES.fetch_add(1, Ordering::Relaxed);
    }
    buf
}

/// Folded stacks (root first) with the harness stage as the root frame. The
/// count of each stack is its CPU cycles in units of 10^5 (about 28 µs at the
/// i7-11700K's base clock); `samples` gives plain sample counts instead.
fn fold(buf: &[u64], samples: bool) -> Vec<(String, usize)> {
    let mut names: HashMap<u64, Vec<String>> = HashMap::new();
    let mut counts: HashMap<String, u64> = HashMap::new();
    let mut i = 0;
    while i + 3 <= buf.len() {
        let stage = buf[i] as usize;
        let depth = buf[i + 1] as usize;
        let weight = if samples { 100_000 } else { buf[i + 2] };
        let frames = &buf[i + 3..i + 3 + depth];
        i += 3 + depth;
        let mut parts: Vec<String> = vec![STAGES[stage.min(STAGES.len() - 1)].to_string()];
        for &pc in frames.iter().rev() {
            let chain = names.entry(pc).or_insert_with(|| {
                let mut v = Vec::new();
                backtrace::resolve(pc as *mut std::ffi::c_void, |s| {
                    let n = s
                        .name()
                        .map(|n| format!("{n:#}"))
                        .unwrap_or_else(|| format!("0x{pc:x}"));
                    v.push(n.replace(';', ":"));
                });
                if v.is_empty() {
                    v.push(format!("0x{pc:x}"));
                }
                v.reverse(); // outermost inline frame first
                v
            });
            parts.extend(chain.iter().cloned());
        }
        *counts.entry(parts.join(";")).or_default() += weight;
    }
    let mut v: Vec<_> = counts
        .into_iter()
        .map(|(k, c)| (k, (c / 100_000) as usize))
        .filter(|(_, c)| *c > 0)
        .collect();
    v.sort();
    v
}

// ---------------------------------------------------------------- stages

struct Timer {
    rows: Vec<Value>,
    /// Main thread handle, for its CPU time.
    thread: win::Handle,
    /// Heap bytes that belong to the harness (the sampler's buffer), excluded.
    base: usize,
}

impl Timer {
    fn stage<T>(&mut self, id: u8, f: impl FnOnce() -> T) -> T {
        heap_reset_peak();
        let (cur0, _, n0) = heap_now();
        let c0 = win::thread_cpu(self.thread);
        STAGE.store(id, Ordering::Relaxed);
        let t = Instant::now();
        let out = f();
        let dt = t.elapsed().as_secs_f64();
        STAGE.store(7, Ordering::Relaxed);
        let cpu = win::thread_cpu(self.thread) - c0;
        let (cur1, peak, n1) = heap_now();
        let m = win::mem();
        let b = self.base;
        self.rows.push(json!({
            "stage": STAGES[id as usize],
            "seconds": dt,
            "cpu_seconds": cpu,
            "heap_before_bytes": cur0.saturating_sub(b),
            "heap_after_bytes": cur1.saturating_sub(b),
            "heap_peak_bytes": peak.saturating_sub(b),
            "allocations": n1 - n0,
            "process_peak_working_set_bytes": m.peak_working_set,
        }));
        out
    }
}

fn main() {
    if let Err(e) = run() {
        eprintln!("fc-profile: {e}");
        std::process::exit(2);
    }
}

fn run() -> Result<(), String> {
    #[cfg(feature = "dhat-heap")]
    let _dhat = dhat::Profiler::new_heap();

    let args: Vec<String> = std::env::args().skip(1).collect();
    let input = args
        .first()
        .ok_or("usage: fc-profile <input.json> [options]")?
        .clone();
    let (mut out, mut export, mut into, mut area, mut hdf) = (
        None,
        "none".to_string(),
        None,
        "2D Area 1".to_string(),
        None,
    );
    let (mut sample, mut sample_ms, mut buf_mb) = (false, 1u32, 256usize);
    let mut it = args[1..].iter();
    while let Some(f) = it.next() {
        let mut val = || it.next().cloned().ok_or(format!("{f} needs a value"));
        match f.as_str() {
            "--out" => out = Some(val()?),
            "--export" => export = val()?,
            "--into" => into = Some(val()?),
            "--area" => area = val()?,
            "--hdf" => hdf = Some(val()?),
            "--sample" => sample = true,
            "--sample-ms" => sample_ms = val()?.parse().map_err(|e| format!("{e}"))?,
            "--sample-buf-mb" => buf_mb = val()?.parse().map_err(|e| format!("{e}"))?,
            o => return Err(format!("unknown option {o}")),
        }
    }
    let main_thread =
        unsafe { win::OpenThread(0x0002 | 0x0008 | 0x0040, 0, win::GetCurrentThreadId()) };
    if main_thread.is_null() {
        return Err("OpenThread failed".into());
    }
    let sampler_handle = if sample {
        let buf: Vec<u64> = Vec::with_capacity(buf_mb * (1 << 20) / 8);
        let h = SendHandle(main_thread);
        Some(std::thread::spawn(move || sampler(h, sample_ms, buf)))
    } else {
        None
    };
    let cpu0 = win::thread_cpu(main_thread);
    let wall0 = Instant::now();
    let mut t = Timer {
        rows: Vec::new(),
        thread: main_thread,
        base: heap_now().0,
    };

    let spec = t.stage(1, || -> Result<FaceCentricInput, String> {
        let text = std::fs::read_to_string(&input).map_err(|e| format!("{input}: {e}"))?;
        FaceCentricInput::from_json(&text).map_err(|e| format!("{input}: {e}"))
    })?;
    let mesh = t
        .stage(2, || face_centric::generate(&spec))
        .map_err(|e| format!("{input}: {e}"))?;
    let report = t.stage(3, || {
        validate::validate(&mesh.topology, &ValidationOptions::default())
    });
    let mut export_rows = Vec::new();
    if export != "none" {
        let (parts, split) = t
            .stage(4, || face_centric::boundary::split_parts(&mesh.topology))
            .map_err(|e| format!("split_parts: {e}"))?;
        let out_hdf = PathBuf::from(hdf.clone().ok_or("--hdf is required with --export")?);
        let r = t.stage(5, || -> Result<_, String> {
            let settings = match (&export[..], &into) {
                ("into", Some(src)) => {
                    let a = reader::read_area(Path::new(src), &area).map_err(|e| e.to_string())?;
                    let fx = a.to_fixture(src, "");
                    fx.inputs.as_ref().map_or_else(AreaSettings::default, |i| {
                        AreaSettings::from_fixture(&i.attributes)
                    })
                }
                ("into", None) => return Err("--export into needs --into <source.hdf>".into()),
                _ => AreaSettings::default(),
            };
            let data_date = dss_now();
            let exports: Vec<AreaExport> = parts
                .into_iter()
                .enumerate()
                .map(|(k, p)| AreaExport {
                    name: face_centric::boundary::part_name(&area, k),
                    mesh: p.topology,
                    perimeter: p.perimeter,
                    seeds: None,
                    settings,
                    locked: false,
                    data_date: data_date.clone(),
                    layout: None,
                })
                .collect();
            let opts = StandaloneOptions {
                overwrite: true,
                ..Default::default()
            };
            match &into {
                Some(src) if export == "into" => {
                    writer::replace_parts_in_copy(Path::new(src), &out_hdf, &exports, true)
                }
                _ => writer::write_standalone(&out_hdf, &exports, &opts),
            }
            .map_err(|e| e.to_string())
        })?;
        for s in &r.areas {
            export_rows.push(
                json!({"name": s.name, "real_cells": s.real_cells, "ghost_cells": s.ghost_cells,
                "faces": s.faces, "facepoints": s.facepoints}),
            );
        }
        export_rows.push(json!({"components": split.components, "holes_cut": split.holes_cut, "strip_cells": split.strip_cells}));
    }
    STAGE.store(0, Ordering::Relaxed);
    let wall = wall0.elapsed().as_secs_f64();
    let cpu = win::thread_cpu(main_thread) - cpu0;

    let mut folded_path = None;
    if let Some(h) = sampler_handle {
        STOP.store(true, Ordering::Relaxed);
        let buf = h.join().map_err(|_| "sampler panicked")?;
        if let Some(p) = &out {
            for (suffix, by_samples) in [("folded", false), ("samples.folded", true)] {
                let path = format!("{p}.{suffix}");
                let mut s = String::new();
                for (k, n) in fold(&buf, by_samples) {
                    s.push_str(&format!("{k} {n}\n"));
                }
                std::fs::write(&path, s).map_err(|e| format!("{path}: {e}"))?;
                if !by_samples {
                    folded_path = Some(path);
                }
            }
        }
    }
    let m = win::mem();
    let cells: usize = mesh.regions.iter().map(|r| r.cells).sum();
    let summary = json!({
        "schema": "fc-profile/v0",
        "input": input,
        "export": export,
        "cells": cells,
        "regions": mesh.regions.iter().map(|r| json!({"name": r.name, "kind": r.kind, "cells": r.cells,
            "inner_boundaries": r.inner_boundaries})).collect::<Vec<_>>(),
        "stats": serde_json::to_value(&mesh.stats).map_err(|e| e.to_string())?,
        "validate_errors": report.error_count(),
        "wall_seconds": wall,
        "main_thread_cpu_seconds": cpu,
        "stages": t.rows,
        "export_areas": export_rows,
        "process_peak_working_set_bytes": m.peak_working_set,
        "process_peak_pagefile_bytes": m.peak_pagefile,
        "samples": SAMPLES.load(Ordering::Relaxed),
        "samples_dropped": DROPPED.load(Ordering::Relaxed),
        "sample_interval_ms": if sample { Some(sample_ms) } else { None },
        "folded": folded_path,
    });
    match &out {
        Some(p) => std::fs::write(
            format!("{p}.json"),
            serde_json::to_string_pretty(&summary).unwrap(),
        )
        .map_err(|e| format!("{p}.json: {e}"))?,
        None => println!("{}", serde_json::to_string_pretty(&summary).unwrap()),
    }
    Ok(())
}
