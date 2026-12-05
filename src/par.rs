//! Minimal deterministic data parallelism on `std::thread::scope`.
//!
//! Every helper returns results in input order, and callers only run work
//! in parallel whose items are independent (each reads shared state that
//! nothing writes during the call). Reductions over the results stay
//! sequential in the caller, so floating-point sums keep their order and
//! the output is identical to a single-threaded run.
//!
//! The thread count is `FAST_MESH_THREADS` when set (`0` or `1` runs
//! everything on the calling thread), else `min(4, logical CPUs)` via
//! `std::thread::available_parallelism()`. [`with_threads`] overrides it for
//! one call tree (tests compare runs at different counts in one process);
//! worker threads inherit the count of the thread that spawned them.

use std::cell::Cell;
use std::ops::Range;
use std::sync::OnceLock;

/// Maximum worker threads used by default when `FAST_MESH_THREADS` is unset.
pub const DEFAULT_MAX_THREADS: usize = 4;

thread_local! {
    static LOCAL: Cell<Option<usize>> = const { Cell::new(None) };
}

fn resolve_threads(env_val: Option<&str>, available_cpus: usize) -> usize {
    env_val
        .and_then(|v| v.trim().parse::<usize>().ok())
        .map(|n| n.max(1))
        .unwrap_or_else(|| available_cpus.clamp(1, DEFAULT_MAX_THREADS))
}

fn global() -> usize {
    static N: OnceLock<usize> = OnceLock::new();
    *N.get_or_init(|| {
        let env_val = std::env::var("FAST_MESH_THREADS").ok();
        let avail = std::thread::available_parallelism().map_or(1, |n| n.get());
        resolve_threads(env_val.as_deref(), avail)
    })
}

/// Worker threads to use (at least 1).
pub fn threads() -> usize {
    LOCAL.with(|c| c.get()).unwrap_or_else(global)
}

/// Run `f` with the thread count set to `n` (at least 1) on this thread and
/// on every worker it spawns through this module.
pub fn with_threads<R>(n: usize, f: impl FnOnce() -> R) -> R {
    struct Restore(Option<usize>);
    impl Drop for Restore {
        fn drop(&mut self) {
            LOCAL.with(|c| c.set(self.0));
        }
    }
    let _restore = Restore(LOCAL.with(|c| c.replace(Some(n.max(1)))));
    f()
}

/// Split `0..n` into at most `threads()` contiguous ranges of at least
/// `min_chunk` items and run `f` on each, returning the results in range
/// order. Runs inline when one range suffices.
pub fn map_ranges<R, F>(n: usize, min_chunk: usize, f: F) -> Vec<R>
where
    R: Send,
    F: Fn(Range<usize>) -> R + Sync,
{
    let nt = threads();
    let t = nt.min(n.div_ceil(min_chunk.max(1))).max(1);
    if t <= 1 {
        return vec![f(0..n)];
    }
    let chunk = n.div_ceil(t);
    let ranges: Vec<Range<usize>> = (0..t)
        .map(|k| (k * chunk).min(n)..((k + 1) * chunk).min(n))
        .filter(|r| !r.is_empty())
        .collect();
    let capturing = crate::legacy::netpow::is_capturing();
    std::thread::scope(|s| {
        let f = &f;
        let mut handles: Vec<_> = ranges[1..]
            .iter()
            .cloned()
            .map(|r| {
                s.spawn(move || {
                    LOCAL.with(|c| c.set(Some(nt)));
                    if capturing {
                        crate::legacy::netpow::begin_capture();
                    }
                    let res = f(r);
                    let cap = if capturing {
                        Some(crate::legacy::netpow::end_capture())
                    } else {
                        None
                    };
                    (res, cap)
                })
            })
            .collect();
        let first = f(ranges[0].clone());
        let mut out = Vec::with_capacity(ranges.len());
        out.push(first);
        for h in handles.drain(..) {
            let (res, cap) = h.join().unwrap_or_else(|e| std::panic::resume_unwind(e));
            if let Some(cap) = cap {
                crate::legacy::netpow::add_captured(cap);
            }
            out.push(res);
        }
        out
    })
}

/// `f(i)` for every `i` in `0..n`, in order (chunked as [`map_ranges`]).
pub fn map<R, F>(n: usize, min_chunk: usize, f: F) -> Vec<R>
where
    R: Send,
    F: Fn(usize) -> R + Sync,
{
    let parts = map_ranges(n, min_chunk, |r| r.map(&f).collect::<Vec<R>>());
    if parts.len() == 1 {
        return parts.into_iter().next().unwrap_or_default();
    }
    let mut out = Vec::with_capacity(n);
    for p in parts {
        out.extend(p);
    }
    out
}

/// Run two independent closures, the second on another thread when more
/// than one thread is allowed.
pub fn join<A, B, FA, FB>(fa: FA, fb: FB) -> (A, B)
where
    A: Send,
    B: Send,
    FA: FnOnce() -> A + Send,
    FB: FnOnce() -> B + Send,
{
    let nt = threads();
    if nt <= 1 {
        let a = fa();
        return (a, fb());
    }
    let capturing = crate::legacy::netpow::is_capturing();
    std::thread::scope(|s| {
        let hb = s.spawn(move || {
            LOCAL.with(|c| c.set(Some(nt)));
            if capturing {
                crate::legacy::netpow::begin_capture();
            }
            let res = fb();
            let cap = if capturing {
                Some(crate::legacy::netpow::end_capture())
            } else {
                None
            };
            (res, cap)
        });
        let a = fa();
        let (b, cap) = hb.join().unwrap_or_else(|e| std::panic::resume_unwind(e));
        if let Some(cap) = cap {
            crate::legacy::netpow::add_captured(cap);
        }
        (a, b)
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn map_keeps_order() {
        for n in [1, 3, 8] {
            with_threads(n, || {
                let v = map(10_007, 7, |i| i * 3);
                assert_eq!(v.len(), 10_007);
                assert!(v.iter().enumerate().all(|(i, &x)| x == i * 3));
                assert_eq!(map(0, 1, |i| i), Vec::<usize>::new());
                let (a, b) = join(|| 1, threads);
                assert_eq!((a, b), (1, n));
                // Workers inherit the count.
                let seen = map(64, 1, |_| threads());
                assert!(seen.iter().all(|&t| t == n));
            });
        }
    }

    #[test]
    fn default_caps_at_four_and_env_overrides() {
        // Unset env: min(4, logical CPUs), clamped to at least 1.
        assert_eq!(resolve_threads(None, 0), 1);
        assert_eq!(resolve_threads(None, 1), 1);
        assert_eq!(resolve_threads(None, 2), 2);
        assert_eq!(resolve_threads(None, 3), 3);
        assert_eq!(resolve_threads(None, 4), 4);
        assert_eq!(resolve_threads(None, 6), 4);
        assert_eq!(resolve_threads(None, 8), 4);
        assert_eq!(resolve_threads(None, 64), 4);

        // Explicit FAST_MESH_THREADS always wins (with 0 clamped to 1).
        assert_eq!(resolve_threads(Some("0"), 8), 1);
        assert_eq!(resolve_threads(Some("1"), 8), 1);
        assert_eq!(resolve_threads(Some("2"), 8), 2);
        assert_eq!(resolve_threads(Some("4"), 8), 4);
        assert_eq!(resolve_threads(Some("8"), 8), 8);
        assert_eq!(resolve_threads(Some(" 16 "), 4), 16);

        // Blank or invalid values fall back to the capped default.
        assert_eq!(resolve_threads(Some(""), 8), 4);
        assert_eq!(resolve_threads(Some("   "), 2), 2);
        assert_eq!(resolve_threads(Some("abc"), 8), 4);
        assert_eq!(resolve_threads(Some("-2"), 8), 4);

        // Process-level threads() matches resolve_threads for the active env.
        let env_val = std::env::var("FAST_MESH_THREADS").ok();
        let avail = std::thread::available_parallelism().map_or(1, |n| n.get());
        assert_eq!(threads(), resolve_threads(env_val.as_deref(), avail));
    }
}
