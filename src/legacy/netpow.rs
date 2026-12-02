//! .NET Framework `Math.Pow(x, 2)` and `Math.Pow(s, 0.5)`, bit for bit.
//!
//! HEC-RAS 7.0.1 takes squares and lengths with `Math.Pow`. .NET Framework
//! forwards `Math.Pow` to the C runtime's `pow`, and that routine is not the
//! correctly rounded `x * x` or `sqrt`. These are our own measurements, on 4
//! million arguments (log-uniform magnitudes 1e-4 to 1e8, both signs; see
//! `docs/legacy-mesher.md`):
//!
//! - x64 .NET Framework 4.8 differs from `x * x` for 0.195% of arguments and
//!   from `sqrt` for 0.193%, always by one ulp. It is bit-identical to `pow`
//!   in `System32\ucrtbase_clr0400.dll`, called directly.
//! - x86 differs for 0.111% and 0.109%, mostly downward. It is bit-identical
//!   to `pow` in `SysWOW64\ucrtbase_clr0400.dll` (and `msvcr120_clr0400.dll`).
//!   The x87 precision control (53 or 64 bits) does not change it.
//! - Every difference lies where the exact square or root is within 0.0161
//!   ulp of a rounding midpoint (x64: |r| >= 0.4839, x86: |r| >= 0.4889, with
//!   `r` the exact value's distance from the rounded double in ulps).
//!   Outside that band both runtimes return the correctly rounded value.
//!
//! The runtime routines therefore evaluate in a few bits more than double
//! precision and round once. Their internal error is a deterministic but
//! irregular function of the argument, and the measurements do not determine
//! it, so it is not modelled. Instead:
//!
//! 1. The correctly rounded value is computed with its exact residual (by
//!    fused multiply-add). When the exact value lies farther than [`BAND`]
//!    ulp from the midpoint (|r| <= `BAND`), that value is what .NET returns.
//! 2. Inside the band the value is taken from the runtime routine itself:
//!    - x64: `pow` in `System32\ucrtbase_clr0400.dll`, loaded in process;
//!    - x86: the `netpow32` helper (`tools/netpow/NetPow.cs`, fast-mesh's own
//!      code), a 32-bit .NET Framework process that evaluates `Math.Pow` on
//!      request. It is found through `FAST_MESH_NETPOW32` or next to the
//!      running executable. Both locations use the same pinned SHA-256 and
//!      runtime probes before answers qualify for equivalence.
//! 3. Without that routine (other platforms, no .NET Framework, or
//!    `FAST_MESH_NETPOW=off`), the correctly rounded value is used and the
//!    call is counted as unresolved ([`stats`]).
//!
//! The routines are called as black boxes, and the band was characterized from
//! their outputs.

use std::sync::Mutex;
use std::sync::OnceLock;
use std::sync::atomic::{AtomicU64, Ordering};

use super::mesh_tin::TinArithmetic;

/// Distance from the rounding midpoint, in ulps of the result, at and below
/// which the correctly rounded value is returned without asking the runtime.
/// The measured differences start at 0.4839 (x64) and 0.4889 (x86).
pub const BAND: f64 = 0.47;

/// The .NET Framework process architecture whose `Math.Pow` is emulated.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum NetHost {
    /// 64-bit: RAS Mapper and `Ras.exe`'s 64-bit mesh helper.
    X64,
    /// 32-bit: `Ras.exe` 7.0.1 meshing in process (x87 arithmetic).
    X86,
}

impl From<TinArithmetic> for NetHost {
    fn from(a: TinArithmetic) -> Self {
        match a {
            TinArithmetic::Double => NetHost::X64,
            TinArithmetic::X87Extended => NetHost::X86,
        }
    }
}

#[derive(Clone, Copy)]
enum Op {
    Square,
    Root,
}

/// Call counts for one host.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct PowStats {
    /// `Math.Pow` evaluations.
    pub calls: u64,
    /// Evaluations inside the midpoint band.
    pub in_band: u64,
    /// In-band evaluations the runtime routine answered.
    pub resolved: u64,
    /// In-band evaluations that differed from the correctly rounded value.
    pub differed: u64,
}

impl PowStats {
    /// In-band evaluations without a runtime routine: correctly rounded, and
    /// possibly one ulp away from what .NET returns.
    pub fn unresolved(&self) -> u64 {
        self.in_band - self.resolved
    }
}

struct Counters([AtomicU64; 4]);

impl Counters {
    const fn new() -> Self {
        Counters([
            AtomicU64::new(0),
            AtomicU64::new(0),
            AtomicU64::new(0),
            AtomicU64::new(0),
        ])
    }
    fn bump(&self, i: usize) {
        self.0[i].fetch_add(1, Ordering::Relaxed);
    }
    fn get(&self) -> PowStats {
        let g = |i: usize| self.0[i].load(Ordering::Relaxed);
        PowStats {
            calls: g(0),
            in_band: g(1),
            resolved: g(2),
            differed: g(3),
        }
    }
    fn reset(&self) {
        for c in &self.0 {
            c.store(0, Ordering::Relaxed);
        }
    }
}

static COUNTS_X64: Counters = Counters::new();
static COUNTS_X86: Counters = Counters::new();

fn counters(host: NetHost) -> &'static Counters {
    match host {
        NetHost::X64 => &COUNTS_X64,
        NetHost::X86 => &COUNTS_X86,
    }
}

// One extra private counter records use of an unverified oracle. The four
// process-wide counters used by legacy-compare keep their existing contract.
const UNVERIFIED_ORACLE: usize = 4;

std::thread_local! {
    /// Counts of a helper thread whose work may be discarded
    /// (`legacy::Background`) or the current run's private counters.
    static CAPTURE: std::cell::Cell<Option<Captured>> = const { std::cell::Cell::new(None) };
}

/// Counts captured on one thread ([`begin_capture`]).
#[derive(Debug, Clone, Copy, Default)]
pub(crate) struct Captured([[u64; 5]; 2]);

impl Captured {
    fn stats(self, host: NetHost) -> PowStats {
        let [calls, in_band, resolved, differed, _] = self.0[host as usize];
        PowStats {
            calls,
            in_band,
            resolved,
            differed,
        }
    }

    /// Evaluations counted for `host`.
    #[cfg(test)]
    pub(crate) fn calls(&self, host: NetHost) -> u64 {
        self.stats(host).calls
    }
}

/// Whether this thread is currently capturing `netpow` counts privately.
pub(crate) fn is_capturing() -> bool {
    CAPTURE.get().is_some()
}

/// Arithmetic actually used while generating seeds and building the mesh.
#[derive(Debug, Clone, Copy)]
pub struct RunEvidence(Captured);

impl RunEvidence {
    pub fn stats(self, host: NetHost) -> PowStats {
        self.0.stats(host)
    }

    fn unverified_calls(self, host: NetHost) -> u64 {
        self.0.0[host as usize][UNVERIFIED_ORACLE]
    }

    pub fn equivalence_reasons(self) -> Vec<&'static str> {
        let mut reasons = Vec::new();
        if self.stats(NetHost::X86).unresolved() != 0 {
            reasons.push("hec-math-pow-x86-unresolved");
        }
        if self.stats(NetHost::X64).unresolved() != 0 {
            reasons.push("hec-math-pow-x64-unresolved");
        }
        if self.unverified_calls(NetHost::X86) != 0 {
            reasons.push("hec-math-pow-x86-unverified-helper");
        }
        if self.unverified_calls(NetHost::X64) != 0 {
            reasons.push("hec-math-pow-x64-unverified-runtime");
        }
        reasons
    }

    /// Opt-in diagnostics for independent qualification of a corpus run.
    pub fn trace(self, area: &str) {
        if std::env::var_os("FAST_MESH_EQUIVALENCE_TRACE").is_some() {
            let x86 = self.stats(NetHost::X86);
            let x64 = self.stats(NetHost::X64);
            let unverified_x86 = self.unverified_calls(NetHost::X86);
            let unverified_x64 = self.unverified_calls(NetHost::X64);
            eprintln!(
                "[prof] hec-equivalence arithmetic area={area:?} x86_calls={} x86_unresolved={} x64_calls={} x64_unresolved={} x86_unverified_helper={unverified_x86} x64_unverified_runtime={unverified_x64}",
                x86.calls,
                x86.unresolved(),
                x64.calls,
                x64.unresolved()
            );
        }
    }
}

/// Capture only this run's calls, including completed helper work the caller
/// actually used. Each thread has its own scope. Nested work is attributed to
/// its parent scope as well, and process-wide diagnostic counts are preserved.
pub fn capture_run<T>(f: impl FnOnce() -> T) -> (T, RunEvidence) {
    struct CaptureScope(Option<Captured>);
    impl Drop for CaptureScope {
        fn drop(&mut self) {
            let counts = end_capture();
            CAPTURE.set(self.0);
            add_captured(counts);
        }
    }
    let _scope = CaptureScope(CAPTURE.replace(Some(Captured::default())));
    let result = f();
    let counts = CAPTURE.get().expect("active arithmetic capture");
    (result, RunEvidence(counts))
}

/// Count this thread's evaluations privately from now on.
pub(crate) fn begin_capture() {
    CAPTURE.set(Some(Captured::default()));
}

/// Stop capturing on this thread and return what was counted.
pub(crate) fn end_capture() -> Captured {
    CAPTURE.take().unwrap_or_default()
}

/// Add the counts of work used by the caller to its capture, or to the
/// process counters when the caller has no capture.
pub(crate) fn add_captured(counts: Captured) {
    if let Some(mut active) = CAPTURE.get() {
        for (dest, src) in active.0.iter_mut().zip(counts.0) {
            for (total, n) in dest.iter_mut().zip(src) {
                *total += n;
            }
        }
        CAPTURE.set(Some(active));
        return;
    }
    for (host, row) in [(NetHost::X64, counts.0[0]), (NetHost::X86, counts.0[1])] {
        for (counter, n) in counters(host).0.iter().zip(row) {
            if n > 0 {
                counter.fetch_add(n, Ordering::Relaxed);
            }
        }
    }
}

fn bump(host: NetHost, i: usize) {
    if let Some(mut active) = CAPTURE.get() {
        active.0[host as usize][i] += 1;
        CAPTURE.set(Some(active));
    } else if i != UNVERIFIED_ORACLE {
        counters(host).bump(i);
    }
}

/// Process-wide call counts for `host` since the last [`reset_stats`].
pub fn stats(host: NetHost) -> PowStats {
    counters(host).get()
}

/// Reset the counts of both hosts.
pub fn reset_stats() {
    COUNTS_X64.reset();
    COUNTS_X86.reset();
}

/// The correctly rounded square, and whether the exact square lies inside
/// the midpoint band.
fn square_cr(x: f64) -> (f64, bool) {
    let p = x * x;
    if p == 0.0 || !p.is_finite() {
        return (p, false);
    }
    if !p.is_normal() {
        // The residual is not exact for subnormal results.
        return (p, true);
    }
    // x * x = p + e exactly (p normal).
    let e = x.mul_add(x, -p);
    (p, beyond_band(p, e))
}

/// The correctly rounded square root, and whether the exact root lies inside
/// the midpoint band.
fn root_cr(s: f64) -> (f64, bool) {
    let q = s.sqrt();
    if q == 0.0 || !q.is_finite() {
        return (q, false);
    }
    if !s.is_normal() {
        return (q, true);
    }
    // sqrt(s) = q + (s - q^2) / (2 q) to second order; s - q^2 is rounded
    // once (relative error 2^-53), far below what the band test needs.
    let c = (-q).mul_add(q, s);
    (q, beyond_band(q, c / (2.0 * q)))
}

/// True when `v + d` (with |d| below half an ulp of `v`) lies more than
/// `BAND` ulp from `v`, measured in the ulp on `d`'s side.
fn beyond_band(v: f64, d: f64) -> bool {
    if d == 0.0 {
        return false;
    }
    let ulp = if (d > 0.0) == (v > 0.0) {
        (v.next_up() - v).abs()
    } else {
        (v - v.next_down()).abs()
    };
    d.abs() > BAND * ulp
}

struct OracleAnswer {
    value: f64,
    verified: bool,
}

fn evaluate(host: NetHost, op: Op, x: f64) -> f64 {
    evaluate_with(host, op, x, oracle)
}

fn evaluate_with(
    host: NetHost,
    op: Op,
    x: f64,
    query: impl FnOnce(NetHost, Op, f64) -> Option<OracleAnswer>,
) -> f64 {
    let (cr, band) = match op {
        Op::Square => square_cr(x),
        Op::Root => root_cr(x),
    };
    bump(host, 0);
    if !band {
        return cr;
    }
    bump(host, 1);
    match query(host, op, x) {
        Some(answer) => {
            bump(host, 2);
            if answer.value.to_bits() != cr.to_bits() {
                bump(host, 3);
            }
            if !answer.verified {
                bump(host, UNVERIFIED_ORACLE);
            }
            answer.value
        }
        None => cr,
    }
}

/// `Math.Pow(x, 2)` as .NET Framework on `host` returns it.
pub fn square(host: NetHost, x: f64) -> f64 {
    evaluate(host, Op::Square, x)
}

/// `Math.Pow(s, 0.5)` as .NET Framework on `host` returns it.
pub fn root(host: NetHost, s: f64) -> f64 {
    evaluate(host, Op::Root, s)
}

/// Whether in-band arguments are answered by the runtime routine on `host`.
pub fn available(host: NetHost) -> bool {
    match host {
        NetHost::X64 => x64_pow().is_some(),
        NetHost::X86 => x86_helper().is_some(),
    }
}

fn disabled() -> bool {
    std::env::var("FAST_MESH_NETPOW").is_ok_and(|v| v.eq_ignore_ascii_case("off"))
}

fn oracle(host: NetHost, op: Op, x: f64) -> Option<OracleAnswer> {
    let y = match op {
        Op::Square => 2.0,
        Op::Root => 0.5,
    };
    match host {
        NetHost::X64 => x64_pow().map(|runtime| OracleAnswer {
            value: (runtime.pow)(x, y),
            verified: runtime.verified,
        }),
        NetHost::X86 => {
            let helper = x86_helper()?;
            let mut h = helper.lock().ok()?;
            let value = h.call(op, x)?;
            Some(OracleAnswer {
                value,
                verified: h.verified,
            })
        }
    }
}

type PowFn = extern "C" fn(f64, f64) -> f64;

#[cfg(all(windows, target_arch = "x86_64"))]
fn load_x64_pow() -> Option<PowFn> {
    use std::ffi::c_void;
    #[link(name = "kernel32")]
    unsafe extern "system" {
        fn GetSystemDirectoryW(buf: *mut u16, size: u32) -> u32;
        fn LoadLibraryW(name: *const u16) -> *mut c_void;
        fn GetProcAddress(module: *mut c_void, name: *const u8) -> *mut c_void;
    }
    let mut buf = [0u16; 520];
    // SAFETY: the buffer and its length are valid; the call writes at most
    // `size` UTF-16 units.
    let n = unsafe { GetSystemDirectoryW(buf.as_mut_ptr(), buf.len() as u32) } as usize;
    if n == 0 || n >= buf.len() {
        return None;
    }
    // A full System32 path, so no other copy of the DLL can be picked up.
    let path: Vec<u16> = buf[..n]
        .iter()
        .copied()
        .chain("\\ucrtbase_clr0400.dll".encode_utf16())
        .chain([0])
        .collect();
    // SAFETY: `path` is NUL-terminated UTF-16. The module is never unloaded,
    // so the function pointer stays valid for the life of the process.
    unsafe {
        let module = LoadLibraryW(path.as_ptr());
        if module.is_null() {
            return None;
        }
        let f = GetProcAddress(module, c"pow".as_ptr().cast());
        if f.is_null() {
            return None;
        }
        Some(std::mem::transmute::<*mut c_void, PowFn>(f))
    }
}

#[cfg(not(all(windows, target_arch = "x86_64")))]
fn load_x64_pow() -> Option<PowFn> {
    None
}

struct X64Runtime {
    pow: PowFn,
    verified: bool,
}

fn x64_pow() -> Option<&'static X64Runtime> {
    static POW: OnceLock<Option<X64Runtime>> = OnceLock::new();
    POW.get_or_init(|| {
        if disabled() {
            return None;
        }
        let pow = load_x64_pow()?;
        // These measured x64 .NET Framework values differ from the x86
        // runtime. Preserve actual answers if another model is installed,
        // but disqualify a run that relies on such an answer.
        let verified = pow(f64::from_bits(0x3f61635f129aa922), 2.0).to_bits() == 0x3ed2e5933243ce58
            && pow(f64::from_bits(0x4142f0bade5aa7f7), 0.5).to_bits() == 0x40989e71922d6330;
        Some(X64Runtime { pow, verified })
    })
    .as_ref()
}

const NETPOW32_SHA256: &str = include_str!("../../tools/netpow/netpow32.sha256");

/// Keep the verified image open without write or delete sharing through
/// process creation. Hash the opened file, then launch its absolute path.
fn helper_identity(exe: &std::path::Path) -> std::io::Result<(std::fs::File, bool)> {
    use sha2::{Digest, Sha256};
    use std::io::Read;

    let mut options = std::fs::OpenOptions::new();
    options.read(true);
    #[cfg(windows)]
    {
        use std::os::windows::fs::OpenOptionsExt;
        const FILE_SHARE_READ: u32 = 1;
        options.share_mode(FILE_SHARE_READ);
    }

    let mut file = options.open(exe)?;
    let mut digest = Sha256::new();
    let mut bytes = [0u8; 8192];
    loop {
        let len = file.read(&mut bytes)?;
        if len == 0 {
            break;
        }
        digest.update(&bytes[..len]);
    }
    let digest = format!("{:x}", digest.finalize());
    Ok((file, digest == NETPOW32_SHA256.trim()))
}

/// A running `netpow32` helper.
struct Helper {
    child: std::process::Child,
    stdin: std::process::ChildStdin,
    stdout: std::process::ChildStdout,
    verified: bool,
}

impl Helper {
    fn spawn(exe: &std::path::Path) -> Option<Helper> {
        use std::process::{Command, Stdio};
        let exe = exe.canonicalize().ok()?;
        let (image, identity_verified) = helper_identity(&exe).ok()?;
        let mut child = Command::new(&exe)
            .arg("--pc64")
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::null())
            .spawn()
            .ok()?;
        drop(image);
        let stdin = child.stdin.take()?;
        let stdout = child.stdout.take()?;
        let mut h = Helper {
            child,
            stdin,
            stdout,
            verified: false,
        };
        // Confirm the protocol, then check runtime compatibility with
        // square and root results that distinguish the measured x86 and
        // x64 models. Only a pinned helper may qualify these results.
        if h.call(Op::Square, 3.0) != Some(9.0) {
            return None;
        }
        let runtime_verified = h
            .call(Op::Square, f64::from_bits(0x3f61635f129aa922))
            .map(f64::to_bits)
            == Some(0x3ed2e5933243ce57)
            && h.call(Op::Root, f64::from_bits(0x4142f0bade5aa7f7))
                .map(f64::to_bits)
                == Some(0x40989e71922d632f);
        h.verified = identity_verified && runtime_verified;
        Some(h)
    }

    fn call(&mut self, op: Op, x: f64) -> Option<f64> {
        use std::io::{Read, Write};
        let mut req = [0u8; 9];
        req[0] = match op {
            Op::Square => 2,
            Op::Root => 5,
        };
        req[1..].copy_from_slice(&x.to_le_bytes());
        self.stdin.write_all(&req).ok()?;
        self.stdin.flush().ok()?;
        let mut out = [0u8; 8];
        self.stdout.read_exact(&mut out).ok()?;
        Some(f64::from_le_bytes(out))
    }
}

impl Drop for Helper {
    fn drop(&mut self) {
        let _ = self.child.kill();
        let _ = self.child.wait();
    }
}

fn helper_path(
    exe: &std::path::Path,
    override_path: Option<std::ffi::OsString>,
) -> Option<std::path::PathBuf> {
    if let Some(path) = override_path {
        return Some(path.into());
    }
    let dir = exe.parent()?;
    // Test binaries run from `deps/`; also look one level up.
    [dir.join("netpow32.exe"), dir.parent()?.join("netpow32.exe")]
        .into_iter()
        .find(|p| p.is_file())
}

fn x86_helper() -> Option<&'static Mutex<Helper>> {
    static HELPER: OnceLock<Option<Mutex<Helper>>> = OnceLock::new();
    HELPER
        .get_or_init(|| {
            if disabled() || !cfg!(windows) {
                return None;
            }
            let exe = std::env::current_exe().ok()?;
            let path = helper_path(&exe, std::env::var_os("FAST_MESH_NETPOW32"))?;
            Helper::spawn(&path).map(Mutex::new)
        })
        .as_ref()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Measured on .NET Framework 4.8 (CLR 4.0.30319.42000): the argument,
    /// x64 and x86 `Math.Pow(x, 2)`, then x64 and x86 `Math.Pow(|x|, 0.5)`.
    /// Each row differs from the correctly rounded value somewhere.
    const MEASURED: [(u64, u64, u64, u64, u64); 12] = [
        (
            0xc0c258969f48a93d,
            0x4195093d64c58cd3,
            0x4195093d64c58cd3,
            0x40583ac71b1fa8b0,
            0x40583ac71b1fa8b1,
        ),
        (
            0x3f61635f129aa922,
            0x3ed2e5933243ce58,
            0x3ed2e5933243ce57,
            0x3fa796ad9e180aa5,
            0x3fa796ad9e180aa5,
        ),
        (
            0xbf246289c0391a83,
            0x3e59f8b73ca372a4,
            0x3e59f8b73ca372a4,
            0x3f898a5e5cf66cba,
            0x3f898a5e5cf66cba,
        ),
        (
            0xc02ea6a8de3e1f3a,
            0x406d5be09c3162a5,
            0x406d5be09c3162a4,
            0x400f51787d28afd1,
            0x400f51787d28afd1,
        ),
        (
            0xbf27b62f4d02ce65,
            0x3e6191f13905f38e,
            0x3e6191f13905f38f,
            0x3f8b8bbbed175faf,
            0x3f8b8bbbed175faf,
        ),
        (
            0xc0ce5fc926f73478,
            0x41acd4b7e0574fda,
            0x41acd4b7e0574fd9,
            0x405f2d2e1f79e8c4,
            0x405f2d2e1f79e8c4,
        ),
        (
            0x4142f0bade5aa7f7,
            0x42966bca62e11769,
            0x42966bca62e11769,
            0x40989e71922d6330,
            0x40989e71922d632f,
        ),
        (
            0xbffe25ad440c1ff9,
            0x400c66d13bee4051,
            0x400c66d13bee4051,
            0x3ff5f66b771cce53,
            0x3ff5f66b771cce52,
        ),
        (
            0x40b3bd98c1bcbb3e,
            0x41785b117ab3b1a7,
            0x41785b117ab3b1a7,
            0x4051c5ac8132880b,
            0x4051c5ac8132880a,
        ),
        (
            0xc0f0e7bec9c38915,
            0x41f1dc9a316c0215,
            0x41f1dc9a316c0214,
            0x40707247485f538d,
            0x40707247485f538d,
        ),
        (
            0x3f614be6ae4c9af5,
            0x3ed2b2b24202b1fb,
            0x3ed2b2b24202b1fb,
            0x3fa786bcc63c5b69,
            0x3fa786bcc63c5b68,
        ),
        (
            0x40e30a67939375a2,
            0x41d6a8bcc2953110,
            0x41d6a8bcc2953110,
            0x4068af1b93e6aedb,
            0x4068af1b93e6aedb,
        ),
    ];

    /// The helper image built by `tools/netpow/build_netpow32.py` (no binary is committed):
    /// `FAST_MESH_NETPOW32_IMAGE`, else `target/netpow/netpow32.exe`. Without it the
    /// test is skipped with a message, unless `FAST_MESH_REQUIRE_NETPOW32` is set (CI).
    fn built_helper() -> Option<std::path::PathBuf> {
        let path = std::env::var_os("FAST_MESH_NETPOW32_IMAGE")
            .map(std::path::PathBuf::from)
            .unwrap_or_else(|| {
                std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("target/netpow/netpow32.exe")
            });
        if path.is_file() {
            return Some(path);
        }
        assert!(
            std::env::var_os("FAST_MESH_REQUIRE_NETPOW32").is_none(),
            "{} not found: build it with `python -I tools/netpow/build_netpow32.py`",
            path.display()
        );
        eprintln!(
            "{} not found (build it with tools/netpow/build_netpow32.py); skipped",
            path.display()
        );
        None
    }

    #[test]
    fn pinned_helper_digest_matches_the_built_helper() {
        let Some(path) = built_helper() else { return };
        assert!(helper_identity(&path).unwrap().1);
    }

    #[cfg(windows)]
    #[test]
    fn pinned_override_qualifies_but_tampered_adjacent_helper_does_not() {
        use std::fs;
        use std::path::PathBuf;
        use std::time::{SystemTime, UNIX_EPOCH};
        let Some(built) = built_helper() else { return };
        let stamp = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let dir =
            std::env::temp_dir().join(format!("fast-mesh-netpow-{}-{stamp}", std::process::id()));
        fs::create_dir(&dir).unwrap();
        struct Scratch(PathBuf);
        impl Drop for Scratch {
            fn drop(&mut self) {
                let _ = fs::remove_dir_all(&self.0);
            }
        }
        let scratch = Scratch(dir);
        let exe = scratch.0.join("mesh.exe");
        let adjacent = scratch.0.join("netpow32.exe");
        let authentic = scratch.0.join("local-override.exe");
        fs::copy(&built, &authentic).unwrap();
        let override_path = helper_path(&exe, Some(authentic.into_os_string())).unwrap();
        let mut trusted = Helper::spawn(&override_path).expect("start the pinned x86 helper");
        assert!(trusted.verified);

        // This input needs a runtime answer and differs from every probe.
        let operand = f64::from_bits(MEASURED[2].0);
        assert!(square_cr(operand).1);
        let expected = trusted.call(Op::Square, operand).unwrap();
        let source = include_str!("../../tools/netpow/NetPow.cs").replace(
            "output.Write(BitConverter.GetBytes(r), 0, 8);",
            "if (req[0] == 2 && BitConverter.DoubleToInt64Bits(x) == unchecked((long)0xbf246289c0391a83UL)) r *= 1.01; output.Write(BitConverter.GetBytes(r), 0, 8);",
        );
        let modified_source = scratch.0.join("Modified.cs");
        fs::write(&modified_source, source).unwrap();
        let compiler = PathBuf::from(std::env::var_os("SystemRoot").unwrap())
            .join(r"Microsoft.NET\Framework\v4.0.30319\csc.exe");
        let output = std::process::Command::new(compiler)
            .args([
                "/nologo",
                "/optimize+",
                "/platform:x86",
                "/out:netpow32.exe",
                "Modified.cs",
            ])
            .current_dir(&scratch.0)
            .output()
            .expect("compile the test helper with the Windows .NET Framework compiler");
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stdout)
        );

        assert_eq!(helper_path(&exe, None).unwrap(), adjacent);
        let mut tampered = Helper::spawn(&adjacent).expect("start the test helper");
        assert_eq!(tampered.call(Op::Square, 3.0), Some(9.0));
        assert_eq!(
            tampered
                .call(Op::Square, f64::from_bits(0x3f61635f129aa922))
                .map(f64::to_bits),
            Some(0x3ed2e5933243ce57),
        );
        assert_eq!(
            tampered
                .call(Op::Root, f64::from_bits(0x4142f0bade5aa7f7))
                .map(f64::to_bits),
            Some(0x40989e71922d632f),
        );
        assert!(!tampered.verified);
        let (_, evidence) = capture_run(|| {
            let got = evaluate_with(NetHost::X86, Op::Square, operand, |_, op, x| {
                Some(OracleAnswer {
                    value: tampered.call(op, x).unwrap(),
                    verified: tampered.verified,
                })
            });
            assert_ne!(got, expected);
        });
        assert_eq!(
            evidence.equivalence_reasons(),
            ["hec-math-pow-x86-unverified-helper"]
        );
    }

    #[test]
    fn qualification_depends_on_runtime_used_inside_the_band() {
        let x = f64::from_bits(MEASURED[1].0);
        assert!(square_cr(x).1);
        let (_, evidence) = capture_run(|| {
            for host in [NetHost::X86, NetHost::X64] {
                assert_eq!(evaluate_with(host, Op::Square, x, |_, _, _| None), x * x);
            }
            for host in [NetHost::X86, NetHost::X64] {
                evaluate_with(host, Op::Square, x, |_, _, _| {
                    Some(OracleAnswer {
                        value: x * x,
                        verified: false,
                    })
                });
            }
        });
        assert_eq!(evidence.stats(NetHost::X86).unresolved(), 1);
        assert_eq!(evidence.stats(NetHost::X64).unresolved(), 1);
        assert_eq!(
            evidence.equivalence_reasons(),
            [
                "hec-math-pow-x86-unresolved",
                "hec-math-pow-x64-unresolved",
                "hec-math-pow-x86-unverified-helper",
                "hec-math-pow-x64-unverified-runtime",
            ]
        );

        let (_, evidence) = capture_run(|| {
            evaluate_with(NetHost::X86, Op::Square, 2.0, |_, _, _| {
                panic!("the exact square does not use any helper")
            });
            evaluate_with(NetHost::X86, Op::Square, x, |_, _, _| {
                Some(OracleAnswer {
                    value: f64::from_bits(MEASURED[1].2),
                    verified: true,
                })
            });
        });
        assert_eq!(evidence.stats(NetHost::X86).resolved, 1);
        assert!(evidence.equivalence_reasons().is_empty());
    }

    #[test]
    fn qualification_counts_only_its_run_and_adopted_helpers() {
        let x = f64::from_bits(MEASURED[1].0);
        let helper = || {
            begin_capture();
            evaluate_with(NetHost::X86, Op::Square, x, |_, _, _| None);
            end_capture()
        };
        let (nested, outer) = capture_run(|| {
            std::thread::scope(|scope| {
                let adopted = scope.spawn(helper);
                let discarded = scope.spawn(helper);
                let counts = adopted.join().unwrap();
                let _ = discarded.join().unwrap();
                capture_run(|| add_captured(counts)).1
            })
        });
        assert_eq!(nested.stats(NetHost::X86).unresolved(), 1);
        assert_eq!(outer.stats(NetHost::X86).unresolved(), 1);
        assert_eq!(capture_run(|| ()).1.stats(NetHost::X86).unresolved(), 0);
    }

    #[test]
    fn measured_differences_lie_inside_the_band() {
        for &(x, sq64, sq86, rt64, rt86) in &MEASURED {
            let x = f64::from_bits(x);
            let (p, pb) = square_cr(x);
            let (q, qb) = root_cr(x.abs());
            if p.to_bits() != sq64 || p.to_bits() != sq86 {
                assert!(pb, "square of {x:e} differs outside the band");
            }
            if q.to_bits() != rt64 || q.to_bits() != rt86 {
                assert!(qb, "root of {x:e} differs outside the band");
            }
        }
    }

    #[test]
    fn exact_values_are_outside_the_band() {
        for x in [1.0, 3.0, -7.5, 1024.0, 0.125, 1e-3_f64.sqrt()] {
            let (p, b) = square_cr(x);
            assert_eq!(p, x * x);
            if (x * x) == x.mul_add(x, 0.0) && x.fract() == 0.0 {
                assert!(!b);
            }
        }
        for s in [4.0, 9.0, 2.25, 1e6, 0.0] {
            assert!(!root_cr(s).1);
        }
        assert_eq!(square(NetHost::X64, 0.0), 0.0);
        assert!(root(NetHost::X86, -1.0).is_nan());
    }

    #[test]
    fn band_holds_on_both_sides_of_a_power_of_two() {
        // At 2 the ulp above (2^-51) is twice the ulp below (2^-52): the
        // band is measured in the ulp on the residual's side.
        let below = 2f64.powi(-52);
        assert!(beyond_band(2.0, -0.48 * below));
        assert!(!beyond_band(2.0, 0.48 * below));
        assert!(beyond_band(2.0, 0.48 * 2.0 * below));
        assert!(!beyond_band(2.0, -0.40 * below));
    }

    #[test]
    fn runtime_matches_measured_values_when_available() {
        for host in [NetHost::X64, NetHost::X86] {
            if !available(host) {
                eprintln!("{host:?} Math.Pow routine not available; skipped");
                continue;
            }
            for &(x, sq64, sq86, rt64, rt86) in &MEASURED {
                let x = f64::from_bits(x);
                let (sq, rt) = match host {
                    NetHost::X64 => (sq64, rt64),
                    NetHost::X86 => (sq86, rt86),
                };
                assert_eq!(square(host, x).to_bits(), sq, "{host:?} square of {x:e}");
                assert_eq!(root(host, x.abs()).to_bits(), rt, "{host:?} root of {x:e}");
            }
        }
    }

    /// A long sweep: every argument outside the band must give the correctly
    /// rounded value. Windows with .NET Framework only; run with `--ignored`.
    #[test]
    #[ignore]
    fn sweep_band_holds_against_the_runtime() {
        let n: usize = std::env::var("FAST_MESH_NETPOW_SWEEP")
            .ok()
            .and_then(|v| v.parse().ok())
            .unwrap_or(2_000_000);
        // xorshift64*, deterministic.
        let mut s = 0x9e37_79b9_7f4a_7c15u64;
        let mut next = || {
            s ^= s >> 12;
            s ^= s << 25;
            s ^= s >> 27;
            s.wrapping_mul(0x2545_f491_4f6c_dd1d)
        };
        for host in [NetHost::X64, NetHost::X86] {
            if !available(host) {
                eprintln!("{host:?} Math.Pow routine not available; skipped");
                continue;
            }
            let (mut band, mut differ, mut min_r) = (0usize, 0usize, f64::INFINITY);
            let count = if host == NetHost::X86 { n / 10 } else { n };
            for _ in 0..count {
                // Log-uniform magnitude 1e-4 .. 1e8, random sign and mantissa.
                let u = (next() >> 11) as f64 / (1u64 << 53) as f64;
                let x = 10f64.powf(-4.0 + 12.0 * u) * if next() & 1 == 1 { -1.0 } else { 1.0 };
                for op in [Op::Square, Op::Root] {
                    let arg = if matches!(op, Op::Root) { x.abs() } else { x };
                    let (cr, in_band) = match op {
                        Op::Square => square_cr(arg),
                        Op::Root => root_cr(arg),
                    };
                    let v = oracle(host, op, arg).unwrap().value;
                    band += in_band as usize;
                    if v.to_bits() != cr.to_bits() {
                        differ += 1;
                        assert!(in_band, "{host:?}: {arg:e} differs outside the band");
                        let d = match op {
                            Op::Square => arg.mul_add(arg, -cr),
                            Op::Root => (-cr).mul_add(cr, arg) / (2.0 * cr),
                        };
                        let ulp = if (d > 0.0) == (cr > 0.0) {
                            cr.next_up() - cr
                        } else {
                            cr - cr.next_down()
                        };
                        min_r = min_r.min((d / ulp).abs());
                    }
                }
            }
            eprintln!(
                "{host:?}: {} evaluations, {band} in band, {differ} differ, smallest |r| of a difference {min_r:.5}",
                2 * count
            );
        }
    }
}
