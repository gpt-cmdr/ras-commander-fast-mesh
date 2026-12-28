//! Parallel gzip for HDF5 chunks with byte-identical files.
//!
//! HDF5 compresses chunks one at a time through its deflate filter
//! (`H5Z__filter_deflate`: `compress2` into a `compressBound` buffer at the
//! dataset's level). This module registers a replacement for filter id 1
//! (`deflate`) that does exactly the same, plus one shortcut: before a
//! dataset is written, the writer compresses the chunks it is about to hand
//! HDF5 on all threads ([`precompress`]). When HDF5 later passes a chunk to the
//! filter, a stored result for that exact input (same length, same bytes) is
//! returned instead of compressing again. `compress2` output depends only on
//! the input and the level, and both run the same statically linked zlib, so
//! every chunk is identical to what the built-in filter writes.
//!
//! HDF5 still drives the write: chunking, chunk cache, flush order, file
//! space allocation and metadata are unchanged. The filter id is below 256,
//! so its name is not stored in the file. Decompression is the built-in
//! filter's `inflate` loop.

use crate::fxhash::FxHashMap;
use hdf5_sys::h5::{H5allocate_memory, H5free_memory};
use hdf5_sys::h5z::{H5Z_CLASS_T_VERS, H5Z_FILTER_DEFLATE, H5Z_FLAG_REVERSE, H5Z_class2_t};
use libz_sys as z;
use std::ffi::c_void;
use std::hash::Hasher;
use std::sync::Mutex;

/// Stored results: (level, input length, input hash) -> [(input, compressed)].
type Store = FxHashMap<(u32, usize, u64), Vec<(Vec<u8>, Vec<u8>)>>;
static STORE: Mutex<Option<Store>> = Mutex::new(None);

/// `FAST_MESH_PZIP_TRACE` set: report each compressed chunk (stderr).
fn trace() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("FAST_MESH_PZIP_TRACE").is_some())
}

fn hash(b: &[u8]) -> u64 {
    let mut h = crate::fxhash::FxHasher::default();
    h.write(b);
    h.finish()
}

/// `compress2` at `level` into a `compressBound` buffer, as HDF5 does.
fn compress(input: &[u8], level: i32) -> Option<Vec<u8>> {
    // zlib lengths are `uLong` (32 bits on Windows): HDF5 refuses larger
    // chunks too ("nbytes too large to cast to uLong").
    if input.len() as z::uLong as usize != input.len() {
        return None;
    }
    // SAFETY: `compressBound` only computes a size from its argument.
    let bound = unsafe { z::compressBound(input.len() as z::uLong) };
    let mut out = vec![0u8; bound as usize];
    let mut n = bound;
    // SAFETY: `out` has `n` writable bytes, `input` has the length passed (checked
    // above to fit `uLong`), and the two do not overlap.
    let status = unsafe {
        z::compress2(
            out.as_mut_ptr(),
            &mut n,
            input.as_ptr(),
            input.len() as z::uLong,
            level,
        )
    };
    (status == z::Z_OK).then(|| {
        out.truncate(n as usize);
        out
    })
}

/// Compress `chunks` (the exact chunk buffers HDF5 will filter) on all
/// threads and store the results for the filter. Small inputs are left to
/// the filter itself.
pub fn precompress(chunks: Vec<Vec<u8>>, level: u32) {
    if level > 9 || crate::par::threads() <= 1 || chunks.len() < 2 {
        return;
    }
    let done: Vec<Option<Vec<u8>>> =
        crate::par::map(chunks.len(), 1, |k| compress(&chunks[k], level as i32));
    let mut g = STORE.lock().unwrap_or_else(|e| e.into_inner());
    let store = g.get_or_insert_with(Store::default);
    for (input, out) in chunks.into_iter().zip(done) {
        if let Some(out) = out {
            store
                .entry((level, input.len(), hash(&input)))
                .or_default()
                .push((input, out));
        }
    }
}

/// Drop every stored result. The writer calls this when a file is complete
/// (closed, so HDF5 has flushed every chunk), so results HDF5 never asked
/// for (for example a chunk whose bytes differed) do not accumulate.
pub fn clear() {
    if let Ok(mut g) = STORE.lock() {
        *g = None;
    }
}

fn take(input: &[u8], level: u32) -> Option<Vec<u8>> {
    let mut g = STORE.lock().ok()?;
    let store = g.as_mut()?;
    let key = (level, input.len(), hash(input));
    let list = store.get_mut(&key)?;
    let i = list.iter().position(|(inp, _)| inp.as_slice() == input)?;
    let (_, out) = list.swap_remove(i);
    if list.is_empty() {
        store.remove(&key);
    }
    Some(out)
}

/// HDF5 filter callback (same contract as `H5Z__filter_deflate`).
extern "C" fn filter(
    flags: u32,
    cd_nelmts: usize,
    cd_values: *const u32,
    nbytes: usize,
    buf_size: *mut usize,
    buf: *mut *mut c_void,
) -> usize {
    // SAFETY: only HDF5 calls this, through the class `register` installs, under
    // its filter contract: `cd_values` has `cd_nelmts` values, `*buf` is a buffer
    // from HDF5's allocator with `*buf_size` bytes, and its first `nbytes` are the
    // input. The new buffer is at least `out.len()` bytes and separate from `out`.
    // `input` is not used after `*buf` is freed and replaced.
    unsafe {
        if cd_nelmts != 1
            || cd_values.is_null()
            || *cd_values > 9
            || buf.is_null()
            || (*buf).is_null()
            || buf_size.is_null()
        {
            return 0;
        }
        let level = *cd_values as i32;
        if flags & H5Z_FLAG_REVERSE != 0 {
            return inflate(nbytes, buf_size, buf);
        }
        if nbytes as z::uLong as usize != nbytes {
            return 0; // as HDF5: a chunk too large for zlib's uLong
        }
        let input = std::slice::from_raw_parts(*buf as *const u8, nbytes);
        let stored = take(input, level as u32);
        if trace() {
            eprintln!(
                "pzip {} {nbytes}",
                if stored.is_some() { "hit" } else { "miss" }
            );
        }
        let Some(out) = stored.or_else(|| compress(input, level)) else {
            return 0;
        };
        let bound = z::compressBound(nbytes as z::uLong) as usize;
        let dst = H5allocate_memory(bound.max(out.len()), 0) as *mut u8;
        if dst.is_null() {
            return 0;
        }
        std::ptr::copy_nonoverlapping(out.as_ptr(), dst, out.len());
        H5free_memory(*buf);
        *buf = dst as *mut c_void;
        *buf_size = bound.max(out.len());
        out.len()
    }
}

/// The built-in filter's decompression: `inflate` with `Z_SYNC_FLUSH`,
/// doubling the output buffer as needed.
///
/// # Safety
///
/// `buf` and `buf_size` must be valid for reads and writes, and `*buf` must come
/// from HDF5's allocator and hold at least `nbytes` readable bytes.
unsafe fn inflate(nbytes: usize, buf_size: *mut usize, buf: *mut *mut c_void) -> usize {
    // SAFETY: the caller guarantees `buf`, `buf_size` and the `nbytes` input bytes.
    // `s` points to a zeroed `z_stream` that is not moved while zlib uses it, and
    // `inflateInit_` succeeds before `inflate` runs. `next_out`/`avail_out` always
    // describe the unused end of `out` and are reset when it is reallocated. At
    // most `nalloc` bytes were produced, so `total` fits both `out` and `dst`.
    unsafe {
        if nbytes as z::uInt as usize != nbytes {
            return 0;
        }
        let mut nalloc = (*buf_size).max(1);
        if nalloc as z::uInt as usize != nalloc {
            return 0;
        }
        let mut out: Vec<u8> = vec![0u8; nalloc];
        // A zeroed C `z_stream` (null allocators = zlib's defaults), only
        // accessed through the raw pointer.
        let mut strm = std::mem::MaybeUninit::<z::z_stream>::zeroed();
        let s = strm.as_mut_ptr();
        (*s).next_in = *buf as *mut u8;
        (*s).avail_in = nbytes as z::uInt;
        (*s).next_out = out.as_mut_ptr();
        (*s).avail_out = nalloc as z::uInt;
        if z::inflateInit_(
            s,
            z::zlibVersion(),
            std::mem::size_of::<z::z_stream>() as i32,
        ) != z::Z_OK
        {
            return 0;
        }
        loop {
            let status = z::inflate(s, z::Z_SYNC_FLUSH);
            if status == z::Z_STREAM_END {
                break;
            }
            if status != z::Z_OK {
                z::inflateEnd(s);
                return 0;
            }
            if (*s).avail_out == 0 {
                // Doubling stays within zlib's uInt counts, else fail as a
                // filter error instead of overflowing.
                let Some(next) = nalloc
                    .checked_mul(2)
                    .filter(|&n| n as z::uInt as usize == n)
                else {
                    z::inflateEnd(s);
                    return 0;
                };
                nalloc = next;
                out.resize(nalloc, 0);
                (*s).next_out = out.as_mut_ptr().add((*s).total_out as usize);
                (*s).avail_out = (nalloc - (*s).total_out as usize) as z::uInt;
            }
        }
        let total = (*s).total_out as usize;
        z::inflateEnd(s);
        let dst = H5allocate_memory(nalloc, 0) as *mut u8;
        if dst.is_null() {
            return 0;
        }
        std::ptr::copy_nonoverlapping(out.as_ptr(), dst, total);
        H5free_memory(*buf);
        *buf = dst as *mut c_void;
        *buf_size = nalloc;
        total
    }
}

static NAME: &[u8] = b"deflate\0";

/// Register the filter in place of HDF5's built-in deflate (once, under the
/// HDF5 lock, after `H5open`).
pub(super) fn register() -> bool {
    let class = Box::leak(Box::new(H5Z_class2_t {
        version: H5Z_CLASS_T_VERS as i32,
        id: H5Z_FILTER_DEFLATE,
        encoder_present: 1,
        decoder_present: 1,
        name: NAME.as_ptr() as *const _,
        can_apply: None,
        set_local: None,
        filter: Some(filter),
    }));
    // The public `H5Zregister` refuses ids below 256 ("unable to modify
    // predefined filters"). The library-internal `H5Z_register` (linked from
    // the bundled static HDF5) replaces the table entry for the id in place,
    // which is all this needs; a missing symbol fails the build. Its
    // prototype and `H5Z_class2_t` layout were checked against the bundled
    // HDF5 2.2.0 only, so any other library version keeps the built-in filter
    // (and the writer then skips precompression).
    // SAFETY: the declaration matches the C prototype of the bundled HDF5 2.2.0.
    unsafe extern "C" {
        fn H5Z_register(cls: *const H5Z_class2_t) -> hdf5_sys::h5::herr_t;
    }
    let (mut a, mut b, mut c) = (0u32, 0u32, 0u32);
    // SAFETY: the three pointers are to live local `u32`s.
    unsafe { hdf5_sys::h5::H5get_libversion(&mut a, &mut b, &mut c) };
    if (a, b, c) != (2, 2, 0) {
        if trace() {
            eprintln!("pzip not registered: HDF5 {a}.{b}.{c} (checked against 2.2.0)");
        }
        return false;
    }
    // SAFETY: the version check above confirmed the library the prototype was
    // checked against. `class` is leaked, so it and the `'static` name it points to
    // outlive the library, and the caller holds the HDF5 lock after `H5open`.
    let ok = unsafe { H5Z_register(class as *const H5Z_class2_t) >= 0 };
    if trace() {
        eprintln!("pzip registered: {ok}");
    }
    ok
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pzip_precompress_hits_exact_bytes_and_misses_on_mismatch() {
        let _guard = hdf5_sys::LOCK.lock();
        clear();
        let c0: Vec<u8> = (0..65536).map(|i| ((i * 31) & 0xff) as u8).collect();
        let c1: Vec<u8> = (0..65536).map(|i| ((i * 17 + 5) & 0xff) as u8).collect();
        let expected0 = compress(&c0, 1).expect("zlib compress2 c0");
        let expected1 = compress(&c1, 1).expect("zlib compress2 c1");
        crate::par::with_threads(4, || {
            precompress(vec![c0.clone(), c1.clone()], 1);
        });
        // Byte-mismatch guard: flipping one byte must miss even with same length.
        let mut wrong = c0.clone();
        wrong[1234] ^= 1;
        assert!(take(&wrong, 1).is_none());
        // Exact inputs hit and match `compress2` byte-for-byte.
        assert_eq!(take(&c0, 1).as_deref(), Some(expected0.as_slice()));
        assert_eq!(take(&c1, 1).as_deref(), Some(expected1.as_slice()));
        // Entries are consumed on hit.
        assert!(take(&c0, 1).is_none());
        // `clear` drops unused stored chunks.
        crate::par::with_threads(4, || {
            precompress(vec![c0.clone(), c1.clone()], 1);
        });
        clear();
        assert!(take(&c0, 1).is_none());
    }
}
