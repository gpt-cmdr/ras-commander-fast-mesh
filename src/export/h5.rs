//! Minimal safe wrapper over the HDF5 C API (`hdf5-metno-sys`, bundled static build).
//!
//! The write features the HEC-RAS geometry writer needs are exposed:
//! files with earliest-format bounds, groups, chunked gzip datasets of i32/f32/f64,
//! packed compound datasets written from raw bytes, and fixed-length NULLTERM
//! ASCII attributes (the form HEC-RAS writes). Raw link inspection detects
//! unreadable feature links before the pure-Rust [`super::reader`] reads data.
//! Every call holds the crate-wide re-entrant HDF5 lock, so
//! concurrent callers (for example parallel tests) are serialized.

use hdf5_sys::h5::{H5open, herr_t, hsize_t};
use hdf5_sys::h5a::{H5Aclose, H5Acreate2, H5Adelete, H5Aexists, H5Awrite};
use hdf5_sys::h5d::{H5Dclose, H5Dcreate2, H5Dopen2, H5Dwrite};
use hdf5_sys::h5e::{H5E_DEFAULT, H5Eset_auto2};
use hdf5_sys::h5f::{
    H5F_ACC_EXCL, H5F_ACC_RDONLY, H5F_ACC_RDWR, H5F_libver_t, H5F_scope_t, H5Fclose, H5Fcreate,
    H5Fflush, H5Fopen,
};
use hdf5_sys::h5g::{H5Gclose, H5Gcreate2, H5Gopen2};
use hdf5_sys::h5i::hid_t;
use hdf5_sys::h5l::{H5L_info2_t, H5L_type_t, H5Ldelete, H5Lexists, H5Lget_info2};
use hdf5_sys::h5p::{
    H5P_CLS_DATASET_CREATE, H5P_CLS_FILE_ACCESS, H5P_DEFAULT, H5Pclose, H5Pcreate, H5Pset_chunk,
    H5Pset_deflate, H5Pset_libver_bounds,
};
use hdf5_sys::h5s::{H5S_ALL, H5S_UNLIMITED, H5S_class_t, H5Sclose, H5Screate, H5Screate_simple};
use hdf5_sys::h5t::{
    H5T_C_S1, H5T_NATIVE_DOUBLE, H5T_NATIVE_FLOAT, H5T_NATIVE_INT, H5T_NATIVE_UINT8, H5T_class_t,
    H5T_cset_t, H5T_str_t, H5Tclose, H5Tcopy, H5Tcreate, H5Tget_size, H5Tinsert, H5Tset_cset,
    H5Tset_size, H5Tset_strpad,
};
use std::ffi::{CString, c_void};
use std::fmt;
use std::path::Path;

/// Error from an HDF5 call, with the operation and object it concerned.
#[derive(Debug, Clone, PartialEq)]
pub struct H5Error(pub String);

impl fmt::Display for H5Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "HDF5: {}", self.0)
    }
}

impl std::error::Error for H5Error {}

pub type Result<T> = std::result::Result<T, H5Error>;

fn err<T>(what: impl Into<String>) -> Result<T> {
    Err(H5Error(what.into()))
}

fn cstr(s: &str) -> Result<CString> {
    CString::new(s).map_err(|_| H5Error(format!("name contains NUL: {s:?}")))
}

/// Whether the parallel-precompression deflate filter is registered.
static PZIP: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);

/// Hand the chunks HDF5 is about to filter to [`super::pzip::precompress`]:
/// the dataset is chunked by rows only (every other chunk dimension spans
/// the whole extent), so chunk `k` is a contiguous run of rows, the last one
/// zero-padded to the chunk size.
fn precompress_rows(buf: &[u8], shape: &[usize], chunk: &[hsize_t], elem: usize, level: u32) {
    const MIN_BYTES: usize = 256 * 1024;
    if !PZIP.load(std::sync::atomic::Ordering::Relaxed)
        || buf.len() < MIN_BYTES
        || shape.is_empty()
        || shape.len() != chunk.len()
        || shape[1..]
            .iter()
            .zip(&chunk[1..])
            .any(|(&d, &c)| d as hsize_t != c)
    {
        return;
    }
    let row_bytes = elem * shape[1..].iter().product::<usize>();
    let cr = chunk[0] as usize;
    // No copy when the precompression would not run: one thread, or a
    // single chunk (`pzip::precompress` needs at least two).
    if row_bytes == 0
        || cr == 0
        || buf.len() != row_bytes * shape[0]
        || crate::par::threads() <= 1
        || shape[0] <= cr
    {
        return;
    }
    let size = cr * row_bytes;
    let chunks: Vec<Vec<u8>> = (0..shape[0].div_ceil(cr))
        .map(|k| {
            let start = k * size;
            let end = (start + size).min(buf.len());
            let mut c = buf[start..end].to_vec();
            c.resize(size, 0);
            c
        })
        .collect();
    super::pzip::precompress(chunks, level);
}

fn lock() -> impl Sized + 'static {
    let g = hdf5_sys::LOCK.lock();
    static INIT: std::sync::Once = std::sync::Once::new();
    // SAFETY: the library lock `g` is held. `H5open` takes no arguments; a null
    // callback and client data are the documented way to turn error printing off.
    INIT.call_once(|| unsafe {
        H5open();
        // Errors are reported through return codes; silence the stderr stack dump.
        H5Eset_auto2(H5E_DEFAULT, None, std::ptr::null_mut());
        // Deflate with parallel precompression (byte-identical chunks).
        PZIP.store(
            super::pzip::register(),
            std::sync::atomic::Ordering::Relaxed,
        );
    });
    g
}

fn check(code: herr_t, what: impl FnOnce() -> String) -> Result<()> {
    if code < 0 { err(what()) } else { Ok(()) }
}

fn check_id(id: hid_t, what: impl FnOnce() -> String) -> Result<hid_t> {
    if id < 0 { err(what()) } else { Ok(id) }
}

/// HDF5 library version (major, minor, release) linked into this binary.
pub fn library_version() -> (u32, u32, u32) {
    let _g = lock();
    let (mut a, mut b, mut c) = (0u32, 0u32, 0u32);
    // SAFETY: the lock is held and the three pointers are to live local `u32`s.
    unsafe {
        hdf5_sys::h5::H5get_libversion(&mut a, &mut b, &mut c);
    }
    (a, b, c)
}

macro_rules! handle {
    ($name:ident, $close:ident) => {
        pub struct $name(hid_t);
        impl $name {
            pub fn id(&self) -> hid_t {
                self.0
            }
        }
        impl Drop for $name {
            fn drop(&mut self) {
                let _g = lock();
                // SAFETY: this handle owns the id, which its constructor checked, and
                // closes it only here. HDF5 returns an error for an id that is no
                // longer open.
                unsafe {
                    $close(self.0);
                }
            }
        }
    };
}

pub struct File(hid_t);
impl File {
    pub fn id(&self) -> hid_t {
        self.0
    }
}
impl Drop for File {
    fn drop(&mut self) {
        let _g = lock();
        // SAFETY: this handle owns the file id, which its constructor checked, and
        // closes it only here; the lock is held.
        unsafe {
            H5Fclose(self.0);
        }
        // Chunks are flushed by now (or, for a dataset still open, are
        // compressed inline when it closes): drop any stored results.
        super::pzip::clear();
    }
}
handle!(Group, H5Gclose);
handle!(Dataset, H5Dclose);
handle!(Space, H5Sclose);
handle!(Type, H5Tclose);
handle!(Plist, H5Pclose);
handle!(Attr, H5Aclose);

/// Element type of a numeric dataset.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Num {
    I32,
    F32,
    F64,
    U8,
}

impl Num {
    pub fn size(self) -> usize {
        match self {
            Num::I32 | Num::F32 => 4,
            Num::F64 => 8,
            Num::U8 => 1,
        }
    }
    fn native(self) -> hid_t {
        // Global type ids are valid only after H5open, which `lock` guarantees.
        let _g = lock();
        {
            match self {
                Num::I32 => *H5T_NATIVE_INT,
                Num::F32 => *H5T_NATIVE_FLOAT,
                Num::F64 => *H5T_NATIVE_DOUBLE,
                Num::U8 => *H5T_NATIVE_UINT8,
            }
        }
    }
}

/// Plain-old-data element that maps to a [`Num`].
pub trait Element: Copy + Default {
    const NUM: Num;
}
impl Element for i32 {
    const NUM: Num = Num::I32;
}
impl Element for f32 {
    const NUM: Num = Num::F32;
}
impl Element for f64 {
    const NUM: Num = Num::F64;
}
impl Element for u8 {
    const NUM: Num = Num::U8;
}

/// Fixed-length NULLTERM ASCII string type of `size` bytes (HEC-RAS attribute style).
pub fn string_type(size: usize) -> Result<Type> {
    let _g = lock();
    // SAFETY: the lock is held, so the predefined string type id is initialized.
    // The setters act on the copy `t` owns, after its id was checked.
    unsafe {
        let t = Type(check_id(H5Tcopy(*H5T_C_S1), || "H5Tcopy".into())?);
        check(H5Tset_size(t.0, size.max(1)), || "H5Tset_size".into())?;
        check(H5Tset_strpad(t.0, H5T_str_t::H5T_STR_NULLTERM), || {
            "H5Tset_strpad".into()
        })?;
        check(H5Tset_cset(t.0, H5T_cset_t::H5T_CSET_ASCII), || {
            "H5Tset_cset".into()
        })?;
        Ok(t)
    }
}

/// Member of a packed compound type.
pub enum Member {
    /// Fixed-length NULLTERM ASCII field of the given byte size.
    Str(usize),
    Num(Num),
}

impl Member {
    pub fn size(&self) -> usize {
        match self {
            Member::Str(n) => *n,
            Member::Num(n) => n.size(),
        }
    }
}

/// Packed compound type (no alignment padding), as HEC-RAS writes its `Attributes` tables.
pub fn compound_type(members: &[(&str, Member)]) -> Result<Type> {
    let _g = lock();
    let total: usize = members.iter().map(|(_, m)| m.size()).sum();
    // SAFETY: the lock is held and every id is checked before use. `n` is
    // NUL-terminated and outlives `H5Tinsert`, which copies the name and the
    // member type. HDF5 returns an error for a member that does not fit.
    unsafe {
        let t = Type(check_id(
            H5Tcreate(H5T_class_t::H5T_COMPOUND, total),
            || "H5Tcreate compound".into(),
        )?);
        let mut off = 0usize;
        for (name, m) in members {
            let n = cstr(name)?;
            let mt = match m {
                Member::Str(s) => string_type(*s)?,
                Member::Num(x) => Type(check_id(H5Tcopy(x.native()), || "H5Tcopy".into())?),
            };
            check(H5Tinsert(t.0, n.as_ptr(), off, mt.0), || {
                format!("H5Tinsert {name}")
            })?;
            off += m.size();
        }
        Ok(t)
    }
}

impl File {
    /// Create a new file; fails if it exists. Object formats are bounded to the
    /// HDF5 1.8 format so HEC-RAS's older HDF5 library can read the file.
    pub fn create_new(path: &Path) -> Result<File> {
        let _g = lock();
        let p = cstr(&path.to_string_lossy())?;
        // SAFETY: the lock is held, `p` is a NUL-terminated path that outlives the
        // call, and `fapl` is a checked property list that is open until the end.
        unsafe {
            let fapl = Plist(check_id(H5Pcreate(*H5P_CLS_FILE_ACCESS), || {
                "H5Pcreate fapl".into()
            })?);
            check(
                H5Pset_libver_bounds(
                    fapl.0,
                    H5F_libver_t::H5F_LIBVER_EARLIEST,
                    H5F_libver_t::H5F_LIBVER_V18,
                ),
                || "H5Pset_libver_bounds".into(),
            )?;
            let id = H5Fcreate(p.as_ptr(), H5F_ACC_EXCL, H5P_DEFAULT, fapl.0);
            Ok(File(check_id(id, || format!("create {}", path.display()))?))
        }
    }

    pub fn open(path: &Path, write: bool) -> Result<File> {
        let _g = lock();
        let p = cstr(&path.to_string_lossy())?;
        // SAFETY: the lock is held, `p` is a NUL-terminated path that outlives the
        // call, and `fapl` is a checked property list that is open until the end.
        unsafe {
            let fapl = Plist(check_id(H5Pcreate(*H5P_CLS_FILE_ACCESS), || {
                "H5Pcreate fapl".into()
            })?);
            check(
                H5Pset_libver_bounds(
                    fapl.0,
                    H5F_libver_t::H5F_LIBVER_EARLIEST,
                    H5F_libver_t::H5F_LIBVER_V18,
                ),
                || "H5Pset_libver_bounds".into(),
            )?;
            let flags = if write { H5F_ACC_RDWR } else { H5F_ACC_RDONLY };
            let id = H5Fopen(p.as_ptr(), flags, fapl.0);
            Ok(File(check_id(id, || format!("open {}", path.display()))?))
        }
    }

    pub fn flush(&self) -> Result<()> {
        let _g = lock();
        // SAFETY: the lock is held and `self` keeps the file id open.
        unsafe {
            check(H5Fflush(self.0, H5F_scope_t::H5F_SCOPE_LOCAL), || {
                "H5Fflush".into()
            })
        }
    }
}

/// Anything that can hold links and attributes (a file root or a group).
pub trait Location {
    fn loc(&self) -> hid_t;

    fn exists(&self, path: &str) -> Result<bool> {
        let _g = lock();
        // Check each component so missing parents return false instead of erroring.
        let mut prefix = String::new();
        for part in path.split('/').filter(|s| !s.is_empty()) {
            if !prefix.is_empty() {
                prefix.push('/');
            }
            prefix.push_str(part);
            let c = cstr(&prefix)?;
            // SAFETY: the lock is held, `self` keeps the location id open, and `c`
            // is NUL-terminated and outlives the call.
            let r = unsafe { H5Lexists(self.loc(), c.as_ptr(), H5P_DEFAULT) };
            if r <= 0 {
                return Ok(false);
            }
        }
        Ok(!prefix.is_empty())
    }

    /// Inspect one direct child without resolving symbolic links.
    fn hard_link_exists(&self, name: &str) -> Result<bool> {
        debug_assert!(!name.contains('/'));
        let _g = lock();
        let c = cstr(name)?;
        // SAFETY: the lock is held, `self` keeps the location id open, and `c` is
        // NUL-terminated and outlives the call.
        match unsafe { H5Lexists(self.loc(), c.as_ptr(), H5P_DEFAULT) } {
            0 => return Ok(false),
            n if n < 0 => return err(format!("inspect link {name}")),
            _ => {}
        }
        let mut info = std::mem::MaybeUninit::<H5L_info2_t>::uninit();
        check(
            // SAFETY: as for `H5Lexists` above; `info` is writable storage of the
            // size and alignment of the struct HDF5 fills in.
            unsafe { H5Lget_info2(self.loc(), c.as_ptr(), info.as_mut_ptr(), H5P_DEFAULT) },
            || format!("read metadata for link {name}"),
        )?;
        // HDF5 can return user-defined link classes with values outside the
        // Rust binding's enum. Read the C discriminant without creating that enum.
        // SAFETY: `H5Lget_info2` succeeded, so it set `type_`. The field is a C enum
        // with the size of `c_int`, and no reference to it is made.
        let link_type = unsafe {
            (&raw const (*info.as_ptr()).type_)
                .cast::<std::ffi::c_int>()
                .read()
        };
        if link_type == H5L_type_t::H5L_TYPE_HARD as std::ffi::c_int {
            Ok(true)
        } else {
            let description = match link_type {
                n if n == H5L_type_t::H5L_TYPE_SOFT as std::ffi::c_int => "soft link",
                n if n == H5L_type_t::H5L_TYPE_EXTERNAL as std::ffi::c_int => "external link",
                _ => "link type",
            };
            err(format!("{description} at {name} is unsupported"))
        }
    }

    fn group(&self, path: &str) -> Result<Group> {
        let _g = lock();
        let c = cstr(path)?;
        // SAFETY: the lock is held, `self` keeps the location id open, and `c` is
        // NUL-terminated and outlives the call.
        unsafe {
            Ok(Group(check_id(
                H5Gopen2(self.loc(), c.as_ptr(), H5P_DEFAULT),
                || format!("open group {path}"),
            )?))
        }
    }

    fn create_group(&self, path: &str) -> Result<Group> {
        let _g = lock();
        let c = cstr(path)?;
        // SAFETY: the lock is held, `self` keeps the location id open, and `c` is
        // NUL-terminated and outlives the call.
        unsafe {
            Ok(Group(check_id(
                H5Gcreate2(
                    self.loc(),
                    c.as_ptr(),
                    H5P_DEFAULT,
                    H5P_DEFAULT,
                    H5P_DEFAULT,
                ),
                || format!("create group {path}"),
            )?))
        }
    }

    /// Open a group, creating it when absent.
    fn require_group(&self, path: &str) -> Result<Group> {
        if self.exists(path)? {
            self.group(path)
        } else {
            self.create_group(path)
        }
    }

    fn unlink(&self, path: &str) -> Result<()> {
        let _g = lock();
        let c = cstr(path)?;
        // SAFETY: the lock is held, `self` keeps the location id open, and `c` is
        // NUL-terminated and outlives the call.
        unsafe {
            check(H5Ldelete(self.loc(), c.as_ptr(), H5P_DEFAULT), || {
                format!("delete {path}")
            })
        }
    }

    fn dataset(&self, path: &str) -> Result<Dataset> {
        let _g = lock();
        let c = cstr(path)?;
        // SAFETY: the lock is held, `self` keeps the location id open, and `c` is
        // NUL-terminated and outlives the call.
        unsafe {
            Ok(Dataset(check_id(
                H5Dopen2(self.loc(), c.as_ptr(), H5P_DEFAULT),
                || format!("open dataset {path}"),
            )?))
        }
    }

    /// Chunked, gzip-1 dataset with unlimited maximum extent on every axis, as
    /// RAS Mapper's extendible datasets are created. `chunk_rows` must be > 0.
    fn write_numeric<T: Element>(
        &self,
        name: &str,
        data: &[T],
        shape: &[usize],
        chunk_rows: usize,
    ) -> Result<Dataset> {
        let n: usize = shape.iter().product();
        if n != data.len() {
            return err(format!("{name}: {} values for shape {shape:?}", data.len()));
        }
        let mut chunk: Vec<hsize_t> = shape.iter().map(|&d| d.max(1) as hsize_t).collect();
        chunk[0] = chunk_rows.max(1) as hsize_t;
        let maxdims = vec![H5S_UNLIMITED; shape.len()];
        self.write_with(
            name,
            T::NUM.native(),
            as_bytes(data),
            shape,
            Some((&chunk, &maxdims)),
        )
    }

    /// Contiguous-shape chunked dataset with fixed maximum extent (chunk = whole
    /// dataset), as HEC-RAS writes the shared `Cell Points`/`Polygon` tables.
    fn write_numeric_fixed<T: Element>(
        &self,
        name: &str,
        data: &[T],
        shape: &[usize],
    ) -> Result<Dataset> {
        let n: usize = shape.iter().product();
        if n != data.len() {
            return err(format!("{name}: {} values for shape {shape:?}", data.len()));
        }
        let chunk: Vec<hsize_t> = shape.iter().map(|&d| d.max(1) as hsize_t).collect();
        let maxdims: Vec<hsize_t> = shape.iter().map(|&d| d as hsize_t).collect();
        self.write_with(
            name,
            T::NUM.native(),
            as_bytes(data),
            shape,
            Some((&chunk, &maxdims)),
        )
    }

    /// One-dimensional compound dataset written from packed raw bytes.
    /// Chunked gzip-1 with unlimited extent (HEC-RAS `Attributes` style).
    fn write_compound(&self, name: &str, t: &Type, rows: usize, bytes: &[u8]) -> Result<Dataset> {
        let _g = lock();
        // SAFETY: the lock is held and `t` keeps the type id open.
        let size = unsafe { H5Tget_size(t.0) };
        if size * rows != bytes.len() {
            return err(format!(
                "{name}: {} bytes for {rows} rows of {size}",
                bytes.len()
            ));
        }
        let chunk = [rows.max(1) as hsize_t];
        let maxdims = [H5S_UNLIMITED];
        self.write_with(name, t.0, bytes, &[rows], Some((&chunk, &maxdims)))
    }

    #[doc(hidden)]
    fn write_with(
        &self,
        name: &str,
        mem_type: hid_t,
        buf: &[u8],
        shape: &[usize],
        chunked: Option<(&[hsize_t], &[hsize_t])>,
    ) -> Result<Dataset> {
        let elem = {
            let _g = lock();
            // SAFETY: the lock is held. HDF5 returns 0 for an id that is not a type.
            unsafe { H5Tget_size(mem_type) }
        };
        // `H5Dwrite` and the property list setters read through raw pointers and
        // cannot see how long these slices are.
        if elem == 0
            || buf.len() != elem * shape.iter().product::<usize>()
            || chunked.is_some_and(|(c, m)| c.len() != shape.len() || m.len() != shape.len())
        {
            return err(format!(
                "{name}: {} bytes do not match shape {shape:?} of {elem}-byte elements",
                buf.len()
            ));
        }
        // Chunks are compressed on all threads before the write takes the
        // HDF5 lock, so other threads' HDF5 calls are not held up meanwhile.
        if let Some((chunk, _)) = chunked
            && shape.iter().all(|&d| d > 0)
        {
            precompress_rows(buf, shape, chunk, elem, 1);
        }
        let _g = lock();
        let c = cstr(name)?;
        let dims: Vec<hsize_t> = shape.iter().map(|&d| d as hsize_t).collect();
        // SAFETY: the lock is held, every created id is checked and owned by a handle
        // that outlives its use, and `c`, `dims`, `chunk` and `maxdims` outlive the
        // calls. The check above gives `chunk` and `maxdims` one entry per dimension
        // and `buf` exactly the bytes `H5Dwrite` reads for the whole dataspace.
        unsafe {
            let (maxp, dcpl) = match chunked {
                Some((chunk, maxdims)) => {
                    let dcpl = Plist(check_id(H5Pcreate(*H5P_CLS_DATASET_CREATE), || {
                        "H5Pcreate dcpl".into()
                    })?);
                    check(
                        H5Pset_chunk(dcpl.0, chunk.len() as i32, chunk.as_ptr()),
                        || format!("{name}: H5Pset_chunk"),
                    )?;
                    check(H5Pset_deflate(dcpl.0, 1), || {
                        format!("{name}: H5Pset_deflate")
                    })?;
                    (maxdims.as_ptr(), Some(dcpl))
                }
                None => (std::ptr::null(), None),
            };
            let space = Space(check_id(
                H5Screate_simple(dims.len() as i32, dims.as_ptr(), maxp),
                || format!("{name}: dataspace"),
            )?);
            let ftype = Type(check_id(H5Tcopy(mem_type), || "H5Tcopy".into())?);
            let ds = Dataset(check_id(
                H5Dcreate2(
                    self.loc(),
                    c.as_ptr(),
                    ftype.0,
                    space.0,
                    H5P_DEFAULT,
                    dcpl.as_ref().map_or(H5P_DEFAULT, |p| p.0),
                    H5P_DEFAULT,
                ),
                || format!("create dataset {name}"),
            )?);
            if dims.iter().all(|&d| d > 0) {
                check(
                    H5Dwrite(
                        ds.0,
                        mem_type,
                        H5S_ALL,
                        H5S_ALL,
                        H5P_DEFAULT,
                        buf.as_ptr() as *const c_void,
                    ),
                    || format!("write {name}"),
                )?;
            }
            Ok(ds)
        }
    }

    /// Scalar fixed-length string attribute (NULLTERM, size = string length).
    fn attr_str(&self, name: &str, value: &str) -> Result<()> {
        attr_write(
            self.loc(),
            name,
            &string_type(value.len())?,
            &[],
            value.as_bytes(),
        )
    }

    /// 1-D fixed-length string array attribute; size = longest entry.
    fn attr_str_array(&self, name: &str, values: &[&str]) -> Result<()> {
        let size = values.iter().map(|s| s.len()).max().unwrap_or(1).max(1);
        let mut buf = vec![0u8; size * values.len()];
        for (i, v) in values.iter().enumerate() {
            buf[i * size..i * size + v.len()].copy_from_slice(v.as_bytes());
        }
        attr_write(self.loc(), name, &string_type(size)?, &[values.len()], &buf)
    }

    fn attr_num<T: Element>(&self, name: &str, value: T) -> Result<()> {
        let t = {
            let _g = lock();
            // SAFETY: the lock is held and the predefined type id is initialized.
            unsafe { Type(check_id(H5Tcopy(T::NUM.native()), || "H5Tcopy".into())?) }
        };
        // SAFETY: `value` is a live local, and Element is implemented only for i32,
        // f32, f64 and u8, which have no padding.
        let bytes = unsafe {
            std::slice::from_raw_parts(&value as *const T as *const u8, std::mem::size_of::<T>())
        };
        attr_write(self.loc(), name, &t, &[], bytes)
    }

    fn attr_num_array<T: Element>(&self, name: &str, values: &[T]) -> Result<()> {
        let t = {
            let _g = lock();
            // SAFETY: the lock is held and the predefined type id is initialized.
            unsafe { Type(check_id(H5Tcopy(T::NUM.native()), || "H5Tcopy".into())?) }
        };
        // SAFETY: the length is that of the borrowed slice, and Element is implemented
        // only for i32, f32, f64 and u8, which have no padding.
        let bytes = unsafe {
            std::slice::from_raw_parts(values.as_ptr() as *const u8, std::mem::size_of_val(values))
        };
        attr_write(self.loc(), name, &t, &[values.len()], bytes)
    }
}

impl Location for File {
    fn loc(&self) -> hid_t {
        self.0
    }
}
impl Location for Group {
    fn loc(&self) -> hid_t {
        self.0
    }
}
impl Location for Dataset {
    fn loc(&self) -> hid_t {
        self.0
    }
}

/// View plain numeric elements as bytes (Element types are POD with no padding).
fn as_bytes<T: Element>(data: &[T]) -> &[u8] {
    // SAFETY: Element is implemented only for i32, f32, f64 and u8.
    unsafe { std::slice::from_raw_parts(data.as_ptr() as *const u8, std::mem::size_of_val(data)) }
}

fn attr_write(loc: hid_t, name: &str, t: &Type, dims: &[usize], bytes: &[u8]) -> Result<()> {
    let _g = lock();
    let c = cstr(name)?;
    // SAFETY: the lock is held; the callers' handles keep `loc` and `t` open, and
    // every id created here is checked and owned. `c` and `d` outlive the calls
    // that read them. `buf` holds one element of `t` for each dataspace point,
    // which is what `H5Awrite` reads (nothing when a dimension is 0).
    unsafe {
        if H5Aexists(loc, c.as_ptr()) > 0 {
            check(H5Adelete(loc, c.as_ptr()), || {
                format!("delete attribute {name}")
            })?;
        }
        let space = if dims.is_empty() {
            Space(check_id(H5Screate(H5S_class_t::H5S_SCALAR), || {
                "scalar space".into()
            })?)
        } else {
            let d: Vec<hsize_t> = dims.iter().map(|&x| x as hsize_t).collect();
            Space(check_id(
                H5Screate_simple(d.len() as i32, d.as_ptr(), std::ptr::null()),
                || "attr space".into(),
            )?)
        };
        let a = Attr(check_id(
            H5Acreate2(loc, c.as_ptr(), t.0, space.0, H5P_DEFAULT, H5P_DEFAULT),
            || format!("create attribute {name}"),
        )?);
        // Fixed strings need a full-size buffer (value bytes then NUL padding).
        let size = H5Tget_size(t.0);
        let n: usize = dims.iter().product::<usize>().max(1);
        let mut buf = vec![0u8; size * n];
        let m = bytes.len().min(buf.len());
        buf[..m].copy_from_slice(&bytes[..m]);
        check(H5Awrite(a.0, t.0, buf.as_ptr() as *const c_void), || {
            format!("write attribute {name}")
        })
    }
}
