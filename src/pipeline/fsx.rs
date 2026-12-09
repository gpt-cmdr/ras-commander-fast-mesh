//! File-system helpers for the `mesh` pipeline: hashing, staging names,
//! project copies and Windows long-path handling.
//!
//! Rust's standard library already accepts paths longer than `MAX_PATH` on
//! Windows. The bundled HDF5 C library does not, so paths handed to the HDF
//! writer go through [`hdf_path`], which uses the `\\?\` verbatim form for long
//! absolute paths.

use super::PipelineError;
use sha2::{Digest, Sha256};
use std::io::Read;
use std::path::{Path, PathBuf};

/// Paths at or above this length are given to HDF5 in verbatim form.
pub const LONG_PATH: usize = 240;

pub fn io_err(path: &Path, e: impl std::fmt::Display) -> PipelineError {
    PipelineError::Io {
        path: path.to_path_buf(),
        message: e.to_string(),
    }
}

/// Absolute form of `p` (without resolving symlinks; `p` need not exist).
pub fn absolute(p: &Path) -> Result<PathBuf, PipelineError> {
    std::path::absolute(p).map_err(|e| io_err(p, e))
}

/// A path the HDF5 C library can open: the verbatim `\\?\` form on Windows
/// when the absolute path is long, otherwise `p` unchanged.
pub fn hdf_path(p: &Path) -> Result<PathBuf, PipelineError> {
    let abs = absolute(p)?;
    let s = abs.as_os_str().to_string_lossy();
    if !cfg!(windows) || s.len() < LONG_PATH || s.starts_with(r"\\?\") {
        return Ok(p.to_path_buf());
    }
    Ok(match s.strip_prefix(r"\\") {
        Some(unc) => PathBuf::from(format!(r"\\?\UNC\{unc}")),
        None => PathBuf::from(format!(r"\\?\{s}")),
    })
}

/// Lower-case hex SHA-256 of a file, streamed. Files larger than one 4 MiB
/// block are read by a helper thread while this thread hashes the previous
/// block, so reading (often from a network share) and hashing overlap; three
/// buffers circulate between the two threads. The bytes are hashed in file
/// order, so the digest is the same as a sequential read's. Small files, and
/// every file with `FAST_MESH_THREADS=1`, are read on this thread.
pub fn sha256_file(p: &Path) -> Result<String, PipelineError> {
    const BLOCK: usize = 4 << 20;
    let mut f = std::fs::File::open(p).map_err(|e| io_err(p, e))?;
    let len = f.metadata().map_or(u64::MAX, |m| m.len());
    if !crate::legacy::threads_enabled() || len <= BLOCK as u64 {
        return sha256_sequential(&mut f).map_err(|e| io_err(p, e));
    }
    let mut h = Sha256::new();
    // Filled blocks go to the hasher; emptied buffers come back to the reader.
    let (full_tx, full_rx) = std::sync::mpsc::sync_channel::<std::io::Result<(Vec<u8>, usize)>>(3);
    let (free_tx, free_rx) = std::sync::mpsc::sync_channel::<Vec<u8>>(3);
    for _ in 0..3 {
        free_tx
            .send(vec![0u8; BLOCK])
            .expect("the channel has room for three");
    }
    std::thread::scope(|s| {
        s.spawn(move || {
            while let Ok(mut buf) = free_rx.recv() {
                let r = fill(&mut f, &mut buf);
                let last = !matches!(r, Ok(n) if n == BLOCK);
                if full_tx.send(r.map(|n| (buf, n))).is_err() || last {
                    break;
                }
            }
        });
        let mut result = Ok(());
        for block in &full_rx {
            match block {
                Ok((buf, n)) => {
                    h.update(&buf[..n]);
                    // The reader may have stopped already (last block).
                    let _ = free_tx.send(buf);
                }
                Err(e) => {
                    result = Err(io_err(p, e));
                    break;
                }
            }
        }
        // Unblock the reader if it still waits (after a read error here).
        drop(full_rx);
        drop(free_tx);
        result
    })?;
    Ok(hex(&h.finalize()))
}

/// Read until `buf` is full or the file ends; the number of bytes read.
fn fill(f: &mut std::fs::File, buf: &mut [u8]) -> std::io::Result<usize> {
    let mut n = 0;
    while n < buf.len() {
        match f.read(&mut buf[n..]) {
            Ok(0) => break,
            Ok(k) => n += k,
            Err(e) if e.kind() == std::io::ErrorKind::Interrupted => {}
            Err(e) => return Err(e),
        }
    }
    Ok(n)
}

fn sha256_sequential(f: &mut std::fs::File) -> std::io::Result<String> {
    let mut h = Sha256::new();
    let mut buf = vec![0u8; 1 << 20];
    loop {
        let n = f.read(&mut buf)?;
        if n == 0 {
            break;
        }
        h.update(&buf[..n]);
    }
    Ok(hex(&h.finalize()))
}
pub fn sha256_bytes(b: &[u8]) -> String {
    hex(&Sha256::digest(b))
}

fn hex(b: &[u8]) -> String {
    b.iter().map(|x| format!("{x:02x}")).collect()
}

/// `.<name>.fm-<tag>-<pid>` next to `dest`.
pub fn sibling(dest: &Path, tag: &str) -> Result<PathBuf, PipelineError> {
    let name = dest
        .file_name()
        .ok_or_else(|| io_err(dest, "no file name"))?
        .to_string_lossy();
    Ok(dest.with_file_name(format!(".{name}.fm-{tag}-{}", std::process::id())))
}

/// Canonical form when the path exists, otherwise its absolute form.
fn resolved(p: &Path) -> Result<PathBuf, PipelineError> {
    match p.canonicalize() {
        Ok(c) => Ok(c),
        Err(_) => {
            let abs = absolute(p)?;
            // Canonicalize the deepest existing ancestor so both sides compare alike.
            let mut tail = Vec::new();
            let mut cur = abs.as_path();
            while let Some(parent) = cur.parent() {
                tail.push(cur.file_name().map(|n| n.to_os_string()));
                if let Ok(c) = parent.canonicalize() {
                    let mut out = c;
                    for t in tail.iter().rev().flatten() {
                        out.push(t);
                    }
                    return Ok(out);
                }
                cur = parent;
            }
            Ok(abs)
        }
    }
}

fn eq_path(a: &Path, b: &Path) -> bool {
    if cfg!(windows) {
        a.as_os_str().to_string_lossy().to_lowercase()
            == b.as_os_str().to_string_lossy().to_lowercase()
    } else {
        a == b
    }
}

/// Whether `a` and `b` name the same location.
pub fn same_path(a: &Path, b: &Path) -> Result<bool, PipelineError> {
    Ok(eq_path(&resolved(a)?, &resolved(b)?))
}

/// Whether `inner` is `outer` or below it.
pub fn is_within(inner: &Path, outer: &Path) -> Result<bool, PipelineError> {
    let (i, o) = (resolved(inner)?, resolved(outer)?);
    Ok(i.ancestors().any(|a| eq_path(a, &o)))
}

/// Give the owner write access to `path` if it lacks it. `std::fs::copy`
/// carries the source's permissions to the copy (on Windows the read-only
/// attribute), so a copy of a read-only input is read-only too: HDF5 cannot
/// open it for writing, and Windows refuses to rename another file onto it.
/// Copies this crate writes to must therefore be made writable; the input
/// itself is never touched.
pub fn make_writable(path: &Path) -> std::io::Result<()> {
    let mut perm = std::fs::metadata(path)?.permissions();
    #[cfg(unix)]
    {
        // `readonly()` is false when any write bit is set (e.g. 0464), so test
        // the owner-write bit directly.
        use std::os::unix::fs::PermissionsExt;
        if perm.mode() & 0o200 != 0 {
            return Ok(());
        }
        perm.set_mode(perm.mode() | 0o200);
    }
    #[cfg(not(unix))]
    {
        if !perm.readonly() {
            return Ok(());
        }
        // Windows: clears FILE_ATTRIBUTE_READONLY only (no ACL change).
        #[allow(clippy::permissions_set_readonly_false)]
        perm.set_readonly(false);
    }
    std::fs::set_permissions(path, perm)
}

/// What [`copy_tree`] copied.
#[derive(Debug, Clone, Default, serde::Serialize)]
pub struct CopyStats {
    pub files: u64,
    pub bytes: u64,
    pub dirs: u64,
}

/// Recursively copy `src` into the new directory `dst` (created; must not exist).
/// Directory symlinks and junctions are refused rather than followed.
pub fn copy_tree(src: &Path, dst: &Path) -> Result<CopyStats, PipelineError> {
    let mut stats = CopyStats::default();
    std::fs::create_dir(dst).map_err(|e| io_err(dst, e))?;
    copy_dir(src, dst, &mut stats)?;
    Ok(stats)
}

fn copy_dir(src: &Path, dst: &Path, stats: &mut CopyStats) -> Result<(), PipelineError> {
    stats.dirs += 1;
    let entries = std::fs::read_dir(src).map_err(|e| io_err(src, e))?;
    for entry in entries {
        let entry = entry.map_err(|e| io_err(src, e))?;
        let from = entry.path();
        let to = dst.join(entry.file_name());
        let meta = std::fs::symlink_metadata(&from).map_err(|e| io_err(&from, e))?;
        let ft = meta.file_type();
        if ft.is_symlink() {
            let target = std::fs::metadata(&from).map_err(|e| io_err(&from, e))?;
            if target.is_dir() {
                return Err(io_err(
                    &from,
                    "directory symlink or junction in the project folder; refusing to follow it",
                ));
            }
        }
        if ft.is_dir() && !ft.is_symlink() {
            std::fs::create_dir(&to).map_err(|e| io_err(&to, e))?;
            copy_dir(&from, &to, stats)?;
        } else {
            let n = std::fs::copy(&from, &to).map_err(|e| io_err(&from, e))?;
            // The project copy is a new, writable project: the run replaces
            // its geometry files, and HEC-RAS writes to it afterwards.
            make_writable(&to).map_err(|e| io_err(&to, e))?;
            stats.files += 1;
            stats.bytes += n;
        }
    }
    Ok(())
}

/// Fail unless every `(path, sha256)` still hashes to the digest recorded when
/// it was read (`None`: the file was not hashed and is skipped).
pub fn check_unchanged(digests: &[(PathBuf, Option<String>)]) -> Result<(), PipelineError> {
    for (p, want) in digests {
        let Some(want) = want else { continue };
        let now = sha256_file(p)?;
        if &now != want {
            return Err(PipelineError::Verify(format!(
                "input {} changed during the run (sha256 {want} when read, {now} now); \
                 nothing published",
                p.display()
            )));
        }
    }
    Ok(())
}

/// Write `bytes` to a temporary sibling of `dest`, then rename it into place.
pub fn write_atomic(dest: &Path, bytes: &[u8]) -> Result<(), PipelineError> {
    let tmp = sibling(dest, "tmp")?;
    let r = std::fs::write(&tmp, bytes)
        .map_err(|e| io_err(&tmp, e))
        .and_then(|_| std::fs::rename(&tmp, dest).map_err(|e| io_err(dest, e)));
    if r.is_err() {
        let _ = std::fs::remove_file(&tmp);
    }
    r
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sha256_known_vector() {
        assert_eq!(
            sha256_bytes(b"abc"),
            "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
        );
    }

    #[test]
    fn streamed_file_hash_equals_the_in_memory_hash() {
        let dir = std::env::temp_dir().join(format!("fm-sha-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let block = 4usize << 20;
        for (i, len) in [
            0,
            1,
            4095,
            block - 1,
            block,
            block + 1,
            3 * block,
            2 * block + 17,
        ]
        .into_iter()
        .enumerate()
        {
            let bytes: Vec<u8> = (0..len).map(|k| (k * 31 + k / 7 + i) as u8).collect();
            let f = dir.join(format!("{i}.bin"));
            std::fs::write(&f, &bytes).unwrap();
            assert_eq!(
                sha256_file(&f).unwrap(),
                sha256_bytes(&bytes),
                "length {len}"
            );
        }
        assert!(sha256_file(&dir.join("missing.bin")).is_err());
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn long_paths_become_verbatim_for_hdf5() {
        let short = Path::new("a.hdf");
        assert_eq!(hdf_path(short).unwrap(), short);
        let long = std::env::temp_dir().join("x".repeat(300)).join("g.hdf");
        let p = hdf_path(&long).unwrap();
        if cfg!(windows) {
            assert!(p.to_string_lossy().starts_with(r"\\?\"), "{}", p.display());
        } else {
            assert_eq!(p, long);
        }
    }

    #[test]
    fn copy_tree_and_containment() {
        let root = std::env::temp_dir().join(format!("fm-fsx-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&root);
        let src = root.join("src");
        std::fs::create_dir_all(src.join("sub")).unwrap();
        std::fs::write(src.join("a.txt"), b"hello").unwrap();
        std::fs::write(src.join("sub").join("b.txt"), b"xy").unwrap();
        let dst = root.join("dst");
        let s = copy_tree(&src, &dst).unwrap();
        assert_eq!((s.files, s.bytes, s.dirs), (2, 7, 2));
        assert_eq!(std::fs::read(dst.join("sub").join("b.txt")).unwrap(), b"xy");
        assert!(copy_tree(&src, &dst).is_err(), "destination must be new");
        assert!(is_within(&src.join("sub"), &src).unwrap());
        assert!(is_within(&src.join("new").join("x"), &src).unwrap());
        assert!(!is_within(&dst, &src).unwrap());
        assert!(same_path(&src.join("sub").join(".."), &src).unwrap());
        write_atomic(&dst.join("a.txt"), b"new").unwrap();
        assert_eq!(std::fs::read(dst.join("a.txt")).unwrap(), b"new");
        // Inputs re-checked against the digest of the bytes that were used.
        let a = dst.join("a.txt");
        let d = vec![(a.clone(), Some(sha256_bytes(b"new"))), (dst.clone(), None)];
        check_unchanged(&d).unwrap();
        std::fs::write(&a, b"edited").unwrap();
        let e = check_unchanged(&d).unwrap_err();
        assert!(matches!(e, PipelineError::Verify(_)), "{e}");
        let _ = std::fs::remove_dir_all(&root);
    }

    fn set_readonly(path: &Path, readonly: bool) {
        let mut perm = std::fs::metadata(path).unwrap().permissions();
        #[allow(clippy::permissions_set_readonly_false)]
        perm.set_readonly(readonly);
        std::fs::set_permissions(path, perm).unwrap();
    }

    /// A read-only input project gives a writable project copy (the run then
    /// replaces its geometry files in place), and the input stays read-only.
    #[test]
    fn copy_tree_makes_read_only_files_writable() {
        let root = std::env::temp_dir().join(format!("fm-fsx-ro-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&root);
        let src = root.join("src");
        std::fs::create_dir_all(&src).unwrap();
        let f = src.join("g.g01.hdf");
        std::fs::write(&f, b"bytes").unwrap();
        set_readonly(&f, true);
        let dst = root.join("dst");
        copy_tree(&src, &dst).unwrap();
        let copy = dst.join("g.g01.hdf");
        assert!(!std::fs::metadata(&copy).unwrap().permissions().readonly());
        assert!(std::fs::metadata(&f).unwrap().permissions().readonly());
        // Renaming a staged file onto the copy (as publishing does) works.
        write_atomic(&copy, b"new").unwrap();
        assert_eq!(std::fs::read(&copy).unwrap(), b"new");
        make_writable(&copy).unwrap(); // already writable: no-op
        set_readonly(&f, false);
        let _ = std::fs::remove_dir_all(&root);
    }

    /// Group-write without owner-write (0464) is not `readonly()`, but the
    /// owner still cannot write; make_writable must add owner-write.
    #[cfg(unix)]
    #[test]
    fn make_writable_adds_owner_write_when_only_group_can_write() {
        use std::os::unix::fs::PermissionsExt;
        let f = std::env::temp_dir().join(format!("fm-fsx-0464-{}", std::process::id()));
        std::fs::write(&f, b"bytes").unwrap();
        std::fs::set_permissions(&f, std::fs::Permissions::from_mode(0o464)).unwrap();
        make_writable(&f).unwrap();
        let mode = std::fs::metadata(&f).unwrap().permissions().mode();
        assert_eq!(mode & 0o777, 0o664);
        let _ = std::fs::remove_file(&f);
    }
}
