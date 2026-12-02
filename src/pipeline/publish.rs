//! Publishing staged outputs to explicit paths (`--geom-out`/`--hdf-out`).
//!
//! Separate output paths cannot be replaced atomically as a set; project-copy
//! mode, which is a single directory rename, can. Publishing here is ordered
//! so a failure can be undone, and recoverable when it cannot:
//!
//! 1. A journal (`.<manifest>.fm-journal-<pid>`, next to the final manifest)
//!    is written first. It names every staged file, final path and backup path.
//! 2. With `overwrite`, each existing destination is renamed to its backup
//!    (`.<name>.fm-bak-<pid>`).
//! 3. Each staged file is moved to its final path in the order given (the HDF,
//!    the text, then the manifest last, so a manifest is present only when its
//!    outputs are). Without `overwrite` the move never replaces anything: a
//!    destination that appeared after the preflight check aborts the publish.
//! 4. On success the backups and the journal are removed.
//!
//! On failure the files this run placed are removed and the backups renamed
//! back. If that rollback fails too, the error names every path left behind and
//! the journal is kept, so the outputs can be recovered by hand: each backup
//! listed there is the previous content of its final path.

use super::PipelineError;
use super::fsx::{self, io_err};
use serde_json::json;
use std::path::{Path, PathBuf};

/// One staged output and where it goes.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Move {
    pub staged: PathBuf,
    pub dest: PathBuf,
}

/// Move `staged` to `dest`, failing (and leaving `dest` alone) if `dest` exists.
///
/// A hard link is created first, which the file system refuses atomically when
/// the name is taken; the staged name is then removed. Where hard links are not
/// supported the file is copied into a newly created `dest` (`create_new`, which
/// is also refused when the name is taken).
pub fn move_no_replace(staged: &Path, dest: &Path) -> std::io::Result<()> {
    match std::fs::hard_link(staged, dest) {
        Ok(()) => {
            // The content is in place; a leftover staged name is removed by the
            // caller's cleanup.
            let _ = std::fs::remove_file(staged);
            Ok(())
        }
        Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => Err(e),
        Err(_) => {
            let mut out = std::fs::OpenOptions::new()
                .write(true)
                .create_new(true)
                .open(dest)?;
            let r = std::fs::File::open(staged)
                .and_then(|mut f| std::io::copy(&mut f, &mut out))
                .and_then(|_| out.sync_all());
            if let Err(e) = r {
                drop(out);
                let _ = std::fs::remove_file(dest);
                return Err(e);
            }
            let _ = std::fs::remove_file(staged);
            Ok(())
        }
    }
}

/// Undo a partial publish: remove what this run placed, then restore the
/// backups. Returns one message per step that failed (empty: fully restored).
pub fn rollback(placed: &[PathBuf], backups: &[(PathBuf, PathBuf)]) -> Vec<String> {
    let mut failures = Vec::new();
    for fin in placed {
        if let Err(e) = std::fs::remove_file(fin) {
            failures.push(format!(
                "could not remove this run's {}: {e}",
                fin.display()
            ));
        }
    }
    for (bak, fin) in backups {
        if let Err(e) = std::fs::rename(bak, fin) {
            failures.push(format!(
                "could not restore {} from its backup {} (backup kept): {e}",
                fin.display(),
                bak.display()
            ));
        }
    }
    failures
}

fn write_journal(
    path: &Path,
    moves: &[Move],
    backups: &[(PathBuf, PathBuf)],
) -> Result<(), PipelineError> {
    let bak_of = |dest: &Path| {
        backups
            .iter()
            .find(|(_, f)| f == dest)
            .map(|(b, _)| b.display().to_string())
    };
    let j = json!({
        "schema": "fast-mesh-publish-journal/v1",
        "pid": std::process::id(),
        "note": "Written before publishing explicit output paths and removed when publishing \
                 finishes or is fully rolled back. If it remains, publishing was interrupted: \
                 a listed backup holds the previous content of its destination, and a listed \
                 staged file is this run's unpublished output.",
        "moves": moves.iter().map(|m| json!({
            "staged": m.staged.display().to_string(),
            "destination": m.dest.display().to_string(),
            "backup": bak_of(&m.dest),
        })).collect::<Vec<_>>(),
    });
    let bytes =
        serde_json::to_vec_pretty(&j).map_err(|e| PipelineError::Internal(e.to_string()))?;
    fsx::write_atomic(path, &bytes)
}

/// Marker in an [`PipelineError::Io`] message whose rollback failed; callers
/// (`--json-errors`) report it as `rollback_incomplete`.
pub const ROLLBACK_INCOMPLETE: &str = "ROLLBACK INCOMPLETE";

/// The publish error `e`, extended with the rollback failures (if any) and
/// the kept journal.
pub fn rollback_error(e: PipelineError, failures: Vec<String>, journal: &Path) -> PipelineError {
    if failures.is_empty() {
        return e;
    }
    let path = match &e {
        PipelineError::Io { path, .. } => path.clone(),
        _ => journal.to_path_buf(),
    };
    PipelineError::Io {
        path,
        message: format!(
            "{e}; {ROLLBACK_INCOMPLETE}: {}; recovery journal kept at {}",
            failures.join("; "),
            journal.display()
        ),
    }
}

/// Where the journal for these moves goes: next to the last destination (the
/// manifest).
pub fn journal_path(moves: &[Move]) -> Result<PathBuf, PipelineError> {
    let last = moves
        .last()
        .ok_or_else(|| PipelineError::Internal("nothing to publish".into()))?;
    fsx::sibling(&last.dest, "journal")
}

/// Publish `moves` in order (see the module note).
pub fn publish(moves: &[Move], overwrite: bool) -> Result<(), PipelineError> {
    let journal = journal_path(moves)?;
    let mut backups: Vec<(PathBuf, PathBuf)> = Vec::new();
    if overwrite {
        for m in moves {
            if m.dest.exists() {
                backups.push((fsx::sibling(&m.dest, "bak")?, m.dest.clone()));
            }
        }
    }
    write_journal(&journal, moves, &backups)?;
    let fail = |e: PipelineError, placed: &[PathBuf], set_aside: &[(PathBuf, PathBuf)]| {
        let failures = rollback(placed, set_aside);
        if failures.is_empty() {
            let _ = std::fs::remove_file(&journal);
        }
        rollback_error(e, failures, &journal)
    };
    let mut set_aside: Vec<(PathBuf, PathBuf)> = Vec::new();
    for (bak, fin) in &backups {
        if let Err(e) = std::fs::rename(fin, bak) {
            let e = io_err(fin, format!("{e} (setting the existing file aside)"));
            return Err(fail(e, &[], &set_aside));
        }
        set_aside.push((bak.clone(), fin.clone()));
    }
    let mut placed: Vec<PathBuf> = Vec::new();
    for m in moves {
        let r = if overwrite {
            std::fs::rename(&m.staged, &m.dest)
        } else {
            move_no_replace(&m.staged, &m.dest)
        };
        if let Err(e) = r {
            let why = if e.kind() == std::io::ErrorKind::AlreadyExists {
                format!(
                    "{e} (it appeared after the preflight check; not replaced without --overwrite)"
                )
            } else {
                e.to_string()
            };
            let e = io_err(
                &m.dest,
                format!("{why}; no output was published, previous files restored"),
            );
            return Err(fail(e, &placed, &set_aside));
        }
        placed.push(m.dest.clone());
    }
    let mut leftovers = Vec::new();
    for (bak, _) in &set_aside {
        if let Err(e) = std::fs::remove_file(bak) {
            leftovers.push(format!("{}: {e}", bak.display()));
        }
    }
    if leftovers.is_empty() {
        let _ = std::fs::remove_file(&journal);
    } else {
        eprintln!(
            "warning: published, but backups of the replaced outputs could not be removed ({}); \
             journal kept at {}",
            leftovers.join("; "),
            journal.display()
        );
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn dir(name: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("fm-publish-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        d
    }

    fn staged(d: &Path, names: &[&str]) -> Vec<Move> {
        names
            .iter()
            .map(|n| {
                let staged = fsx::sibling(&d.join(n), "stage").unwrap();
                std::fs::write(&staged, format!("new {n}")).unwrap();
                Move {
                    staged,
                    dest: d.join(n),
                }
            })
            .collect()
    }

    fn leftovers(d: &Path) -> Vec<String> {
        std::fs::read_dir(d)
            .unwrap()
            .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
            .filter(|n| n.contains(".fm-") && !n.contains("fm-stage"))
            .collect()
    }

    #[test]
    fn no_overwrite_refuses_a_destination_that_appeared() {
        let d = dir("race");
        let moves = staged(&d, &["a.hdf", "a.g01", "a.json"]);
        // Passed the preflight, then another process created the text output.
        std::fs::write(d.join("a.g01"), "theirs").unwrap();
        let e = publish(&moves, false).unwrap_err();
        assert!(e.to_string().contains("appeared"), "{e}");
        assert_eq!(std::fs::read_to_string(d.join("a.g01")).unwrap(), "theirs");
        assert!(!d.join("a.hdf").exists(), "this run's HDF was rolled back");
        assert!(!d.join("a.json").exists());
        assert!(leftovers(&d).is_empty(), "{:?}", leftovers(&d));
        let _ = std::fs::remove_dir_all(&d);
    }

    #[test]
    fn publishes_new_files_and_replaces_with_overwrite() {
        let d = dir("ok");
        publish(&staged(&d, &["b.hdf", "b.g01"]), false).unwrap();
        assert_eq!(
            std::fs::read_to_string(d.join("b.g01")).unwrap(),
            "new b.g01"
        );
        let moves = staged(&d, &["b.hdf", "b.g01"]);
        std::fs::write(&moves[0].staged, "newer").unwrap();
        publish(&moves, true).unwrap();
        assert_eq!(std::fs::read_to_string(d.join("b.hdf")).unwrap(), "newer");
        assert!(leftovers(&d).is_empty(), "{:?}", leftovers(&d));
        assert!(!moves[0].staged.exists() && !moves[1].staged.exists());
        let _ = std::fs::remove_dir_all(&d);
    }

    #[test]
    fn move_no_replace_keeps_an_existing_destination() {
        let d = dir("mnr");
        let (s, t) = (d.join("s"), d.join("t"));
        std::fs::write(&s, "s").unwrap();
        std::fs::write(&t, "t").unwrap();
        assert_eq!(
            move_no_replace(&s, &t).unwrap_err().kind(),
            std::io::ErrorKind::AlreadyExists
        );
        assert_eq!(std::fs::read_to_string(&t).unwrap(), "t");
        std::fs::remove_file(&t).unwrap();
        move_no_replace(&s, &t).unwrap();
        assert!(!s.exists());
        assert_eq!(std::fs::read_to_string(&t).unwrap(), "s");
        let _ = std::fs::remove_dir_all(&d);
    }

    #[test]
    fn rollback_reports_every_failure_and_the_kept_backups() {
        let d = dir("rb");
        let placed = d.join("placed.g01");
        std::fs::write(&placed, "x").unwrap();
        let ok_bak = (d.join(".b.fm-bak"), d.join("b.hdf"));
        std::fs::write(&ok_bak.0, "old b").unwrap();
        // A backup that cannot be restored: it is gone.
        let lost = (d.join(".c.fm-bak"), d.join("c.hdf"));
        let f = rollback(
            &[placed.clone(), d.join("never-placed")],
            &[ok_bak.clone(), lost.clone()],
        );
        assert!(!placed.exists());
        assert_eq!(std::fs::read_to_string(&ok_bak.1).unwrap(), "old b");
        assert_eq!(f.len(), 2, "{f:?}");
        assert!(f[0].contains("never-placed"), "{f:?}");
        assert!(
            f[1].contains("c.hdf") && f[1].contains(".c.fm-bak") && f[1].contains("backup kept"),
            "{f:?}"
        );
        assert!(rollback(&[], &[]).is_empty());
        let _ = std::fs::remove_dir_all(&d);
    }

    #[test]
    fn incomplete_rollback_error_names_the_journal() {
        let j = Path::new("x.json.fm-journal-1");
        let e = io_err(Path::new("x.g01"), "denied");
        assert_eq!(rollback_error(e.clone(), Vec::new(), j), e);
        let e = rollback_error(e, vec!["could not restore x.hdf".into()], j);
        let s = e.to_string();
        assert!(
            s.contains("ROLLBACK INCOMPLETE")
                && s.contains("x.hdf")
                && s.contains("x.json.fm-journal-1"),
            "{s}"
        );
        assert!(matches!(e, PipelineError::Io { path, .. } if path == Path::new("x.g01")));
    }
}
