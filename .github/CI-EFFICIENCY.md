# CI efficiency: purpose and validation boundaries

The maintainer requested this implementation on 2026-11-26 after reviewing Vincent Koc's [OpenClaw CI assessment](https://vincent.build/openclaw-ci-cost-reduction/). The goal is shorter useful feedback, less repeated setup and lower Windows queue pressure, so burst machines return to engineering sooner. It is not a target for deleting tests or claiming OpenClaw's savings for this fleet.

## Repository behavior

Keep all three Windows Rust feature combinations, Windows/Linux wheel builds, installed-wheel smoke tests, SBOM and notice checks. Formatting, `cargo test` (default and `hdf` features) and the portable acceptance-driver contract tests run on Linux. Windows-specific compilation and behavior remain native. Cargo caches resolve CARGO_HOME instead of assuming ~/.cargo; keys retain OS, compiler/toolchain, feature family and Cargo.lock boundaries. Linux target/CMake outputs remain uncached because they embed job-specific paths. Release tags, manual requests and unknown inputs always retain full validation.

## Agent guidance

Run cheap local formatting/lint and focused checks before pushing, then retain the repository's normal CI and release evidence. Do not install hooks or change dependency versions merely to optimize CI. Record a named behavior contract before consolidating tests; preserve the only useful regression guard and platform/integration boundaries. Shared inputs, fixtures, lockfiles, workflow edits and unknown owners widen selection. CLB_CI_FULL=true is a repository-variable escape hatch for the conservative planner where present; scheduled/manual validation is broad. Main/release results qualify their exact revision, not a later commit.

Use command timing receipts and cache-hit evidence to distinguish setup from useful work. CI timing JSONL files are written under RUNNER_TEMP/ci-receipts and phase summaries appear in job summaries. Linux max_individual_child_rss_mib is a maximum individual child process, not aggregate parallel/container memory. Windows peak memory is explicitly unmeasured. Never shrink memory limits on that metric; qualify actual native peak memory and OOM/swap behavior independently. Shadow an unproven selector against the full suite before allowing it to omit tests.

Compare the same OS/toolchain, revision, selected inventory and warm/cold cache conditions. Track job creation-to-start delay, setup/test time, retries/cancellations and PR feedback time together. Fewer jobs or a smaller green suite alone do not establish savings or coverage. The shared self-hosted CI usage reporter provides retrospective GitHub receipts; its creation-to-start interval may include workflow admission and is not pure runner wait.

No runner cap, guest memory profile, network isolation, credential scope or dedicated/burst policy changes here. Only the dedicated runner hosts are reserved for CI; burst hosts finish active CI before yielding. Revert the workflow/script patch to roll back; retain required check names and inspect repository rules before changing them. Full native CI receipts and owner review remain the promotion gate; local static tests are not a claim that all platform tests passed.

Main pushes always retain full validation; documentation-only narrowing is PR-only. Existing fast-mesh supersession still validates the newest complete revision, including release/tag paths.

## Where the test time went

Measured 2026-12-31 on quiet 4-core Linux nodes: Rust 1.99.1, `hdf` feature, `CARGO_INCREMENTAL=0`, dependencies already built, the same 449 tests each time.

| change | rebuild crate and tests | run | total |
|---|---|---|---|
| before | 22.9 s | 129.8 s | 153 s |
| tests at optimization level 1, line tables | 57.3 s | 26.5 s | 84 s |
| **slow search fixed, level 0, line tables** | 17.4 s | 29.5 s | 47 s |

One test, `size_sources_tree_matches_ring_search`, took 102 s. Its reference search walked the whole square for every ring instead of the border. The code is fixed; the test and its queries are unchanged. `ci.yml` sets `line-tables-only` debug info, and the optimization level stays 0: a higher one costs more to build than it saves. Look at the slowest tests (`--report-time`) before changing profiles or splitting jobs. 

On the GitHub runners, whole jobs in seconds, one run each (the pull request before, 2026-12-31, and this change, 2027-01-01):

| job | before | after |
|---|---|---|
| linux / default | 275 | 86 |
| linux / hdf | 256 | 127 |
| windows / default | 217 | 181 |
| windows / hdf | 305 | 167 |
| windows / hdf5 | 323 | 393 |

The `hdf5` job spent 209 s in clippy, which comes first. The changed profile variables gave it a new cache key, so a cold HDF5 build is the likely reason; compare a later run with a warm cache.
