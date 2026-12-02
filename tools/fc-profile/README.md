# fc-profile: profiling harness for `face_centric`

A standalone crate (not a workspace member; its own `Cargo.lock`) plus Python drivers. It
calls the same library functions as the `face-centric` and `face-centric-export` commands and
changes no meshing code. Findings: [docs/performance-face-centric.md](../../docs/performance-face-centric.md).

```powershell
# Shares the library's target directory, so the bundled HDF5 is built once.
cargo build --profile profiling --features hdf5          # from the repository root
$env:CARGO_TARGET_DIR = "<repo>\target"; cargo build --profile profiling   # here
```

`fc-profile <input.json> [--out <prefix>] [--export none|standalone|into] [--into <src.g##.hdf>]
[--area <name>] [--hdf <out.hdf>] [--sample] [--sample-ms 1]` writes `<prefix>.json` with:

- the stage timers (`read_parse`, `generate`, `validate`, `split_parts`, `export_write`),
  each with wall time, main-thread CPU time, heap peak and allocation count;
- the process peak working set;
- `BuildStats`.

With `--sample`, it also writes folded stacks. These come from an in-process sampler that
needs no administrator rights: it suspends the main thread, unwinds it with `RtlVirtualUnwind`
and weights each sample by CPU cycles.

- `<prefix>.folded` is cycle-weighted, in units of 1e5 cycles.
- `<prefix>.samples.folded` holds sample counts.

`--features dhat-heap` swaps in dhat-rs (totals only on Windows).

| Script | Purpose |
|---|---|
| `make_inputs.py` | The scaled inputs: 10 layouts, about 1k to 2M cells |
| `make_ras2025_set.py` | `Default()`-recipe copies for the RAS2025 comparison |
| `bench.py` | Repeated runs, interleaved by repetition. Records wall time, peak working set, process CPU, the load before each run and concurrent heavy processes; waits briefly for a quieter host |
| `ras2025_time.py` | Times RAS2025's `ras geometry generate-mesh` headlessly (command-line tools only) |
| `analyze.py` | Stage split and self/inclusive hot spots from `.folded` |
| `callers.py` | Callers of a frame regex, with their share of CPU |
| `summarize.py`, `scaling.py`, `tables.py` | Per-input medians, scaling exponents, the report tables |
| `dhat_top.py` | Top sites of a `dhat-heap.json` (when dhat recorded backtraces) |
| `identity.py` | Byte-identity manifest of one build: SHA-256 of `face-centric --dump` and stdout, and of the standalone and `--into` HDFs from `face-centric-export` (with a fixed `--data-date`; each HDF5 object modification time is masked); `compare` diffs two manifests |
| `compare.py` | Before/after timing of two CLI builds, interleaved per input and repetition (alternating order), with process CPU, peak working set and load; `--single` adds a `FAST_MESH_THREADS=1` run for the serial fraction; `summary` prints the table |

Flame graphs: `inferno-flamegraph < run.folded > run.svg`.
