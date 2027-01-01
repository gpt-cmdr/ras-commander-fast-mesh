# Mesh cost under local time stepping (`lts-cost`)

What a mesh costs a local-time-stepping (LTS) solver, which cells set that cost, and what was
measured on a real base-level-engineering model. For agents: start with the
[skill](../.claude/skills/lts-mesh-optimization/SKILL.md).

The LTS solver meant here is the `swe-sx` engine of fast-unsteady (Mode 2). It is experimental, is
not HEC-RAS and is never a regulatory result.

## The idea

- **Implicit solver (HEC-RAS, diffusion wave).** All cells share one step, so every cell pays for
  the worst one. Small cells cost accuracy (Courant number) or a shorter step everywhere.
- **LTS solver.** Each cell takes its own step, in powers of two. A small cell costs only its own
  extra updates, so detail is cheap where it is local. There is one limit: a cell steps at most
  `2^l_max` times the smallest step in the mesh (32 times at `l_max` 5). One cell far below the rest
  holds all of them back.

So a mesh for LTS may vary its cell size widely, but must not have a few extreme cells.

The step limit of a cell at Courant number 1:

```text
1/dt = sqrt(g * sum(A_f / d_f) / (2 S)) + Q_out / (V + S * film)
```

`A_f` wet area of a face, `d_f` distance of the two cell centroids along the face normal, `S` storage
slope dV/dz, `V` volume, `Q_out` outflow. The distance is between polygon centroids, not HEC-RAS cell
centres; with centres the worst cells come out 3 to 5 times too slow.

Without the depth, a length is left that needs no solve and no terrain:

```text
h_e = sqrt(2 A / sum(L_f / d_f))        dt ~ h_e / sqrt(g D)
```

A square of side `h` has `h_e = h / sqrt(2)`.

## Commands

```text
ras-commander-fast-mesh lts-cost <geometry.hdf | plan-result.hdf | fixture.json | face-centric-input.json>
    [--area <name>] [--rows <i>[,<i>...]] [--l-max 5] [--cfl 0.7] [--worst 20]
    [--json <report.json>] [--limits <limits.csv>]
```

- Without `--rows` it uses the mesh alone. Use it to find slivers before any solve.
- With `--rows` it reads the property tables and the water levels of those output rows from a plan
  result.
- HDF input needs the `hdf` feature.
- `--json` writes `fast-mesh-lts-cost/v1`, `--limits` the values of every cell.

"Work over ideal" compares cell updates with a solver in which every cell takes exactly its own step.
The line "if the worst n cells limited nobody" is an upper bound on what a repair brings: a merged
cell still has a limit of its own.

In the library, `lts_cost::drop_slivers` takes out the seeds of sliver cells (`h_e` under 0.05 of the
mesh median) and meshes again until none is left or a budget is used up. `examples/lts_methods.rs`
meshes one area with each method and prints these measures.

## Measurements

One 2D area of a base-level-engineering model with rain on grid, 500 ft cells and 2,940 breaklines:
53,134 cells. Measured 2026-12-31.

### Is the cost model right?

- Step limits against the solver's own, at one wet output row: 99.9 % of cells within 1 %, the 20
  worst cells the same.
- The two cells that held the base step back longest in a 48 h run are ranked 1 and 3 of 53,134 by
  `h_e`, from the mesh alone.
- **The saving is overstated.** The table "if the worst n cells limited nobody" promised about 5
  times less work. Merging away 70 small cells gave 2.3 times fewer base steps but only 14 % fewer
  cell updates and 14 % less time. Use the ranking to find cells, and a solver run to price them.

These figures were taken before concave cells (at bends of the perimeter) were measured exactly. That
changes `h_e` by more than 1 % in 85 cells (up to 47 %) and a step limit by more than 1 % in about 50
(up to 6 %). The smallest `h_e`, the slivers and the base steps are the same.

### Meshing methods

Same area, by shape only. "Slivers" have `h_e` under 0.05 of the median; "one step" is the work of a
solver with one shared step over the ideal.

| method | cells | smallest `h_e`, ft | slivers | one step / ideal | ideal work | validation errors |
|---|---|---|---|---|---|---|
| mesh in the file (HEC-RAS) | 53,134 | 3.60 | 7 | 92 | 160 | 0 |
| `legacy_701`, stored seeds, breaklines | 53,134 | 3.60 | 7 | 92 | 160 | 0 |
| **the same, sliver seeds dropped** | 53,128 | 19.1 | 0 | 17 | 159 | 0 |
| `legacy_701`, new seeds, breaklines | 53,065 | 0.34 | 8 | 968 | 163 | 22 |
| `face_centric` Cartesian, no breaklines | 53,344 | 131 | 0 | 2.6 | 155 | 0 |
| `face_centric` triangles, no breaklines | 120,494 | 154 | 0 | 1.3 | 591 | 0 |
| `face_centric` Cartesian, breaklines | 139,211 | 0.57 | 12,727 | 42 | 5,892 | 0 |
| `face_centric` triangles, breaklines | 127,677 | 0.24 | 393 | 611 | 883 | 0 |

- Dropping 6 seeds in 2 rounds removes every sliver and changes nothing else worth measuring. It is
  the best method here.
- The RAS2025 methods give the cleanest meshes only while the breaklines are left out. Real
  breaklines lie closer together than the cell size, and these methods follow every one of them.
- Not compared: four-sided (quad) regions, which need regions drawn for them, and this is one area.

### What was tried and refuted

- *Slivers stall the solver.* No. The stall came with and without them.
- *The Courant number is too high.* No. 0.5 stalls in the same hour and cells as 0.7.
- *Cells that drain freely (short residence time) can be named from the mesh.* No. The cells that
  stalled ranked near 45,000 of 52,000.

What did stall it was a rule of the solver. Its step limit ignores outflow when a cell's volume is
exactly zero, but not when a residue of 1e-14 ft3 is left, and such a cell then asks for a step near
zero. In a test copy of the solver, cells holding less than 1e-6 of the film depth (0.01 ft) were
treated as empty:

| mesh | rule | simulated | wall, 2 cores | smallest base step |
|---|---|---|---|---|
| original | as released | 11.1 h, stopped | 900 s (busy machine) | 0.0016 s |
| 70 cells merged | as released | 12.3 h, stopped | 1,500 s | 0.00009 s |
| original | test copy | 48 h | 1,209 s | 0.0010 s |
| 70 cells merged | test copy | 48 h | 1,038 s | 0.0011 s |

Volume closes to 1e-14. The rule is not free of effect: at hour 11, 184 cells change by more than
0.1 ft (largest 6.0 ft), half up and half down, and the 99th percentile is 0.01 ft. That is the size
of the solver's own sensitivity: Courant 0.7 against 0.5, with the released rule, changes 218 cells
by more than 0.1 ft (largest 6.7 ft). So a few hundred cells on the rising limb are not settled in
time under either rule. Until the solver has such a rule, a long stall is not a reason to change the
mesh.

LTS is not the diffusion wave. Against it the stage differs by 2.2 ft at the 95th percentile on the
rising limb (hour 12; median 0.6 ft), 1.1 ft at hour 15 and 0.3 ft at hour 48 (median 0.04 ft). Most
of this is the momentum equation, not the mesh, and no converged full-momentum reference exists yet
to split the two.

### Is LTS faster than the diffusion wave?

Not here. On the 53,134-cell mesh the diffusion wave took 696 s on one core (15 s smallest step). LTS
took 1,209 s on two, and 1,038 s with the small cells merged: about three times the core time. It
solves the full momentum equation, so the two are not the same job.

## Time step of the diffusion wave

The plans use a 1 minute step, and the Courant controller may halve it twice (15 s). Each run below
changes only the number of halvings. Every step converged, and the largest volume error was
0.012 %. Differences are crest stage, the maximum over all steps, against the run with a 3.75 s floor.

| cells | halvings | floor | steps | wall, 1 core | p95, ft | p99, ft | largest, ft | cells over 0.1 ft |
|---|---|---|---|---|---|---|---|---|
| 53,134 (48 h) | 2 | 15 s | 8,839 | 696 s | 0.025 | 0.040 | 2.36 | 75 |
| | 3 | 7.5 s | 15,928 | 1,043 s | 0.008 | 0.012 | 1.09 | 8 |
| | 4 | 3.75 s | 27,670 | 1,514 s | | | | |
| 273,628 (16 h) | 2 | 15 s | 3,684 | 4,192 s | 0.106 | 0.395 | 8.67 | 14,448 (5.3 %) |
| | 3 | 7.5 s | 7,105 | 6,493 s | 0.027 | 0.054 | 4.62 | 456 (0.2 %) |
| | 4 | 3.75 s | 13,089 | 9,923 s | | | | |

- **Control:** two halvings reproduce the stored HEC-RAS result to 0.001 ft in every cell.
- From 15 s to 7.5 s the 95th and 99th percentile fall about threefold on the smaller mesh, as a
  first-order method should against a 3.75 s reference. That reference then has an error of its own,
  about a third of the 15 s difference. On the larger mesh they fall 4 and 7 times, so 15 s is too
  coarse there for that estimate to hold.
- "Every step converged" says nothing about the step being small enough. Both are needed.
- A fifth halving on the 53,134-cell mesh changed nothing: the controller never asked for it. An
  unused halving costs nothing.
- Errors peak on the rising limb (hours 11 to 13) and fade after the crest.

- **Take the crest from `Maximum Water Surface`, not from the hourly rows.** An earlier version of this
  page used the rows. It gave 25 and 3,254 cells over 0.1 ft at the 15 s floor instead of 75 and 14,448.
- **The Courant number that halves the step does not mark the cells that are wrong.** At the 15 s
  floor, 2 cells of the 53,134 and 6,382 of the 273,628 ever pass Courant 1.5. They hold none of the 75
  and 179 of the 14,448 cells whose crest is off by more than 0.1 ft. On the larger mesh a limit of 0.5
  would catch 87 % of them, but it also marks 36 % of all wet cells, and on the smaller mesh it catches
  none.

**Use three halvings (7.5 s floor)**: 1.5 times the run time of two. Two are enough for mean results
at 500 ft cells. Use four to check a model once, or where a few cells decide the answer. The
controller already halves only when it must, so a schedule of its own would add little before the
crest. Holding the recession at a longer step looks promising but was not tested.

The input of the 53,134-cell runs was rebuilt from the plan result; an unset minimum infiltration rate
was set to 0. The control covers both.
