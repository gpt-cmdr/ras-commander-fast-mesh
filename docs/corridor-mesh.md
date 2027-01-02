# A mesh that is fine only where water collects (`corridor`)

Most of a rain-on-grid model never floods. Refining it everywhere spends most cells on hillsides. The
`corridor` command puts fine cells where a cheap coarse run holds water and keeps coarse cells
elsewhere. For agents: the steps are in the
[mesh skill](../.claude/skills/lts-mesh-optimization/SKILL.md).

## Use

1. Make a coarse and a fine geometry of the same 2D area (same perimeter), for example with 500 ft and
   200 ft cells and closer spacing along the channels in the fine one. The fine one needs seeds only,
   no run.
2. Run the coarse geometry in HEC-RAS or fast-unsteady.
3. Put the seeds together and mesh them:

```text
ras-commander-fast-mesh corridor <coarse-result.hdf> --coarse <coarse.g##> --fine <fine.g##> \
    --out-geom <new.g##> [--min-depth <d>] [--rings <n>] [--json <report.json>]
ras-commander-fast-mesh mesh <new.g##> --seeds stored --repair \
    --repair-midpoint-rounds 10 --repair-max-iterations 20 --source-hdf <coarse.g##.hdf> ...
```

- A cell is in the corridor when its **mean depth at the crest** (volume over plan area, from
  `Maximum Water Surface`) is over `--min-depth`: 0.35 ft or 0.1 m by default. Depth over the lowest
  point would not do: on a hillside a thin sheet stands feet above it.
- `--rings` adds rings of coarse neighbours. One ring took the corridor of the model below from 35 % to
  81 % of the area at a limit of 0.25 ft, so prefer a lower limit to a ring.
- The new text is the coarse one with other seeds, unlocked. Its breakline spacings are still the
  coarse ones: mesh from the stored seeds, and do not generate them again.
- Large cells beside small ones get more than 8 sides, which HEC-RAS refuses. Each repair round adds
  seeds on their long faces. The default of 5 rounds was just enough for corridor A and left two cells
  in two other meshes, which one more round mended, hence the 10.
- The command stops when the seeds or the perimeter of the coarse text are not those of the run, or the
  fine perimeter differs. It does not compare breaklines: the new mesh follows those of the coarse text.
- Beside a breakline a seed can be nearer to the centre of the cell across it, and is then treated as
  part of that cell. The meshes below were made the same way.
- Keep the ends of neighbouring boundary condition lines at least one cell apart in the coarse text.
  Where two lines claim the same face, HEC-RAS refuses the geometry ("use the same face"). The second
  area below needed 700 ft between the lines at 500 ft cells. The new mesh takes its boundary lines
  from the coarse text, so shortened lines stay shortened: compare the edge outflows.
- Needs the `hdf` feature.

## Measured

One base-level-engineering area (13 billion square feet, 2,940 breaklines, 1 % storm on the grid,
48 h), HEC-RAS 6.6, diffusion wave, two cores. Measured 2027-01-01 and 02. Differences are crest stage, the
maximum over all steps, against the finest mesh at the centres of its flooded cells, weighted by area.
"Deep" is a mean depth over 3 ft (3.1 % of the area), "shallow" 1 to 3 ft (1.6 %).

| mesh | cells | solve | deep: median / p95, ft | deep: over 1 ft | shallow: median / p95, ft | shallow: over 1 ft |
|---|---|---|---|---|---|---|
| 500 ft | 53,134 | 646 s | 0.85 / 3.52 | 44 % | 1.34 / 8.26 | 61 % |
| 400 ft | 81,740 | 1,181 s | 0.69 / 2.79 | 36 % | 1.02 / 6.64 | 51 % |
| **corridor B** | 116,240 | 1,856 s | 0.17 / 0.71 | 3 % | 0.34 / 5.48 | 28 % |
| 305 ft | 138,699 | 2,361 s | 0.52 / 2.28 | 26 % | 0.78 / 4.36 | 40 % |
| **corridor A** | 164,936 | 2,800 s | 0.09 / 0.44 | 1 % | 0.20 / 3.00 | 13 % |
| **`corridor`, default 0.35 ft** | 164,196 | 3,342 s | 0.10 / 0.47 | 1 % | 0.21 / 2.88 | 13 % |
| finest, every spacing x 1.58 | 188,642 | 3,792 s | 0.34 / 1.41 | 13 % | 0.45 / 3.58 | 22 % |
| **`corridor`, 0.25 ft** | 204,336 | 4,405 s | 0.12 / 0.39 | 1 % | 0.18 / 1.78 | 9 % |
| 200 ft | 320,251 | 9,195 s | 0.41 / 1.90 | 17 % | 0.28 / 1.62 | 12 % |
| finest: 200 ft, breaklines 100 and 50 ft | 413,150 | 15,289 s | | | | |

Peak outflow: 198,900 cfs at 500 ft, 194,700 at 305 ft, 201,300 at 200 ft, 202,800 for the finest
with every spacing x 1.58, 216,700 and 219,900 for corridor B and A, 220,300 and 221,000 for the two
meshes of the command, 220,500 for the finest mesh.
Corridor A and B were made by hand before the command existed. The two meshes of the command shared a
node with another job, so their times are high.

- The fair comparison is the finest mesh with every spacing 1.58 times as large: the 200 to 500 ft
  meshes use one size everywhere, breaklines too. **It is 0.34 ft off, the mesh of the command 0.10 ft
  with fewer cells.** But 92 % of the deep area has the same cells in the finest mesh and in corridor A,
  and the command's meshes are made the same way.
- **Against the 200 ft mesh, which has the same cells in only 5 % of the deep area, the two are
  level**: 0.38 ft and 0.36 ft. The finest mesh is 0.40 ft off there, so the 200 ft mesh is too coarse to tell them apart.
  The second area below has a finer judge, this one does not yet.
- **Corridor A gives the deep crests of the finest mesh to 0.09 ft in the median, in under a fifth of
  the time.** One cell in twenty is off by more than 0.44 ft.
- With local time stepping (fast-unsteady Mode 2, experimental, not HEC-RAS) the result is the same:
  corridor A is 0.09 ft from the finest mesh in the median of the deep cells, the 305 ft mesh 0.52 ft
  (hourly crests). It took 11 minutes on a small GPU against 24 for the finest mesh, and 4 for 305 ft.

### A second area

The next area downstream (9.2 billion square feet, 1,676 breaklines, the same kind of storm plus a
river inflow of 291,000 cfs, 48 h), measured 2027-01-02 in the same way. The reference is the original
mesh: 200 ft cells, 100 ft along most breaklines and 50 ft along 91 of them. "Deep" is 6.7 % of this
area, "shallow" 2.8 %.

| mesh | cells | solve | deep: median / p95, ft | deep: over 1 ft | shallow: median / p95, ft | shallow: over 1 ft | peak outflow, cfs |
|---|---|---|---|---|---|---|---|
| 500 ft | 40,552 | 422 s | 3.57 / 17.34 | 90 % | 2.92 / 22.23 | 81 % | 268,900 |
| 300 ft | 105,974 | 1,557 s | 3.69 / 11.06 | 89 % | 1.96 / 10.90 | 72 % | 286,900 |
| 260 ft | 139,535 | 3,535 s | 3.59 / 9.90 | 89 % | 1.73 / 8.94 | 68 % | 288,300 |
| original, every spacing x 1.45 | 156,503 | 3,953 s | 2.39 / 11.78 | 85 % | 1.26 / 8.70 | 58 % | 277,100 |
| **`corridor`, default 0.35 ft** | 141,066 | 3,150 s | 0.03 / 0.54 | 1 % | 0.27 / 10.14 | 23 % | 289,500 |
| original | 292,677 | 9,053 s | | | | | 290,200 |

The 500, 300 and 260 ft meshes use one size everywhere, breaklines too. The fair comparison is the
original with every spacing 1.45 times as large. Most runs shared a node with other jobs, so the
times are good to some tens of percent.

- **The corridor gives the original's deep crests in about a third of its time.** A mesh of about as
  many cells, coarsened evenly, does not.
- 99 % of the deep area has the very same cells in both, so this table shows that the corridor
  reproduces the original, not that the original is right. The next table answers that.
- **Where it keeps coarse cells it is worse than the evenly coarsened mesh.** A quarter of the shallow
  area (23 %) has other cells than the original. There 72 % is over 1 ft off, against 61 % for the
  evenly coarsened mesh. At mean depths of 0.3 to 1 ft, 59 % of the whole class is over 1 ft off.
- The two normal-depth edges let out 28 % and 34 % more at the peak than in the original. Their cells
  are coarse and their lines were shortened; which of the two does it was not separated.

The same meshes against a finer one: a corridor from the original with every spacing divided by 1.45
and its seeds generated anew (246,293 cells, 5,466 s). Only 0.3 % of its deep
area has the same cells as the original or the corridor.

| mesh | deep: median / p95, ft | deep: over 1 ft | shallow: median / p95, ft | shallow: over 1 ft |
|---|---|---|---|---|
| original | 0.34 / 2.85 | 12 % | 0.67 / 4.55 | 36 % |
| **`corridor`, default 0.35 ft** | 0.32 / 2.74 | 11 % | 0.64 / 6.09 | 36 % |
| original, every spacing x 1.45 | 2.02 / 12.64 | 80 % | 1.28 / 8.12 | 59 % |
| 260 ft | 3.31 / 10.66 | 87 % | 1.65 / 8.31 | 68 % |

- **Judged by a mesh that shares almost no fine cells with either, the corridor is as good as the
  original in deep water**, with half the cells and a third of the time. Two fine meshes still
  differ by a third of a foot in the median.
- The judge and the corridor have the same coarse cells outside, which favours the corridor there.

### How far to trust this

- "Every spacing" leaves out one refinement region in each area (0.3 % of it), 50 ft in all meshes: its
  spacing is in the geometry HDF, not in the text. Without the region no median of the deep cells
  moves by more than 0.04 ft.
- **Two neighbouring areas and one kind of storm.** Check the recipe on your model before relying on
  it.
- **The corridor meshes share their fine cells with the reference, which favours them.** Against the
  200 ft mesh, which shares few fine cells with them, corridor A is 0.36 ft off in the median and the
  finest mesh itself 0.40 ft. So A is as good as the finest mesh, but two fine meshes differ by that
  much.
- **Shallow flooding is the weak spot.** At the default limit the corridor covers 80 % of it. At
  0.25 ft it covers 87 % for a third more time, and the 95th percentile there falls from 2.9 to 1.8 ft,
  near the 1.6 ft of the 200 ft mesh.
- Corridor A and B were chosen by hourly water levels, over 0.25 ft (A) and 0.5 ft (B). `Maximum Water
  Surface` is higher, so the same limit gives a larger corridor. The default of 0.35 ft picks 93 % of
  the coarse cells of A and does as well.

### What was tried and refuted

- *A few faces hold the error, so refining those is enough.* No. Inside the flooded area the error is
  spread out. Stage drop, bed drop, depth and wet share from the coarse run rank the cells hardly
  better than chance.
