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
| **`corridor`, 0.25 ft** | 204,336 | 4,405 s | 0.12 / 0.39 | 1 % | 0.18 / 1.78 | 9 % |
| 200 ft | 320,251 | 9,195 s | 0.41 / 1.90 | 17 % | 0.28 / 1.62 | 12 % |
| finest: 200 ft, channels 100 ft | 413,150 | 15,289 s | | | | |

Peak outflow: 198,900 cfs at 500 ft, 194,700 at 305 ft, 201,300 at 200 ft, 216,700 and 219,900 for
corridor B and A, 220,300 and 221,000 for the two meshes of the command, 220,500 for the finest mesh.
Corridor A and B were made by hand before the command existed. The two meshes of the command shared a
node with another job, so their times are high.

- **With fewer cells than the 305 ft mesh, corridor B has a third of its median error.**
- **Corridor A gives the deep crests of the finest mesh to 0.09 ft in the median, in under a fifth of
  the time.** One cell in twenty is off by more than 0.44 ft.
- With local time stepping (fast-unsteady Mode 2, experimental, not HEC-RAS) the result is the same:
  corridor A is 0.09 ft from the finest mesh in the median of the deep cells, the 305 ft mesh 0.52 ft
  (hourly crests). It took 11 minutes on a small GPU against 24 for the finest mesh, and 4 for 305 ft.

### How far to trust this

- **One watershed and one storm.** Check the recipe on your model before relying on it.
- **The corridor meshes share their fine cells with the reference, which favours them.** Against the
  200 ft mesh, which shares no fine cells with them, corridor A is 0.36 ft off in the median and the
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
