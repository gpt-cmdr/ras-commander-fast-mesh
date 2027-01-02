---
name: lts-mesh-optimization
description: Judge and improve a HEC-RAS 2D mesh for a local-time-stepping (LTS) solver such as fast-unsteady Mode 2. Use when asked why an LTS run is slow or stalls, which cells set the time step, which meshing method to use, where to refine, how fine a mesh can be made for its cost, or whether a diffusion-wave run is converged in time step.
---

# Mesh optimization for local time stepping

Background, formulas and measurements: [docs/lts-mesh-cost.md](../../../docs/lts-mesh-cost.md).

LTS Mode 2 is experimental. It is not HEC-RAS and never a regulatory result; say so in any report.

## Steps

1. **Measure the mesh before any solve.**

   ```text
   ras-commander-fast-mesh lts-cost <geometry.hdf> --worst 20 --json mesh.json
   ```

   Look at the slivers (`h_e` under 0.05 of the median) and the worst cells. Needs the `hdf` feature.

2. **Remove slivers, keep the rest.** `lts_cost::drop_slivers` takes out their seeds and meshes again
   with `legacy_701` from the stored seeds and breaklines. Two rounds and 6 of 53,134 seeds were
   enough on the measured area. It is a library call; the `mesh` command does not do it. Validate the
   mesh after it: 0 errors.

3. **Price it with states.** With a plan result of the same mesh:

   ```text
   ras-commander-fast-mesh lts-cost <plan-result.hdf> --rows <dry>,<rising>,<peak>
   ```

   This names the cells that hold the step back. It overstates what removing them saves (5 times
   promised, 1.16 times measured), so never quote it as a speed-up.

4. **Run the solver on both meshes** and compare cell updates, base steps and wall time on a quiet
   machine. Only this is a result.

5. **Compare stages in signed feet**, by cell: median, 95th and 99th percentile, largest, and the
   number of cells over 0.1 ft. Never a percentage of the peak. Before blaming the mesh, run the same
   comparison for a change of Courant number: a few hundred cells move by feet from that alone.

## Diffusion-wave time step

Allow three halvings of a 1 minute step (7.5 s floor). To check a model, run it once more with four and
compare crests in feet by cell, from `Maximum Water Surface`; hourly rows hide most of the error.
Converged iterations do not prove the step is small enough.

## Where to put fine cells

Do not refine everywhere. Run a coarse mesh once, then use `corridor` to put the seeds of a fine
geometry where that run holds water, and mesh with `--seeds stored --repair
--repair-midpoint-rounds 10 --repair-max-iterations 20`
([docs/corridor-mesh.md](../../../docs/corridor-mesh.md)).

- It serves the diffusion wave and LTS alike: both need the same mesh.
- Compare with a uniform mesh of about as many cells, in feet at flooded cells only. On a hillside the
  stage of a coarse cell is not comparable with that of a small one.
- Coarsen the breakline spacings of that uniform mesh too, by the same factor. One size everywhere is
  an unfair comparison when the original is finer along its lines.
- "Use the same face" from HEC-RAS: two boundary condition lines are less than a coarse cell apart.
  Shorten one in the coarse text.
- It reproduces the fine mesh and is no better than it. To judge the fine mesh, divide every spacing of
  its geometry text by about 1.5, run `mesh --seeds generated` on that, pass the geometry it writes as
  `--fine` of a second corridor, and compare. `corridor` takes the stored seeds: with new spacings
  alone the second corridor would be the first one again. The spacings of refinement regions are in
  the geometry HDF only: divide them too, in a copy, and give that copy as `--source-hdf`.
- Say that it was measured on two neighbouring areas. Check shallow flooding (1 to 3 ft) separately, and use `--min-depth 0.25` (ft) where it matters.

## Choosing a method

- Real breaklines: `legacy_701` from stored seeds, slivers dropped.
- No breaklines: `face_centric` Cartesian gives the evenest cells.
- `face_centric` with many close breaklines makes thousands of small cells. Thin the lines first, or
  do not use it.
- Put detail where it is needed. Under LTS a fine patch costs its own updates only, as long as their
  step stays above about 1/32 of the step most cells can take (`l_max` 5).

## Do not repeat

- A run that stalls with cells of almost no volume at level 0 is the solver's step rule, not the
  mesh. Check the volumes of the cells that set the step before editing anything.
- Lowering the Courant number does not cure that stall.
- Use polygon centroids, not HEC-RAS cell centres, for the distance between cells.
- HEC-RAS face tables can have more than two columns. Read the stored width.
