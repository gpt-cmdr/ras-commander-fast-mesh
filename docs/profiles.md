# Mesh profiles

Select the mesher with `mesh --profile <name>`. The default is `hec701-exact`.
Each mode selects its default profile when used without `--profile`. If both
flags are supplied, they must select the same mesh type.

| Profile | Label | Availability | Default mode |
| --- | --- | --- | --- |
| `hec701-exact` | Official equivalent: HEC-RAS 7.0.1 | Available | `legacy_701` |
| `hec702-exact` | Official equivalent: HEC-RAS 7.0.2 | Available | `legacy_702` |
| `ras2025-exact` | Official equivalent: RAS2025 (build 0.1.0.5048) | Available | `face_centric` |
| `hec701-fast` | Fast, 7.0.1 type (not official-equivalent) | Planned | |
| `ras2025-fast` | Fast, RAS2025 type (not official-equivalent) | Planned | |
| `rascmdr-7x` | RAS2025-type mesh for HEC-RAS 7.x, not an official equivalent | Available (`face_centric`) | |

The exact profiles reproduce the respective reference mesher on qualified
inputs. See the [7.0.1 corpus results](corpus-results.md) and
[RAS2025 reference coverage](face-centric.md). Selecting a planned profile
returns a command-line error.

`rascmdr-7x` derives the conceptual mesh from the 7.x geometry and reads
[mesh tags](mesh-tags.md). Tags are bracketed groups in breakline and
refinement-region names, plus an optional `<geometry>.fastmesh.json` sidecar
or `--tags <file>`. With them, channel banks become quad corridors, high
ground and divides become constant FollowExactly arcs, and refinement regions
or the area become triangle or Cartesian regions. Its runs always report
`official_equivalent: false`. With the same effective geometry features and
no tags, it produces the same mesh as `ras2025-exact`. When the build cannot
read a supplied source HDF, `rascmdr-7x` can derive from 7.x text and an explicit
`ras2025-exact` request refuses the source. Every parsed
tag, inferred arc, junction patch and rejected piece is recorded under
`areas[].derivation.tags`. `--tags` with any other profile is a usage error.
`rascmdr-7x` refuses `--conceptual`.
The legacy controls that `ras2025-exact` refuses (`--repair`,
`--no-enforce-breaklines`) are refused here too.

```text
ras-commander-fast-mesh mesh model.g01 --profile hec701-exact --out-dir meshed
ras-commander-fast-mesh mesh model.g01 --profile ras2025-exact --conceptual input.json --dry-run
ras-commander-fast-mesh mesh model.g02 --profile rascmdr-7x --out-dir meshed   # reads model.g02.fastmesh.json if present
```

Every run manifest records `profile`, `label` and `official_equivalent`. The CLI
prints the label for written runs and includes it in the JSON for dry runs.
The executable installed by the Python wheel behaves the same way.
`capabilities --json` lists the profiles and their availability.

## Equivalence scope

The label describes mesh generation for the selected inputs and controls. It
covers the selected areas and supplied geometry features. Supply the matching
source HDF when the project has refinement or structure features stored only
in HDF. Supply the project's actual units with `--si` or `--us` if automatic
unit resolution is unavailable. These flags declare units rather than
converting coordinates. Explicit exact profiles refuse conflicting owning-project
units. The implicit selection preserves the override and records
`project-unit-conflict`. Replace mode also checks the source HDF units.

| Input or control | Equivalence behavior |
| --- | --- |
| 7.0.1 generated seeds with `ras701`, stored seeds, and standard breakline enforcement | Eligible for the 7.0.1 claim. `--numbering rasexe` selects compiled geometry and `--numbering rasmapper` selects RAS Mapper's in-memory mesh. These are distinct 7.0.1 reference paths. |
| `--seed-rules v6fit`, `--no-enforce-breaklines`, or the face-centric-only `--region-type` on a 7.0.1 mesh | Explicit `hec701-exact` refuses these controls. The implicit legacy invocation retains its behavior and reports `official_equivalent: false` with `equivalence_reasons`. |
| `--force` | Explicit exact profiles refuse it. Implicit invocations report `official_equivalent: false` and record the validation override. Failed mesh validation also disqualifies a dry-run report. |
| `--repair` or any `--repair-*` budget or iteration control on a 7.0.1 mesh | Supported for explicit and implicit selection. A qualified run reports `HEC-RAS 7.0.1 equivalent from RAS Commander-repaired inputs` and `input_modified_by: "ras-commander-repair"`. Each area's repair record lists actual decisions, including any seed and perimeter changes. An incomplete repair disqualifies the claim. |
| Explicit conceptual JSON or native RAS2025 conceptual input | Eligible for the RAS2025 claim for the supplied conceptual mesh. See the reference coverage for qualified inputs. |
| Conceptual mesh derived from 7.x geometry, including `--region-type` on that path | The run reports `official_equivalent: false` and records the derivation reason because RAS2025 has no equivalent mapping. With explicit conceptual input, `--region-type` has no effect. |
| Legacy mesh controls with `ras2025-exact` | `--seeds`, `--seed-rules` and `--numbering` are usage errors. Explicit exact also refuses `--no-enforce-breaklines` and all repair controls. Implicit face-centric invocations preserve the earlier behavior of ignoring those controls and report `official_equivalent: false`. |

For a 7.0.1 text-only run, `equivalence_input_scope: "geometry-text-only"`
limits the claim to the supplied text features. Without a source HDF,
fast-mesh enforces what `Ras.exe` enforces when it compiles the text:

- **Breaklines:** every text breakline.
- **SA/2D connections:** every connection centerline (`Connection=` blocks,
  `Connection Line=`), after the breaklines and in text order.
- **Connection settings:** `Conn CellSize Min` / `Max`, `Conn Near Repeats` and
  `Conn Protection Radius` map to the `Geometry/Structures` columns that
  HEC-RAS 7.0.1 writes. They affect only generated seeds.

BLE TXB2 (four connections) and TXB3 (one) give 15 / 15 tables from text
alone against HEC-RAS 7.0.1's terrain-less compile. The area manifest records
`enforced_lines.structure_source` (`geometry text`, `source HDF`, `source HDF and geometry text`
or `none`).

**When a source HDF and the text differ,** the text decides, for connections as for breaklines. The
connections are compared one by one:

| Connection | In the mesh | Reported |
|---|---|---|
| It has a row of its name in the HDF's structure table with the same points: within 1e-4, in either vertex order | the HDF row, unchanged, with all its parts | nothing |
| It is drawn elsewhere in the HDF, or is not in the table, or the HDF has no structure table (as in a file that fast-mesh wrote from scratch) | the text's line, in place of the HDF's rows of its name | warning |
| It is only in the HDF | nothing | warning |
| The text has no line for it (fewer than two distinct points) | the HDF row of its name, if there is one | warning, once per run |
| Its `Connection Line=` cannot be read: the count or a number is not valid, there are more or fewer values than the count announces, or a second record with other points follows in its block | the HDF row of its name, if there is one | **error** (`line_lost`); with `--no-enforce-breaklines` a warning |

The text has no field for parts. Of an HDF row with several parts, only the first part is compared
with the text's line, never all points in a row: between two parts there is no line. A row whose part
ranges do not fit its points counts as different. A second record without points changes nothing. The
warning names ten connections. The manifest area lists all of them under `connection_differences`
(in `derivation` for a derived conceptual mesh, otherwise in `enforced_lines`), with what differs and
the HDF rows that are left out.

Only the points are compared. If a connection's cell spacing was edited in the text alone, the
HDF's value is used and nothing is reported. Lateral structures always come from the HDF: a
`Lateral Weir Centerline=` in the text is not compared with it, even if it cannot be read. Save the
geometry in HEC-RAS to bring the HDF up to date.

An unreadable connection counts for every 2D area it names (`Connection Up SA=`,
`Connection Dn SA=`), or for every meshed area if it names no 2D area. If it names only 2D areas
that the run does not mesh, it is a warning. With a supplied conceptual mesh (`--conceptual`) an
area takes no line from the text or the HDF, so an unreadable connection is only a warning there
too.

Some structures that HEC-RAS 7.0.1 enforces cannot be read from the text:

- **Lateral structures:** HEC-RAS writes their centerline to the geometry HDF,
  often derived from the river stationing. This applies to a lateral whose
  tail water (fourth field of `Lateral Weir End=`) is the area, or whose
  `Lateral Weir Centerline=` touches the area.
- **Unreadable records:** a connection or lateral centerline whose count or
  values cannot be read. For a connection this is also the error above.

A text-only run with any of these reports `official_equivalent: false` with
`text-only-structures-unrepresented`. The area's
`enforced_lines.unrepresented` and `warnings` name each structure. Supply the
HEC-written geometry HDF (`--source-hdf`) to enforce them.

Inline structures, bridges and culverts sit on 1D reaches, and this check does
not cover them. Refinement regions are stored only in the HDF. HEC-RAS 7.0.1
does not enforce them when it compiles saved points, so they matter only for
generated seeds. Supplying an HDF that the
build cannot read is a usage error for an explicit exact profile. Implicit
runs record `source-hdf-skipped` and report false. A `face_centric` run with
a `--conceptual` input for every meshed area reads no features from a source
HDF. Its conceptual JSON is the whole mesh input, so a supplied `--source-hdf`
does not add `source-hdf-skipped`. It can still be the replace-mode output
template. A conceptual JSON derived from 7.x geometry still reports
`derived-7x-conceptual-input`. A source must declare a
HEC-RAS file type and version and contain `/Geometry` and the selected 2D
flow areas. The reader qualifies only the exact file-version strings in
`QUALIFIED_SOURCE_FILE_VERSIONS`, drawn from the geometry corpus, reference
fixtures, and the writer.

The regional-watershed expanded corpus added `HEC-RAS 6.3.1 September 2022` (Bartholomew `BW.g01`), `HEC-RAS 6.4.1 June 2023` (Lower Red, Lower Calcasieu)
and `HEC-RAS 6.5 February 2024` (Mermentau). In those files every structure
the reader uses has the 7.0.1 layout: `Polyline`, `Polygon` and `Centerline`
`Info` `[n, 4]` int32, `Parts` `[n, 2]` int32 and `Points` `[n, 2]` float64;
breakline `Attributes` with the same five fields; one per-area group per
`2D Flow Areas/Attributes` row. The area `Attributes` lack only `Locked` and
`Min Face Length Ratio` (6.3.1 also `Composite LC`), which the checks skip when
absent, as for 6.2 to 6.6; structure `Attributes` have 90 or 91 of 7.0.1's 96
fields, and the mesher reads only their names. Lower Calcasieu and the five
Bartholomew areas mesh from their stored seeds 15 / 15 against HEC-RAS
7.0.1, the same from the as-delivered 6.x HDF as from the 7.0.1 recompile
([corpus-expanded.md](corpus-expanded.md)).

HEC-RAS 6.6 can store a refinement region's `Polygon Points` three wide, with
the dataset's `Column` attribute `X`, `Y`, `Z` (West Coastal
`WC.g04`: Z is NaN for 154,860 of 154,987 points and 0 for the rest). No 7.0.1
file in the corpus has the third column. The mesher is planar, so the reader
takes X and Y and ignores Z; a three-wide `Points` dataset whose `Column`
attribute is anything else, or absent, is still refused. The required `Units System` value is either
`US Customary` or `SI Units`. The source metadata checks follow the field's role.

| Source fields | Use and validation |
| --- | --- |
| File Type, File Version, area Name, area Version | Select the supported layout and the requested area. Require recognized file values and one matching area row. Check area Version when present. |
| Units System | Drives unit selection and output. Require an exact HEC string and check agreement with the run. |
| Mann, cell and face tolerances, laminar depth, spacing, shifts, flags | Area settings. Check each value's domain. Zero spacing and NaN for unset shifts are HEC conventions. The geometry text supplies meshing controls. |
| Cell Count | Stored real-cell count. Cross-check the real and ghost face rows when both the count and the face rows are available. |
| Area cell sizes and Extents | The writer recomputes these. Check available sizes in minimum-to-maximum order and cap the largest available size by the bounding-box area when that area is positive. Per-area extents must contain the stored `Perimeter`, `FacePoints Coordinate`, and `Faces Perimeter Values` within 0.0001 coordinate units. Global feature lines can extend outside an individual area. |
| Area Data Date | Read for diagnostics and require a valid DSS date if present. The writer stamps a fresh date. |
| Projection | Parse the CRS to qualify the source. Copy the decoded text verbatim after removing HDF NUL padding and trailing whitespace. The writer preserves the CRS and coordinate values. A projected horizontal axis in metres is compatible with SI Units. International feet and US survey feet are compatible with US Customary. A mismatch produces a stderr and manifest input warning only. |
| Geometry-level Extents and opaque replace-mode attributes | Preserved when replacing a mesh, and unused by the mesher. The Cummins source, for example, carries a global `[0, 1, 0, 1]` placeholder alongside valid per-area bounds. |

In the corpus, all 13 retained 7.0.1 output paths with available projection
files stored the same WKT text as the project file. The compiled BaldEagle
and Davis files carry the project WKT
where the earlier geometry HDF has no projection. Chippewa has no projection
in either file. The standalone writer uses the source WKT when available and
falls back to the project projection otherwise. The qualification parses a
supplied WKT to reject a malformed CRS before using either output mode.
The project projection fallback also parses the CRS. An explicit exact request
refuses malformed fallback WKT. An implicit standalone run omits it and reports
`invalid-project-projection`.

For present feature tables, attribute and info row counts must
agree, and the indexed point and part ranges must account for every entry.
Explicit exact requests refuse an inconsistent source and identify the problem.
Implicit requests use the readable data, report `official_equivalent: false`
with `source-hdf-features-skipped`, and list each omission in
`skipped_source_features` by group, dataset, and row or name when available.
The feature reader reports soft and external links as unreadable, including
links whose targets are available.

A wholly absent optional family is a valid input. Cleanly removing a whole
family can change the mesh while preserving `official_equivalent: true`.
The claim applies to the supplied file, which HEC-RAS also meshes without
the absent family. The corpus mutation test classifies whole-family removals
separately from incomplete or unreadable tables.
Feature-source units are checked even with standalone output. The per-area
enforcement record says whether breaklines came from HDF or text when the two
disagree.

A 7.0.1 run reports false if any arithmetic evaluation actually falls back
to an unqualified runtime or if HEC numbering replay fails. Disabling or
missing an optional arithmetic oracle disqualifies the run when an ambiguous
rounding case needs that oracle. The final mesh can still match when fallback
arithmetic is used. The software x87 arithmetic is separate from the optional
x86 `Math.Pow` helper.

The Windows wheel installs the mesh executable. For qualified x86
`Math.Pow` answers, the Windows wheel installs the pinned helper next to it. For
other installs, build it with `tools/netpow/build_netpow32.py` (it lands in
`target/netpow/netpow32.exe`) and copy it next to the executable or point `FAST_MESH_NETPOW32` at that same file. Either method qualifies
when the executable matches the build's pinned SHA-256 and passes the
reference host probes. A different executable that supplies answers produces
`hec-math-pow-x86-unverified-helper`. The label explains that its identity
and host compatibility were unverified. An unavailable helper or one that
fails to answer an ambiguous call produces `hec-math-pow-x86-unresolved`.
The scope includes the decision and final mesh passes of a repaired run.
Set `FAST_MESH_EQUIVALENCE_TRACE=1` to print the per-area arithmetic counts
used for qualification.

### Validation findings HEC-RAS 7.0.1 accepts

`hec701-exact` reproduces HEC-RAS 7.0.1's construction, whose own checks
(`ValidateCell`, the face-perimeter walk, cell and face limits) are replayed.
fast-mesh's validator also runs checks HEC-RAS does not. Where HEC-RAS writes
meshes that one of those checks rejects, the exact profile keeps the finding as
a warning instead of refusing the mesh: it is counted under the manifest's
`validation.accepted` (code, count and rule) and the run stays
`official_equivalent: true`. Other profiles keep these findings as errors.

| Code | Rule | Evidence |
| --- | --- | --- |
| `face_crossing` | HEC-RAS 7.0.1 has no face-crossing check and writes meshes whose faces cross. | Regional-watershed Lower Red (1,047,615 cells, stored seeds): HEC's own `Lower_Red.g05.hdf` has face 1876703 crossing faces 1876425 and 1876734; fast-mesh reproduces those faces ([corpus-expanded.md](corpus-expanded.md)). |

A RAS2025 run reports false for fast-mesh conceptual controls and if the
actual arc, region, or recipe path uses a fast-mesh fallback. The standalone
and geometry-pipeline commands apply the same qualification.

Area selection, destination and manifest paths, HDF packaging, overwrite,
`--create-area` with conceptual input, and the geometry lock control the
workflow around mesh generation. The profile claim covers the generated mesh.

## Geometry lock

HEC-RAS keeps the mesh of a locked area and rebuilds an unlocked one from its
seed points. The lock is in two places, which have to agree: `2D Locked=` in the
geometry text (`-1`, or `0` or no key) and `Attributes.Locked` in the geometry
HDF (1 or 0). `mesh` writes both alike:

| Run | No flag | `--lock` | `--no-lock` |
| --- | --- | --- | --- |
| `legacy_701` (`hec701-exact`, `hec702-exact`) | the authored `2D Locked=` of each area | locked | not locked |
| `face_centric` (`ras2025-exact`, `rascmdr-7x`) | locked: HEC-RAS cannot rebuild this mesh from seeds | locked | not locked |

`-1`, `1` and `true` lock an area; `0` and `false` do not. Any other value, or lines
of one area that contradict each other, is a settings error in both modes unless
`--lock` or `--no-lock` decides.

`--out-hdf` without `--out-geom` writes no text. It warns when the HDF's lock
differs from the text's, because of a flag or the `face_centric` default, and
`ras-preprocess build-hdf` refuses such a pair. A `legacy_701` run that HEC-RAS would not rebuild alike
(`--no-enforce-breaklines`, `--numbering rasmapper`) warns when the text leaves
the area unlocked. The manifest records `areas[].locked` and
`areas[].lock_source`.

## Cold builds without a source geometry HDF

With only the geometry text (no `<geometry>.hdf` and no `--source-hdf`), `mesh`
writes a standalone HDF. Two things are not in the text:

- **Refinement regions.** HEC-RAS 7.x stores them only in the geometry HDF. They
  shape generated seeds. HEC-RAS compiles saved points without them, so a
  `--seeds stored` mesh is the same with and without them. For generated seeds,
  pass the HDF that has them (`--source-hdf`). The standalone file never contains
  them; replace mode keeps them.
- **Land cover, soils, infiltration and sediment bed material.** A compiled
  geometry HDF names these layers in attributes. The text does not, and the
  project's `.rasmap` lists the layers but not which geometry uses which. `mesh`
  does not guess: it writes no association, and its warning names the layers of
  `<stem>.rasmap`. `ras-preprocess build-hdf` also accepts no other `Geometry`
  attributes in a mesh file. Name the layers there (`--land-cover <layer>`,
  `--infiltration <layer>`) or associate them in RAS Mapper before computing.

The text's breaklines and SA/2D connections are enforced. A lateral structure
that ends in or touches the area is not, and has its own warning (see above).

`face-centric input.json [--profile ras2025-exact] [--dump topology.json]`
defaults to `ras2025-exact`. It prints the profile label, quality metrics and
validation findings. Its optional topology JSON includes the profile metadata.
For a 7.x geometry HDF and a run manifest, use `mesh`. Profile names and errors
are shared by the CLI and the executable installed by the wheel.
