# Known gaps

Status 2026-11-22, against `main` at `2bc4a6b` (both meshers merged). This is the register of every known gap in `ras-commander-fast-mesh`: open residuals against HEC-RAS 7.0.1 (`legacy_701`) and RAS2025 (`face_centric`), behaviour that is not implemented, not modelled or not qualified, limits, unverified claims, and the infrastructure, release and RAS Commander work the project depends on.

Each gap has an ID, a GitHub issue labelled `known-gap` and a severity label, and a link to the detailed section that holds its evidence. The detailed docs remain the source of the evidence; this page indexes it. When a gap closes, close its issue, mark the entry **Closed** with the commit or PR, and keep the entry.

Severities:

- **correctness**: fast-mesh or its tooling can produce a wrong result or misbehave.
- **parity**: Output differs from the HEC reference, or equality with it is not established.
- **performance**: Run time or memory is the gap.
- **limit**: An input or behaviour is outside the supported scope, by design or because it is blocked.
- **infra**: CI, release, process, documentation or an external dependency.

Counts:

| Area | Prefix | Gaps |
|---|---|---|
| legacy_701 (HEC-RAS 7.0.1 mesher) | `L701-` | 22 |
| face_centric (RAS2025 mesher) | `FC-` | 18 |
| HDF export, `mesh` pipeline and acceptance tooling | `EXP-` | 5 |
| Infrastructure and release | `INFRA-` | 10 |
| RAS Commander dependencies | `DEP-` | 18 |
| **Total** | | **73** |

By severity: correctness 2, parity 27, performance 3, limit 13, infra 28.

## Index

| ID | Gap | Severity | Issue |
|---|---|---|---|
| [L701-01](#l701-01) | LBSG_503: one extra line point from Breakline 197 (13 / 15 tables) | parity | [#21](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/21) |
| [L701-02](#l701-02) | x87 register model is inferred from decisions, not from machine code | parity | [#22](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/22) |
| [L701-03](#l701-03) | Breakline self-crossings are thread-dependent in 32-bit Ras.exe (flagged, not modelled) | limit | [#23](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/23) |
| [L701-04](#l701-04) | More than 255 disconnected groups in the disconnected-cell check are not modelled | limit | [#24](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/24) |
| [L701-05](#l701-05) | Projection-miss fallback facepoints are verified by verdict only | parity | [#25](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/25) |
| [L701-06](#l701-06) | Holes and multi-part perimeters are not qualified through Ras.exe | limit | [#26](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/26) |
| [L701-07](#l701-07) | RAS Commander's Douglas-Peucker perimeter simplification is not ported | limit | [#27](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/27) |
| [L701-08](#l701-08) | GEOS-based refinement-polygon repairs are not ported | limit | [#28](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/28) |
| [L701-09](#l701-09) | Clipper sort order is host-dependent; pythonnet order is the only one reachable from the CLI | parity | [#29](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/29) |
| [L701-10](#l701-10) | reference_conformance and the hdf_export reference test need older flat fixture formats | infra | [#30](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/30) |
| [L701-11](#l701-11) | mesh --repair costs about four full meshes (657 s at 1.5M cells); incremental meshing not attempted | performance | [#31](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/31) |
| [L701-12](#l701-12) | The hexagon seed option is a fast-mesh extension, not HEC-RAS behaviour | limit | [#32](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/32) |
| [L701-13](#l701-13) | RAS Commander's tolerance-ladder seed dedupe is not ported | limit | [#33](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/33) |
| [L701-14](#l701-14) | Multi-cell seed removals and the CellAreaTotal / DisconnectedGraphs repair path are not compared with RAS Commander | parity | [#34](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/34) |
| [L701-15](#l701-15) | RAS Commander's pre-mesh containment gate is not ported | limit | [#35](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/35) |
| [L701-16](#l701-16) | Without a source .g##.hdf only text breaklines are enforced | parity | [#36](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/36) |
| [L701-17](#l701-17) | Breakline protection radius is parsed but not modelled | limit | [#37](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/37) |
| [L701-18](#l701-18) | Math.Pow emulation needs a Windows .NET runtime routine inside the midpoint band | parity | [#38](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/38) |
| [L701-19](#l701-19) | Reference coverage: generated seeds on most HEC examples and several features have no 7.0.1 reference | parity | [#39](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/39) |
| [L701-20](#l701-20) | HEC-RAS 7.0.1 plan-run acceptance of legacy_701 meshes covers two areas | parity | [#40](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/40) |
| [L701-21](#l701-21) | Regional-watershed Lower Red: one facepoint on a parallel connection and line points at breakline junctions (11 / 15) | parity | [#129](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/129) |
| [L701-22](#l701-22) | LBSG_501: HEC-RAS 7.0.1's perimeter tables change from run to run at a three-breakline junction | parity | [#130](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/130) |
| [FC-01](#fc-01) | raw_arc_bias_curve: 8 facepoints and 2 cells differ (exact tie at paver insertion 27) | parity | [#41](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/41) |
| [FC-02](#fc-02) | Cartesian raw_c_40x25_rot0 (94.4%) and raw_cb_40_rot15_unset (97.9%): mirror-pair optimizer path | parity | [#42](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/42) |
| [FC-03](#fc-03) | raw_cb_40_rot20_curve: five facepoints on the curved arc differ by up to 0.003 ft (99.4%) | parity | [#43](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/43) |
| [FC-04](#fc-04) | Fix Conceptual Mesh is not compared with RAS2025 output | parity | [#44](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/44) |
| [FC-05](#fc-05) | Three short, strongly curved channels fail on both quad paths; RAS2025 never run on them | correctness | [#45](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/45) |
| [FC-06](#fc-06) | Split parts pass no flow, and structures stay on the original area | limit | [#46](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/46) |
| [FC-07](#fc-07) | RAS2025's own meshing time was never measured | performance | [#47](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/47) |
| [FC-08](#fc-08) | HEC-RAS 7.0.1 acceptance of face_centric meshes covers only a few cases | parity | [#48](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/48) |
| [FC-09](#fc-09) | The 0.5 ft translation case has no RAS2025 reference | parity | [#49](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/49) |
| [FC-10](#fc-10) | A face_centric run needs a hand-written conceptual-mesh JSON | limit | [#50](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/50) |
| [FC-11](#fc-11) | Graded triangular regions next to Cartesian regions use lattice seeding, not the RAS2025 paver | parity | [#51](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/51) |
| [FC-12](#fc-12) | Quad-region fallbacks and unreferenced quad configurations | parity | [#52](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/52) |
| [FC-13](#fc-13) | Floating arcs and arc options off the RAS2025 paths; Cartesian floating arcs and breaklines unreferenced | parity | [#53](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/53) |
| [FC-14](#fc-14) | Curved-cell centres agree with RAS2025 to about 1e-12, not bit for bit | parity | [#54](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/54) |
| [FC-15](#fc-15) | Non-default recipes and Default() outside paved regions are approximations; schema defaults differ from RAS2025's | parity | [#55](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/55) |
| [FC-16](#fc-16) | All RAS2025 references come from one beta build (0.1.0.5048-dev) | parity | [#56](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/56) |
| [FC-17](#fc-17) | face_centric text perimeter is rounded but the mesh's perimeter facepoints keep full precision | parity | [#57](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/57) |
| [FC-18](#fc-18) | RAS2025 derivation of self-crossing breaklines is not checked against RAS2025 | parity | [#128](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/128) |
| [EXP-01](#exp-01) | Standalone HDF mode loses land-cover, soils and sediment associations | limit | [#58](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/58) |
| [EXP-02](#exp-02) | Re-exporting a stored mesh (--mesh hec) rotates interior facepoint fans | parity | [#59](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/59) |
| [EXP-03](#exp-03) | RAS Mapper's GUI mesh import path is not exercised | parity | [#60](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/60) |
| [EXP-04](#exp-04) | HEC-RAS rewrites fast-mesh's writer and Projection attributes on preprocess | limit | [#61](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/61) |
| [EXP-05](#exp-05) | Project-copy publish is not race-free on non-Windows hosts | correctness | [#62](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/62) |
| [INFRA-01](#infra-01) | One Windows CI slot | infra | [#64](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/64) |
| [INFRA-02](#infra-02) | Rust toolchain is not pinned in ci.yml | infra | [#65](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/65) |
| [INFRA-03](#infra-03) | CI pool record for fast-mesh is unmerged | infra | [#66](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/66) |
| [INFRA-04](#infra-04) | A CI credential drop-in is waiting on a token | infra | [#67](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/67) |
| [INFRA-06](#infra-06) | Public publishing and contract versioning decisions pending | infra | [#69](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/69) |
| [INFRA-07](#infra-07) | Older branches on origin are not reviewed | infra | [#70](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/70) |
| [INFRA-08](#infra-08) | Real-data qualification does not run in CI | infra | [#71](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/71) |
| [INFRA-09](#infra-09) | Linux is built and smoke-tested only in CI; qualification is Windows-only | infra | [#72](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/72) |
| [INFRA-10](#infra-10) | Benchmarks exist only from a shared, loaded host; fast-mesh is single-threaded | performance | [#73](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/73) |
| [INFRA-11](#infra-11) | Stale statements in the docs | infra | [#74](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/74) |
| [DEP-01](#dep-01) | gpt-cmdr/ras-commander#809: Add opt-in bounded seed repair for constrained meshes | infra | [#75](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/75) |
| [DEP-02](#dep-02) | gpt-cmdr/ras-commander#879: fix(geom): accept native 1-ULP center rounding in preprocess binding check | infra | [#76](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/76) |
| [DEP-03](#dep-03) | gpt-cmdr/ras-commander#880: GeomStorage: read and write the HEC-RAS 7.x '2D Locked' key | infra | [#77](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/77) |
| [DEP-04](#dep-04) | gpt-cmdr/ras-commander#881: fix(geom): accept native empty Faces Perimeter Values in preprocess contract | infra | [#78](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/78) |
| [DEP-05](#dep-05) | gpt-cmdr/ras-commander#882: GeomMesh: audit only the selected area's breaklines; opt-in boundary SA/2D connections | infra | [#79](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/79) |
| [DEP-06](#dep-06) | gpt-cmdr/ras-commander#883: GeomMesh: author multi-part breaklines and refinement regions | infra | [#80](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/80) |
| [DEP-07](#dep-07) | gpt-cmdr/ras-commander#884: fix(geom): treat land-cover calibration table as HEC-owned preprocessor output | infra | [#81](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/81) |
| [DEP-08](#dep-08) | gpt-cmdr/ras-commander#885: fix(paths): keep mapped drive letters on project and run paths | infra | [#82](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/82) |
| [DEP-09](#dep-09) | gpt-cmdr/ras-commander#886: fix(GeomMesh): replace HDF seed tables on regeneration and keep native area names | infra | [#83](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/83) |
| [DEP-10](#dep-10) | gpt-cmdr/ras-commander#887: feat(GeomLateral): add delete_lateral_structure for 1D lateral structure nodes | infra | [#84](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/84) |
| [DEP-11](#dep-11) | gpt-cmdr/ras-commander#888: feat(GeomStorage): opt-in keyhole perimeter authoring (draft: HEC-RAS 7.0.1 does not mesh it) | infra | [#85](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/85) |
| [DEP-12](#dep-12) | gpt-cmdr/ras-commander#889: fix(geom): hold a native handle so preprocessing child exit codes are not lost | infra | [#86](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/86) |
| [DEP-13](#dep-13) | gpt-cmdr/ras-commander#890: fix(GeomMesh): do not treat 1D storage areas with leftover points as 2D areas | infra | [#87](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/87) |
| [DEP-14](#dep-14) | gpt-cmdr/ras-commander#891: fix(geom): treat a Projection attribute HEC-RAS removes as HEC-owned output | infra | [#88](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/88) |
| [DEP-15](#dep-15) | gpt-cmdr/ras-commander#892: feat(GeomMesh): opt-in warn-only pre-mesh containment policy (stacked on #882) | infra | [#89](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/89) |
| [DEP-16](#dep-16) | gpt-cmdr/ras-commander#893: fix(geom): accept a 1-point breakline that HEC-RAS stores verbatim | infra | [#90](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/90) |
| [DEP-17](#dep-17) | RAS Commander findings from the fast-mesh work are not reported upstream | infra | [#91](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/91) |
| [DEP-18](#dep-18) | RAS Commander has no fast-mesh API (GeomFastMesh, ras-commander[mesh]) | infra | [#92](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/92) |

## legacy_701 (HEC-RAS 7.0.1 mesher)

### L701-01

**LBSG_503: one extra line point from Breakline 197 (13 / 15 tables)**

Area: legacy_701 (HEC-RAS 7.0.1 mesher) · Severity: **parity** · Issue: [#21](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/21)

- **Description.** From HEC-RAS's stored seeds, San Gabriel LBSG_503 g04 (122,457 cells) is the only HEC-RAS 7.0.1 corpus area that is not byte-identical. Every cell, facepoint and cell centre is exact. One interior face gets one line point, the middle vertex of `Breakline 197`, that HEC-RAS does not write. That shifts `Faces Perimeter Info` and `Faces Perimeter Values`.
- **Evidence.** 13 / 15 datasets on both the fixture path (schema-v5 fixture, `legacy-compare --seeds stored`) and the production path (`mesh --seeds stored`); `Faces Perimeter Values` has 12,454 rows against HEC's 12,453. The face lies between a facepoint moved onto `Breakline 197` segment 1 with a collapse and a facepoint snapped to the vertex where `Breakline 197`, `198` and `205` meet (three crossings, two of them tied).
- **Ruled out.** Invalid cells (both pass HEC's tolerant `ValidateCell` in either orientation); an earlier face of either cell holding points (the only other one has a higher HEC index); facepoint visiting order (equal to HEC's slot order on the whole area); the collapse survivor's slot; the three-way tie (both tied crossings give the same first label).
- **Suspected cause.** HEC's crossing-list order, most likely a thread-order artefact of the parallel The self-intersection search (see L701-03), or the face lists after the magnetizer's collapse.
- **Next step.** Cut a small synthetic geometry around the `Breakline 197/198/205` junction, compile it with HEC-RAS 7.0.1 through `GeomPreprocessor.run_geometry_preprocessor` several times, and check whether HEC-RAS's own output is stable. If it varies, document the face as run-dependent; if not, trace the crossing-list order.
- **Detail.** [line-crossings: Open residual](line-crossings.md#open-residual-lbsg_503); [corpus-results: stored seeds through mesh](corpus-results.md#stored-seeds-through-mesh-production-path).

### L701-02

**x87 register model is inferred from decisions, not from machine code**

Area: legacy_701 (HEC-RAS 7.0.1 mesher) · Severity: **parity** · Issue: [#22](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/22)

- **Description.** `Ras.exe` 7.0.1 is 32-bit and meshes areas of up to 5,500 cells in process at x87 extended precision. Which locals the .NET JIT keeps in 80-bit registers decides some in-circle tests and the TIN frame offset. fast-mesh's storage model (store the first squared length, keep two later intermediates extended, rounded square; keep the frame scale product extended) was chosen because it reproduces observed decisions.
- **Evidence.** Weise_2D (SI, 0–16 m) is 15 / 15 only with this model: 64 of 1,024 in-circle storage models match all 38,854 decisions; three of the four frame variants that keep `num` extended match all 2,702 centres. All 36 reference areas are byte-identical under it.
- **Ruled out.** A one-method 32-bit harness (it differs in 717 decisions); storing the frame scale product.
- **Suspected cause.** The register allocation belongs to the JIT and the HEC-RAS build. Another HEC-RAS build or .NET Framework JIT could allocate differently, and inputs outside the corpus could exercise locals the corpus does not.
- **Next step.** Widen the decision corpus (more areas below 5,500 cells) to test the model, and record the .NET Framework build it holds for. Re-check on any new HEC-RAS 7.0.x build.
- **Detail.** [legacy-mesher: x87 in-circle storage (v5)](legacy-mesher.md#x87-in-circle-storage-v5-srclegacymesh_tinrs-srclegacytin_geometryrs); [legacy-mesher: TIN frame under x87](legacy-mesher.md#tin-frame-under-x87-v5-srclegacymesh_tinrs); [legacy-mesher: Residuals (v5)](legacy-mesher.md#residuals-v5).

### L701-03

**Breakline self-crossings are thread-dependent in 32-bit Ras.exe (flagged, not modelled)**

Area: legacy_701 (HEC-RAS 7.0.1 mesher) · Severity: **limit** · Issue: [#23](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/23)

- **Description.** The self-intersection search evaluates its spatial bins in a `Parallel.ForEach` and concatenates per-thread lists. In 32-bit `Ras.exe` (areas of up to 5,500 cells) thread-pool workers run at 53-bit precision while the main thread runs at 64-bit, so a crossing point is the x87 or the double value depending on which thread evaluated its bin, and the list order varies. No implementation can reproduce a run-dependent result.
- **Evidence.** Measured in a 32-bit .NET Framework process: the main thread's share of a 64-item loop varied run to run (16, 49, 56, 7; then 26, 16, 35, 37). `legacy-compare` computes each crossing both ways and reports those whose point differs ("depend on Ras.exe's thread scheduling"). No corpus or qualification area has one.
- **Ruled out.** –
- **Suspected cause.** HEC-RAS's own non-determinism.
- **Next step.** Keep the report. If a production area hits it, document that HEC-RAS's own mesh is run-dependent there and compare against several `Ras.exe` compiles. Consider surfacing the count in the `mesh` manifest.
- **Detail.** [legacy-mesher: Residuals (v4)](legacy-mesher.md#residuals-v4).

### L701-04

**More than 255 disconnected groups in the disconnected-cell check are not modelled**

Area: legacy_701 (HEC-RAS 7.0.1 mesher) · Severity: **limit** · Issue: [#24](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/24)

- **Description.** HEC's the disconnected-cell check numbers cell groups in a byte. fast-mesh stops at 255 groups; HEC's reported cell list beyond that is not modelled.
- **Evidence.** `src/legacy/mod.rs` ("HEC-RAS numbers groups in a byte, so it stops at 255"). No reference or corpus area has more than a few groups.
- **Ruled out.** –
- **Suspected cause.** Not investigated; HEC's byte overflow behaviour is unknown.
- **Next step.** Build a synthetic perimeter with more than 256 disjoint parts through RAS Mapper's in-memory preview and record RAS Mapper's mesher's verdict and cell list; implement it if it is deterministic.
- **Detail.** [legacy-mesher: Holes and multi-part perimeters (v5)](legacy-mesher.md#holes-and-multi-part-perimeters-v5).

### L701-05

**Projection-miss fallback facepoints are verified by verdict only**

Area: legacy_701 (HEC-RAS 7.0.1 mesher) · Severity: **parity** · Issue: [#25](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/25)

- **Description.** When the ray along the two centres' normal meets no perimeter segment, HEC takes the perimeter point nearest the midpoint (nearest point on the polyline). v5 implements the formulas under each host's arithmetic, but the resulting facepoint coordinates have never been compared with HEC output.
- **Evidence.** Fallback facepoints occur only in meshes HEC-RAS rejects. The three sweep draws that need the fallback give RAS Mapper's verdicts and cell lists; no coordinate table exists for them.
- **Ruled out.** –
- **Suspected cause.** HEC-RAS writes no mesh in these cases, so there is no table to compare.
- **Next step.** Read the facepoints from RAS Mapper's in-memory RAS Mapper's mesher state (RAS Commander's native preview) for the three draws and compare coordinates bit for bit.
- **Detail.** [legacy-mesher: Disconnected clipped cells (v5)](legacy-mesher.md#disconnected-clipped-cells-v5).

### L701-06

**Holes and multi-part perimeters are not qualified through Ras.exe**

Area: legacy_701 (HEC-RAS 7.0.1 mesher) · Severity: **limit** · Issue: [#26](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/26)

- **Description.** `legacy::generate_with_parts` meshes holes and multi-part perimeters as RAS Mapper 7.0.1 does in memory, but no HDF written by HEC-RAS confirms it. The `.g##` text holds one `Storage Area Surface Line` ring, so a two-part perimeter has no text form, and the `mesh` pipeline (the v1 clipped path) refuses several parts (`MultiPartPerimeter`).
- **Evidence.** A rectangle with a hole equals RAS Mapper's in-memory mesh bit for bit (`tests/legacy_parts.rs`); disjoint parts give HEC's `DisconnectedGraphs`. RAS Commander PR gpt-cmdr/ras-commander#888 (draft) adds keyhole-ring authoring, and its qualification found that `Ras.exe` 7.0.1 did not mesh a keyhole perimeter in any variant tried ("Error generating Mesh"), while in-process RAS Mapper's mesher gives `FacePerimeterConnectionError` next to a diagonal cut. No corpus area has a hole or a multi-part perimeter.
- **Ruled out.** Hand-written keyhole text (it would bypass RAS Commander, and #888 shows `Ras.exe` refuses the variants tried).
- **Suspected cause.** HEC-RAS 7.0.1 may mesh holes only from multi-part perimeters RAS Mapper holds in memory, not from text.
- **Next step.** Decide with the maintainer of #888 whether holes are reachable from `.g##` at all. If they are not, document holes as RAS Mapper-only and qualify against RAS Mapper-saved HDFs (`GeomMesh.generate`), not `Ras.exe` compiles.
- **Detail.** [legacy-mesher: Holes and multi-part perimeters (v5)](legacy-mesher.md#holes-and-multi-part-perimeters-v5); [legacy-mesher: Residuals (v5)](legacy-mesher.md#residuals-v5).

### L701-07

**RAS Commander's Douglas-Peucker perimeter simplification is not ported**

Area: legacy_701 (HEC-RAS 7.0.1 mesher) · Severity: **limit** · Issue: [#27](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/27)

- **Description.** `mesh --repair` stops with `complete: false` where RAS Commander's last-resort tier (`_localized_douglas_peucker`, `_douglas_peucker_polygon`; tags `DP:local`, `DP:global`) would simplify the perimeter near error zones at 0.1–0.5 × cell size. The result then goes through the validation gate.
- **Evidence.** `docs/mesh-repair.md` inventory row "Douglas-Peucker tier": not ported. No corpus area needed it.
- **Ruled out.** –
- **Suspected cause.** Deliberate at the time: the tier moves the authored perimeter by up to half a cell. The coordinator reports that a port is in progress in a separate task.
- **Next step.** Port the tier behind an explicit option, record the displacement and area change in the repair report, and qualify it against RAS Commander on a case that reaches the tier.
- **Detail.** [mesh-repair: Inventory](mesh-repair.md#inventory-of-ras-commander-repairs); [mesh-repair: Not covered](mesh-repair.md#not-covered).

### L701-08

**GEOS-based refinement-polygon repairs are not ported**

Area: legacy_701 (HEC-RAS 7.0.1 mesher) · Severity: **limit** · Issue: [#28](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/28)

- **Description.** fast-mesh reads refinement-region rings as stored. RAS Commander's `repair_refinement_polygon` / `clip_refinement_regions(invalid_regions="repair")` (GEOS `make_valid`, Delaunay hole partition) and `GeomMeshRepair.plan/apply_refinement_support` (a support lattice in sliver regions from `representative_point` and `buffer`) have no fast-mesh equivalent.
- **Evidence.** `docs/mesh-repair.md` inventory rows: not ported, "needs a GEOS-equivalent". Refinement regions appear only in synthetic Chippewa experiments in the corpus.
- **Ruled out.** –
- **Suspected cause.** They need GEOS-equivalent geometry operations. The coordinator reports a port in progress.
- **Next step.** Port with exact predicates (or a vetted geometry crate, reviewed per the dependency policy in roadmap.md), and qualify on an invalid refinement polygon RAS Commander repairs.
- **Detail.** [mesh-repair: Inventory](mesh-repair.md#inventory-of-ras-commander-repairs).

### L701-09

**Clipper sort order is host-dependent; pythonnet order is the only one reachable from the CLI**

Area: legacy_701 (HEC-RAS 7.0.1 mesher) · Severity: **parity** · Issue: [#29](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/29)

- **Description.** RAS Mapper's point clearing calls Clipper, whose scanline `List.Sort` depends on the host's target framework: RAS Mapper (.NET 4.7.2) gets the introspective sort, a pythonnet host (RAS Commander's `GeomMesh.generate`) the pre-4.5 depth-limited quicksort. Equal keys order differently, which can rotate a Clipper result and change the clearing TIN.
- **Evidence.** `clipper::NetSort` provides both and matches the shipped DLL in both modes (3,314 / 3,314 cases each). `seeds::Clearing` defaults to `NetSort::Legacy` (pythonnet). No CLI option selects the introspective order, and every seed-generation reference came from `GeomMesh.generate`, so seeds generated inside the RAS Mapper GUI have no reference.
- **Ruled out.** –
- **Suspected cause.** A .NET Framework compatibility switch, not HEC code.
- **Next step.** Add a seed-option/CLI switch for the RAS Mapper (introspective) order and qualify it against a mesh generated in the RAS Mapper GUI.
- **Detail.** [legacy-mesher: Point clearing](legacy-mesher.md#point-clearing-ras-mappers-construction).

### L701-10

**reference_conformance and the hdf_export reference test need older flat fixture formats**

Area: legacy_701 (HEC-RAS 7.0.1 mesher) · Severity: **infra** · Issue: [#30](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/30)

- **Description.** `tests/reference_conformance.rs` reads only the top level of `FAST_MESH_REFERENCE_DIR`, and `tests/hdf_export.rs` requires schema-v2 fixtures ("no schema-v2 fixtures"). The current corpus is schema v4/v5 in sub-folders (`legacy_reference.rs` searches sub-folders), so these two tests cannot run on it.
- **Evidence.** `tests/reference_conformance.rs` (`read_dir` of one directory); `tests/hdf_export.rs` line 286. hdf-writer.md reports these tests on the 5 schema-v2 fixtures and BaldEagle g06 LockHaven only.
- **Ruled out.** –
- **Suspected cause.** The tests predate fixture schemas v3–v5 and the sub-folder layout.
- **Next step.** Make both tests walk sub-folders and accept schemas v2–v5, then run them on the corpus fixtures.
- **Detail.** [hdf-writer: Round-trip results](hdf-writer.md#round-trip-results).

### L701-11

**mesh --repair costs about four full meshes (657 s at 1.5M cells); incremental meshing not attempted**

Area: legacy_701 (HEC-RAS 7.0.1 mesher) · Severity: **performance** · Issue: [#31](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/31)

- **Description.** Each repair round remeshes the whole area. On BLE Cummins2D 1 m the chain is RAS Mapper meshes for three rounds plus the final `Ras.exe` mesh from the written text, each with HEC's face replay.
- **Evidence.** benchmarks.md: `mesh --repair` from generated seeds 657 s (median of 3, 2.21 GB) against 82 s from stored seeds; 91 s for Cummins low detail; 582 s in a single run in corpus-results.md. The host was loaded (see INFRA-10).
- **Ruled out.** –
- **Suspected cause.** Whole-area remeshing per round; MaxFaces midpoints and seed removals are local changes.
- **Next step.** Profile one Cummins round; prototype local remeshing of the cells around added or removed seeds, with a full mesh only for the final output, and require byte-identical results on the corpus.
- **Detail.** [benchmarks: integrated build](benchmarks.md#integrated-build-legacy-701-integration-2026-11-22).

### L701-12

**The hexagon seed option is a fast-mesh extension, not HEC-RAS behaviour**

Area: legacy_701 (HEC-RAS 7.0.1 mesher) · Severity: **limit** · Issue: [#32](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/32)

- **Description.** `SeedOptions::hexagon` / `hexagon_regions` generate a hexagonal lattice. RAS Mapper 7.0.1 shows a "Generate as Hexagon" column, but it is not saved, resets to false on load and is read by nothing, so HEC-RAS 7.0.1 always generates the rectangular lattice.
- **Evidence.** legacy-mesher.md, Seed generation additions. No run can produce a HEC-RAS reference.
- **Ruled out.** –
- **Suspected cause.** By design of HEC-RAS 7.0.1.
- **Next step.** Keep it off by default and label it as an extension in `capabilities` and the manifest; revisit if a later HEC-RAS build implements it.
- **Detail.** [legacy-mesher: Seed generation additions](legacy-mesher.md#seed-generation-additions).

### L701-13

**RAS Commander's tolerance-ladder seed dedupe is not ported**

Area: legacy_701 (HEC-RAS 7.0.1 mesher) · Severity: **limit** · Issue: [#33](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/33)

- **Description.** fast-mesh removes exact repeats (`DuplicatePoints:dedupe(tol=0)`) and the near-duplicates HEC's TIN rejects (`bad-index-removal`). RAS Commander's `_dedupe_seed_points` ladder from `max(cell·1e-8, 1e-6)` to `max(cell·1e-4, 1e-2)`, used when `DuplicatePoints` has no bad indexes, is not ported.
- **Evidence.** mesh-repair.md inventory ("partly") and Not covered. sg_g is reproduced with the bad-index rule.
- **Ruled out.** –
- **Suspected cause.** Not needed by any corpus area so far.
- **Next step.** Find or build a case where RAS Mapper reports `DuplicatePoints` without bad indexes, then port the ladder (noting RAS Commander's bucketing quirks, mesh-repair finding 7).
- **Detail.** [mesh-repair: Not covered](mesh-repair.md#not-covered).

### L701-14

**Multi-cell seed removals and the CellAreaTotal / DisconnectedGraphs repair path are not compared with RAS Commander**

Area: legacy_701 (HEC-RAS 7.0.1 mesher) · Severity: **parity** · Issue: [#34](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/34)

- **Description.** Since v5 `FacePerimeterConnection` removes every named cell at once, as RAS Commander does; `CellAreaTotal` and `DisconnectedGraphs` have no RAS Commander seed rule and escalate the ratio. Only single-cell removals (Cummins 1 m) have been compared.
- **Evidence.** mesh-repair.md, Not covered: "Multi-cell cases have not been compared with RAS Commander".
- **Ruled out.** –
- **Suspected cause.** No reference case.
- **Next step.** Run RAS Commander's `generate` and `mesh --repair` on a slot-sweep draw with two or more bad cells and on a `CellAreaTotal` draw; compare decisions and final seeds.
- **Detail.** [mesh-repair: Identified-seed removal](mesh-repair.md#identified-seed-removal-pr-809-geommeshrepairplan_native_seed_removal).

### L701-15

**RAS Commander's pre-mesh containment gate is not ported**

Area: legacy_701 (HEC-RAS 7.0.1 mesher) · Severity: **limit** · Issue: [#35](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/35)

- **Description.** `GeomMesh.generate` refuses areas whose breaklines or SA/2D structures are not one cell inside the perimeter (`_audit_domain_containment_hdf`). fast-mesh has no such policy and meshes those areas.
- **Evidence.** The gate refuses every BaldEagle and San Gabriel corpus area; the reference decisions came from a gate-bypassed `generate` (`rc_generate_nogate.py`).
- **Ruled out.** –
- **Suspected cause.** It refuses rather than repairs; whether fast-mesh should refuse too is a policy decision.
- **Next step.** Decide the policy with RAS Commander (see DEP-04 and DEP-14) and, if adopted, add it as an opt-in check that reports, not refuses, by default.
- **Detail.** [mesh-repair: Findings in RAS Commander](mesh-repair.md#findings-in-ras-commander-not-reported-upstream).

### L701-16

**Without a source .g##.hdf, lateral-structure centrelines are not enforced**

Area: legacy_701 (HEC-RAS 7.0.1 mesher) · Severity: **parity** · Issue: [#36](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/36)

- **Description.** Without a readable source HDF (including the default build without `hdf5`), `mesh` enforces the text breaklines and the SA/2D connection centrelines from the text (`Connection Line=`). Lateral-structure centrelines are not enforced. HEC-RAS 7.x stores them only in the geometry HDF, and often derives them from the river stationing. A text-only `hec701-exact` run with a lateral structure ending in or touching the area reports `official_equivalent: false` with `text-only-structures-unrepresented` ([profiles.md](profiles.md)). Refinement regions are also HDF-only. They shape only generated seeds, and the warning of a text-only run says so for its seed source ([cold builds](profiles.md#cold-builds-without-a-source-geometry-hdf)).
- **Evidence.** SA/2D connections read from the text give 15 / 15 tables, against 13 / 15 and 1 / 15 before, on BLE TXB3 (one connection) and TXB2 (four connections). The reference is HEC-RAS 7.0.1's terrain-less compile.
- **Ruled out.** –
- **Suspected cause.** No lateral-weir centreline derivation from river stationing.
- **Next step.** Derive lateral-weir centrelines from the river stationing and compare them against the HDF rows on the corpus (Muncie, BaldEagle).
- **Detail.** [e2e-acceptance: Not done / open](e2e-acceptance.md#not-done--open).

### L701-17

**Breakline protection radius is parsed but not modelled**

Area: legacy_701 (HEC-RAS 7.0.1 mesher) · Severity: **limit** · Issue: [#37](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/37)

- **Description.** RAS Mapper builds protection zones only around inactive lines. Full regeneration, which `GeomMesh.generate` does, makes every line active, so the flag has no effect there; fast-mesh parses it and ignores it.
- **Evidence.** legacy-mesher.md, Seed generation, item 4.
- **Ruled out.** –
- **Suspected cause.** Partial regeneration (inactive lines) is not modelled.
- **Next step.** Model only if partial regeneration from the RAS Mapper GUI becomes a supported input.
- **Detail.** [legacy-mesher: Seed generation](legacy-mesher.md#seed-generation-srclegacyseeds701rs).

### L701-18

**Math.Pow emulation needs a Windows .NET runtime routine inside the midpoint band**

Area: legacy_701 (HEC-RAS 7.0.1 mesher) · Severity: **parity** · Issue: [#38](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/38)

- **Status.** Accepted limitation (2026-12-11). The difference is documented, and no change to the arithmetic is planned.
- **Description.** HEC-RAS takes squares and square roots with .NET Framework's `Math.Pow`, which is not correctly rounded. For about 0.7% of calls the value lies too close to a rounding midpoint to be derived from the correctly rounded one, so fast-mesh asks the installed runtime: `ucrtbase_clr0400.dll` in process (x64) or `netpow32.exe` (x86; installed next to the engine by the Windows wheel, or `FAST_MESH_NETPOW32`). Without it (native Linux and other platforms, `FAST_MESH_NETPOW=off`, a missing helper) the correctly rounded value is used, the call is counted as unresolved, and the `mesh` manifest reports `official_equivalent: false` with the reason.
- **Size of the difference.** Where the runtime and the correctly rounded value differ, they differ by exactly 1 ulp. For arguments with log-uniform magnitudes from 1e-4 to 1e8, that is 0.11% of calls for x86 and 0.19-0.20% for x64. Of the 234,703 distinct x86 arguments the 36 public fixtures produce, 300 differ (0.13%).
- **Mesh tables, Windows and Linux.** On Windows, stored-seed runs match all 15 HEC-RAS 7.0.1 mesh tables for 32 of the 34 corpus areas. The other two are below 15 / 15 for separate reasons ([L701-01](#l701-01), [L701-21](#l701-21)). On native Linux, only the 1,511,766-cell public BLE area has been checked; it matches all 15 tables from stored seeds.
- **How much one bit can change a mesh.** The x64 runtime routine itself gives two slightly different sets of answers, depending on whether the processor supports FMA3. They differ by 1 ulp on 1,449 of the 1,146,260 distinct x64 arguments the fixtures produce (0.13%). The 36 fixtures were meshed with each set of answers (two host models and two seed modes, so 144 runs per set). This shows how sensitive a mesh is to differences of this size:

  | Result with the non-FMA3 answers | Runs |
  |---|---|
  | Same comparison report as with the FMA3 answers | 141 |
  | Cummins2D low detail (191,810 cells), stored seeds: 4 facepoint coordinate rows differ in the last bit; 14 / 15 tables | 2 |
  | Chippewa_2D `v3b_region_props` (1,744 cells), stored seeds: 1,637 rows differ, including face and cell topology; 9 / 15 tables | 1 |

  The Chippewa case is the unfavourable one: last-bit differences gave a different mesh, not only different coordinates. With the FMA3 answers, all three of these runs match HEC-RAS in all 15 tables. This compares the two sets of runtime answers with each other. It does not compare native Linux with HEC-RAS.
- **Not measured.** Apart from that one area, native-Linux meshes have not been compared with HEC-RAS across the corpus, from stored or generated seeds ([INFRA-09](#infra-09)). The effect of these differences on computed water surfaces has not been measured, so nothing here shows that they are hydraulically negligible. No run was made on a processor without FMA3, and the manifest does not record whether the processor has it.
- **Evidence.** On Muncie g04, 2,541 of 329,250 x86 calls fall in the band and 56 differ. The smoke test checks a band geometry: 232 of 8,853 x86 calls are unresolved by the engine alone and 0 with the installed helper. On Muncie g04 generated seeds, 24 calls are unresolved without the helper and 0 with it.
- **What to do.** Use Windows, on a processor with FMA3, when the mesh must match HEC-RAS exactly. On native Linux, check `official_equivalent` and its reasons in the manifest, and review the mesh before you use it.
- **Detail.** [legacy-mesher: Math.Pow emulation](legacy-mesher.md#mathpow-emulation-legacynetpow).

### L701-19

**Reference coverage: generated seeds on most HEC examples and several features have no 7.0.1 reference**

Area: legacy_701 (HEC-RAS 7.0.1 mesher) · Severity: **parity** · Issue: [#39](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/39)

- **Description.** Generated-seed meshes are only checked against RAS Mapper 7.0.1 where RAS Commander's `GeomMesh.generate` ran. On the HEC-compiled corpus the stored seeds came from older RAS Mapper versions, edits or repair tiers, so generated seeds there are only checked for validity. Refinement regions are qualified only on synthetic Chippewa experiments, and RAS Mapper could not be timed or referenced above 2,705 cells because the containment gate refuses larger areas.
- **Evidence.** corpus-results.md baseline: 15 of 26 generated-seed meshes valid without repair; g06 193 is the only area whose shipped 6.x seeds are reproduced (plus 3 extra). The five shipped 6.x areas are 15 / 15 only with `--hec-host ras-mapper`; under the default `Ras.exe` host they are 2 to 15 / 15.
- **Ruled out.** –
- **Suspected cause.** RAS Commander's containment gate (DEP-04) and missing RAS Mapper 7.0.1 regenerations.
- **Next step.** Once DEP-04/DEP-14 land, regenerate the BaldEagle, Muncie and BLE areas with `GeomMesh.generate` and add them as generated-seed references; add a real-project refinement-region case.
- **Detail.** [corpus-results: per-area results](corpus-results.md#corpus-and-per-area-results-2026-11-21); [corpus-results: 6.x shipped areas](corpus-results.md#6x-shipped-areas).

### L701-20

**HEC-RAS 7.0.1 plan-run acceptance of legacy_701 meshes covers two areas**

Area: legacy_701 (HEC-RAS 7.0.1 mesher) · Severity: **parity** · Issue: [#40](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/40)

- **Description.** Byte-identical preprocessed geometry and plan results (|ΔWSE| = 0) are shown for locked `mesh --seeds stored` output on Muncie g04 (6 h) and BaldEagle g10 Upstream2D (12 h). Generated-seed and repaired meshes were preprocessed (mesh kept 16 / 16) but not run through a plan on v5.
- **Evidence.** legacy-mesher.md, HEC-RAS 7.0.1 runs (v4); mesh-repair.md, HEC-RAS 7.0.1 acceptance (preprocess only); e2e-acceptance.md windows of 6 h, 12 h and 0.1 h, with g06 194 and LockHaven dry in 12 h.
- **Ruled out.** –
- **Suspected cause.** Run time and the shared host.
- **Next step.** Run full-length plans on BaldEagle g01, a San Gabriel area with terrain and Cummins low detail with locked fast-mesh meshes, and compare plan results with HEC-RAS's own mesh.
- **Detail.** [legacy-mesher: HEC-RAS 7.0.1 runs (v4)](legacy-mesher.md#hec-ras-701-runs-v4); [mesh-repair: HEC-RAS 7.0.1 acceptance](mesh-repair.md#hec-ras-701-acceptance).

### L701-21

**Regional-watershed Lower Red: one facepoint on a parallel connection and line points at breakline junctions (11 / 15)**

Area: legacy_701 (HEC-RAS 7.0.1 mesher) · Severity: **parity** · Issue: [#129](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/129)

- **Description.** The regional-watershed area Lower Red (`Lower_Red.g05`, 1,047,615 cells, stored seeds, `hec701-exact`) is 11 / 15 against HEC-RAS 7.0.1. Every cell, face and facepoint index table and every cell centre is exact. (1) One facepoint (344306), and so the normals of its 4 faces: HEC's position is fast-mesh's projected onto the SA/2D connection centerline `ByBarbueT2_2.0RR` (to 1 ULP). That 2-point line runs parallel to breakline `ByBarbue_BL1.0(10)` 1.42e-5 ft away and starts 3e-5 ft from the facepoint; fast-mesh leaves the facepoint on the breakline (vertex 20 of its 47 faces). (2) `Faces Perimeter Values` at 9 facepoints where three or more breaklines meet.
- **Evidence.** Three HEC-RAS 7.0.1 compiles of the same text through RAS Commander differ from each other in `Faces Perimeter Info` and `Values` (435,895, 435,890 and 435,895 rows on different faces; the PR #111 compile had 435,894), and agree on the other 13 tables, the facepoint included. Of the 9 junction sites, 3 are run-dependent in HEC and fast-mesh matches one run at each; at 6 all three HEC runs agree and fast-mesh puts the line points on a neighbouring face or takes another breakline's vertices. fast-mesh writes 435,897 rows.
- **Ruled out.** The raw Voronoi position (all four circumcentres around facepoint 344306 are nearer the breakline, so nearest-segment magnetization gives fast-mesh's point); a crossing of the two lines (their intersection lies at t = 54.8 on the breakline).
- **Suspected cause.** (1) A projection onto structure centerlines after breakline snapping. (2) In part HEC-RAS's own run-dependent order at multi-line junctions, in 64-bit `Ras.exe` (unlike L701-03's 32-bit case).
- **Next step.** Qualify (1) on a synthetic project with a breakline and a parallel SA/2D connection 1e-5 ft apart, compiled by `Ras.exe` 7.0.1 through RAS Commander. For (2), compare the 6 stable sites with the LBSG_503 rule (L701-01); a byte-exact claim on Perimeter tables needs several HEC compiles as reference.
- **Detail.** [corpus-expanded: regional-watershed](corpus-expanded.md); [profiles: validation findings HEC-RAS 7.0.1 accepts](profiles.md#validation-findings-hec-ras-701-accepts).


### L701-22

**LBSG_501: HEC-RAS 7.0.1's perimeter tables change from run to run at a three-breakline junction**

Area: legacy_701 (HEC-RAS 7.0.1 mesher) · Severity: **parity** · Issue: [#130](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/130)

- **Description.** Compiles of the same San Gabriel LBSG_501 text (area `1207020501`, text SHA-256 `66633447…`) on the same HEC-RAS 7.0.1 install produce one of two results. The difference is one face line point at a junction where three breaklines end at the same vertex, which is facepoint 268792: Breakline 1181, Breakline 1193 and source row 2282. Of the two faces that leave that facepoint along the breaklines:
  - **Outcome A (the 2026-11-21 compile):** face 11283 carries Breakline 1181's last interior vertex, at (2959040.54, 10292798.96).
  - **Outcome B (the first 2026-11-25 compile):** face 11891 carries Breakline 1193's last interior vertex, at (2959056.35, 10292601.20).

  The remaining differences follow from that one move: 608 `Faces Perimeter Info` rows and 55 `Faces Perimeter Values` rows are offset by one row. Cells, faces, facepoints and every other table are identical, and the `Faces Perimeter Values` shape is the same (52,159 rows). fast-mesh is deterministic and gives outcome A, so it matches the 2026-11-21 compile 15 / 15 and the other 13 / 15. No fast-mesh change is needed. A result that depends on the run cannot be reproduced; the outcome to match has to be chosen.
- **Evidence.** All compiles below ran on copies of `LBSG_501\Input`, through RAS Commander only (`GeomPreprocessor.run_geometry_preprocessor`, plan 24, `native_worker_threads=1`, ras-commander 0.124.0). Each was compared table by table with the 2026-11-21 compile.
  - **Load is the only variable that predicts the outcome.**

    | Host state during the compile | Compiles | Wall time | Outcome |
    |---|---:|---|---|
    | 100% CPU from other work, terrain-less copy or full copy with `.c##`/`.x##` and support folders, two ras-commander environments | 4 | 87–123 s | A |
    | 8 busy-loop processes started for the run (100%) | 2 | 82–118 s | A |
    | Quiet gate passed, then load rose to a median of 84% | 1 | 59 s | A |
    | Quiet (median 39–47%) | 2 | 48–51 s | B |

  - **What both outcomes share.** The two B compiles are table-identical to each other. The 2026-11-21 compile (outcome A) took 155 s at 95–100% CPU. The 2026-11-25 compiles that gave B took about 44 s on a quieter host, as recorded in `corpus-expanded.md` on the expanded-corpus branch.
  - **The other junctions are stable.** LBSG_501 has 87 endpoints shared by three or more breaklines and 780 shared by two, and only this one junction changes between runs. LBSG_503's two compiles (23 such triple endpoints) agree in all 15 tables.
- **Ruled out.**
  - The text, the install (same `Ras.exe`) and the preprocessing worker setting (1 thread, and the inherited pool on 2026-11-25).
  - Terrain or projection files, support folders, and `.c##`/`.x##`/`.bco##` files: the same copy style gives either outcome depending on load.
  - Input path length: every copy used the same 60-character geometry path, yet both outcomes occurred.
  - The ras-commander environment and date: both environments, and both days, give outcome A under load.
- **Suspected cause.** HEC-RAS's own run-to-run nondeterminism. When several breaklines end at one facepoint, the face line point appears to go to whichever breakline is processed first, and that order follows thread scheduling. This is related to [L701-03](#l701-03), which records thread-dependent breakline self-crossings in 32-bit `Ras.exe`. LBSG_501 (217,472 cells) runs in 64-bit `Ras.exe`, so the dependence there is on ordering, not on x87 precision. This is inferred from the measured outcomes only; no HEC code was examined for it.
- **Next step.**
  - Use the 2026-11-21 compile (outcome A) as the LBSG_501 reference, and keep both outcomes on record.
  - For a production area with breaklines that end at a shared facepoint, compare against at least one quiet-host and one loaded compile.
  - Consider making `legacy-compare` report "face line points at a multi-breakline end facepoint" as run-dependent. That count would also flag the other 86 three-way junctions, which are stable, so the narrower condition has to be found first.
- **Detail.** This entry, which also holds the evidence. The table comparison used every dataset under `Geometry/2D Flow Areas/1207020501`, compared bit for bit.
## face_centric (RAS2025 mesher)

### FC-01

**raw_arc_bias_curve: 8 facepoints and 2 cells differ (exact tie at paver insertion 27)**

Area: face_centric (RAS2025 mesher) · Severity: **parity** · Issue: [#41](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/41)

- **Description.** `raw_arc_bias_curve` is at 98.6% facepoints exact, with 1,070 cells against RAS2025's 1,072. At insertion 27 two boundary triangles either side of y = 800 on the right arc have the same constrained circumradius to the last bit (103.07764064044152). fast-mesh pops the one on face y 750–800; RAS2025 pops the one on face y 800–850, and the fronts differ from there.
- **Evidence.** With `FAST_MESH_PAVER_TRACE` the first 27 insertions match bit for bit. Processing the two triangles in the other order in the initial labelling gives 100% and 1,072 cells. RAS2025 variants isolate it to the biased count arc together with the curved breakline. Traces: a local evidence folder.
- **Ruled out.** Point placement, target radius and clamps, size query and barycentric weights, telescoping and fill, the .NET 4-ary heap rules, candidate selection, the acceptance cascade, post-insertion updates, created-triangle order, a normalizing TIN offset, the breakline-before-perimeter edge recovery, FMA and float/double conversions.
- **Suspected cause.** Where the two triangles' indexes (or their initial heap positions) come from in RAS2025's TIN construction; RAS2025's TIN numbering for this input is unknown.
- **Next step.** Read RAS2025's TIN construction for this input (triangle creation order around the breakline end node (800, 800)) and compare triangle indexes, not only geometry.
- **Detail.** [face-centric: Not implemented (v5)](face-centric.md#not-implemented-v5); [face-centric: Parity against RAS2025](face-centric.md#parity-against-ras2025).

### FC-02

**Cartesian raw_c_40x25_rot0 (94.4%) and raw_cb_40_rot15_unset (97.9%): mirror-pair optimizer path**

Area: face_centric (RAS2025 mesher) · Severity: **parity** · Issue: [#42](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/42)

- **Description.** On `raw_c_40x25_rot0` the top and bottom arcs lie on grid lines; their facepoints shift by 1.34–1.36 ft along the arc in the opposite direction from RAS2025 (RAS2025 moves the first interior node toward the arc's start corner; fast-mesh keeps it and moves the last). `raw_cb_40_rot15_unset` shows the same pattern as half-turn-symmetric pairs on the left and right arcs. Cell counts match.
- **Evidence.** face-centric.md v5 Cartesian table. The same geometry without a stretch rate is exact. fast-mesh's optimizer moves RAS2025's final positions by at most about 0.02 ft, so the losses are close and the paths differ.
- **Ruled out.** Walk numbering (reversing it breaks every other case); gap ring starts (seven outer and seven hole rotations); triangle diagonals; face targets; a floating-point tie (the loss has a clear minimum).
- **Suspected cause.** The perimeter-cleanup skew optimizer's search path (Gauss-Seidel sweep order or golden-section bracket) when the problem is symmetric.
- **Next step.** Trace RAS2025's optimizer iteration by iteration on `raw_c_40x25_rot0` (sweep order, bracket start, acceptance test) against ours.
- **Detail.** [face-centric: Parity against RAS2025](face-centric.md#parity-against-ras2025); [face-centric: Cartesian regions](face-centric.md#cartesian-regions).

### FC-03

**raw_cb_40_rot20_curve: five facepoints on the curved arc differ by up to 0.003 ft (99.4%)**

Area: face_centric (RAS2025 mesher) · Severity: **parity** · Issue: [#43](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/43)

- **Description.** The Cartesian boundary-band reference with a curved arc matches the cell count, but five facepoints on the curved arc differ by up to 0.003 ft.
- **Evidence.** face-centric.md v5 Cartesian table (99.4% exact, 100% within 10%).
- **Ruled out.** Not investigated separately.
- **Suspected cause.** Possibly the same optimizer path as FC-02, or the crossing trace along a curved raw polyline.
- **Next step.** Check whether the stretch-0 variant of this geometry is exact (as for FC-02); if so, trace the optimizer, otherwise the boundary re-placement.
- **Detail.** [face-centric: Parity against RAS2025](face-centric.md#parity-against-ras2025).

### FC-04

**Fix Conceptual Mesh is not compared with RAS2025 output**

Area: face_centric (RAS2025 mesher) · Severity: **parity** · Issue: [#44](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/44)

- **Description.** `options.fix_conceptual` reproduces RAS2025's import behaviour (split intersections, snap within 1e-4, drop short arcs, hanging arcs and isolated nodes), but the GUI command "Fix Conceptual Mesh" has no command-line form, so its options could not be read or run and no reference exists.
- **Evidence.** face-centric.md, Conceptual model; `stats.fix` reports every change.
- **Ruled out.** –
- **Suspected cause.** No headless entry point in RAS2025 0.1.0.5048.
- **Next step.** Produce references in the RAS2025 GUI for crossing, T-junction and overlap inputs (manual run with recorded provenance), or check a later RAS2025 build for a CLI form.
- **Detail.** [face-centric: Conceptual model](face-centric.md#conceptual-model).

### FC-05

**Three short, strongly curved channels fail on both quad paths; RAS2025 never run on them**

Area: face_centric (RAS2025 mesher) · Severity: **correctness** · Issue: [#45](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/45)

- **Description.** In the v5 stress run of 120 random single-region channels, 3 failed on both the RAS2025 path and the v4 fallback grid, with a folded or non-convex cell: channels only 1.5 to 2.3 widths long with a meander amplitude of 1.3 to 1.5 widths. 4 others fell back to the v4 grid and meshed.
- **Evidence.** face-centric.md, Quad (channel) regions, v5 stress run.
- **Ruled out.** –
- **Suspected cause.** Unknown; RAS2025 itself was not run on these inputs, so it is not known whether RAS2025 meshes them.
- **Next step.** Run the three inputs (and the four fallbacks) through RAS2025 `generate-mesh` with `build_reference.py`. If RAS2025 meshes them, find where our patch folds; if not, return a typed error that names the cause.
- **Detail.** [face-centric: Quad (channel) regions](face-centric.md#quad-channel-regions).

### FC-06

**Split parts pass no flow, and structures stay on the original area**

Area: face_centric (RAS2025 mesher) · Severity: **limit** · Issue: [#46](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/46)

- **Description.** A face_centric mesh with holes or disjoint parts is written as several 2D areas (`split_parts`). Faces along a cut are perimeter faces of both areas, so HEC-RAS passes no flow across them unless the areas are connected; lateral structures, connections and BC lines keep the original area name.
- **Evidence.** On Muncie a split leaving lateral weir RS 7300 on the second part stopped the plan ("the user specified intersection for weir stationing versus river station is not in numerical order"). In the hole and island acceptance runs the strip and island stayed dry. RAS2025's `exportmesh` writes only one boundary loop for such meshes.
- **Ruled out.** –
- **Suspected cause.** A HEC-RAS 2D flow area has one simple perimeter.
- **Next step.** Generate SA/2D connections across the cut faces (through RAS Commander `GeomLateral`) and re-point structures on added parts; until then keep the warnings.
- **Detail.** [face-centric: Holes and disjoint parts](face-centric.md#holes-and-disjoint-parts-as-separate-2d-areas-v5).

### FC-07

**RAS2025's own meshing time was never measured**

Area: face_centric (RAS2025 mesher) · Severity: **performance** · Issue: [#47](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/47)

- **Description.** face_centric timings exist (for example 15.6 s for 421,580 cells), but there is no RAS2025 `ras geometry generate-mesh` time to compare with.
- **Evidence.** benchmarks.md, face_centric: "RAS2025 itself was not timed".
- **Ruled out.** –
- **Suspected cause.** Run times were not recorded when the references were built.
- **Next step.** Time `generate-mesh` on the six v1 references and the spacing-divided synthetic inputs (median of 3, host load recorded), and add the column to benchmarks.md.
- **Detail.** [benchmarks: face_centric](benchmarks.md#face_centric).

### FC-08

**HEC-RAS 7.0.1 acceptance of face_centric meshes covers only a few cases**

Area: face_centric (RAS2025 mesher) · Severity: **parity** · Issue: [#48](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/48)

- **Description.** Locked face_centric meshes were preprocessed and kept (16 / 16) on: Muncie with one triangular region (plan run 6 h), two Cartesian blocks on Muncie (preprocess only), two quad channels on BaldEagle g09 (preprocess only) and a hole and an island on Muncie (plan run 6 h). There is no SI case and no full-length plan, and the quad case on Muncie stopped on its 1D lateral structure.
- **Evidence.** face-centric.md, HEC-RAS 7.0.1 usability, Cartesian regions and v5 quad acceptance.
- **Ruled out.** –
- **Suspected cause.** Each project needs feature edits (structures, BC lines) for a new boundary; RAS Commander lacks `delete_lateral_structure` (DEP-09).
- **Next step.** Add an SI project, a plan run for the quad and Cartesian meshes, and a mixed quad + triangular + Cartesian domain; use DEP-09 to clear Muncie's lateral structure.
- **Detail.** [face-centric: HEC-RAS 7.0.1 usability](face-centric.md#hec-ras-701-usability); [face-centric: v5 quad acceptance](face-centric.md#v5-quad-acceptance).

### FC-09

**The 0.5 ft translation case has no RAS2025 reference**

Area: face_centric (RAS2025 mesher) · Severity: **parity** · Issue: [#49](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/49)

- **Description.** RAS2025's floodplain paving next to a quad region depends on where the domain sits. Translations by (1000, 1000) and (2030226.375, 337835.795) ft are bit-exact; for (0.5, 0.25) ft RAS2025's `migrate exportmesh` wrote no mesh group in two attempts.
- **Evidence.** face-centric.md, Observed (v5, translated references): RAS2025's log reports 3,434 cells, the count v5 gives, but there is no fixture.
- **Ruled out.** –
- **Suspected cause.** Unknown `exportmesh` failure. The translation sensitivity itself is likely the paver queue's ordering of near-equal circumradii (not traced).
- **Next step.** Read the mesh directly from RAS2025's `.h5` (`/Geometry/2D Flow Areas/Mesh`) instead of `exportmesh`, and add it as a fixture.
- **Detail.** [face-centric: Quad (channel) regions](face-centric.md#quad-channel-regions).

### FC-10

**A face_centric run needs a hand-written conceptual-mesh JSON**

Area: face_centric (RAS2025 mesher) · Severity: **limit** · Issue: [#50](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/50)

- **Description.** `mesh --mode face_centric` requires `--conceptual <input.json>` in schema `face-centric-input/v0`. There is no path that builds it from the HEC-RAS geometry (perimeter, breaklines, refinement regions) or imports a RAS2025 conceptual mesh (`/Geometry/Mesh Topology`).
- **Evidence.** face-centric.md, CLI and input schema; every acceptance input was written by a script.
- **Ruled out.** –
- **Suspected cause.** Not implemented.
- **Next step.** Add a RAS2025 `.h5` topology importer, and a starter generator that turns the area perimeter and breaklines into nodes, arcs and one triangular region.
- **Detail.** [face-centric: CLI and input schema](face-centric.md#cli-and-input-schema); [face-centric: file format](face-centric.md#ras2025-conceptual-mesh-file-format-observed-build-0105048).

### FC-11

**Graded triangular regions next to Cartesian regions use lattice seeding, not the RAS2025 paver**

Area: face_centric (RAS2025 mesher) · Severity: **parity** · Issue: [#51](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/51)

- **Description.** The RAS2025 paver is used for triangular regions when every region is triangular or a hole, or when the region's arcs are discretized exactly or uniformly. Graded triangular regions next to Cartesian regions fall back to v3 lattice seeding.
- **Evidence.** face-centric.md, Not implemented (v5), first item; Triangular regions (v4).
- **Ruled out.** –
- **Suspected cause.** Not implemented.
- **Next step.** Extend the paver's eligibility to regions bounded by RAS2025-path Cartesian arcs and build a reference with a graded triangular neighbour.
- **Detail.** [face-centric: Triangular regions](face-centric.md#triangular-regions); [face-centric: Not implemented (v5)](face-centric.md#not-implemented-v5).

### FC-12

**Quad-region fallbacks and unreferenced quad configurations**

Area: face_centric (RAS2025 mesher) · Severity: **parity** · Issue: [#52](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/52)

- **Description.** Quad regions whose blank side arcs no size reaches, and those where the RAS2025 patch fails, use the v4 path (P1 bank march, Winslow grid). Quad regions with more than one arc per side, `size_tolerance` of 1 or more, and different primary and secondary sizes have no RAS2025 reference.
- **Evidence.** face-centric.md, Not implemented (v5); Size inference (quad side order follows our quad mesher; references use equal sizes). `ras_quad_patch_failures` counts fallbacks.
- **Ruled out.** –
- **Suspected cause.** Not referenced.
- **Next step.** Build `q_` references for multi-arc sides, `size_tolerance` 1 and unequal primary/secondary sizes.
- **Detail.** [face-centric: Not implemented (v5)](face-centric.md#not-implemented-v5); [face-centric: Size inference](face-centric.md#size-inference-blank-arcs-and-regions).

### FC-13

**Floating arcs and arc options off the RAS2025 paths; Cartesian floating arcs and breaklines unreferenced**

Area: face_centric (RAS2025 mesher) · Severity: **parity** · Issue: [#53](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/53)

- **Description.** On meshes the RAS2025 paver does not take, floating arcs and RAS2025's arc options keep their own discretization. Floating arcs in Cartesian regions and breaklines inside them are implemented from the specification but have no references.
- **Evidence.** face-centric.md, Not implemented (v5).
- **Ruled out.** –
- **Suspected cause.** Not implemented / not referenced.
- **Next step.** Add `cb_` references with a floating arc and an interior breakline.
- **Detail.** [face-centric: Not implemented (v5)](face-centric.md#not-implemented-v5).

### FC-14

**Curved-cell centres agree with RAS2025 to about 1e-12, not bit for bit**

Area: face_centric (RAS2025 mesher) · Severity: **parity** · Issue: [#54](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/54)

- **Description.** Cells with multipoint faces outside quad patches use RAS2025's three centre formulas, but fast-mesh's cell face order can start elsewhere than RAS2025's, so the sums round differently.
- **Evidence.** face-centric.md, Computational centers: rebuilding all 88,865 centres from RAS2025's stored geometry is bit-exact, so the formulas are right.
- **Ruled out.** The formulas themselves.
- **Suspected cause.** Cell face-order start.
- **Next step.** Adopt RAS2025's cell face-order start for curved cells (from its node and face order) and recheck the parity test.
- **Detail.** [face-centric: Computational centers](face-centric.md#computational-centers).

### FC-15

**Non-default recipes and Default() outside paved regions are approximations; schema defaults differ from RAS2025's**

Area: face_centric (RAS2025 mesher) · Severity: **parity** · Issue: [#55](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/55)

- **Description.** `Default()` is bit-exact on paved triangular and quad regions. Elsewhere it means `SwapEdges(), CentroidSmooth(3)`, and the other operations (`Smooth`, `SmoothAngles`, `MergeFaces`, `RemoveFaces`, `Split`) reproduce RAS2025's effects qualitatively, not its positions. The input schema defaults (`recipe: ""`, `arc_rules: "v4"`, `distance_straight_line: false`, `magnetism: 0`) are not RAS2025's defaults (`Default()`, straight-line distance on, magnetism 0.1).
- **Evidence.** face-centric.md, Post-processing recipes and CLI and input schema.
- **Ruled out.** –
- **Suspected cause.** Only `Default()` is reproduced from RAS2025 (v4/v5).
- **Next step.** Read and implement each recipe operation separately with `rec_` references; decide whether a `ras2025` preset should set RAS2025's defaults in one switch.
- **Detail.** [face-centric: Post-processing recipes](face-centric.md#post-processing-recipes); [face-centric: CLI and input schema](face-centric.md#cli-and-input-schema).

### FC-16

**All RAS2025 references come from one beta build (0.1.0.5048-dev)**

Area: face_centric (RAS2025 mesher) · Severity: **parity** · Issue: [#56](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/56)

- **Description.** The RAS2025 rules were checked against HEC-RAS 2025 beta 0.1.0.5048-dev (31 Aug 2026), except where this register says a behaviour is not checked or differs (for example FC-04, FC-05, FC-09 and FC-18). The roadmap's milestone 1 (freeze a specific RAS2025 build) still says the build is not selected, and HEC's documentation mixes statements from several builds.
- **Evidence.** face-centric.md, Sources; roadmap.md milestone 1.
- **Ruled out.** –
- **Suspected cause.** RAS2025 is pre-release.
- **Next step.** Record 0.1.0.5048-dev as the frozen reference in roadmap.md, and rerun `face_centric_parity` against each new RAS2025 release to detect behaviour changes.
- **Detail.** [face-centric: Sources](face-centric.md#sources); [roadmap](roadmap.md).

### FC-17

**face_centric text perimeter is rounded but the mesh's perimeter facepoints keep full precision**

Area: face_centric (RAS2025 mesher) · Severity: **parity** · Issue: [#57](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/57)

- **Description.** For face_centric, `mesh` rewrites `Storage Area Surface Line` rounded to the 16-character field (up to 5e-9 ft), while the perimeter facepoints in the HDF keep full precision.
- **Evidence.** e2e-acceptance.md, Not done / open ("Text-perimeter facepoints").
- **Ruled out.** –
- **Suspected cause.** Text field width.
- **Next step.** Round the perimeter facepoints to the text values before writing (as legacy_701 does for seeds), or document the difference as accepted after checking HEC-RAS's perimeter consistency checks.
- **Detail.** [e2e-acceptance: Not done / open](e2e-acceptance.md#not-done--open).

### FC-18

**RAS2025 derivation of self-crossing breaklines is not checked against RAS2025**

Area: face_centric (RAS2025 mesher) · Severity: **parity** · Issue: [#128](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/128)

- **Description.** The RAS2025 derivation turns each breakline part into one conceptual arc, so a breakline that crosses itself gives an arc that crosses itself. With #135 alone the derivation stopped there with `ArcSelfIntersection`. Since #127, Fix Conceptual Mesh splits such arcs at their crossings and the derivation meshes. Whether RAS2025 splits them the same way is not checked.
- **Evidence.** The imported-seed regional-watershed area (307k cells, 12 self-crossing breaklines) on the v0.1.0 tree: the derivation meshes 933,069 cells with 0 validation errors (53 `center_outside_cell` warnings). `derivation.fix` reports 14 crossings split in 3 passes, and `derivation.discretization_repair` refines the arcs still in a crossing pair. Before #127: `ArcSelfIntersection { arc: 2145 }`.
- **Ruled out.** –
- **Suspected cause.** Input data: HEC-RAS 7.0.1 enforces self-crossing breaklines (L701-03), RAS2025 arcs must be simple.
- **Next step.** Draw a self-crossing line in a RAS2025 project, compare RAS2025's split with the derivation's, and record the split under `derivation.approximations`.
- **Detail.** [corpus-expanded: regional-watershed](corpus-expanded.md).
## HDF export, `mesh` pipeline and acceptance tooling

### EXP-01

**Standalone HDF mode loses land-cover, soils and sediment associations**

Area: HDF export, `mesh` pipeline and acceptance tooling · Severity: **limit** · Issue: [#58](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/58)

- **Description.** A standalone geometry HDF has no `Geometry` attributes for land cover, soils or sediment bed material and no `Sediment Bed Material` group. HEC-RAS 7.0.1 re-associates only the terrain when it preprocesses. Every standalone write warns and names the classification layers of the project's `.rasmap`; replace mode is the default when a source HDF exists.
- **Evidence.** `w_standalone` (Weise) failed with "Invalid Sediment Bed Material Input"; Muncie, which has none of those associations, computed identically. Re-association through RAS Commander `RasMap` was not tried.
- **Ruled out.** –
- **Suspected cause.** The standalone writer writes only mesh-related groups.
- **Next step.** Re-associate the layers after a standalone write through RAS Commander `RasMap` and rerun Weise. For a 7.0.2 chain, `ras-preprocess build-hdf --land-cover <layer> --infiltration <layer>` associates them when it compiles the mesh. `mesh` cannot copy them from the `.rasmap`: that file does not say which geometry uses which layer, and `build-hdf` refuses a mesh file with other `Geometry` attributes.
- **Detail.** [e2e-acceptance: Findings](e2e-acceptance.md#findings); [e2e-acceptance: Not done / open](e2e-acceptance.md#not-done--open).

### EXP-02

**Re-exporting a stored mesh (--mesh hec) rotates interior facepoint fans**

Area: HDF export, `mesh` pipeline and acceptance tooling · Severity: **parity** · Issue: [#59](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/59)

- **Description.** `export --mesh hec` writes 14 of 16 datasets value-identical. `FacePoints Cell Index Values` and `FacePoints Face and Orientation Values` differ by a cyclic rotation of interior fans, because RAS Mapper starts each fan at the facepoint's first face in construction order, which a stored mesh does not record. `legacy_701` output carries HEC's fan starts; this affects only re-exports of a mesh read from an HDF.
- **Evidence.** hdf-writer.md, Round-trip results (Muncie g04, BaldEagle g10 Upstream2D).
- **Ruled out.** –
- **Suspected cause.** Construction order is not stored in the HDF.
- **Next step.** Preserve the source file's fan order when re-exporting (read and keep the stored fan start).
- **Detail.** [hdf-writer: Round-trip results](hdf-writer.md#round-trip-results); [hdf-writer: Open issues](hdf-writer.md#open-issues).

### EXP-03

**RAS Mapper's GUI mesh import path is not exercised**

Area: HDF export, `mesh` pipeline and acceptance tooling · Severity: **parity** · Issue: [#60](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/60)

- **Description.** Acceptance used the headless path (text `2D Locked=-1` plus HDF `Attributes.Locked`). RAS Mapper's `Import Mesh (DEBUG)`, which reads a geometry HDF, was never tried with fast-mesh output.
- **Evidence.** hdf-writer.md, Open issues.
- **Ruled out.** –
- **Suspected cause.** Not attempted.
- **Next step.** Import one legacy_701 and one face_centric HDF through RAS Mapper and compare the saved mesh tables.
- **Detail.** [hdf-writer: Open issues](hdf-writer.md#open-issues).

### EXP-04

**HEC-RAS rewrites fast-mesh's writer and Projection attributes on preprocess**

Area: HDF export, `mesh` pipeline and acceptance tooling · Severity: **limit** · Issue: [#61](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/61)

- **Description.** After HEC-RAS rewrites a locked geometry HDF it drops fast-mesh's root `ras-commander-fast-mesh Writer` attribute and re-derives `Projection`: it cleared the project WKT fast-mesh wrote on San Gabriel (no terrain), wrote its own on BaldEagle, and kept the source's on Cummins.
- **Evidence.** hdf-writer.md, Open issues; mesh-repair.md, Standalone projection.
- **Ruled out.** –
- **Suspected cause.** HEC-RAS owns these attributes on preprocess.
- **Next step.** Treat both as pre-preprocess metadata only; record provenance in the manifest (already done) and do not rely on the HDF attribute afterwards.
- **Detail.** [mesh-repair: Standalone projection](mesh-repair.md#standalone-projection).

### EXP-05

**Project-copy publish is not race-free on non-Windows hosts**

Area: HDF export, `mesh` pipeline and acceptance tooling · Severity: **correctness** · Issue: [#62](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/62)

- **Description.** The project copy is published with one directory rename. Windows refuses to rename onto an existing directory, but POSIX `rename` replaces an empty directory created after the preflight check.
- **Evidence.** e2e-acceptance.md, Not done / open. The Linux wheel ships the same `mesh` command.
- **Ruled out.** –
- **Suspected cause.** POSIX rename semantics.
- **Next step.** On POSIX use `renameat2(RENAME_NOREPLACE)` where available, or create the destination exclusively and move into it; add a test.
- **Detail.** [e2e-acceptance: Not done / open](e2e-acceptance.md#not-done--open).

## Infrastructure and release

### INFRA-01

**One Windows CI slot**

Area: Infrastructure and release · Severity: **infra** · Issue: [#64](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/64)

- **Description.** Every CI and wheel job runs on CLB self-hosted lanes; Windows jobs share one VM (4 CPU / 12 GiB, rolled back after each job). Runs queue behind each other, and with `cancel-in-progress` pushes cancel earlier runs.
- **Evidence.** `.github/workflows/ci.yml` header; on 2026-11-22 several runs of `legacy-701-repair-perf` and `face-centric-v5-cartesian` were cancelled, and main's CI run for `2bc4a6b` was still pending after its wheels run finished.
- **Runner images (2026-12-01, v0.1.0 merges).** Two Windows image problems failed jobs that passed on re-run on the dedicated VM:
  - One VM instance selected rustc 1.99.1, which has no clippy, after the job had installed stable with clippy, so `cargo clippy` failed.
  - A burst Windows image enforces Windows Application Control, which blocks newly built executables ("An Application Control policy has blocked this file", os error 4551): a test binary, and `netpow32.exe` copied to `%TEMP%` by `pinned_override_qualifies_but_tampered_adjacent_helper_does_not`. That test has no skip.
  Runner policy and labels are a maintainer decision.
- **Update (2026-12-27).** The maintainer moved this public repository's jobs to GitHub-hosted runners, so its runs no longer share the CLB Windows VM.
- **Ruled out.** –
- **Suspected cause.** CLB lane capacity.
- **Next step.** Add a second Windows lane to the fast-mesh pools (see INFRA-03), or split the `hdf5` matrix leg onto another lane.
- **Detail.** [integration: Packaging](integration.md#packaging-implemented-following-fast-map).

### INFRA-02

**Rust toolchain is not pinned in ci.yml**

Area: Infrastructure and release · Severity: **infra** · Issue: [#65](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/65)

- **Description.** `ci.yml` installs `stable`; `wheels.yml` pins Rust 1.100.0; local builds and every recorded qualification used 1.99.1. There is no `rust-toolchain.toml`. A new stable release broke the lint step (`clippy::needless_range_loop` on Rust 1.100, fixed in #19). `ci.yml` also keeps actions v4/v5 while `wheels.yml` uses v6/v7.
- **Evidence.** `.github/workflows/ci.yml` (Rust toolchain step), `.github/workflows/wheels.yml` (`RUST_TOOLCHAIN: "1.100.0"`), roadmap.md dependency review, #19 commit "fix(legacy): satisfy clippy needless_range_loop on Rust 1.100".
- **Ruled out.** –
- **Suspected cause.** No single toolchain source.
- **Next step.** Add `rust-toolchain.toml` (channel, components rustfmt and clippy), have both workflows read it, and update it in a reviewed PR; align action versions.
- **Detail.** [roadmap: dependency review](roadmap.md#initial-dependency-review).

### INFRA-03

**CI pool record for fast-mesh is unmerged**

Area: Infrastructure and release · Severity: **infra** · Issue: [#66](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/66)

- **Description.** A pending change in CLB's CI infrastructure repository records fast-mesh in the runner pools that serve fast-map. Until it merges, a rebuild of the CI pools from that record would drop fast-mesh.
- **Evidence.** Infrastructure change open since 2026-11-22.
- **Ruled out.** –
- **Suspected cause.** Awaiting review.
- **Next step.** Review and merge the infrastructure change.

### INFRA-04

**A CI credential drop-in is waiting on a token**

Area: Infrastructure and release · Severity: **infra** · Issue: [#67](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/67)

- **Description.** The coordinator reports that a credential drop-in for the CI lanes is waiting on a token. This repository holds no record of it.
- **Evidence.** Coordinator report (2026-11-22); no file in this repository or its task notes names it.
- **Ruled out.** –
- **Suspected cause.** Waiting on the token holder.
- **Next step.** Record what the drop-in enables and where it lives in the CI infrastructure repository, and close this once the token is installed.

### INFRA-06

**Public publishing and contract versioning decisions pending**

Area: Infrastructure and release · Severity: **infra** · Issue: [#69](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/69)

- **Implemented.** The internal release workflow (since `0.1.0-rc.1`) verifies the tag, runs CI and wheel builds, checks the wheel filenames, and creates a GitHub release with checksums. Since #142 every job, the release job included, runs on CLB self-hosted lanes. The wheel workflow sanitizes maturin's SBOM before the installed-wheel smoke test and artifact upload.
- **Evidence.** `.github/workflows/release.yml`, `.github/workflows/wheels.yml`, and `scripts/sanitize_wheel_sbom.py`.
- **Open.** Explicitly approve and implement a PyPI publishing switch, and define a versioning policy for the CLI, `fast-mesh-run-manifest/v1`, and `fast-mesh-capabilities/v1`.
- **Detail.** [integration: Packaging](integration.md#packaging-implemented-following-fast-map).

### INFRA-07

**Older branches on origin are not reviewed**

Area: Infrastructure and release · Severity: **infra** · Issue: [#70](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/70)

- **Description.** 15 branches remain: chore-pycache, e2e-mesh-command, face-centric-v0 to v4, hec7-hdf-writer, legacy-701-v1 to v4, legacy-701-voronoi, pipeline-hardening and ras701-reference-corpus. Each belongs to a merged PR (#1–#15). Their commits are mostly pre-squash history, but no one has checked that none holds work made after its merge.
- **Evidence.** `git rev-list --count origin/main..origin/<branch>` on 2026-11-22: 1 to 11 commits each; `git cherry` finds no unmatched patch on chore-pycache, legacy-701-voronoi and ras701-reference-corpus, and 2 to 9 on the others (squash merges change patch IDs).
- **Ruled out.** –
- **Suspected cause.** Branches were kept after squash merges.
- **Next step.** For each branch compare its tip with the PR's merged head (`gh pr view --json headRefOid`); delete branches whose tip equals it, and open an issue for any that differ.

### INFRA-08

**Real-data qualification does not run in CI**

Area: Infrastructure and release · Severity: **infra** · Issue: [#71](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/71)

- **Description.** Every corpus, reference, parity and acceptance test is env-gated (`FAST_MESH_REFERENCE_DIR`, `FAST_MESH_RAS2025_DIR`, `FAST_MESH_SEEDGEN_DIR`, `FAST_MESH_E2E_GEOMETRY`, ...) and skips in CI. Fixtures live on `H:`, `I:` and `%LOCALAPPDATA%` of one workstation; the Cummins 1 m fixture (1.2 GB) is no longer on disk.
- **Evidence.** e2e-acceptance.md, Tests; face-centric.md, Parity regression test; corpus-results.md (Cummins fixture note).
- **Ruled out.** –
- **Suspected cause.** Fixtures are large and kept outside the repository by policy.
- **Next step.** Put the fixture set on a CLB share mounted by a CI lane, and add a scheduled job that runs the byte-identity and parity tests there.
- **Detail.** [face-centric: Parity regression test](face-centric.md#parity-regression-test); [e2e-acceptance: Tests](e2e-acceptance.md#tests).

### INFRA-09

**Linux is built and smoke-tested only in CI; qualification is Windows-only**

Area: Infrastructure and release · Severity: **infra** · Issue: [#72](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/72)

- **Description.** The manylinux_2_28 wheel is built with `maturin --zig` and smoke-tested in CI. The expanded corpus has not been run on Linux; only its 1,511,766-cell public BLE area has been checked there (stored seeds, 15 / 15 tables). No acceptance run has been made on Linux, and the `Math.Pow` helper is Windows-only (L701-18).
- **Evidence.** integration.md, Open items before the API lands.
- **Ruled out.** –
- **Suspected cause.** HEC-RAS 7.0.1 acceptance needs Windows.
- **Next step.** Run the corpus byte-identity test on a Linux lane and record which areas depend on the `Math.Pow` band.
- **Detail.** [integration: Open items](integration.md#open-items-before-the-api-lands).

### INFRA-10

**Benchmarks exist only from a shared, loaded host; fast-mesh is single-threaded**

Area: Infrastructure and release · Severity: **performance** · Issue: [#73](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/73)

- **Description.** All timings ran on one workstation at 44–100% CPU before each run with other agents' `Ras.exe`, builds and Python drivers. There is no quiet-host figure, no like-for-like HEC-RAS mesh-only time, and no parallel speedup was attempted.
- **Evidence.** benchmarks.md, Host and load and What these numbers do not show.
- **Ruled out.** –
- **Suspected cause.** No idle CLB host was available without admin changes.
- **Next step.** Repeat the benchmark on an idle CLB lane; then profile and evaluate parallel TIN or validation stages.
- **Detail.** [benchmarks: What these numbers do not show](benchmarks.md#what-these-numbers-do-not-show).

### INFRA-11

**Stale statements in the docs**

Area: Infrastructure and release · Severity: **infra** · Issue: [#74](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/74)

- **Description.** Several docs still state gaps that later versions closed, or describe superseded behaviour.
- **Evidence.** README.md "Current capability" paragraph (describes the early scaffold) and the v3 counts in its first paragraph; roadmap.md milestones 1–2 ("no fixtures have been acquired yet"); hdf-writer.md Open issues ("No rule for HEC's own face numbering is implemented", closed by v4; "No SI-unit ... area has been accepted", contradicted by Weise in e2e-acceptance.md); e2e-acceptance.md Not done / open ("Standalone projection" and "Generated seeds near structures", both closed; "face_centric scope", superseded by v5); benchmarks.md face_centric ("Meshes with a hole cannot be written", superseded by `split_parts`); legacy-mesher.md Residuals (v3) (collapsed-cell and s1 face order, closed by v4 byte identity).
- **Ruled out.** –
- **Suspected cause.** Docs were appended per version rather than revised.
- **Next step.** Revise those sections to the current state and point their open items at this register.
- **Detail.** [hdf-writer: Open issues](hdf-writer.md#open-issues); [legacy-mesher: Residuals](legacy-mesher.md#residuals).

## RAS Commander dependencies

### DEP-01

**gpt-cmdr/ras-commander#809: Add opt-in bounded seed repair for constrained meshes**

Area: RAS Commander dependencies · Severity: **infra** · Issue: [#75](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/75)

- **Description.** Open RAS Commander PR gpt-cmdr/ras-commander#809. Defines the `native_seed_removal_budget` rule that RAS Commander's BLE runs used and that `mesh --repair` ports (identified-seed removal with a cumulative budget).
- **Evidence.** mesh-repair.md cites it as one of the two open PRs its inventory covers.
- **Ruled out.** –
- **Suspected cause.** Awaiting review and merge in RAS Commander.
- **Next step.** Review and merge gpt-cmdr/ras-commander#809 (or close it with a recorded decision), then rerun the affected fast-mesh qualification on a RAS Commander release that includes it.
- **Detail.** [detail](mesh-repair.md#identified-seed-removal-pr-809-geommeshrepairplan_native_seed_removal).

### DEP-02

**gpt-cmdr/ras-commander#879: fix(geom): accept native 1-ULP center rounding in preprocess binding check**

Area: RAS Commander dependencies · Severity: **infra** · Issue: [#76](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/76)

- **Description.** Open RAS Commander PR gpt-cmdr/ras-commander#879. RAS Commander's completion check compares cell centres with the authored computation points exactly, so HEC-RAS's 1-ulp TIN round trip is reported as a failure (`interior centers differ from authored computation points`).
- **Evidence.** Weise and both Cummins builds report false failures; Cummins 1 m differs by at most 1.9e-9.
- **Ruled out.** –
- **Suspected cause.** Awaiting review and merge in RAS Commander.
- **Next step.** Review and merge gpt-cmdr/ras-commander#879 (or close it with a recorded decision), then rerun the affected fast-mesh qualification on a RAS Commander release that includes it.
- **Detail.** [detail](mesh-repair.md#findings-in-ras-commander-not-reported-upstream).

### DEP-03

**gpt-cmdr/ras-commander#880: GeomStorage: read and write the HEC-RAS 7.x '2D Locked' key**

Area: RAS Commander dependencies · Severity: **infra** · Issue: [#77](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/77)

- **Description.** Open RAS Commander PR gpt-cmdr/ras-commander#880. Adds `locked=` to `GeomStorage.set_2d_flow_area_settings`. Acceptance runs used the PR snapshot (`d153c76`) for the text lock key; fast-mesh's `mesh` command writes the key itself.
- **Evidence.** hdf-writer.md and integration.md cite it.
- **Ruled out.** –
- **Suspected cause.** Awaiting review and merge in RAS Commander.
- **Next step.** Review and merge gpt-cmdr/ras-commander#880 (or close it with a recorded decision), then rerun the affected fast-mesh qualification on a RAS Commander release that includes it.
- **Detail.** [detail](hdf-writer.md#hec-ras-701-acceptance).

### DEP-04

**gpt-cmdr/ras-commander#881: fix(geom): accept native empty Faces Perimeter Values in preprocess contract**

Area: RAS Commander dependencies · Severity: **infra** · Issue: [#78](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/78)

- **Description.** Open RAS Commander PR gpt-cmdr/ras-commander#881. An empty `Faces Perimeter Values` in native output makes RAS Commander report `preprocess_success = False` for meshes HEC-RAS wrote correctly. (The coordinator listed #881 as an issue; it is an open PR.)
- **Evidence.** Seed-generation qualification runs sg_c to sg_j.
- **Ruled out.** –
- **Suspected cause.** Awaiting review and merge in RAS Commander.
- **Next step.** Review and merge gpt-cmdr/ras-commander#881 (or close it with a recorded decision), then rerun the affected fast-mesh qualification on a RAS Commander release that includes it.
- **Detail.** [detail](legacy-mesher.md#seed-generation-qualification-runs-2026-11-21).

### DEP-05

**gpt-cmdr/ras-commander#882: GeomMesh: audit only the selected area's breaklines; opt-in boundary SA/2D connections**

Area: RAS Commander dependencies · Severity: **infra** · Issue: [#79](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/79)

- **Description.** Open RAS Commander PR gpt-cmdr/ras-commander#882. `GeomMesh.generate`'s containment gate audits every breakline of the geometry and refuses SA/2D connections on the perimeter, so multi-area geometries and most HEC examples cannot be regenerated.
- **Evidence.** Refuses g10, g12, g06 LockHaven, all BaldEagle and San Gabriel corpus areas; run v3e used the PR branch.
- **Ruled out.** –
- **Suspected cause.** Awaiting review and merge in RAS Commander.
- **Next step.** Review and merge gpt-cmdr/ras-commander#882 (or close it with a recorded decision), then rerun the affected fast-mesh qualification on a RAS Commander release that includes it.
- **Detail.** [detail](corpus-results.md#ras-commander-findings-2026-11-21).

### DEP-06

**gpt-cmdr/ras-commander#883: GeomMesh: author multi-part breaklines and refinement regions**

Area: RAS Commander dependencies · Severity: **infra** · Issue: [#80](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/80)

- **Description.** Open RAS Commander PR gpt-cmdr/ras-commander#883. Adds `GeomMesh.set_breakline_parts` and multi-part `replace_refinement_regions`; the multi-part seed-generation qualification (sg_c to sg_j) depends on it.
- **Evidence.** legacy-mesher.md, Seed-generation qualification runs provenance.
- **Ruled out.** –
- **Suspected cause.** Awaiting review and merge in RAS Commander.
- **Next step.** Review and merge gpt-cmdr/ras-commander#883 (or close it with a recorded decision), then rerun the affected fast-mesh qualification on a RAS Commander release that includes it.
- **Detail.** [detail](legacy-mesher.md#ras-commander-findings).

### DEP-07

**gpt-cmdr/ras-commander#884: fix(geom): treat land-cover calibration table as HEC-owned preprocessor output**

Area: RAS Commander dependencies · Severity: **infra** · Issue: [#81](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/81)

- **Description.** Open RAS Commander PR gpt-cmdr/ras-commander#884. HEC-RAS 7.0.1 rewrites the land-cover calibration table on preprocess, and RAS Commander reports `GEOMETRY_INPUT_CHANGED` for it.
- **Evidence.** Both v5 quad acceptance runs on BaldEagle g09 and the control with only Sayers Dam removed read FAILED.
- **Ruled out.** –
- **Suspected cause.** Awaiting review and merge in RAS Commander.
- **Next step.** Review and merge gpt-cmdr/ras-commander#884 (or close it with a recorded decision), then rerun the affected fast-mesh qualification on a RAS Commander release that includes it.
- **Detail.** [detail](face-centric.md#v5-quad-acceptance).

### DEP-08

**gpt-cmdr/ras-commander#885: fix(paths): keep mapped drive letters on project and run paths**

Area: RAS Commander dependencies · Severity: **infra** · Issue: [#82](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/82)

- **Description.** Open RAS Commander PR gpt-cmdr/ras-commander#885. RAS Commander resolves mapped drives to UNC paths; HEC-RAS 7.0.1 then stops at a hidden "Error loading project data" dialog or starts interactively.
- **Evidence.** face_centric Cartesian runs from the NAS project path failed. The acceptance driver now keeps mapped drive letters (`Path.absolute()`).
- **Ruled out.** –
- **Suspected cause.** Awaiting review and merge in RAS Commander.
- **Next step.** Review and merge gpt-cmdr/ras-commander#885 (or close it with a recorded decision), then rerun the affected fast-mesh qualification on a RAS Commander release that includes it.
- **Detail.** [detail](face-centric.md#cartesian-regions).

### DEP-09

**gpt-cmdr/ras-commander#886: fix(GeomMesh): replace HDF seed tables on regeneration and keep native area names**

Area: RAS Commander dependencies · Severity: **infra** · Issue: [#83](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/83)

- **Description.** Open RAS Commander PR gpt-cmdr/ras-commander#886. `GeomMesh.generate` leaves stale `Cell Points` in the geometry HDF when the seed count changes, so fixtures had to take `Cells Center Coordinate` as seeds.
- **Evidence.** Chippewa 354 → 33 and Weise 2,702 → 1,348 (`*.centers.json` fixtures); sg_e's `Cell Points` held the placeholder lattice.
- **Ruled out.** –
- **Suspected cause.** Awaiting review and merge in RAS Commander.
- **Next step.** Review and merge gpt-cmdr/ras-commander#886 (or close it with a recorded decision), then rerun the affected fast-mesh qualification on a RAS Commander release that includes it.
- **Detail.** [detail](corpus-results.md#ras-commander-findings-2026-11-21).

### DEP-10

**gpt-cmdr/ras-commander#887: feat(GeomLateral): add delete_lateral_structure for 1D lateral structure nodes**

Area: RAS Commander dependencies · Severity: **infra** · Issue: [#84](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/84)

- **Description.** Open RAS Commander PR gpt-cmdr/ras-commander#887. RAS Commander has no API to remove a lateral structure, so face_centric acceptance on Muncie stopped on its 1D lateral weir that follows the old perimeter.
- **Evidence.** face-centric.md, v5 quad acceptance (Muncie not used further).
- **Ruled out.** –
- **Suspected cause.** Awaiting review and merge in RAS Commander.
- **Next step.** Review and merge gpt-cmdr/ras-commander#887 (or close it with a recorded decision), then rerun the affected fast-mesh qualification on a RAS Commander release that includes it.
- **Detail.** [detail](face-centric.md#v5-quad-acceptance).

### DEP-11

**gpt-cmdr/ras-commander#888: feat(GeomStorage): opt-in keyhole perimeter authoring (draft: HEC-RAS 7.0.1 does not mesh it)**

Area: RAS Commander dependencies · Severity: **infra** · Issue: [#85](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/85)

- **Description.** Open RAS Commander PR gpt-cmdr/ras-commander#888. Keyhole-ring authoring is the only API route to put a hole in front of `Ras.exe`. The draft's qualification found that `Ras.exe` 7.0.1 did not mesh a keyhole perimeter in any variant tried.
- **Evidence.** Blocks L701-06.
- **Ruled out.** –
- **Suspected cause.** Awaiting review and merge in RAS Commander.
- **Next step.** Review and merge gpt-cmdr/ras-commander#888 (or close it with a recorded decision), then rerun the affected fast-mesh qualification on a RAS Commander release that includes it.
- **Detail.** [detail](legacy-mesher.md#holes-and-multi-part-perimeters-v5).

### DEP-12

**gpt-cmdr/ras-commander#889: fix(geom): hold a native handle so preprocessing child exit codes are not lost**

Area: RAS Commander dependencies · Severity: **infra** · Issue: [#86](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/86)

- **Description.** Open RAS Commander PR gpt-cmdr/ras-commander#889. `run_geometry_preprocessor` reports `GEOMETRY_PROCESS_COMPLETION_UNVERIFIED: preprocessing child <pid> exit status None` although HEC-RAS wrote the geometry.
- **Evidence.** BaldEagle g02 and g13 repair acceptance; one of three g01 corpus repeats.
- **Ruled out.** –
- **Suspected cause.** Awaiting review and merge in RAS Commander.
- **Next step.** Review and merge gpt-cmdr/ras-commander#889 (or close it with a recorded decision), then rerun the affected fast-mesh qualification on a RAS Commander release that includes it.
- **Detail.** [detail](mesh-repair.md#findings-in-ras-commander-not-reported-upstream).

### DEP-13

**gpt-cmdr/ras-commander#890: fix(GeomMesh): do not treat 1D storage areas with leftover points as 2D areas**

Area: RAS Commander dependencies · Severity: **infra** · Issue: [#87](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/87)

- **Description.** Open RAS Commander PR gpt-cmdr/ras-commander#890. RAS Commander reads a 1D storage area that still carries point-generation data and computation points as a 2D area, so `GeomMesh.audit_domain_containment` (and `GeomMesh.generate`) stops with "Compiled geometry HDF is stale" and positional `mesh_index` lookups shift.
- **Evidence.** BaldEagleCrkMulti2D g13 (`Reservoir Pool`, `Storage Area Is2D=0`), a fast-mesh corpus geometry whose RAS Mapper regeneration this blocks.
- **Ruled out.** –
- **Suspected cause.** Awaiting review and merge in RAS Commander.
- **Next step.** Review and merge gpt-cmdr/ras-commander#890 (or close it with a recorded decision), then rerun the affected fast-mesh qualification on a RAS Commander release that includes it.

### DEP-14

**gpt-cmdr/ras-commander#891: fix(geom): treat a Projection attribute HEC-RAS removes as HEC-owned output**

Area: RAS Commander dependencies · Severity: **infra** · Issue: [#88](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/88)

- **Description.** Open RAS Commander PR gpt-cmdr/ras-commander#891. HEC-RAS clears the root `Projection` on preprocess (San Gabriel, no terrain), and RAS Commander reports `GEOMETRY_INPUT_CHANGED: /@Projection`.
- **Evidence.** mesh-repair.md, Standalone projection and findings.
- **Ruled out.** –
- **Suspected cause.** Awaiting review and merge in RAS Commander.
- **Next step.** Review and merge gpt-cmdr/ras-commander#891 (or close it with a recorded decision), then rerun the affected fast-mesh qualification on a RAS Commander release that includes it.
- **Detail.** [detail](mesh-repair.md#standalone-projection).

### DEP-15

**gpt-cmdr/ras-commander#892: feat(GeomMesh): opt-in warn-only pre-mesh containment policy (stacked on #882)**

Area: RAS Commander dependencies · Severity: **infra** · Issue: [#89](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/89)

- **Description.** Open RAS Commander PR gpt-cmdr/ras-commander#892. Lets `GeomMesh.generate` report rather than refuse containment violations, which the gate-bypassed reference runs (`rc_generate_nogate.py`) emulate today.
- **Evidence.** mesh-repair.md, Gate bypass; see L701-15.
- **Ruled out.** –
- **Suspected cause.** Awaiting review and merge in RAS Commander.
- **Next step.** Review and merge gpt-cmdr/ras-commander#892 (or close it with a recorded decision), then rerun the affected fast-mesh qualification on a RAS Commander release that includes it.
- **Detail.** [detail](mesh-repair.md#findings-in-ras-commander-not-reported-upstream).

### DEP-16

**gpt-cmdr/ras-commander#893: fix(geom): accept a 1-point breakline that HEC-RAS stores verbatim**

Area: RAS Commander dependencies · Severity: **infra** · Issue: [#90](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/90)

- **Description.** Open RAS Commander PR gpt-cmdr/ras-commander#893. One-point breaklines are valid HEC-RAS input that `Ras.exe` passes to the mesher (line-crossings rule 1), but RAS Commander refuses them.
- **Evidence.** LBSG_503 `Breakline 48`; the San Gabriel geometries hold 4 to 11 one-point breaklines.
- **Ruled out.** –
- **Suspected cause.** Awaiting review and merge in RAS Commander.
- **Next step.** Review and merge gpt-cmdr/ras-commander#893 (or close it with a recorded decision), then rerun the affected fast-mesh qualification on a RAS Commander release that includes it.
- **Detail.** [detail](line-crossings.md#3-crossing-labels-come-from-a-binary-search).

### DEP-17

**RAS Commander findings from the fast-mesh work are not reported upstream**

Area: RAS Commander dependencies · Severity: **infra** · Issue: [#91](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/91)

- **Description.** The fast-mesh runs recorded RAS Commander defects that have no PR or issue: `_autofix_max_faces` swallows per-face exceptions; the bootstrap repair is not fail-closed; `plan_native_seed_removal` silently drops out-of-range indexes; `_dedupe_seed_points` buckets by rounding; the `PointsOutsidePerimeter` fallback keeps seeds on the perimeter; robustness screening adds midpoints to production seeds; perimeter-repair evidence is measured on the wrong ring; `fix_bc_conflicts` reads only the legacy BC layout; absolute, unit-dependent tolerances; the RAS Mapper GDAL junction cannot be made on non-NTFS volumes; repeated `GeomMesh.generate` calls in one process keep their run folder open.
- **Evidence.** mesh-repair.md findings 3–12 (4–12 from reading code at `e0b1e78`, not reproduced); corpus-results.md, RAS Commander findings. Both say reporting upstream needs the maintainer's decision.
- **Ruled out.** –
- **Suspected cause.** Maintainer decision pending.
- **Next step.** Decide which to report; file them through the ras-commander-contributing workflow, with no private project data.
- **Detail.** [mesh-repair: Findings](mesh-repair.md#findings-in-ras-commander-not-reported-upstream); [corpus-results: RAS Commander findings](corpus-results.md#ras-commander-findings-2026-11-21).

### DEP-18

**RAS Commander has no fast-mesh API (GeomFastMesh, ras-commander[mesh])**

Area: RAS Commander dependencies · Severity: **infra** · Issue: [#92](https://github.com/gpt-cmdr/ras-commander-fast-mesh/issues/92)

- **Description.** The engine side of the integration exists (wheel, `capabilities`, `--json-errors`, manifest). The RAS Commander side (`GeomFastMesh.get_engine_info`, `mesh_project`, `dry_run`, a private engine hook, the `ras-commander[mesh]` extra and a `schemas.py` declaration for `result.areas`) is a proposal only.
- **Evidence.** integration.md, Proposal: the RAS Commander side.
- **Ruled out.** –
- **Suspected cause.** Not started; depends on a first published fast-mesh release (INFRA-06).
- **Next step.** Open a RAS Commander PR from the proposal once a fast-mesh release exists.
- **Detail.** [integration: Proposal](integration.md#proposal-the-ras-commander-side).
