# Initial architecture proposal

Research proposal dated 2026-11-20; interfaces remain provisional.

## Existing engine lessons

Reviewed local siblings ras-commander-fast-map (0.11.0) and ras-commander-fast-hdf (0.2.3). Fast-map is a pure Rust library and CLI; maturin packages its executable with bindings=bin. Fast-hdf separates its pure Rust library from optional PyO3 features. Start with the library and CLI; evaluate Python bindings after the mesh contract stabilizes.

Relevant source evidence: sibling fast-map Cargo.toml, pyproject.toml, docs/performance-qualification.md and .github/workflows/build.yml; sibling fast-hdf Cargo.toml and docs/architecture.md. These are local source observations, not verified latest release claims.

## Proposed pipeline

Validated domain/constraints -> selected mode -> shared topology -> quality validation -> HEC-RAS 7.x mesh export.

The shared representation needs vertices, oriented polyline faces, left/right cell incidence, ordered cell rings, computational centers distinct from centroids, region/constraint provenance, explicit CRS and units, and stable method/build identities. Both algorithms must supply complete connectivity. Never regenerate a face-centric mesh from seeds during export.

Use explicit projected coordinates in US survey feet for CLB workflows. Inspect source BLE model CRS/datum before choosing a projection; no model has been selected yet. Convert metric and international-foot inputs explicitly, including elevations and flow where present. Never relabel units. Keep internal algorithms translation-tolerant with scale-aware predicates.

Use checked allocation sizes, typed errors, deterministic ordering and tie-breaking, input validation, configurable memory/CPU budgets and staged atomic output. Separate terrain-dependent hydraulic properties and solver preprocessing from planar mesh generation. HDF schema and ownership remain unresolved; fast-hdf's read support does not establish writer capability.

## Qualification

Validate area coverage, overlap/gaps, positive area, manifold topology, face crossings, ring orientation, adjacency symmetry, constraint preservation, side limits and determinism. Compare geometry tolerances, topology, quality and solver usability separately from byte identity. Retain real public reference meshes and hash manifests externally. Optional HEC validation is separate from the runtime and must use RAS Commander APIs. No HEC execution has occurred.
