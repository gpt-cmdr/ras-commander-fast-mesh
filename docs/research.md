# Mesher research, 2026-11-20

## Scope and evidence

Two standalone generation modes, both producing HEC-RAS 7.x meshes. No RAS2025 project output and no HEC-RAS runtime dependency. Published descriptions establish behavior and a possible architecture, but do not establish exact reproduction of undocumented algorithms.

## Legacy mode

HEC's 7.0 computational mesh manual describes mixed polygon cells with up to eight sides, computational centers distinct from centroids, and faces with intermediate points. It recognizes meshes from other software. Mesh generation is separate from terrain-dependent hydraulic preprocessing.

The older 6.5 manual describes Delaunay triangulation followed by Voronoi construction. This is evidence for legacy algorithm lineage, not proof of all 7.0.1 internals. Mapper describes base points, refinement/perimeter constraints, breakline point insertion and buffering, then triangulation and mesh construction. Reproduce controls incrementally; establish undocumented precedence and tolerances through reference fixtures.

Sources:
- https://www.hec.usace.army.mil/confluence/rasdocs/r2dum/7.0/development-of-a-2d-or-combined-1d-2d-model/development-of-the-2d-computational-mesh
- https://www.hec.usace.army.mil/confluence/rasdocs/r2dum/6.5/development-of-a-2d-or-combined-1d-2d-model/development-of-the-2d-computational-mesh
- https://www.hec.usace.army.mil/confluence/rasdocs/rmum/latest/geometry-data/2d-flow-areas
- https://www.hec.usace.army.mil/confluence/rasdocs/rasrn/7.0.1

## Face-centric mode

RAS2025 describes conceptual arcs/nodes forming regions, explicit face placement, and region interiors governed by size functions. Documented region types include quadrilateral, triangular, Cartesian and holes. Controls include arc spacing/count, bias, strictness, magnetism and following; Cartesian rotation/stretching; quality adjustments for orthogonality, growth, triangles and short faces. Some algorithm documentation remains pending. These descriptions support independently implementing behavior; they do not disclose a complete algorithm.

Sources:
- https://www.hec.usace.army.mil/confluence/rasdocs/hecras/latest/advanced-meshing
- https://www.hec.usace.army.mil/software/hec-ras/2025/
- https://www.hec.usace.army.mil/confluence/rasdocs/hecras/latest/announcements

## Export compatibility

The current Mapper guide documents an exported mesh HDF imported as locked geometry. Regenerating it with the legacy mesher changes topology. Preserve full topology and constraints instead of exporting only centers. Its title and instructions retain version-6 terminology despite residing in the current 7.0 manual; actual 7.0.1 compatibility remains to be checked. The guide also discusses preserved holes and limitations on their boundary conditions.

- https://www.hec.usace.army.mil/confluence/rasdocs/rmum/latest/geometry-data/importing-a-hec-ras-2025-mesh-to-hec-ras-6
- Public fixture candidate: https://www.hec.usace.army.mil/confluence/hecras/latest/tutorials/mesh-development-for-hec-ras-6-x

No complete writer schema was established, no reference meshes downloaded, no vendor source inspected, and no HEC software executed in this research pass. Later work did inspect HEC-RAS 7.x and HEC-RAS 2025 program files and run both programs; see [face-centric.md](face-centric.md#how-the-rules-were-found) and [legacy-mesher.md](legacy-mesher.md#evidence-and-method). Record a specific RAS2025 build before parity comparisons because the beta evolves. Linked manuals are references, not runtime dependencies.
