# Agent guidance

## CI efficiency purpose and goals

See [.github/CI-EFFICIENCY.md](.github/CI-EFFICIENCY.md) for the owner-requested CI efficiency work: remove redundant setup and irrelevant executions, shorten feedback, and release burst capacity to engineering. Preserve required behavioral, native-platform and release checks; uncertain selection runs broad validation. Record timing/cache evidence rather than claiming savings from job count alone. This note documents the authorized CI change, not new authority to change runner profiles, credentials or engineering acceptance.

## Mesh cost under local time stepping

To judge or improve a mesh, for the experimental LTS solver or to decide where fine cells belong, follow
[the skill](.claude/skills/lts-mesh-optimization/SKILL.md). Background and measurements are in
[docs/lts-mesh-cost.md](docs/lts-mesh-cost.md) and
[docs/corridor-mesh.md](docs/corridor-mesh.md).
