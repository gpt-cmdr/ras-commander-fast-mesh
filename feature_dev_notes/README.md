# Feature Development Notes (`ras-commander-fast-mesh`)

This directory stores forward-looking design notes and hardware acceleration assessments for `ras-commander-fast-mesh`.

## Active Initiatives

- [Hardware Acceleration Assessment (corrected 2026-12-07)](hardware_acceleration/README.md) — CPU-exact geometry core; validator bench harness; GPU sizing fields deferred to a gated `terrio-clb` `gpu` feature (implemented with wgpu; adaptive mode only, not legacy parity), with bench LXCs on CLB02/CLB13/CLB07 ready for kill-tests.
