//! Standalone meshing research for HEC-RAS 7.x.
//!
//! Implemented: the shared topology model, HEC-RAS 7.x connectivity-table
//! derivation (in memory), an independent validator, and a conformance harness
//! against HEC-RAS-written reference fixtures; a `legacy_701` v1 prototype
//! (mesh-generation settings read from the plain-text geometry ([`settings`],
//! [`gtext`]), seed generation, and Voronoi cells clipped to the perimeter with
//! a comparison against HEC-RAS meshes); a `face_centric` v0 mesher
//! (conceptual arcs/regions -> triangular, Cartesian and quad cells); and a
//! HEC-RAS 7.x geometry HDF writer and reader for 2D flow area meshes
//! ([`export`], HDF5 behind the `hdf5` feature). Not implemented: exact
//! breakline face placement.

pub mod conformance;
pub mod contract;
pub mod corridor;
pub mod export;
pub mod face_centric;
pub mod fixture;
pub mod fxhash;
pub mod geom;
pub mod gtext;
pub mod legacy;
pub mod lts_cost;
pub mod par;
pub mod pipeline;
pub mod settings;
pub mod table_layout;
pub mod topology;
pub mod validate;

/// Research identities; both modes target HEC-RAS 7.x.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MeshMode {
    Legacy701,
    FaceCentric,
}
