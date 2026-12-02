//! Independent implementations of RAS2025's meshing arithmetic (v4).
//!
//! RAS2025 0.1.0.5048 was used as the algorithm reference: its behavior was
//! studied from its outputs (kept
//! out of this repository), and these modules re-implement that behavior so
//! that `face_centric` output matches RAS2025 bit for bit where the inputs
//! allow. Output is always a HEC-RAS 7.x mesh.

// The modules mirror RAS2025's arithmetic literally: negated comparisons
// keep NaN behavior, and index loops keep evaluation order.
#![allow(
    clippy::neg_cmp_op_on_partial_ord,
    clippy::if_same_then_else,
    clippy::needless_range_loop,
    clippy::neg_multiply,
    clippy::assign_op_pattern
)]

pub mod cartesian;
pub mod cartesian_cleanup;
pub mod heap;
pub mod infer;
pub mod paver;
pub mod quadbank;
pub mod quadmap;
pub mod quadpatch;
pub mod recipe;
pub mod sizefn;
pub mod tin;
