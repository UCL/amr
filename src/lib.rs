//! The V3 simulation runs in `engine_v3` through `src/bin/v3_full_horizon.rs`.
//! `config` reads the committed settings and scientific tables. `config_validation`
//! checks the numeric inputs. The shared catalogue in `simulation::population`
//! and the lookups in `rules` provide the indices and tables used by the engine.
//!
//! Replay an older run with its original Git revision, settings and toolchain.

pub mod config;
pub mod config_validation;
#[cfg(feature = "engine-v3")]
pub mod engine_v3;
pub mod rules;
pub mod simulation;
