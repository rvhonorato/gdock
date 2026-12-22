pub mod api;
pub mod chromosome;
pub mod cif;
pub mod clustering;
pub mod constants;
pub mod evaluator;
pub mod fitness;
pub mod ga;
pub mod hall_of_fame;
pub mod input;
pub mod output;
pub mod population;
pub mod record;
pub mod restraints;
pub mod runner;
pub mod select;
pub mod similarity;
pub mod structure;
pub mod toppar;
pub mod utils;

// Modules that use std::fs / CLI deps — not available on wasm32
#[cfg(not(target_arch = "wasm32"))]
pub mod commands;
#[cfg(not(target_arch = "wasm32"))]
pub mod reporting;
