//! Germline structural variant calling for short and long reads.
//! Internal coordinates are zero-based, half-open, with gaps located between bases.
#![forbid(unsafe_code)]

pub mod alignment;
pub mod call;
pub mod cli;
pub mod cohort;
mod dense;
pub mod dna;
pub mod io;
pub mod reference;
pub mod repeats;
pub mod stats;
pub mod tools;
mod vcf;
