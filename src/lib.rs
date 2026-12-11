//! dedup-rs: merged-read aware PCR duplicate removal for ancient DNA.
//!
//! A port of [DeDup](https://github.com/apeltzer/DeDup) 0.13.0. [`dedup`] holds the duplicate
//! rules and the streaming algorithm, independent of any file format; [`report`] writes the
//! DeDup-compatible log, histogram and JSON files.

pub mod dedup;
pub mod report;
