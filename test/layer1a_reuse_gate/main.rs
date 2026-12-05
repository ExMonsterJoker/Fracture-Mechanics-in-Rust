//! Headless Layer 1A Reuse Gate — Pre-Port Benchmark Integration Tests (BM-00a .. BM-00f)
//!
//! Validates all reused native Rust FEA modules from `ExMonsterJoker/fieldcraft-WARP3D`
//! (`crates/fem`, `crates/solver`, `crates/model`) at pinned `develop` commit `eeea6683`
//! BEFORE porting `fracture_engine` (`didriv.f` .. `dicmj.f`) into `Fracture-Mechanics-in-Rust`.

mod common;

mod bm00a;
mod bm00b;
mod bm00c;
mod bm00d;
mod bm00e;
mod bm00f;
mod bm00g;
mod bm00h;
mod bm00i;
