//! Shared verification utilities for `crates/fracture_engine` integration tests:
//! - `observed_order_p` (ASME V&V 10.1 §7.1)
//! - `three_grid_gci` (ASME V&V 10.1 §7.2 / Celik et al. 2008)
//! - `ring_spread_pct`
//! - Procedural straight Hex8 and Hex20 mesh builders
//! - Workspace-root `.json` / `.json.gz` fixture loader with SHA-256 verification

#![allow(dead_code)]

use std::collections::BTreeMap;
use std::fs::{self, File};
use std::io::Read;
use std::path::{Path, PathBuf};

use flate2::read::GzDecoder;
use model::{ElementKind, Material, Model, Section, SectionKind, Set};
use serde::de::DeserializeOwned;
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};

/// Observed spatial order of accuracy `p_obs` (ASME V&V 10.1 §7.1) from two meshes
/// with refinement ratio `r = h_coarse / h_fine > 1.0` and exact solution `w_exact`.
pub fn observed_order_p(w_h1: f64, w_h2: f64, w_exact: f64, r: f64) -> f64 {
    let e_coarse = (w_h2 - w_exact).abs();
    let e_fine = (w_h1 - w_exact).abs().max(1e-30);
    (e_coarse / e_fine).ln() / r.ln()
}

/// 3-grid Grid Convergence Index (GCI) result per ASME V&V 10.1 §7.2 / Celik et al. (2008).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GciResult {
    pub p: f64,
    pub gci_fine: f64,
    pub gci_coarse: f64,
    pub extrapolated: f64,
    pub asymptotic_ratio: f64,
}

/// Compute 3-grid GCI where `w1` is finest, `w2` is medium, `w3` is coarse,
/// `r21 = h2 / h1 > 1.0`, `r32 = h3 / h2 > 1.0`, and `fs` is the safety factor (typically `1.25`).
pub fn three_grid_gci(
    w1: f64,
    w2: f64,
    w3: f64,
    r21: f64,
    r32: f64,
    fs: f64,
) -> Option<GciResult> {
    let eps21 = w2 - w1;
    let eps32 = w3 - w2;
    if eps21.abs() <= 1e-30 || eps32.abs() <= 1e-30 || r21 <= 1.0 || r32 <= 1.0 {
        return None;
    }
    let s = if (eps32 / eps21) < 0.0 { -1.0 } else { 1.0 };
    let ratio = (eps32 / eps21).abs();

    let mut p = ratio.ln() / r21.ln();
    if !p.is_finite() || p <= 0.0 {
        p = 1.0;
    }
    for _ in 0..100 {
        let q = ((r21.powf(p) - s) / (r32.powf(p) - s)).ln();
        let p_next = (ratio.ln() + q) / r21.ln();
        if !p_next.is_finite() || p_next <= 0.0 {
            return None;
        }
        if (p_next - p).abs() < 1e-12 {
            p = p_next;
            break;
        }
        p = p_next;
    }

    let r21_p = r21.powf(p);
    let r32_p = r32.powf(p);
    let extrapolated = (r21_p * w1 - w2) / (r21_p - 1.0);
    let e21 = ((w1 - w2) / w1.abs().max(1e-30)).abs();
    let e32 = ((w2 - w3) / w2.abs().max(1e-30)).abs();
    let gci_fine = fs * e21 / (r21_p - 1.0);
    let gci_coarse = fs * e32 / (r32_p - 1.0);
    let asymptotic_ratio = if gci_fine > 1e-30 {
        gci_coarse / (r21_p * gci_fine)
    } else {
        1.0
    };

    Some(GciResult {
        p,
        gci_fine,
        gci_coarse,
        extrapolated,
        asymptotic_ratio,
    })
}

/// Percentage spread `100 * (max - min) / |mean|` across rings.
/// Returns `None` if fewer than 2 values or `|mean| <= f64::EPSILON`.
pub fn ring_spread_pct(values: &[f64]) -> Option<f64> {
    if values.len() < 2 {
        return None;
    }
    let min = values.iter().copied().fold(f64::INFINITY, f64::min);
    let max = values.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let mean = values.iter().sum::<f64>() / (values.len() as f64);
    if mean.abs() <= f64::EPSILON {
        return None;
    }
    Some(100.0 * (max - min) / mean.abs())
}

/// Build a regular `nx * ny * nz` Hex8 block on `[0, lx] x [0, ly] x [0, lz]`.
pub fn build_hex8_block(
    nx: usize,
    ny: usize,
    nz: usize,
    lx: f64,
    ly: f64,
    lz: f64,
    mat: Material,
) -> (Model, BTreeMap<(usize, usize, usize), u32>) {
    let mut m = Model::default();
    let mut node_map = BTreeMap::new();
    let mut next_node = 1_u32;
    for ix in 0..=nx {
        let x = lx * (ix as f64) / (nx as f64);
        for iy in 0..=ny {
            let y = ly * (iy as f64) / (ny as f64);
            for iz in 0..=nz {
                let z = lz * (iz as f64) / (nz as f64);
                let _ = m.set_node(next_node, [x, y, z]);
                node_map.insert((ix, iy, iz), next_node);
                next_node += 1;
            }
        }
    }

    let mut elems = Vec::new();
    let mut next_el = 1_u32;
    for ix in 0..nx {
        for iy in 0..ny {
            for iz in 0..nz {
                let conn = vec![
                    node_map[&(ix, iy, iz)],
                    node_map[&(ix + 1, iy, iz)],
                    node_map[&(ix + 1, iy + 1, iz)],
                    node_map[&(ix, iy + 1, iz)],
                    node_map[&(ix, iy, iz + 1)],
                    node_map[&(ix + 1, iy, iz + 1)],
                    node_map[&(ix + 1, iy + 1, iz + 1)],
                    node_map[&(ix, iy + 1, iz + 1)],
                ];
                let _ = m.set_element(next_el, ElementKind::Hex8, conn);
                elems.push(next_el);
                next_el += 1;
            }
        }
    }
    let _ = m.add_set("all", Set { elements: elems, ..Set::default() });
    let _ = m.add_material("Mat", mat);
    let _ = m.add_section(
        "solid",
        Section {
            set: "all".into(),
            material: "Mat".into(),
            kind: SectionKind::Solid {},
            formulation: model::Formulation::default(),
            reference_point: None,
        },
    );
    (m, node_map)
}

/// Build a single Hex20 brick on `[0, lx] x [0, ly] x [0, lz]`.
pub fn build_single_hex20_brick(lx: f64, ly: f64, lz: f64, mat: Material) -> Model {
    let mut m = Model::default();
    let coords = [
        [0.0, 0.0, 0.0],
        [lx, 0.0, 0.0],
        [lx, ly, 0.0],
        [0.0, ly, 0.0],
        [0.0, 0.0, lz],
        [lx, 0.0, lz],
        [lx, ly, lz],
        [0.0, ly, lz],
        [0.5 * lx, 0.0, 0.0],
        [lx, 0.5 * ly, 0.0],
        [0.5 * lx, ly, 0.0],
        [0.0, 0.5 * ly, 0.0],
        [0.5 * lx, 0.0, lz],
        [lx, 0.5 * ly, lz],
        [0.5 * lx, ly, lz],
        [0.0, 0.5 * ly, lz],
        [0.0, 0.0, 0.5 * lz],
        [lx, 0.0, 0.5 * lz],
        [lx, ly, 0.5 * lz],
        [0.0, ly, 0.5 * lz],
    ];
    for (i, xyz) in coords.iter().enumerate() {
        let _ = m.set_node((i + 1) as u32, *xyz);
    }
    let conn: Vec<u32> = (1..=20).collect();
    let _ = m.set_element(1, ElementKind::Hex20, conn);
    let _ = m.add_set("all", Set { elements: vec![1], ..Set::default() });
    let _ = m.add_material("Mat", mat);
    let _ = m.add_section(
        "solid",
        Section {
            set: "all".into(),
            material: "Mat".into(),
            kind: SectionKind::Solid {},
            formulation: model::Formulation::default(),
            reference_point: None,
        },
    );
    m
}

/// Fixture manifest schema (`test/fixtures/*/manifest.json`).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct FixtureManifest {
    pub schema_version: u32,
    #[serde(default)]
    pub max_total_bytes: Option<u64>,
    pub entries: Vec<FixtureEntry>,
}

/// Single entry in a fixture manifest.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct FixtureEntry {
    pub name: String,
    pub path: String,
    pub sha256: String,
    #[serde(default)]
    pub bytes: Option<u64>,
}

/// Resolve the repository root from `CARGO_MANIFEST_DIR` (`crates/fracture_engine` -> `../..`).
pub fn workspace_root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .parent()
        .and_then(Path::parent)
        .expect("crates/fracture_engine is two levels below workspace root")
        .to_path_buf()
}

/// Load a [`FixtureManifest`] from a path relative to the workspace root.
pub fn load_manifest(rel_path: &str) -> Result<FixtureManifest, String> {
    let full_path = workspace_root().join(rel_path);
    let raw = fs::read_to_string(&full_path)
        .map_err(|e| format!("failed to read manifest {}: {e}", full_path.display()))?;
    serde_json::from_str(&raw)
        .map_err(|e| format!("failed to parse manifest {}: {e}", full_path.display()))
}

/// Verify lowercase hex SHA-256 digest of `bytes` against `expected_hex`.
pub fn verify_sha256(bytes: &[u8], expected_hex: &str) -> Result<(), String> {
    let mut hasher = Sha256::new();
    hasher.update(bytes);
    let digest = hasher.finalize();
    let actual_hex: String = digest.iter().map(|b| format!("{b:02x}")).collect();
    if actual_hex.eq_ignore_ascii_case(expected_hex) {
        Ok(())
    } else {
        Err(format!(
            "SHA-256 mismatch: expected {expected_hex}, got {actual_hex}"
        ))
    }
}

/// Load and SHA-256-verify a `.json.gz` fixture listed in `manifest_rel`.
pub fn load_gzip_json_verified<T: DeserializeOwned>(
    manifest_rel: &str,
    entry_name: &str,
) -> Result<T, String> {
    let manifest = load_manifest(manifest_rel)?;
    let entry = manifest
        .entries
        .iter()
        .find(|e| e.name == entry_name)
        .ok_or_else(|| format!("fixture `{entry_name}` not found in {manifest_rel}"))?;
    let manifest_dir = workspace_root()
        .join(manifest_rel)
        .parent()
        .ok_or_else(|| format!("invalid manifest path {manifest_rel}"))?
        .to_path_buf();
    let file_path = manifest_dir.join(&entry.path);
    let compressed = fs::read(&file_path)
        .map_err(|e| format!("failed to read {}: {e}", file_path.display()))?;
    verify_sha256(&compressed, &entry.sha256)?;
    let mut decoder = GzDecoder::new(compressed.as_slice());
    let mut json_bytes = Vec::new();
    decoder
        .read_to_end(&mut json_bytes)
        .map_err(|e| format!("gzip decode failed for {}: {e}", file_path.display()))?;
    serde_json::from_slice(&json_bytes)
        .map_err(|e| format!("JSON parse failed for {}: {e}", file_path.display()))
}

/// Load and SHA-256-verify a plain `.json` fixture listed in `manifest_rel`.
pub fn load_json_verified<T: DeserializeOwned>(
    manifest_rel: &str,
    entry_name: &str,
) -> Result<T, String> {
    let manifest = load_manifest(manifest_rel)?;
    let entry = manifest
        .entries
        .iter()
        .find(|e| e.name == entry_name)
        .ok_or_else(|| format!("fixture `{entry_name}` not found in {manifest_rel}"))?;
    let manifest_dir = workspace_root()
        .join(manifest_rel)
        .parent()
        .ok_or_else(|| format!("invalid manifest path {manifest_rel}"))?
        .to_path_buf();
    let file_path = manifest_dir.join(&entry.path);
    let raw = fs::read(&file_path)
        .map_err(|e| format!("failed to read {}: {e}", file_path.display()))?;
    verify_sha256(&raw, &entry.sha256)?;
    serde_json::from_slice(&raw)
        .map_err(|e| format!("JSON parse failed for {}: {e}", file_path.display()))
}

/// Helper to create a `File` for test-only temporary artifacts.
pub fn _touch_unused(_f: File) {}
