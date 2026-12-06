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

/// Neutral `.json.gz` crack-mesh fixture schema (`test/fixtures/meshes/*.json.gz`).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CrackMeshFixture {
    pub schema_version: u32,
    pub name: String,
    pub description: String,
    pub geometry: BTreeMap<String, f64>,
    pub closed_loop: bool,
    pub n_rings: usize,
    pub ring_outer_radii: Vec<f64>,
    pub nodes: Vec<[f64; 3]>,
    pub elements: Vec<[u32; 20]>,
    pub front_nodes: Vec<u32>,
    pub node_sets: BTreeMap<String, Vec<u32>>,
    pub face_sets: BTreeMap<String, Vec<(u32, u8)>>,
}

impl CrackMeshFixture {
    /// Convert this fixture into a `fieldcraft_model::Model` with `"all"` set and `"solid"` section.
    pub fn to_model(&self, mat: Material) -> Model {
        let mut m = Model::default();
        for (i, &xyz) in self.nodes.iter().enumerate() {
            let _ = m.set_node((i + 1) as u32, xyz);
        }
        let mut all_elems = Vec::with_capacity(self.elements.len());
        for (i, conn) in self.elements.iter().enumerate() {
            let lbl = (i + 1) as u32;
            let _ = m.set_element(lbl, ElementKind::Hex20, conn.to_vec());
            all_elems.push(lbl);
        }
        let _ = m.add_set("all", Set { elements: all_elems, ..Set::default() });
        for (name, nodes) in &self.node_sets {
            let _ = m.add_set(name, Set { nodes: nodes.clone(), ..Set::default() });
        }
        for (name, faces) in &self.face_sets {
            let ef: Vec<model::ElementFace> = faces
                .iter()
                .map(|&(element, face)| model::ElementFace { element, face })
                .collect();
            if m.set(name).is_some() {
                let mut existing = m.set(name).cloned().unwrap_or_default();
                existing.faces = ef;
                let _ = m.replace_set(name, existing);
            } else {
                let _ = m.add_set(name, Set { faces: ef, ..Set::default() });
            }
        }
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

    /// Verify `det(J) > 0` at all 27 `Rule::Hex(3)` Gauss points on every Hex20 element.
    pub fn verify_positive_jacobians(&self) -> Result<(), String> {
        let pts = fem::quadrature::Rule::Hex(3).points();
        for (e_idx, conn) in self.elements.iter().enumerate() {
            let mut xyz = [[0.0_f64; 3]; 20];
            for (a, &nid) in conn.iter().enumerate() {
                xyz[a] = *self
                    .nodes
                    .get((nid as usize).saturating_sub(1))
                    .ok_or_else(|| format!("element {} references missing node {nid}", e_idx + 1))?;
            }
            for (gp_idx, pt) in pts.iter().enumerate() {
                let sh = fem::shape::hex20(pt.xi);
                let mut jac = [[0.0_f64; 3]; 3];
                for (a, &dn) in sh.derivatives().iter().enumerate() {
                    for k in 0..3 {
                        for m in 0..3 {
                            jac[k][m] += xyz[a][k] * dn[m];
                        }
                    }
                }
                let det_j = jac[0][0] * (jac[1][1] * jac[2][2] - jac[1][2] * jac[2][1])
                    - jac[0][1] * (jac[1][0] * jac[2][2] - jac[1][2] * jac[2][0])
                    + jac[0][2] * (jac[1][0] * jac[2][1] - jac[1][1] * jac[2][0]);
                if !det_j.is_finite() || det_j <= 0.0 {
                    return Err(format!(
                        "element {} GP {gp_idx} has non-positive det(J) = {det_j}",
                        e_idx + 1
                    ));
                }
            }
        }
        Ok(())
    }
}

/// Per-station golden record from WARP3D 18.5.0.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Warp3dStationGolden {
    pub station_index: usize,
    pub phi_deg: f64,
    pub ring_j: BTreeMap<usize, f64>,
    pub j_avg: f64,
    pub k_i: f64,
    #[serde(default)]
    pub k_ii: Option<f64>,
    #[serde(default)]
    pub k_iii: Option<f64>,
    #[serde(default)]
    pub t_11: Option<f64>,
    #[serde(default)]
    pub t_33: Option<f64>,
    #[serde(default)]
    pub ring_ki: BTreeMap<usize, f64>,
    #[serde(default)]
    pub ring_kii: BTreeMap<usize, f64>,
    #[serde(default)]
    pub ring_kiii: BTreeMap<usize, f64>,
    #[serde(default)]
    pub ring_t11: BTreeMap<usize, f64>,
    #[serde(default)]
    pub ring_t33: BTreeMap<usize, f64>,
}

/// WARP3D 18.5.0 golden output fixture (`test/fixtures/warp3d_golden/*.json`).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Warp3dGoldenFixture {
    pub schema_version: u32,
    pub warp3d_version: String,
    pub mesh_fixture: String,
    pub mesh_sha256: String,
    pub young: f64,
    pub poisson: f64,
    pub sigma_0: f64,
    #[serde(default)]
    pub sigma_t: Option<f64>,
    #[serde(default)]
    pub sigma_b: Option<f64>,
    #[serde(default)]
    pub load_kind: Option<String>,
    pub rings: Vec<usize>,
    pub stations: Vec<Warp3dStationGolden>,
}

/// Build a compact 3D plane-strain half-symmetry Hex20 SECP (`x in [0, w]`, `y in [0, half_h]`,
/// `z in [0, t]`, 1 layer in `z`) with `n_rings` focused polar rings around `(a, 0)`.
pub fn build_secp_hex20(
    w: f64,
    half_h: f64,
    t: f64,
    a: f64,
    n_rings: usize,
) -> CrackMeshFixture {
    assert!(n_rings >= 2, "n_rings must be >= 2");
    let r_box = 0.6 * a.min(w - a);
    let n_theta = 12_usize;

    let mut nodes: Vec<[f64; 3]> = Vec::new();
    let mut node_map: BTreeMap<(i64, i64, i64), u32> = BTreeMap::new();
    let mut tip_map: BTreeMap<(usize, usize), u32> = BTreeMap::new();
    let intern_opt = |nodes: &mut Vec<[f64; 3]>,
                      node_map: &mut BTreeMap<(i64, i64, i64), u32>,
                      xyz: [f64; 3]|
     -> u32 {
        let key = (
            (xyz[0] * 1.0e9).round() as i64,
            (xyz[1] * 1.0e9).round() as i64,
            (xyz[2] * 1.0e9).round() as i64,
        );
        if let Some(&id) = node_map.get(&key) {
            return id;
        }
        let id = (nodes.len() + 1) as u32;
        nodes.push(xyz);
        node_map.insert(key, id);
        id
    };
    let intern_tip = |nodes: &mut Vec<[f64; 3]>,
                      tip_map: &mut BTreeMap<(usize, usize), u32>,
                      z_slot: usize,
                      ang_slot: usize,
                      xyz: [f64; 3]|
     -> u32 {
        if let Some(&id) = tip_map.get(&(z_slot, ang_slot)) {
            return id;
        }
        let id = (nodes.len() + 1) as u32;
        nodes.push(xyz);
        tip_map.insert((z_slot, ang_slot), id);
        id
    };

    let mut elements: Vec<[u32; 20]> = Vec::new();
    let mut crack_face: Vec<(u32, u8)> = Vec::new();
    let mut load_end: Vec<(u32, u8)> = Vec::new();

    let push_hex20 = |elements: &mut Vec<[u32; 20]>,
                      intern: &mut dyn FnMut([f64; 3]) -> u32,
                      c: [[f64; 2]; 4],
                      m: [[f64; 2]; 4]|
     -> u32 {
        let mid = |p0: [f64; 2], p1: [f64; 2]| [0.5 * (p0[0] + p1[0]), 0.5 * (p0[1] + p1[1])];
        let mut conn = [0_u32; 20];
        for i in 0..4 {
            conn[i] = intern([c[i][0], c[i][1], 0.0]);
            conn[4 + i] = intern([c[i][0], c[i][1], t]);
            conn[8 + i] = intern([m[i][0], m[i][1], 0.0]);
            conn[12 + i] = intern([m[i][0], m[i][1], t]);
            conn[16 + i] = intern([c[i][0], c[i][1], 0.5 * t]);
        }
        let _ = mid;
        elements.push(conn);
        elements.len() as u32
    };

    // Polar point on ring `ir` (0..=n_rings) and angle index `it2` (0..=2*n_theta)
    let box_pt = |it2: usize| -> [f64; 2] {
        let s = (it2 as f64) / 2.0; // 0..=12
        if s <= 3.0 {
            [a + r_box, r_box * (s / 3.0)]
        } else if s <= 9.0 {
            [a + r_box * (1.0 - (s - 3.0) / 3.0), r_box]
        } else {
            [a - r_box, r_box * (1.0 - (s - 9.0) / 3.0)]
        }
    };
    let polar_pt = |ir2: usize, it2: usize| -> [f64; 2] {
        if ir2 == 0 {
            return [a, 0.0];
        }
        let frac = (ir2 as f64) / ((2 * n_rings) as f64);
        let r = r_box * frac.powf(1.25);
        let th = std::f64::consts::PI * (it2 as f64) / ((2 * n_theta) as f64);
        let p_circ = [a + r * th.cos(), r * th.sin()];
        if ir2 == 2 * n_rings {
            box_pt(it2)
        } else if ir2 == 2 * n_rings - 1 {
            let p_in = {
                let f_in = ((ir2 - 1) as f64) / ((2 * n_rings) as f64);
                let r_in = r_box * f_in.powf(1.25);
                [a + r_in * th.cos(), r_in * th.sin()]
            };
            let p_out = box_pt(it2);
            [0.5 * (p_in[0] + p_out[0]), 0.5 * (p_in[1] + p_out[1])]
        } else {
            p_circ
        }
    };

    for ir in 0..n_rings {
        let ir2 = 2 * ir;
        for it in 0..n_theta {
            let it2 = 2 * it;
            let p0 = polar_pt(ir2, it2);
            let p1 = polar_pt(ir2 + 2, it2);
            let p2 = polar_pt(ir2 + 2, it2 + 2);
            let p3 = polar_pt(ir2, it2 + 2);
            let m0 = polar_pt(ir2 + 1, it2);
            let m1 = polar_pt(ir2 + 2, it2 + 1);
            let m2 = polar_pt(ir2 + 1, it2 + 2);
            let m3 = polar_pt(ir2, it2 + 1);
            let eid = if ir == 0 {
                let mut conn = [0_u32; 20];
                conn[0] = intern_tip(&mut nodes, &mut tip_map, 0, it2, [p0[0], p0[1], 0.0]);
                conn[1] = intern_opt(&mut nodes, &mut node_map, [p1[0], p1[1], 0.0]);
                conn[2] = intern_opt(&mut nodes, &mut node_map, [p2[0], p2[1], 0.0]);
                conn[3] = intern_tip(&mut nodes, &mut tip_map, 0, it2 + 2, [p3[0], p3[1], 0.0]);
                conn[4] = intern_tip(&mut nodes, &mut tip_map, 2, it2, [p0[0], p0[1], t]);
                conn[5] = intern_opt(&mut nodes, &mut node_map, [p1[0], p1[1], t]);
                conn[6] = intern_opt(&mut nodes, &mut node_map, [p2[0], p2[1], t]);
                conn[7] = intern_tip(&mut nodes, &mut tip_map, 2, it2 + 2, [p3[0], p3[1], t]);
                conn[8] = intern_opt(&mut nodes, &mut node_map, [m0[0], m0[1], 0.0]);
                conn[9] = intern_opt(&mut nodes, &mut node_map, [m1[0], m1[1], 0.0]);
                conn[10] = intern_opt(&mut nodes, &mut node_map, [m2[0], m2[1], 0.0]);
                conn[11] = intern_tip(&mut nodes, &mut tip_map, 0, it2 + 1, [m3[0], m3[1], 0.0]);
                conn[12] = intern_opt(&mut nodes, &mut node_map, [m0[0], m0[1], t]);
                conn[13] = intern_opt(&mut nodes, &mut node_map, [m1[0], m1[1], t]);
                conn[14] = intern_opt(&mut nodes, &mut node_map, [m2[0], m2[1], t]);
                conn[15] = intern_tip(&mut nodes, &mut tip_map, 2, it2 + 1, [m3[0], m3[1], t]);
                conn[16] = intern_tip(&mut nodes, &mut tip_map, 1, it2, [p0[0], p0[1], 0.5 * t]);
                conn[17] = intern_opt(&mut nodes, &mut node_map, [p1[0], p1[1], 0.5 * t]);
                conn[18] = intern_opt(&mut nodes, &mut node_map, [p2[0], p2[1], 0.5 * t]);
                conn[19] = intern_tip(&mut nodes, &mut tip_map, 1, it2 + 2, [p3[0], p3[1], 0.5 * t]);
                elements.push(conn);
                elements.len() as u32
            } else {
                push_hex20(
                    &mut elements,
                    &mut |xyz| intern_opt(&mut nodes, &mut node_map, xyz),
                    [p0, p1, p2, p3],
                    [m0, m1, m2, m3],
                )
            };
            if it + 1 == n_theta {
                // Edge p2->p3 lies on y=0, x <= a (local face 3: nodes 3,2,6,7 -> 1-based face 5)
                crack_face.push((eid, 5));
            }
        }
    }

    // Outer structured grid: x-columns covering [0, a - r_box] + [a - r_box, a + r_box] + [a + r_box, w]
    let mut x_cols: Vec<f64> = (0..=3)
        .map(|i| (a - r_box) * (i as f64) / 3.0)
        .collect();
    let n_x_box_start = x_cols.len() - 1;
    for k in 1..=6 {
        x_cols.push(a - r_box + 2.0 * r_box * (k as f64) / 6.0);
    }
    let n_x_box_end = x_cols.len() - 1;
    let rem = w - (a + r_box);
    for i in 1..=12 {
        x_cols.push(a + r_box + rem * (i as f64) / 12.0);
    }

    let dy = half_h - r_box;
    let y_rows: Vec<f64> = vec![
        0.0,
        r_box / 3.0,
        2.0 * r_box / 3.0,
        r_box,
        r_box + 0.04 * dy,
        r_box + 0.12 * dy,
        r_box + 0.28 * dy,
        r_box + 0.55 * dy,
        half_h,
    ];
    let n_y_box_end = 3_usize; // index of r_box

    for iy in 0..(y_rows.len() - 1) {
        let y0 = y_rows[iy];
        let y1 = y_rows[iy + 1];
        for ix in 0..(x_cols.len() - 1) {
            if iy < n_y_box_end && ix >= n_x_box_start && ix < n_x_box_end {
                continue; // occupied by polar spider-web
            }
            let x0 = x_cols[ix];
            let x1 = x_cols[ix + 1];
            let xm = 0.5 * (x0 + x1);
            let ym = 0.5 * (y0 + y1);
            let eid = push_hex20(
                &mut elements,
                &mut |xyz| intern_opt(&mut nodes, &mut node_map, xyz),
                [[x0, y0], [x1, y0], [x1, y1], [x0, y1]],
                [[xm, y0], [x1, ym], [xm, y1], [x0, ym]],
            );
            if iy == 0 && x1 <= a - r_box + 1e-9 {
                crack_face.push((eid, 3)); // y = y0 = 0 (eta = -1 -> 1-based face 3)
            }
            if iy + 2 == y_rows.len() {
                load_end.push((eid, 5)); // y = y1 = half_h (eta = +1 -> 1-based face 5)
            }
        }
    }

    let front_nodes = vec![elements[0][0], elements[0][16], elements[0][4]];

    let mut ligament = Vec::new();
    let mut all_z = Vec::new();
    let mut pin_x = Vec::new();
    for (idx, xyz) in nodes.iter().enumerate() {
        let nid = (idx + 1) as u32;
        all_z.push(nid);
        if xyz[1].abs() < 1e-9 && xyz[0] >= a - 1e-9 {
            ligament.push(nid);
        }
        if (xyz[0] - w).abs() < 1e-9 && xyz[1].abs() < 1e-9 {
            pin_x.push(nid);
        }
    }

    let mut geometry = BTreeMap::new();
    geometry.insert("w".into(), w);
    geometry.insert("half_h".into(), half_h);
    geometry.insert("t".into(), t);
    geometry.insert("a".into(), a);
    geometry.insert("r_box".into(), r_box);

    let mut node_sets = BTreeMap::new();
    node_sets.insert("ligament".into(), ligament);
    node_sets.insert("all_z".into(), all_z);
    node_sets.insert("pin_x".into(), pin_x);

    let mut face_sets = BTreeMap::new();
    face_sets.insert("crack_face".into(), crack_face);
    face_sets.insert("load_end".into(), load_end);

    let fix = CrackMeshFixture {
        schema_version: 1,
        name: format!("secp_aw{:.2}", a / w),
        description: "Procedural focused Hex20 SECP mesh".into(),
        geometry,
        closed_loop: false,
        n_rings,
        ring_outer_radii: (1..=n_rings)
            .map(|k| r_box * ((k as f64) / (n_rings as f64)).powf(1.25))
            .collect(),
        nodes,
        elements,
        front_nodes,
        node_sets,
        face_sets,
    };
    fix.verify_positive_jacobians()
        .expect("SECP Hex20 mesh must have positive Jacobians");
    fix
}

/// Assign nodal temperatures to `model` and `step`, grouping nodes with identical
/// quantized temperature (`1e-9`) into shared `Set` + `Load::Temperature` items.
pub fn add_grouped_nodal_temperatures(
    model: &mut Model,
    step: &mut model::Step,
    temp_fn: impl Fn([f64; 3]) -> f64,
) {
    let mut groups: BTreeMap<i64, (f64, Vec<u32>)> = BTreeMap::new();
    for (&nid, node) in model.nodes() {
        let t_val = temp_fn(node.xyz);
        let key = (t_val * 1.0e9).round() as i64;
        groups
            .entry(key)
            .and_modify(|(_, v)| v.push(nid))
            .or_insert_with(|| (t_val, vec![nid]));
    }
    for (idx, (_, (t_val, nids))) in groups.into_iter().enumerate() {
        let sname = format!("tgrp_{idx}");
        model
            .add_set(&sname, Set { nodes: nids, ..Set::default() })
            .unwrap();
        model
            .add_load(
                &sname,
                model::Load::Temperature {
                    target: model::Target::Set(sname.clone()),
                    value: t_val,
                },
            )
            .unwrap();
        step.loads.insert(sname);
    }
}
