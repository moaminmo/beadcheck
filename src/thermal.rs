//! Symmetric half-bead 2D transient heat-transfer model for large-format polymer extrusion
//! following Compton et al. (2017), *Additive Manufacturing* 17, 77-86.
//!
//! Each layer spans `[0, width / 2]` horizontally (insulated centerline at `x = 0`, exposed
//! convective/radiative boundary at `x = width / 2`) and `[z - h, z]` vertically with
//! anisotropic conductivity `(k_x, k_z)` and optional bed thermal contact resistance.
//! Setting `lateral_cells = 1` recovers the lumped-across-width 1D model.

use crate::material::Material;
use crate::toolpath::LayerSpec;
use serde::{Deserialize, Serialize};

/// Stefan-Boltzmann constant in W/(m²·K⁴).
pub const STEFAN_BOLTZMANN: f64 = 5.670_374_419e-8;

/// Default number of horizontal cells spanning the symmetric half-bead `[0, w/2]`.
pub const DEFAULT_LATERAL_CELLS: usize = 5;

/// Thermal screening classification for one deposited layer.
#[derive(Clone, Copy, Debug, Eq, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ThermalStatus {
    /// Mean interface and core temperatures both lie inside the acceptable window.
    Ok,
    /// Mean substrate temperature cooled below `min_substrate_temp_c` before the next layer arrived.
    ColdJointRisk,
    /// Core substrate temperature remained hotter than `max_substrate_temp_c` when the next layer arrived.
    SlumpRisk,
}

/// Per-layer thermal screening metrics.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ThermalLayerResult {
    /// Zero-based layer index.
    pub layer_index: usize,
    /// Layer top Z coordinate in metres.
    pub z_m: f64,
    /// Layer execution duration (motion + pre-layer dwell) in seconds.
    pub duration_s: f64,
    /// Width-averaged substrate temperature right before the next layer lands (°C).
    pub substrate_temp_c: f64,
    /// Centerline core temperature right before the next layer lands (°C; governs slump risk).
    pub substrate_core_temp_c: f64,
    /// Exposed outer side-wall surface temperature (°C; directly comparable to IR camera readings).
    pub substrate_surface_temp_c: f64,
    /// Equal-effusivity instantaneous interface temperature `(T_ext + T_sub_mean) / 2` (°C).
    pub interface_temp_c: Option<f64>,
    /// Cumulative seconds this layer's mean temperature remained above `T_g`.
    pub time_above_tg_s: f64,
    /// Screening status for interlayer adhesion / slumping.
    pub status: ThermalStatus,
}

/// Complete thermal report for a polymer/LFAM print.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ThermalReport {
    /// Number of horizontal finite-volume cells across the half-bead `[0, w/2]`.
    pub lateral_cells: usize,
    /// Active extrusion temperature (°C).
    pub extrusion_temp_c: f64,
    /// Active bed temperature (°C).
    pub bed_temp_c: f64,
    /// Active ambient temperature (°C).
    pub ambient_temp_c: f64,
    /// Glass transition temperature `T_g` (°C).
    pub glass_transition_c: f64,
    /// Minimum acceptable mean substrate temperature (°C).
    pub min_substrate_temp_c: f64,
    /// Maximum acceptable core substrate temperature (°C).
    pub max_substrate_temp_c: f64,
    /// Minimum mean substrate temperature observed across layers `0..N-1`.
    pub min_substrate_observed_c: f64,
    /// Maximum mean substrate temperature observed across layers `0..N-1`.
    pub max_substrate_observed_c: f64,
    /// Peak centerline core temperature observed across layers `0..N-1`.
    pub max_core_observed_c: f64,
    /// Minimum exposed side-surface temperature observed across layers `0..N-1`.
    pub min_surface_observed_c: f64,
    /// Count of layers flagged with cold-joint risk.
    pub cold_joint_layers: usize,
    /// Count of layers flagged with slump risk.
    pub slump_layers: usize,
    /// True when no layer is flagged.
    pub passed: bool,
    /// Per-layer thermal history summary.
    pub layers: Vec<ThermalLayerResult>,
}

/// Optional ambient/bed/extrusion and discretization overrides.
#[derive(Clone, Copy, Debug, Default)]
pub struct ThermalOverrides {
    /// Override extrusion temperature (°C).
    pub extrusion_temp_c: Option<f64>,
    /// Override bed temperature (°C).
    pub bed_temp_c: Option<f64>,
    /// Override ambient air temperature (°C).
    pub ambient_temp_c: Option<f64>,
    /// Number of horizontal cells across the symmetric half-bead (defaults to 5).
    pub lateral_cells: Option<usize>,
}

struct ThermalParams {
    rho: f64,
    cp: f64,
    k_z: f64,
    k_x: f64,
    r_bed_contact: f64,
    h_conv: f64,
    eps: f64,
    t_inf_k: f64,
    t_bed_k: f64,
    t_ext_k: f64,
    t_g_k: f64,
    heated_bed: bool,
    min_sub_c: f64,
    max_sub_c: f64,
    extrusion_temp_c: f64,
    bed_temp_c: f64,
    ambient_temp_c: f64,
    glass_transition_c: f64,
    nx: usize,
}

impl ThermalParams {
    fn from_material(material: &Material, overrides: ThermalOverrides) -> Result<Self, String> {
        let base = material
            .thermal
            .as_ref()
            .ok_or("material does not define [thermal] properties")?;
        let nx = overrides.lateral_cells.unwrap_or(DEFAULT_LATERAL_CELLS);
        if nx == 0 || nx > 32 {
            return Err("lateral_cells must be in 1..=32".into());
        }
        let extrusion_temp_c = overrides.extrusion_temp_c.unwrap_or(base.extrusion_temp_c);
        let bed_temp_c = overrides.bed_temp_c.unwrap_or(base.bed_temp_c);
        let ambient_temp_c = overrides.ambient_temp_c.unwrap_or(base.ambient_temp_c);
        let k_z = base.conductivity_z_w_m_k;
        let k_x = base.conductivity_x_w_m_k.unwrap_or(k_z);
        Ok(Self {
            rho: material.common.density_kg_m3,
            cp: base.specific_heat_j_kg_k,
            k_z,
            k_x,
            r_bed_contact: base.bed_contact_resistance_m2_k_w,
            h_conv: base.convection_w_m2_k,
            eps: base.emissivity,
            t_inf_k: ambient_temp_c + 273.15,
            t_bed_k: bed_temp_c + 273.15,
            t_ext_k: extrusion_temp_c + 273.15,
            t_g_k: base.glass_transition_c + 273.15,
            heated_bed: base.heated_bed,
            min_sub_c: base.min_substrate_temp_c,
            max_sub_c: base.max_substrate_temp_c,
            extrusion_temp_c,
            bed_temp_c,
            ambient_temp_c,
            glass_transition_c: base.glass_transition_c,
            nx,
        })
    }
}

struct ColumnScratch {
    sub: Vec<f64>,
    diag: Vec<f64>,
    sup: Vec<f64>,
    rhs: Vec<f64>,
    col_out: Vec<f64>,
    iter_t: Vec<f64>,
}

impl ColumnScratch {
    fn new(layers_max: usize, nx: usize) -> Self {
        Self {
            sub: vec![0.0_f64; layers_max],
            diag: vec![0.0_f64; layers_max],
            sup: vec![0.0_f64; layers_max],
            rhs: vec![0.0_f64; layers_max],
            col_out: vec![0.0_f64; layers_max],
            iter_t: vec![0.0_f64; layers_max * nx],
        }
    }
}

/// Simulates layer-by-layer transient cooling using a symmetric half-bead 2D implicit
/// backward-Euler finite-volume solver with Picard-linearized Stefan-Boltzmann radiation.
pub fn analyze_thermal(
    material: &Material,
    layers: &[LayerSpec],
    extra_dwell_before_layer_s: &[f64],
    overrides: ThermalOverrides,
) -> Result<ThermalReport, String> {
    if layers.is_empty() {
        return Err("cannot run thermal simulation on zero layers".into());
    }
    let p = ThermalParams::from_material(material, overrides)?;
    let n = layers.len();
    let mut temps_k = Vec::with_capacity(n * p.nx);
    let mut time_above_tg = vec![0.0_f64; n];
    let mut results = Vec::with_capacity(n);
    let mut scratch = ColumnScratch::new(n, p.nx);

    let mut min_mean = f64::INFINITY;
    let mut max_mean = f64::NEG_INFINITY;
    let mut max_core = f64::NEG_INFINITY;
    let mut min_surf = f64::INFINITY;
    let mut cold_count = 0;
    let mut slump_count = 0;

    for (i, layer) in layers.iter().enumerate() {
        temps_k.resize((i + 1) * p.nx, p.t_ext_k);
        let next_existing = layers.get(i + 1).map_or(0.0, |next| next.existing_dwell_s);
        let next_extra = extra_dwell_before_layer_s
            .get(i + 1)
            .copied()
            .unwrap_or(0.0);
        let step_total_s = (layer.duration_s + next_existing + next_extra).max(0.0);
        let eff_duration = layer.duration_s
            + layer.existing_dwell_s
            + extra_dwell_before_layer_s.get(i).copied().unwrap_or(0.0);

        advance_stack(
            &mut temps_k,
            i + 1,
            &mut time_above_tg,
            layers,
            step_total_s,
            &p,
            &mut scratch,
        );

        let (core_c, mean_c, surf_c) = layer_temperatures_c(&temps_k, i, layer.width_m, &p);
        let (interface_temp_c, status) = if i + 1 < n {
            min_mean = min_mean.min(mean_c);
            max_mean = max_mean.max(mean_c);
            max_core = max_core.max(core_c);
            min_surf = min_surf.min(surf_c);
            let st = if mean_c < p.min_sub_c {
                cold_count += 1;
                ThermalStatus::ColdJointRisk
            } else if core_c > p.max_sub_c {
                slump_count += 1;
                ThermalStatus::SlumpRisk
            } else {
                ThermalStatus::Ok
            };
            (Some(f64::midpoint(p.extrusion_temp_c, mean_c)), st)
        } else {
            (None, ThermalStatus::Ok)
        };

        results.push(ThermalLayerResult {
            layer_index: i,
            z_m: layer.z_m,
            duration_s: eff_duration,
            substrate_temp_c: mean_c,
            substrate_core_temp_c: core_c,
            substrate_surface_temp_c: surf_c,
            interface_temp_c,
            time_above_tg_s: time_above_tg[i],
            status,
        });
    }

    if n == 1 {
        min_mean = results[0].substrate_temp_c;
        max_mean = results[0].substrate_temp_c;
        max_core = results[0].substrate_core_temp_c;
        min_surf = results[0].substrate_surface_temp_c;
    }

    Ok(ThermalReport {
        lateral_cells: p.nx,
        extrusion_temp_c: p.extrusion_temp_c,
        bed_temp_c: p.bed_temp_c,
        ambient_temp_c: p.ambient_temp_c,
        glass_transition_c: p.glass_transition_c,
        min_substrate_temp_c: p.min_sub_c,
        max_substrate_temp_c: p.max_sub_c,
        min_substrate_observed_c: min_mean,
        max_substrate_observed_c: max_mean,
        max_core_observed_c: max_core,
        min_surface_observed_c: min_surf,
        cold_joint_layers: cold_count,
        slump_layers: slump_count,
        passed: cold_count == 0 && slump_count == 0,
        layers: results,
    })
}

/// Computes per-layer extra cooling pauses (`G4 S...` placed before layer `i+1`) so the
/// centerline core temperature cools to `<= max_substrate_temp_c` before the next layer lands.
/// Cold-joint risk cannot be fixed by waiting longer and is reported unchanged.
pub fn optimize_thermal_dwell(
    material: &Material,
    layers: &[LayerSpec],
    overrides: ThermalOverrides,
    max_dwell_s: f64,
) -> Result<(Vec<f64>, ThermalReport), String> {
    let p = ThermalParams::from_material(material, overrides)?;
    let n = layers.len();
    let mut dwells = vec![0.0_f64; n];
    let mut temps_k = Vec::with_capacity(n * p.nx);
    let mut dummy_tg = vec![0.0_f64; n];
    let mut scratch = ColumnScratch::new(n, p.nx);

    for (i, layer) in layers.iter().enumerate() {
        temps_k.resize((i + 1) * p.nx, p.t_ext_k);
        let next_existing = layers.get(i + 1).map_or(0.0, |next| next.existing_dwell_s);
        let base_dt = (layer.duration_s + next_existing).max(0.0);
        let mut trial = temps_k.clone();
        advance_stack(
            &mut trial,
            i + 1,
            &mut dummy_tg,
            layers,
            base_dt,
            &p,
            &mut scratch,
        );

        let (core_c, _, _) = layer_temperatures_c(&trial, i, layer.width_m, &p);
        let extra = if i + 1 < n && core_c > p.max_sub_c {
            let found = solve_cooling_dwell(&trial, i, layers, &p, max_dwell_s, &mut scratch);
            dwells[i + 1] = found;
            found
        } else {
            0.0
        };

        advance_stack(
            &mut temps_k,
            i + 1,
            &mut dummy_tg,
            layers,
            base_dt + extra,
            &p,
            &mut scratch,
        );
    }

    let report = analyze_thermal(material, layers, &dwells, overrides)?;
    Ok((dwells, report))
}

fn solve_cooling_dwell(
    state_after_layer: &[f64],
    layer_idx: usize,
    layers: &[LayerSpec],
    p: &ThermalParams,
    max_dwell_s: f64,
    scratch: &mut ColumnScratch,
) -> f64 {
    let m = layer_idx + 1;
    let width_m = layers[layer_idx].width_m;
    let mut dummy_tg = vec![0.0_f64; m];
    let mut test_hi = state_after_layer.to_vec();
    advance_stack(
        &mut test_hi,
        m,
        &mut dummy_tg,
        layers,
        max_dwell_s,
        p,
        scratch,
    );
    let (hi_core, _, _) = layer_temperatures_c(&test_hi, layer_idx, width_m, p);
    if hi_core > p.max_sub_c {
        return max_dwell_s;
    }
    let mut lo = 0.0_f64;
    let mut hi = max_dwell_s;
    for _ in 0..20 {
        let mid = f64::midpoint(lo, hi);
        let mut test_mid = state_after_layer.to_vec();
        advance_stack(&mut test_mid, m, &mut dummy_tg, layers, mid, p, scratch);
        let (mid_core, _, _) = layer_temperatures_c(&test_mid, layer_idx, width_m, p);
        if mid_core <= p.max_sub_c {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    ((hi * 100.0).ceil() / 100.0).min(max_dwell_s)
}

fn layer_temperatures_c(
    temps_k: &[f64],
    j: usize,
    width_m: f64,
    p: &ThermalParams,
) -> (f64, f64, f64) {
    let row = &temps_k[j * p.nx..(j + 1) * p.nx];
    let core_k = row[0];
    let mean_k = row.iter().sum::<f64>() / p.nx as f64;
    let outer_k = row[p.nx - 1];
    // Extrapolate true outer wall face temperature via half-cell conduction balance when nx >= 2.
    let surf_k = if p.nx >= 2 && p.k_x > 0.0 {
        let dx = (0.5 * width_m) / p.nx as f64;
        let h_side = p.h_conv + linearized_h_rad(p.eps, outer_k, p.t_inf_k);
        let g_half = 2.0 * p.k_x / dx;
        (g_half * outer_k + h_side * p.t_inf_k) / (g_half + h_side)
    } else {
        outer_k
    };
    (core_k - 273.15, mean_k - 273.15, surf_k - 273.15)
}

fn side_conductance(h_j: f64, dx_j: f64, t_outer_k: f64, p: &ThermalParams) -> f64 {
    let h_side = p.h_conv + linearized_h_rad(p.eps, t_outer_k, p.t_inf_k);
    if h_side <= 0.0 {
        return 0.0;
    }
    if p.nx >= 2 && p.k_x > 0.0 {
        h_j / (1.0 / h_side + 0.5 * dx_j / p.k_x)
    } else if p.nx >= 2 {
        0.0
    } else {
        h_side * h_j
    }
}

fn advance_stack(
    temps_k: &mut [f64],
    active_layers: usize,
    time_above_tg: &mut [f64],
    layers: &[LayerSpec],
    total_dt: f64,
    p: &ThermalParams,
    scratch: &mut ColumnScratch,
) {
    if total_dt <= 0.0 {
        return;
    }
    let nx = p.nx;
    let total_cells = active_layers * nx;
    // Substep at <= 0.5 s (capped for very long dwells; backward Euler stays unconditionally stable).
    let steps = (total_dt / 0.5).ceil().clamp(1.0, 400.0) as usize;
    let dt = total_dt / steps as f64;

    for _ in 0..steps {
        scratch.iter_t[..total_cells].copy_from_slice(&temps_k[..total_cells]);
        for _ in 0..3 {
            let max_sweeps = if nx == 1 { 1 } else { 60 };
            for _ in 0..max_sweeps {
                let mut max_delta = 0.0_f64;
                for col in 0..nx {
                    assemble_column(temps_k, active_layers, layers, col, dt, p, scratch);
                    thomas_solve(
                        &scratch.sub[..active_layers],
                        &mut scratch.diag[..active_layers],
                        &scratch.sup[..active_layers],
                        &mut scratch.rhs[..active_layers],
                        &mut scratch.col_out[..active_layers],
                    );
                    for j in 0..active_layers {
                        let idx = j * nx + col;
                        let new_t = scratch.col_out[j];
                        max_delta = max_delta.max((new_t - scratch.iter_t[idx]).abs());
                        scratch.iter_t[idx] = new_t;
                    }
                }
                if max_delta < 1.0e-6 {
                    break;
                }
            }
        }

        temps_k[..total_cells].copy_from_slice(&scratch.iter_t[..total_cells]);
        for j in 0..active_layers {
            let mean_k = temps_k[j * nx..(j + 1) * nx].iter().sum::<f64>() / nx as f64;
            if mean_k >= p.t_g_k {
                time_above_tg[j] += dt;
            }
        }
    }
}

fn assemble_column(
    temps_k: &[f64],
    active_layers: usize,
    layers: &[LayerSpec],
    col: usize,
    dt: f64,
    p: &ThermalParams,
    scratch: &mut ColumnScratch,
) {
    let nx = p.nx;
    let vol_cap = p.rho * p.cp;
    for j in 0..active_layers {
        let idx = j * nx + col;
        let h_j = layers[j].height_m;
        let dx_j = (0.5 * layers[j].width_m) / nx as f64;
        let cap = vol_cap * h_j * dx_j / dt;

        let mut diag = cap;
        let mut r_val = cap * temps_k[idx];
        let mut sub = 0.0;
        let mut sup = 0.0;

        if col > 0 && p.k_x > 0.0 {
            let gx_left = p.k_x * h_j / dx_j;
            diag += gx_left;
            r_val += gx_left * scratch.iter_t[j * nx + col - 1];
        }
        if col + 1 < nx {
            if p.k_x > 0.0 {
                let gx_right = p.k_x * h_j / dx_j;
                diag += gx_right;
                r_val += gx_right * scratch.iter_t[j * nx + col + 1];
            }
        } else {
            let g_side = side_conductance(h_j, dx_j, scratch.iter_t[idx], p);
            diag += g_side;
            r_val += g_side * p.t_inf_k;
        }

        if j == 0 {
            if p.heated_bed {
                let r_cond = if p.k_z > 0.0 {
                    0.5 * h_j / p.k_z + p.r_bed_contact
                } else {
                    f64::INFINITY
                };
                let g_bed = if r_cond.is_finite() && r_cond > 0.0 {
                    dx_j / r_cond
                } else {
                    0.0
                };
                diag += g_bed;
                r_val += g_bed * p.t_bed_k;
            } else {
                let h_rad_b = linearized_h_rad(p.eps, scratch.iter_t[idx], p.t_inf_k);
                let g_bot = dx_j * (p.h_conv + h_rad_b);
                diag += g_bot;
                r_val += g_bot * p.t_inf_k;
            }
        } else {
            let h_prev = layers[j - 1].height_m;
            let g_down = if p.k_z > 0.0 {
                2.0 * p.k_z * dx_j / (h_j + h_prev)
            } else {
                0.0
            };
            sub = -g_down;
            diag += g_down;
        }

        if j + 1 == active_layers {
            let h_rad_t = linearized_h_rad(p.eps, scratch.iter_t[idx], p.t_inf_k);
            let g_top = dx_j * (p.h_conv + h_rad_t);
            diag += g_top;
            r_val += g_top * p.t_inf_k;
        } else {
            let h_next = layers[j + 1].height_m;
            let g_up = if p.k_z > 0.0 {
                2.0 * p.k_z * dx_j / (h_j + h_next)
            } else {
                0.0
            };
            sup = -g_up;
            diag += g_up;
        }

        scratch.sub[j] = sub;
        scratch.diag[j] = diag;
        scratch.sup[j] = sup;
        scratch.rhs[j] = r_val;
    }
}

/// Linearized radiative heat-transfer coefficient `eps * sigma * (T^2 + T_inf^2) * (T + T_inf)`.
fn linearized_h_rad(eps: f64, t_k: f64, t_inf_k: f64) -> f64 {
    if eps <= 0.0 {
        return 0.0;
    }
    let t = t_k.max(1.0);
    let ti = t_inf_k.max(1.0);
    eps * STEFAN_BOLTZMANN * (t * t + ti * ti) * (t + ti)
}

fn thomas_solve(sub: &[f64], diag: &mut [f64], sup: &[f64], rhs: &mut [f64], out: &mut [f64]) {
    let count = diag.len();
    for i in 1..count {
        let factor = sub[i] / diag[i - 1];
        diag[i] -= factor * sup[i - 1];
        rhs[i] -= factor * rhs[i - 1];
    }
    out[count - 1] = rhs[count - 1] / diag[count - 1];
    for i in (0..(count - 1)).rev() {
        out[i] = (rhs[i] - sup[i] * out[i + 1]) / diag[i];
    }
}
