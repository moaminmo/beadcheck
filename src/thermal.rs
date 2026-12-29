//! 1D vertical transient heat-transfer model for large-format polymer extrusion
//! following Compton et al. (2017), Additive Manufacturing 17, 77-86.

use crate::material::Material;
use crate::toolpath::LayerSpec;
use serde::{Deserialize, Serialize};

/// Stefan-Boltzmann constant in W/(m²·K⁴).
pub const STEFAN_BOLTZMANN: f64 = 5.670_374_419e-8;

/// Thermal screening classification for one deposited layer.
#[derive(Clone, Copy, Debug, Eq, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ThermalStatus {
    /// Substrate temperature is inside `[min_substrate_temp_c, max_substrate_temp_c]`.
    Ok,
    /// Substrate cooled below `min_substrate_temp_c` before the next layer arrived.
    ColdJointRisk,
    /// Substrate remained hotter than `max_substrate_temp_c` when the next layer arrived.
    SlumpRisk,
}

/// Per-layer thermal screening metrics.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ThermalLayerResult {
    /// Zero-based layer index.
    pub layer_index: usize,
    /// Layer top Z coordinate in metres.
    pub z_m: f64,
    /// Layer execution duration (motion + dwell) in seconds.
    pub duration_s: f64,
    /// Top-surface temperature right before the next layer lands (°C), or end-of-print temperature for top layer.
    pub substrate_temp_c: f64,
    /// Equal-effusivity instantaneous interface temperature `(T_ext + T_sub) / 2` (°C) for layers beneath a successor.
    pub interface_temp_c: Option<f64>,
    /// Cumulative seconds this layer remained above `T_g` during the print.
    pub time_above_tg_s: f64,
    /// Screening status for interlayer adhesion / slumping.
    pub status: ThermalStatus,
}

/// Complete thermal report for a polymer/LFAM print.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ThermalReport {
    /// Active extrusion temperature (°C).
    pub extrusion_temp_c: f64,
    /// Active bed temperature (°C).
    pub bed_temp_c: f64,
    /// Active ambient temperature (°C).
    pub ambient_temp_c: f64,
    /// Glass transition temperature `T_g` (°C).
    pub glass_transition_c: f64,
    /// Minimum substrate temperature threshold (°C).
    pub min_substrate_temp_c: f64,
    /// Maximum substrate temperature threshold (°C).
    pub max_substrate_temp_c: f64,
    /// Minimum substrate temperature observed across layers `0..N-1`.
    pub min_substrate_observed_c: f64,
    /// Maximum substrate temperature observed across layers `0..N-1`.
    pub max_substrate_observed_c: f64,
    /// Count of layers flagged with cold-joint risk.
    pub cold_joint_layers: usize,
    /// Count of layers flagged with slump risk.
    pub slump_layers: usize,
    /// True when no layer is flagged.
    pub passed: bool,
    /// Per-layer thermal history summary.
    pub layers: Vec<ThermalLayerResult>,
}

/// Optional ambient/bed/extrusion overrides from CLI or G-code headers.
#[derive(Clone, Copy, Debug, Default)]
pub struct ThermalOverrides {
    /// Override extrusion temperature (°C).
    pub extrusion_temp_c: Option<f64>,
    /// Override bed temperature (°C).
    pub bed_temp_c: Option<f64>,
    /// Override ambient air temperature (°C).
    pub ambient_temp_c: Option<f64>,
}

struct ThermalParams {
    rho: f64,
    cp: f64,
    k_z: f64,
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
}

impl ThermalParams {
    fn from_material(material: &Material, overrides: ThermalOverrides) -> Result<Self, String> {
        let base = material
            .thermal
            .as_ref()
            .ok_or("material does not define [thermal] properties")?;
        let extrusion_temp_c = overrides.extrusion_temp_c.unwrap_or(base.extrusion_temp_c);
        let bed_temp_c = overrides.bed_temp_c.unwrap_or(base.bed_temp_c);
        let ambient_temp_c = overrides.ambient_temp_c.unwrap_or(base.ambient_temp_c);
        Ok(Self {
            rho: material.common.density_kg_m3,
            cp: base.specific_heat_j_kg_k,
            k_z: base.conductivity_z_w_m_k,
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
        })
    }
}

struct ThomasScratch {
    sub: Vec<f64>,
    diag: Vec<f64>,
    sup: Vec<f64>,
    rhs: Vec<f64>,
    iter_t: Vec<f64>,
}

impl ThomasScratch {
    fn new(size: usize) -> Self {
        Self {
            sub: vec![0.0_f64; size],
            diag: vec![0.0_f64; size],
            sup: vec![0.0_f64; size],
            rhs: vec![0.0_f64; size],
            iter_t: vec![0.0_f64; size],
        }
    }
}

/// Simulates layer-by-layer transient cooling using implicit backward-Euler finite volumes
/// with Picard linearization of Stefan-Boltzmann radiation.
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
    let mut temps_k = Vec::with_capacity(n);
    let mut time_above_tg = vec![0.0_f64; n];
    let mut results = Vec::with_capacity(n);
    let mut scratch = ThomasScratch::new(n);

    let mut min_sub = f64::INFINITY;
    let mut max_sub = f64::NEG_INFINITY;
    let mut cold_count = 0;
    let mut slump_count = 0;

    for (i, layer) in layers.iter().enumerate() {
        temps_k.push(p.t_ext_k);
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
            &mut time_above_tg,
            layers,
            step_total_s,
            &p,
            &mut scratch,
        );

        let sub_c = temps_k[i] - 273.15;
        let (interface_temp_c, status) = if i + 1 < n {
            min_sub = min_sub.min(sub_c);
            max_sub = max_sub.max(sub_c);
            let st = if sub_c < p.min_sub_c {
                cold_count += 1;
                ThermalStatus::ColdJointRisk
            } else if sub_c > p.max_sub_c {
                slump_count += 1;
                ThermalStatus::SlumpRisk
            } else {
                ThermalStatus::Ok
            };
            (Some(f64::midpoint(p.extrusion_temp_c, sub_c)), st)
        } else {
            (None, ThermalStatus::Ok)
        };

        results.push(ThermalLayerResult {
            layer_index: i,
            z_m: layer.z_m,
            duration_s: eff_duration,
            substrate_temp_c: sub_c,
            interface_temp_c,
            time_above_tg_s: time_above_tg[i],
            status,
        });
    }

    if n == 1 {
        min_sub = results[0].substrate_temp_c;
        max_sub = results[0].substrate_temp_c;
    }

    Ok(ThermalReport {
        extrusion_temp_c: p.extrusion_temp_c,
        bed_temp_c: p.bed_temp_c,
        ambient_temp_c: p.ambient_temp_c,
        glass_transition_c: p.glass_transition_c,
        min_substrate_temp_c: p.min_sub_c,
        max_substrate_temp_c: p.max_sub_c,
        min_substrate_observed_c: min_sub,
        max_substrate_observed_c: max_sub,
        cold_joint_layers: cold_count,
        slump_layers: slump_count,
        passed: cold_count == 0 && slump_count == 0,
        layers: results,
    })
}

/// Computes per-layer extra cooling pauses (`G4 S...` placed before layer `i+1`) to eliminate
/// slump risk where the substrate would otherwise stay hotter than `max_substrate_temp_c`.
/// Cold-joint risk cannot be fixed by waiting longer and is reported honestly as-is.
pub fn optimize_thermal_dwell(
    material: &Material,
    layers: &[LayerSpec],
    overrides: ThermalOverrides,
    max_dwell_s: f64,
) -> Result<(Vec<f64>, ThermalReport), String> {
    let p = ThermalParams::from_material(material, overrides)?;
    let n = layers.len();
    let mut dwells = vec![0.0_f64; n];
    let mut temps_k = Vec::with_capacity(n);
    let mut dummy_tg = vec![0.0_f64; n];
    let mut scratch = ThomasScratch::new(n);

    for (i, layer) in layers.iter().enumerate() {
        temps_k.push(p.t_ext_k);
        let next_existing = layers.get(i + 1).map_or(0.0, |next| next.existing_dwell_s);
        let base_dt = (layer.duration_s + next_existing).max(0.0);
        let mut trial = temps_k.clone();
        advance_stack(&mut trial, &mut dummy_tg, layers, base_dt, &p, &mut scratch);

        let extra = if i + 1 < n && (trial[i] - 273.15) > p.max_sub_c {
            let found = solve_cooling_dwell(&trial, i, layers, &p, max_dwell_s, &mut scratch);
            dwells[i + 1] = found;
            found
        } else {
            0.0
        };

        advance_stack(
            &mut temps_k,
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
    scratch: &mut ThomasScratch,
) -> f64 {
    let mut dummy_tg = vec![0.0_f64; state_after_layer.len()];
    let mut test_hi = state_after_layer.to_vec();
    advance_stack(&mut test_hi, &mut dummy_tg, layers, max_dwell_s, p, scratch);
    if (test_hi[layer_idx] - 273.15) > p.max_sub_c {
        return max_dwell_s;
    }
    let mut lo = 0.0_f64;
    let mut hi = max_dwell_s;
    for _ in 0..20 {
        let mid = f64::midpoint(lo, hi);
        let mut test_mid = state_after_layer.to_vec();
        advance_stack(&mut test_mid, &mut dummy_tg, layers, mid, p, scratch);
        if (test_mid[layer_idx] - 273.15) <= p.max_sub_c {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    ((hi * 100.0).ceil() / 100.0).min(max_dwell_s)
}

fn advance_stack(
    temps_k: &mut [f64],
    time_above_tg: &mut [f64],
    layers: &[LayerSpec],
    total_dt: f64,
    p: &ThermalParams,
    scratch: &mut ThomasScratch,
) {
    if total_dt <= 0.0 {
        return;
    }
    let m = temps_k.len();
    // Substep at <= 0.5 s (capped to at least 1 step and fine resolution on fast layers).
    let steps = (total_dt / 0.5).ceil().clamp(1.0, 400.0) as usize;
    let dt = total_dt / steps as f64;
    let vol_cap = p.rho * p.cp;

    for _ in 0..steps {
        scratch.iter_t[..m].copy_from_slice(&temps_k[..m]);
        // Picard iteration handles nonlinear Stefan-Boltzmann radiation cleanly.
        for _ in 0..3 {
            for j in 0..m {
                let h_j = layers[j].height_m;
                let w_j = layers[j].width_m;
                let cap = vol_cap * h_j / dt;

                // Side-wall cooling: both sides lose heat over area 2 * h_j per unit length,
                // divided by width w_j to match per-unit-plan-area formulation.
                let h_rad_side = linearized_h_rad(p.eps, scratch.iter_t[j], p.t_inf_k);
                let side_coeff = (2.0 * h_j / w_j) * (p.h_conv + h_rad_side);

                let mut diag = cap + side_coeff;
                let mut r_val = cap * temps_k[j] + side_coeff * p.t_inf_k;
                let mut sub = 0.0;
                let mut sup = 0.0;

                // Bottom interface conduction or bed boundary condition.
                if j == 0 {
                    if p.heated_bed {
                        // Half-cell conduction to isothermal build plate at T_bed.
                        let g_bed = if p.k_z > 0.0 {
                            p.k_z / (0.5 * h_j)
                        } else {
                            0.0
                        };
                        diag += g_bed;
                        r_val += g_bed * p.t_bed_k;
                    } else {
                        let bot_coeff = p.h_conv + h_rad_side;
                        diag += bot_coeff;
                        r_val += bot_coeff * p.t_inf_k;
                    }
                } else {
                    let h_prev = layers[j - 1].height_m;
                    let g_down = if p.k_z > 0.0 {
                        2.0 * p.k_z / (h_j + h_prev)
                    } else {
                        0.0
                    };
                    sub = -g_down;
                    diag += g_down;
                }

                // Top interface conduction or exposed top convection/radiation.
                if j + 1 == m {
                    let h_rad_top = linearized_h_rad(p.eps, scratch.iter_t[j], p.t_inf_k);
                    let top_coeff = p.h_conv + h_rad_top;
                    diag += top_coeff;
                    r_val += top_coeff * p.t_inf_k;
                } else {
                    let h_next = layers[j + 1].height_m;
                    let g_up = if p.k_z > 0.0 {
                        2.0 * p.k_z / (h_j + h_next)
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
            thomas_solve(
                &mut scratch.sub[..m],
                &mut scratch.diag[..m],
                &mut scratch.sup[..m],
                &mut scratch.rhs[..m],
                &mut scratch.iter_t[..m],
            );
        }

        for j in 0..m {
            temps_k[j] = scratch.iter_t[j];
            if temps_k[j] >= p.t_g_k {
                time_above_tg[j] += dt;
            }
        }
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

fn thomas_solve(
    sub: &mut [f64],
    diag: &mut [f64],
    sup: &mut [f64],
    rhs: &mut [f64],
    out: &mut [f64],
) {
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
