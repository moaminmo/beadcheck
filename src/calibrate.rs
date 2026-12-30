//! Parameter fitting from small lab measurements (UCT / shear tables and IR cooling curves).

use crate::material::{CuringModel, Material, MaterialFamily};
use crate::thermal::{ThermalOverrides, analyze_thermal};
use crate::toolpath::LayerSpec;
use serde::{Deserialize, Serialize};

/// Fit diagnostics returned by calibration routines.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct CalibrationSummary {
    /// Number of measurement rows consumed.
    pub samples: usize,
    /// Human-readable summary of fitted parameters and goodness of fit.
    pub notes: Vec<String>,
    /// Root-mean-square error of the fitted primary curve (kPa or °C).
    pub rmse: f64,
    /// Baseline RMSE before calibration (kPa or °C), when available.
    pub initial_rmse: Option<f64>,
    /// Coefficient of determination `R²` (linear regressions).
    pub r_squared: Option<f64>,
}

#[derive(Clone, Copy)]
struct LinearFit {
    intercept: f64,
    slope: f64,
    rmse: f64,
    r2: f64,
    clamped_slope: bool,
}

/// Fits early-age linear `E(t)` and `c(t)` (or `tau_0(t)`) from a CSV table.
///
/// Expected columns (header row, case-insensitive):
/// - `age_s` (seconds, required)
/// - `e_kpa` (Young's modulus in kPa, optional)
/// - `c_kpa` (cohesion in kPa, optional for Mohr-Coulomb)
/// - `yield_kpa` (uniaxial yield strength in kPa, optional; converted via active yield criterion)
/// - `tau_kpa` (static shear yield stress in kPa, optional for von Mises)
pub fn calibrate_buildability_from_csv(
    base: &Material,
    csv: &str,
) -> Result<(Material, CalibrationSummary), String> {
    if base.family != MaterialFamily::Cementitious {
        return Err("buildability calibration requires a cementitious/clay base material".into());
    }
    let mut mat = base.clone();
    let props = mat
        .buildability
        .as_mut()
        .ok_or("base material lacks [buildability]")?;
    let (rows, e_pts, strength_pts) =
        parse_buildability_csv(csv, props.curing_model, props.friction_angle_deg)?;

    let mut notes = Vec::new();
    let mut primary_rmse = 0.0_f64;
    let mut primary_r2 = None;

    if !e_pts.is_empty() {
        let fit = fit_nonneg_linear(&e_pts, "e_kpa")?;
        props.e0_pa = fit.intercept.max(1.0);
        props.e_rate_pa_s = fit.slope;
        let clamp_note = if fit.clamped_slope {
            " (slope clamped to 0)"
        } else {
            ""
        };
        notes.push(format!(
            "E(t) = {:.1} + {:.2}*t Pa (RMSE {:.1} Pa, R2 {:.4}){clamp_note}",
            props.e0_pa, props.e_rate_pa_s, fit.rmse, fit.r2
        ));
        primary_rmse = fit.rmse * 1.0e-3;
        primary_r2 = Some(fit.r2);
    }

    if !strength_pts.is_empty() {
        let fit = fit_nonneg_linear(&strength_pts, "strength")?;
        let clamp_note = if fit.clamped_slope {
            " (slope clamped to 0)"
        } else {
            ""
        };
        match props.curing_model {
            CuringModel::LinearMohrCoulomb => {
                props.c0_pa = fit.intercept.max(1.0);
                props.c_rate_pa_s = fit.slope;
                notes.push(format!(
                    "c(t) = {:.1} + {:.3}*t Pa (RMSE {:.1} Pa, R2 {:.4}){clamp_note}",
                    props.c0_pa, props.c_rate_pa_s, fit.rmse, fit.r2
                ));
            }
            CuringModel::ExponentialVonMises => {
                props.tau0_pa = fit.intercept.max(1.0);
                props.a_thix_pa_s = fit.slope;
                props.t_c_s = 0.0;
                notes.push(format!(
                    "tau_0(t) = {:.1} + {:.3}*t Pa (linearized, RMSE {:.1} Pa, R2 {:.4}){clamp_note}",
                    props.tau0_pa, props.a_thix_pa_s, fit.rmse, fit.r2
                ));
            }
        }
        if primary_r2.is_none() {
            primary_rmse = fit.rmse * 1.0e-3;
            primary_r2 = Some(fit.r2);
        }
    }

    mat.illustrative = false;
    mat.source = format!(
        "Calibrated from {rows} lab measurement row(s) on top of '{}'. {}",
        base.name,
        notes.join("; ")
    );
    mat.validate()?;
    Ok((
        mat,
        CalibrationSummary {
            samples: rows,
            notes,
            rmse: primary_rmse,
            initial_rmse: None,
            r_squared: primary_r2,
        },
    ))
}

#[allow(clippy::type_complexity)]
fn parse_buildability_csv(
    csv: &str,
    model: CuringModel,
    friction_angle_deg: f64,
) -> Result<(usize, Vec<(f64, f64)>, Vec<(f64, f64)>), String> {
    let mut lines = csv
        .lines()
        .map(str::trim)
        .filter(|l| !l.is_empty() && !l.starts_with('#'));
    let header_line = lines.next().ok_or("calibration CSV is empty")?;
    let header: Vec<String> = header_line
        .split(',')
        .map(|s| s.trim().to_ascii_lowercase())
        .collect();
    let find_col = |name: &str| header.iter().position(|h| h == name);

    let col_age = find_col("age_s").ok_or("CSV missing required column 'age_s'")?;
    let col_e = find_col("e_kpa");
    let col_c = find_col("c_kpa");
    let col_yield = find_col("yield_kpa");
    let col_tau = find_col("tau_kpa");
    if col_e.is_none() && col_c.is_none() && col_yield.is_none() && col_tau.is_none() {
        return Err("CSV must include at least one of: e_kpa, c_kpa, yield_kpa, tau_kpa".into());
    }

    let phi = friction_angle_deg.to_radians();
    let mc_factor = (1.0 - phi.sin()) / (2.0 * phi.cos());
    let mut e_pts = Vec::new();
    let mut strength_pts = Vec::new();
    let mut rows = 0usize;

    for (line_idx, row) in lines.enumerate() {
        let fields: Vec<&str> = row.split(',').map(str::trim).collect();
        let parse_opt = |col: usize| -> Result<Option<f64>, String> {
            let Some(raw) = fields.get(col) else {
                return Ok(None);
            };
            if raw.is_empty() {
                return Ok(None);
            }
            let val = raw.parse::<f64>().map_err(|_| {
                format!(
                    "invalid number at CSV data row {}, col {}",
                    line_idx + 1,
                    col + 1
                )
            })?;
            if !val.is_finite() {
                return Err(format!(
                    "non-finite number at CSV data row {}, col {}",
                    line_idx + 1,
                    col + 1
                ));
            }
            Ok(Some(val))
        };

        let age_s = parse_opt(col_age)?
            .ok_or_else(|| format!("missing age_s at CSV data row {}", line_idx + 1))?;
        if age_s < 0.0 {
            return Err("age_s values must be >= 0".into());
        }
        rows += 1;

        if let Some(col) = col_e
            && let Some(e_kpa) = parse_opt(col)?
        {
            e_pts.push((age_s, e_kpa * 1000.0));
        }

        let strength_pa = match model {
            CuringModel::LinearMohrCoulomb => {
                if let Some(col) = col_c
                    && let Some(c_kpa) = parse_opt(col)?
                {
                    Some(c_kpa * 1000.0)
                } else if let Some(col) = col_yield
                    && let Some(y_kpa) = parse_opt(col)?
                {
                    Some(y_kpa * 1000.0 * mc_factor)
                } else {
                    None
                }
            }
            CuringModel::ExponentialVonMises => {
                if let Some(col) = col_tau
                    && let Some(t_kpa) = parse_opt(col)?
                {
                    Some(t_kpa * 1000.0)
                } else if let Some(col) = col_yield
                    && let Some(y_kpa) = parse_opt(col)?
                {
                    Some(y_kpa * 1000.0 / 3.0_f64.sqrt())
                } else {
                    None
                }
            }
        };
        if let Some(val) = strength_pa {
            strength_pts.push((age_s, val));
        }
    }
    Ok((rows, e_pts, strength_pts))
}

fn fit_nonneg_linear(pts: &[(f64, f64)], label: &str) -> Result<LinearFit, String> {
    if pts.len() < 2 {
        return Err(format!("need at least 2 '{label}' points for regression"));
    }
    let n = pts.len() as f64;
    let mean_x = pts.iter().map(|p| p.0).sum::<f64>() / n;
    let mean_y = pts.iter().map(|p| p.1).sum::<f64>() / n;
    let sxx: f64 = pts.iter().map(|p| (p.0 - mean_x).powi(2)).sum();
    if sxx <= 1.0e-12 {
        return Err(format!("'{label}' points must span distinct age_s values"));
    }
    let sxy: f64 = pts.iter().map(|p| (p.0 - mean_x) * (p.1 - mean_y)).sum();
    let raw_slope = sxy / sxx;
    let (intercept, slope, clamped_slope) = if raw_slope < 0.0 {
        (mean_y, 0.0, true)
    } else {
        (mean_y - raw_slope * mean_x, raw_slope, false)
    };
    let sst: f64 = pts.iter().map(|p| (p.1 - mean_y).powi(2)).sum();
    let sse: f64 = pts
        .iter()
        .map(|p| (p.1 - (intercept + slope * p.0)).powi(2))
        .sum();
    let rmse = (sse / n).sqrt();
    let r2 = if sst > 1.0e-12 {
        (1.0 - sse / sst).clamp(0.0, 1.0)
    } else {
        1.0
    };
    Ok(LinearFit {
        intercept,
        slope,
        rmse,
        r2,
        clamped_slope,
    })
}

/// Fits convective coefficient `h_conv` (and optionally lateral conductivity `k_x`) against
/// a measured single-bead surface cooling curve (`time_s,temp_c` CSV) using the 2D thermal solver.
pub fn calibrate_thermal_from_csv(
    base: &Material,
    csv: &str,
    bead_width_m: f64,
    layer_height_m: f64,
    overrides: ThermalOverrides,
    fit_h_only: bool,
) -> Result<(Material, CalibrationSummary), String> {
    if base.family != MaterialFamily::Polymer {
        return Err("thermal calibration requires a polymer base material".into());
    }
    let mut pts = parse_cooling_csv(csv)?;
    let min_pts = if fit_h_only { 2 } else { 3 };
    if pts.len() < min_pts {
        return Err(format!(
            "need at least {min_pts} cooling-curve points (got {})",
            pts.len()
        ));
    }
    pts.sort_by(|a, b| a.0.total_cmp(&b.0));

    let base_th = base
        .thermal
        .as_ref()
        .ok_or("base material lacks [thermal]")?;
    let init_h = base_th.convection_w_m2_k.clamp(1.0, 200.0);
    let init_kx = base_th
        .conductivity_x_w_m_k
        .unwrap_or(base_th.conductivity_z_w_m_k)
        .clamp(0.02, 5.0);

    let eval_rmse = |h_conv: f64, k_x: f64| -> f64 {
        eval_cooling_rmse(
            base,
            &pts,
            bead_width_m,
            layer_height_m,
            overrides,
            h_conv,
            k_x,
        )
    };

    let initial_rmse = eval_rmse(init_h, init_kx);
    let (best_h, best_kx, best_rmse) = if fit_h_only {
        let (h, err) = golden_section(1.0, 200.0, 28, |h| eval_rmse(h, init_kx));
        (h, init_kx, err)
    } else {
        // Optimize in log-space so h_conv and k_x have comparable simplex step scales.
        let mut best = nelder_mead_2d(
            [init_h.ln(), init_kx.ln()],
            [1.0_f64.ln(), 0.02_f64.ln()],
            [200.0_f64.ln(), 5.0_f64.ln()],
            |x| eval_rmse(x[0].exp(), x[1].exp()),
        );
        // Refine h_conv with fixed best k_x in case simplex stalled on a flat ridge.
        let (h_ref, rmse_ref) = golden_section(1.0, 200.0, 20, |h| eval_rmse(h, best.0[1].exp()));
        if rmse_ref < best.1 {
            best = ([h_ref.ln(), best.0[1]], rmse_ref);
        }
        (best.0[0].exp(), best.0[1].exp(), best.1)
    };

    let mut mat = base.clone();
    if let Some(th) = mat.thermal.as_mut() {
        th.convection_w_m2_k = (best_h * 1000.0).round() / 1000.0;
        th.conductivity_x_w_m_k = Some((best_kx * 10_000.0).round() / 10_000.0);
        if let Some(t_ext) = overrides.extrusion_temp_c {
            th.extrusion_temp_c = t_ext;
        }
        if let Some(t_bed) = overrides.bed_temp_c {
            th.bed_temp_c = t_bed;
        }
        if let Some(t_amb) = overrides.ambient_temp_c {
            th.ambient_temp_c = t_amb;
        }
    }
    let notes = vec![format!(
        "h_conv = {best_h:.3} W/(m2*K), k_x = {best_kx:.4} W/(m*K) (surface RMSE {initial_rmse:.2} -> {best_rmse:.2} C)"
    )];
    mat.illustrative = false;
    mat.source = format!(
        "Calibrated from {} cooling-curve point(s) on top of '{}'. {}",
        pts.len(),
        base.name,
        notes[0]
    );
    mat.validate()?;
    Ok((
        mat,
        CalibrationSummary {
            samples: pts.len(),
            notes,
            rmse: best_rmse,
            initial_rmse: Some(initial_rmse),
            r_squared: None,
        },
    ))
}

fn eval_cooling_rmse(
    base: &Material,
    pts: &[(f64, f64)],
    bead_width_m: f64,
    layer_height_m: f64,
    overrides: ThermalOverrides,
    h_conv: f64,
    k_x: f64,
) -> f64 {
    let mut trial = base.clone();
    if let Some(th) = trial.thermal.as_mut() {
        th.convection_w_m2_k = h_conv;
        th.conductivity_x_w_m_k = Some(k_x);
    }
    let mut sq = 0.0_f64;
    for &(t_s, meas_c) in pts {
        let layer = vec![LayerSpec {
            index: 0,
            z_m: layer_height_m,
            height_m: layer_height_m,
            width_m: bead_width_m,
            print_length_m: 1.0,
            travel_length_m: 0.0,
            duration_s: t_s,
            existing_dwell_s: 0.0,
            end_time_s: t_s,
            start_line: None,
        }];
        match analyze_thermal(&trial, &layer, &[0.0], overrides) {
            Ok(rep) => {
                let pred = rep.layers[0].substrate_surface_temp_c;
                let diff = pred - meas_c;
                sq += diff * diff;
            }
            Err(_) => return f64::INFINITY,
        }
    }
    (sq / pts.len() as f64).sqrt()
}

fn parse_cooling_csv(csv: &str) -> Result<Vec<(f64, f64)>, String> {
    let mut out = Vec::new();
    for (idx, raw) in csv.lines().enumerate() {
        let line = raw.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let parts: Vec<&str> = line.split(',').map(str::trim).collect();
        if parts.len() < 2 {
            return Err(format!("line {}: expected time_s,temp_c", idx + 1));
        }
        let Ok(t_s) = parts[0].parse::<f64>() else {
            if idx == 0 {
                continue; // skip header row
            }
            return Err(format!("line {}: invalid time_s '{}'", idx + 1, parts[0]));
        };
        let temp_c: f64 = parts[1]
            .parse()
            .map_err(|_| format!("line {}: invalid temp_c '{}'", idx + 1, parts[1]))?;
        if !t_s.is_finite() || t_s < 0.0 || !temp_c.is_finite() || temp_c <= -273.15 {
            return Err(format!(
                "line {}: out-of-range cooling-curve value",
                idx + 1
            ));
        }
        out.push((t_s, temp_c));
    }
    Ok(out)
}

fn golden_section<F>(mut lo: f64, mut hi: f64, iters: usize, f: F) -> (f64, f64)
where
    F: Fn(f64) -> f64,
{
    let phi = 0.5 * (5.0_f64.sqrt() - 1.0);
    let mut c = hi - phi * (hi - lo);
    let mut d = lo + phi * (hi - lo);
    let mut fc = f(c);
    let mut fd = f(d);
    for _ in 0..iters {
        if fc <= fd {
            hi = d;
            d = c;
            fd = fc;
            c = hi - phi * (hi - lo);
            fc = f(c);
        } else {
            lo = c;
            c = d;
            fc = fd;
            d = lo + phi * (hi - lo);
            fd = f(d);
        }
    }
    if fc <= fd { (c, fc) } else { (d, fd) }
}

fn nelder_mead_2d<F>(start: [f64; 2], lo: [f64; 2], hi: [f64; 2], f: F) -> ([f64; 2], f64)
where
    F: Fn([f64; 2]) -> f64,
{
    let clamp = |p: [f64; 2]| [p[0].clamp(lo[0], hi[0]), p[1].clamp(lo[1], hi[1])];
    let p0 = clamp(start);
    let p1 = clamp([p0[0] + 0.6, p0[1]]);
    let p2 = clamp([p0[0], p0[1] + 0.6]);
    let mut simplex = [(p0, f(p0)), (p1, f(p1)), (p2, f(p2))];

    for _ in 0..60 {
        simplex.sort_by(|a, b| a.1.total_cmp(&b.1));
        if (simplex[2].1 - simplex[0].1).abs() < 1.0e-5 {
            break;
        }
        let best = simplex[0].0;
        let mid = [
            f64::midpoint(simplex[0].0[0], simplex[1].0[0]),
            f64::midpoint(simplex[0].0[1], simplex[1].0[1]),
        ];
        let worst = simplex[2].0;
        let refl = clamp([2.0 * mid[0] - worst[0], 2.0 * mid[1] - worst[1]]);
        let f_refl = f(refl);

        if f_refl < simplex[0].1 {
            let exp = clamp([2.0 * refl[0] - mid[0], 2.0 * refl[1] - mid[1]]);
            let f_exp = f(exp);
            simplex[2] = if f_exp < f_refl {
                (exp, f_exp)
            } else {
                (refl, f_refl)
            };
        } else if f_refl < simplex[1].1 {
            simplex[2] = (refl, f_refl);
        } else {
            let contr = clamp([
                f64::midpoint(mid[0], worst[0]),
                f64::midpoint(mid[1], worst[1]),
            ]);
            let f_contr = f(contr);
            if f_contr < simplex[2].1 {
                simplex[2] = (contr, f_contr);
            } else {
                let s1 = clamp([
                    f64::midpoint(best[0], simplex[1].0[0]),
                    f64::midpoint(best[1], simplex[1].0[1]),
                ]);
                let s2 = clamp([
                    f64::midpoint(best[0], worst[0]),
                    f64::midpoint(best[1], worst[1]),
                ]);
                simplex[1] = (s1, f(s1));
                simplex[2] = (s2, f(s2));
            }
        }
    }
    simplex.sort_by(|a, b| a.1.total_cmp(&b.1));
    simplex[0]
}
