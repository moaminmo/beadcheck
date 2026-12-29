//! Early-age plastic collapse and heterogeneous self-weight elastic buckling solver.

use crate::material::{BuildabilityProperties, CuringModel, Material};
use crate::toolpath::LayerSpec;
use serde::{Deserialize, Serialize};

/// Gravitational acceleration (m/s²).
pub const GRAVITY_M_S2: f64 = 9.806_65;

/// Dominant structural instability risk for a layer or print.
#[derive(Clone, Copy, Debug, Eq, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum FailureMode {
    /// All checks exceed target safety factor.
    None,
    /// Uniaxial compressive self-weight approaches yield strength.
    PlasticCollapse,
    /// Wall approaches elastic bifurcation buckling under self-weight.
    ElasticBuckling,
}

/// Per-layer buildability evaluation evaluated at the moment the print reaches its full height
/// (plus the worst transient plastic safety factor over all intermediate build stages).
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct BuildabilityLayerResult {
    /// Zero-based layer index.
    pub layer_index: usize,
    /// Layer top height `z` in metres.
    pub z_m: f64,
    /// Layer duration (including dwell) in seconds.
    pub duration_s: f64,
    /// Material age at end of print in seconds.
    pub age_at_end_s: f64,
    /// Young's modulus at end of print in Pa.
    pub e_pa: f64,
    /// Uniaxial compressive yield strength at end of print in Pa.
    pub yield_strength_pa: f64,
    /// Overburden compressive stress at the bottom of this layer at end of print in Pa.
    pub stress_pa: f64,
    /// Minimum plastic safety factor observed across all stages when this layer is active.
    pub min_plastic_sf: f64,
    /// Buckling safety factor of the growing wall when deposition reaches this layer.
    pub buckling_sf: Option<f64>,
    /// True when `min(min_plastic_sf, buckling_sf)` is below `target_sf`.
    pub flagged: bool,
}

/// Full buildability report for a cementitious or clay print.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct BuildabilityReport {
    /// Target safety factor used for pass/fail screening.
    pub target_sf: f64,
    /// Boundary condition assumed in the buckling solver (`free_wall`).
    pub boundary_condition: String,
    /// Minimum plastic collapse safety factor across all layers and build stages.
    pub min_plastic_sf: f64,
    /// Zero-based layer index where `min_plastic_sf` occurs.
    pub min_plastic_layer: usize,
    /// Lowest elastic buckling safety factor across the build sequence.
    pub min_buckling_sf: f64,
    /// Zero-based layer index where `min_buckling_sf` occurs (typically top layer).
    pub min_buckling_layer: usize,
    /// Overall governing safety factor `min(min_plastic_sf, min_buckling_sf)`.
    pub governing_sf: f64,
    /// Governing failure mode when `governing_sf < target_sf`.
    pub governing_mode: FailureMode,
    /// True when `governing_sf >= target_sf`.
    pub passed: bool,
    /// Per-layer results.
    pub layers: Vec<BuildabilityLayerResult>,
}

/// One vertical finite element for the heterogeneous buckling eigenproblem.
#[derive(Clone, Copy, Debug)]
pub struct WallElement {
    /// Element height in metres.
    pub height_m: f64,
    /// Bending stiffness per unit wall length `D = E b^3 / (12 (1 - nu^2))` (N·m).
    pub bending_stiffness_nm: f64,
    /// Axial compressive line load at the bottom of this element (N/m).
    pub axial_bottom_n_m: f64,
    /// Axial compressive line load at the top of this element (N/m).
    pub axial_top_n_m: f64,
}

const MAX_WALL_ELEMENTS: usize = 60;
const GAUSS_XI: [f64; 4] = [
    0.069_431_844_202_973_71,
    0.330_009_478_207_571_87,
    0.669_990_521_792_428_1,
    0.930_568_155_797_026_3,
];
const GAUSS_W: [f64; 4] = [
    0.173_927_422_568_726_92,
    0.326_072_577_431_273_1,
    0.326_072_577_431_273_1,
    0.173_927_422_568_726_92,
];

/// Evaluates early-age Young's modulus `E(t)` in Pa at age `age_s` seconds.
#[must_use]
pub fn youngs_modulus_pa(props: &BuildabilityProperties, age_s: f64) -> f64 {
    let t = age_s.max(0.0);
    props.e0_pa + props.e_rate_pa_s * t
}

/// Evaluates uniaxial compressive yield strength `sigma_y(t)` in Pa at age `age_s` seconds.
#[must_use]
pub fn uniaxial_yield_pa(props: &BuildabilityProperties, age_s: f64) -> f64 {
    let t = age_s.max(0.0);
    match props.curing_model {
        CuringModel::LinearMohrCoulomb => {
            let c = props.c0_pa + props.c_rate_pa_s * t;
            let phi = props.friction_angle_deg.to_radians();
            // Mohr-Coulomb uniaxial compression: sigma_c = 2 c cos(phi) / (1 - sin(phi))
            2.0 * c * phi.cos() / (1.0 - phi.sin())
        }
        CuringModel::ExponentialVonMises => {
            // Perrot et al. (2016) exponential structuration converging to linear as t_c -> inf.
            let tau = if props.t_c_s > 0.0 {
                props.tau0_pa + props.a_thix_pa_s * props.t_c_s * ((t / props.t_c_s).exp_m1())
            } else {
                props.tau0_pa + props.a_thix_pa_s * t
            };
            // Roussel (2018) von Mises criterion: sigma_y = sqrt(3) * tau_0.
            3.0_f64.sqrt() * tau
        }
    }
}

/// Evaluates plastic collapse and free-wall elastic buckling across all build stages.
pub fn analyze_buildability(
    material: &Material,
    layers: &[LayerSpec],
    extra_dwell_before_layer_s: &[f64],
    target_sf: f64,
) -> Result<BuildabilityReport, String> {
    if layers.is_empty() {
        return Err("cannot evaluate buildability on zero layers".into());
    }
    let props = material
        .buildability
        .as_ref()
        .ok_or("material does not define [buildability] properties")?;
    let rho = material.common.density_kg_m3;
    let nu = props.poisson_ratio;
    let n = layers.len();

    // Build layer end timestamps incorporating any proposed extra dwells before each layer.
    let mut end_times = Vec::with_capacity(n);
    let mut clock = 0.0;
    let mut durations = Vec::with_capacity(n);
    for (i, layer) in layers.iter().enumerate() {
        let extra = extra_dwell_before_layer_s.get(i).copied().unwrap_or(0.0);
        let pre_dwell = layer.existing_dwell_s + extra;
        clock += pre_dwell + layer.duration_s;
        end_times.push(clock);
        durations.push(pre_dwell + layer.duration_s);
    }

    let mut min_plastic_per_layer = vec![f64::INFINITY; n];
    let mut buckling_per_layer = vec![None; n];
    let cum_h = cumulative_heights(layers);

    // Track buckling at progressive heights; always evaluate the final height and every layer
    // up to 80 layers, or evenly sampled milestones + top layer for very tall prints.
    let stride = if n <= 80 { 1 } else { n.div_ceil(40) };

    for stage in 0..n {
        let t_now = end_times[stage];
        let total_h = cum_h[stage + 1];
        for i in 0..=stage {
            let yield_pa = uniaxial_yield_pa(props, t_now - end_times[i]);
            let stress_pa = rho * GRAVITY_M_S2 * (total_h - cum_h[i]);
            let sf = if stress_pa > 0.0 {
                yield_pa / stress_pa
            } else {
                f64::INFINITY
            };
            min_plastic_per_layer[i] = min_plastic_per_layer[i].min(sf);
        }

        if (stage + 1) % stride == 0 || stage + 1 == n {
            let elems = build_wall_elements(layers, &end_times, stage, rho, nu, props);
            buckling_per_layer[stage] = Some(buckling_load_factor(&elems)?);
        }
    }

    Ok(summarize_buildability(
        &end_times,
        &durations,
        &cum_h,
        &min_plastic_per_layer,
        &buckling_per_layer,
        rho,
        props,
        target_sf,
    ))
}

fn cumulative_heights(layers: &[LayerSpec]) -> Vec<f64> {
    let mut cum_h = Vec::with_capacity(layers.len() + 1);
    cum_h.push(0.0);
    for layer in layers {
        cum_h.push(cum_h.last().copied().unwrap_or(0.0) + layer.height_m);
    }
    cum_h
}

#[allow(clippy::too_many_arguments)]
fn summarize_buildability(
    end_times: &[f64],
    durations: &[f64],
    cum_h: &[f64],
    min_plastic_per_layer: &[f64],
    buckling_per_layer: &[Option<f64>],
    rho: f64,
    props: &BuildabilityProperties,
    target_sf: f64,
) -> BuildabilityReport {
    let n = end_times.len();
    let t_final = end_times[n - 1];
    let total_h_final = cum_h[n];
    let mut min_plastic_sf = f64::INFINITY;
    let mut min_plastic_layer = 0;
    let mut min_buckling_sf = f64::INFINITY;
    let mut min_buckling_layer = n - 1;
    let mut results = Vec::with_capacity(n);

    for i in 0..n {
        let age_end = t_final - end_times[i];
        let psf = min_plastic_per_layer[i];
        if psf < min_plastic_sf {
            min_plastic_sf = psf;
            min_plastic_layer = i;
        }
        if let Some(bsf) = buckling_per_layer[i]
            && bsf < min_buckling_sf
        {
            min_buckling_sf = bsf;
            min_buckling_layer = i;
        }
        let flagged = psf < target_sf || buckling_per_layer[i].is_some_and(|b| b < target_sf);
        results.push(BuildabilityLayerResult {
            layer_index: i,
            z_m: cum_h[i + 1],
            duration_s: durations[i],
            age_at_end_s: age_end,
            e_pa: youngs_modulus_pa(props, age_end),
            yield_strength_pa: uniaxial_yield_pa(props, age_end),
            stress_pa: rho * GRAVITY_M_S2 * (total_h_final - cum_h[i]),
            min_plastic_sf: psf,
            buckling_sf: buckling_per_layer[i],
            flagged,
        });
    }

    let governing_sf = min_plastic_sf.min(min_buckling_sf);
    let governing_mode = if governing_sf >= target_sf {
        FailureMode::None
    } else if min_plastic_sf <= min_buckling_sf {
        FailureMode::PlasticCollapse
    } else {
        FailureMode::ElasticBuckling
    };

    BuildabilityReport {
        target_sf,
        boundary_condition: "free_wall".into(),
        min_plastic_sf,
        min_plastic_layer,
        min_buckling_sf,
        min_buckling_layer,
        governing_sf,
        governing_mode,
        passed: governing_sf >= target_sf,
        layers: results,
    }
}

/// Finds the smallest uniform extra dwell before each layer `1..N` that achieves
/// `governing_sf >= target_sf` (bounded by `max_dwell_s`).
pub fn optimize_buildability_dwell(
    material: &Material,
    layers: &[LayerSpec],
    target_sf: f64,
    max_dwell_s: f64,
) -> Result<(Vec<f64>, BuildabilityReport), String> {
    let n = layers.len();
    let zeros = vec![0.0; n];
    let baseline = analyze_buildability(material, layers, &zeros, target_sf)?;
    if baseline.passed || n <= 1 {
        return Ok((zeros, baseline));
    }

    let make_dwells = |d: f64| {
        let mut v = vec![d; n];
        v[0] = 0.0;
        v
    };

    let upper_dwells = make_dwells(max_dwell_s);
    let upper_report = analyze_buildability(material, layers, &upper_dwells, target_sf)?;
    if !upper_report.passed {
        return Ok((upper_dwells, upper_report));
    }

    let mut lo = 0.0_f64;
    let mut hi = max_dwell_s;
    for _ in 0..22 {
        let mid = f64::midpoint(lo, hi);
        let rep = analyze_buildability(material, layers, &make_dwells(mid), target_sf)?;
        if rep.passed {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    let rounded = (hi * 100.0).ceil() / 100.0;
    let final_dwells = make_dwells(rounded.min(max_dwell_s));
    let final_report = analyze_buildability(material, layers, &final_dwells, target_sf)?;
    Ok((final_dwells, final_report))
}

fn build_wall_elements(
    layers: &[LayerSpec],
    end_times: &[f64],
    top_stage: usize,
    rho: f64,
    nu: f64,
    props: &BuildabilityProperties,
) -> Vec<WallElement> {
    let t_now = end_times[top_stage];
    let active = top_stage + 1;

    // Build raw per-layer elements first.
    let mut raw = Vec::with_capacity(active);
    let mut cumulative_above = 0.0_f64;
    for i in (0..active).rev() {
        let layer = &layers[i];
        let age_s = t_now - end_times[i];
        let e = youngs_modulus_pa(props, age_s);
        let d = e * layer.width_m.powi(3) / (12.0 * (1.0 - nu * nu));
        let weight_n_m = rho * GRAVITY_M_S2 * layer.width_m * layer.height_m;
        let axial_top = cumulative_above;
        let axial_bot = cumulative_above + weight_n_m;
        cumulative_above = axial_bot;
        raw.push(WallElement {
            height_m: layer.height_m,
            bending_stiffness_nm: d,
            axial_bottom_n_m: axial_bot,
            axial_top_n_m: axial_top,
        });
    }
    raw.reverse();

    // Coarsen only for very tall prints so the FE solve stays sub-millisecond.
    if raw.len() <= MAX_WALL_ELEMENTS {
        return if raw.len() < 8 {
            subdivide_elements(&raw, 8)
        } else {
            raw
        };
    }
    let group_size = raw.len().div_ceil(MAX_WALL_ELEMENTS);
    let mut merged = Vec::with_capacity(raw.len().div_ceil(group_size));
    for chunk in raw.chunks(group_size) {
        let h_sum: f64 = chunk.iter().map(|e| e.height_m).sum();
        // Harmonic-like flexibility average matches series bending compliance closely.
        let flex_sum: f64 = chunk
            .iter()
            .map(|e| e.height_m / e.bending_stiffness_nm)
            .sum();
        let d_eff = h_sum / flex_sum;
        merged.push(WallElement {
            height_m: h_sum,
            bending_stiffness_nm: d_eff,
            axial_bottom_n_m: chunk[0].axial_bottom_n_m,
            axial_top_n_m: chunk[chunk.len() - 1].axial_top_n_m,
        });
    }
    merged
}

fn subdivide_elements(raw: &[WallElement], min_count: usize) -> Vec<WallElement> {
    let splits = min_count.div_ceil(raw.len());
    let mut out = Vec::with_capacity(raw.len() * splits);
    for e in raw {
        let dh = e.height_m / splits as f64;
        for s in 0..splits {
            let t0 = s as f64 / splits as f64;
            let t1 = (s + 1) as f64 / splits as f64;
            out.push(WallElement {
                height_m: dh,
                bending_stiffness_nm: e.bending_stiffness_nm,
                axial_bottom_n_m: e.axial_bottom_n_m + (e.axial_top_n_m - e.axial_bottom_n_m) * t0,
                axial_top_n_m: e.axial_bottom_n_m + (e.axial_top_n_m - e.axial_bottom_n_m) * t1,
            });
        }
    }
    out
}

/// Computes the lowest positive bifurcation buckling load factor `lambda_cr` for a fixed-base,
/// free-top 1D Euler-Bernoulli wall/column using cubic Hermite finite elements and exact
/// 4-point Gauss-Legendre integration.
pub fn buckling_load_factor(elements: &[WallElement]) -> Result<f64, String> {
    if elements.is_empty() {
        return Err("buckling solver requires at least one element".into());
    }
    let n_elem = elements.len();
    let total_dof = 2 * (n_elem + 1);
    let dof = total_dof - 2; // Fix w(0) = 0, theta(0) = 0 (indices 0, 1).

    let mut k = vec![0.0_f64; dof * dof];
    let mut kg = vec![0.0_f64; dof * dof];

    for (e_idx, elem) in elements.iter().enumerate() {
        let l = elem.height_m;
        let d = elem.bending_stiffness_nm;
        let mut ke = [0.0_f64; 16];
        let mut kge = [0.0_f64; 16];

        for g in 0..4 {
            let xi = GAUSS_XI[g];
            let wt = GAUSS_W[g] * l;
            let n_axial = elem.axial_bottom_n_m + (elem.axial_top_n_m - elem.axial_bottom_n_m) * xi;

            // First derivatives dN/dz of cubic Hermite shape functions [w1, t1, w2, t2].
            let dn = [
                (6.0 * xi * xi - 6.0 * xi) / l,
                3.0 * xi * xi - 4.0 * xi + 1.0,
                (-6.0 * xi * xi + 6.0 * xi) / l,
                3.0 * xi * xi - 2.0 * xi,
            ];
            // Second derivatives d²N/dz².
            let d2n = [
                (12.0 * xi - 6.0) / (l * l),
                (6.0 * xi - 4.0) / l,
                (-12.0 * xi + 6.0) / (l * l),
                (6.0 * xi - 2.0) / l,
            ];

            for r in 0..4 {
                for c in 0..4 {
                    ke[r * 4 + c] += d * d2n[r] * d2n[c] * wt;
                    kge[r * 4 + c] += n_axial * dn[r] * dn[c] * wt;
                }
            }
        }

        let map = [2 * e_idx, 2 * e_idx + 1, 2 * e_idx + 2, 2 * e_idx + 3];
        for r in 0..4 {
            if map[r] < 2 {
                continue;
            }
            let gr = map[r] - 2;
            for c in 0..4 {
                if map[c] < 2 {
                    continue;
                }
                let gc = map[c] - 2;
                k[gr * dof + gc] += ke[r * 4 + c];
                kg[gr * dof + gc] += kge[r * 4 + c];
            }
        }
    }

    let chol = cholesky_decompose(&k, dof)?;

    // Power iteration on K^-1 K_g converges to the smallest positive buckling load factor lambda_1.
    let mut mode = vec![0.0_f64; dof];
    let mut height_acc = 0.0_f64;
    for (i, elem) in elements.iter().enumerate() {
        height_acc += elem.height_m;
        mode[2 * i] = height_acc * height_acc;
        mode[2 * i + 1] = 2.0 * height_acc;
    }

    let mut rhs_vec = vec![0.0_f64; dof];
    let mut next_vec = vec![0.0_f64; dof];
    let mut lambda = f64::INFINITY;

    for _ in 0..80 {
        mat_vec(&kg, &mode, dof, &mut rhs_vec);
        cholesky_solve(&chol, dof, &rhs_vec, &mut next_vec);
        let num = dot(&next_vec, &rhs_vec, dof);
        mat_vec(&kg, &next_vec, dof, &mut rhs_vec);
        let den = dot(&next_vec, &rhs_vec, dof);
        if den <= 0.0 || !num.is_finite() || !den.is_finite() {
            return Err("degenerate geometric stiffness matrix in buckling solve".into());
        }
        let next_lambda = num / den;
        let max_abs = next_vec.iter().fold(0.0_f64, |acc, x| acc.max(x.abs()));
        if max_abs <= 0.0 {
            return Err("buckling eigenvector collapsed to zero".into());
        }
        for i in 0..dof {
            mode[i] = next_vec[i] / max_abs;
        }
        if (next_lambda - lambda).abs() <= 1.0e-10 * next_lambda.abs().max(1.0) {
            return Ok(next_lambda);
        }
        lambda = next_lambda;
    }

    Ok(lambda)
}

fn cholesky_decompose(a: &[f64], n: usize) -> Result<Vec<f64>, String> {
    let mut l = vec![0.0_f64; n * n];
    for i in 0..n {
        for j in 0..=i {
            let mut sum = a[i * n + j];
            for p in 0..j {
                sum -= l[i * n + p] * l[j * n + p];
            }
            if i == j {
                if sum <= 0.0 || !sum.is_finite() {
                    return Err("stiffness matrix is not positive definite".into());
                }
                l[i * n + j] = sum.sqrt();
            } else {
                l[i * n + j] = sum / l[j * n + j];
            }
        }
    }
    Ok(l)
}

fn cholesky_solve(l: &[f64], n: usize, b: &[f64], x: &mut [f64]) {
    // Forward substitution L y = b
    for i in 0..n {
        let mut sum = b[i];
        for j in 0..i {
            sum -= l[i * n + j] * x[j];
        }
        x[i] = sum / l[i * n + i];
    }
    // Back substitution L^T x = y
    for i in (0..n).rev() {
        let mut sum = x[i];
        for j in (i + 1)..n {
            sum -= l[j * n + i] * x[j];
        }
        x[i] = sum / l[i * n + i];
    }
}

fn mat_vec(a: &[f64], x: &[f64], n: usize, out: &mut [f64]) {
    for (i, slot) in out.iter_mut().enumerate() {
        let row = &a[i * n..(i + 1) * n];
        let mut sum = 0.0;
        for j in 0..n {
            sum += row[j] * x[j];
        }
        *slot = sum;
    }
}

fn dot(a: &[f64], b: &[f64], n: usize) -> f64 {
    let mut sum = 0.0;
    for i in 0..n {
        sum += a[i] * b[i];
    }
    sum
}
