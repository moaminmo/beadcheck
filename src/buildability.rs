//! Early-age plastic collapse and heterogeneous self-weight elastic buckling solver.
//!
//! Supports:
//! - Free-standing straight walls (1D Euler-Bernoulli self-weight buckling; Greenhill 1881).
//! - Laterally supported straight walls with simply-supported or clamped vertical edges
//!   (Kirchhoff plate variational reduction following Suiker 2018, *Int. J. Mech. Sci.* 137).
//! - Hollow cylindrical shells (minimum of global heterogeneous tube Euler buckling and
//!   classical local shell buckling `E (w/R) / sqrt(3 (1 - nu^2))`).
//! - Optional imperfection knockdown factor and lateral nozzle-drag overturning stress.

use crate::material::{BuildabilityProperties, CuringModel, Material};
use crate::toolpath::{FootprintSummary, GeometryClass, LayerSpec};
use serde::{Deserialize, Serialize};

/// Gravitational acceleration (m/s²).
pub const GRAVITY_M_S2: f64 = 9.806_65;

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

/// Structural boundary-condition model for elastic buckling screening.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum BoundaryCondition {
    /// Unbraced straight wall fixed at the base and free along vertical and top edges.
    #[default]
    FreeWall,
    /// Straight wall fixed at the base, free at the top, and simply supported at both vertical edges.
    SimplySupportedWall,
    /// Straight wall fixed at the base, free at the top, and rotationally clamped at both vertical edges.
    ClampedWall,
    /// Closed thin-walled circular cylinder (global tube buckling vs local shell buckling).
    Cylinder,
    /// Infer the boundary condition conservatively from the XY toolpath footprint.
    Auto,
}

/// Dwell allocation strategy used by `optimize_buildability_dwell`.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum DwellStrategy {
    /// Insert pauses only where growing stages approach `target_sf`, minimizing total added time.
    #[default]
    Adaptive,
    /// Insert an identical pause before every layer `1..N`.
    Uniform,
}

/// Additional structural options for buildability screening and dwell optimization.
#[derive(Clone, Copy, Debug)]
pub struct BuildabilityOptions {
    /// Buckling boundary condition (default: `FreeWall`).
    pub boundary: BoundaryCondition,
    /// Override wall panel length `L` (m) for `SimplySupportedWall` or `ClampedWall`.
    pub wall_length_m: Option<f64>,
    /// Override mean shell radius `R` (m) for `Cylinder`.
    pub wall_radius_m: Option<f64>,
    /// Multiplicative imperfection knockdown factor in `(0, 1]` applied to elastic buckling.
    pub knockdown: f64,
    /// Optional lateral nozzle-drag line force at the top edge (N/m) producing bending stress.
    pub nozzle_drag_n_m: f64,
    /// Pause allocation strategy for `fix-gcode`.
    pub dwell_strategy: DwellStrategy,
}

impl Default for BuildabilityOptions {
    fn default() -> Self {
        Self {
            boundary: BoundaryCondition::FreeWall,
            wall_length_m: None,
            wall_radius_m: None,
            knockdown: 1.0,
            nozzle_drag_n_m: 0.0,
            dwell_strategy: DwellStrategy::Adaptive,
        }
    }
}

/// End boundary conditions along the vertical (`z`) axis for the 1D plate FE solver.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum VerticalSupport {
    /// Fixed at `z = 0` (`w = 0, w' = 0`), free at `z = H`.
    Cantilever,
    /// Pinned at `z = 0` and `z = H` (`w = 0`).
    SimplySupportedEnds,
}

/// Dominant structural instability risk for a layer or print.
#[derive(Clone, Copy, Debug, Eq, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum FailureMode {
    /// All checks exceed target safety factor.
    None,
    /// Uniaxial compressive self-weight (plus optional nozzle drag) approaches yield strength.
    PlasticCollapse,
    /// Wall or shell approaches elastic bifurcation buckling under self-weight.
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
    /// Layer duration (including pre-layer dwell) in seconds.
    pub duration_s: f64,
    /// Material age at end of print in seconds.
    pub age_at_end_s: f64,
    /// Young's modulus at end of print in Pa.
    pub e_pa: f64,
    /// Uniaxial compressive yield strength at end of print in Pa.
    pub yield_strength_pa: f64,
    /// Peak compressive stress (overburden + optional drag bending) at the bottom of this layer in Pa.
    pub stress_pa: f64,
    /// Minimum plastic safety factor observed across all stages when this layer is active.
    pub min_plastic_sf: f64,
    /// Buckling safety factor of the growing structure when deposition reaches this layer.
    pub buckling_sf: Option<f64>,
    /// True when `min(min_plastic_sf, buckling_sf)` is below `target_sf`.
    pub flagged: bool,
}

/// Full buildability report for a cementitious or clay print.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct BuildabilityReport {
    /// Target safety factor used for pass/fail screening.
    pub target_sf: f64,
    /// Effective boundary condition applied in the buckling solver.
    pub boundary_condition: String,
    /// Characteristic wall length or shell radius used by braced/shell models (metres), if any.
    pub characteristic_dim_m: Option<f64>,
    /// Imperfection knockdown factor applied to elastic buckling.
    pub knockdown: f64,
    /// Lateral nozzle-drag line force assumed at the top layer (N/m).
    pub nozzle_drag_n_m: f64,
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
    /// Bending stiffness per unit wall length `D = E b^3 / (12 (1 - nu^2))` (N·m) or `EI` (N·m²) for tubes.
    pub bending_stiffness_nm: f64,
    /// Axial compressive load at the bottom of this element (N/m for walls, N for tubes).
    pub axial_bottom_n_m: f64,
    /// Axial compressive load at the top of this element (N/m for walls, N for tubes).
    pub axial_top_n_m: f64,
}

#[derive(Clone, Copy, Debug)]
enum ResolvedBoundary {
    FreeWall,
    SimplySupportedWall { length_m: f64 },
    ClampedWall { length_m: f64 },
    Cylinder { radius_m: f64 },
}

impl ResolvedBoundary {
    fn label(self) -> &'static str {
        match self {
            Self::FreeWall => "free_wall",
            Self::SimplySupportedWall { .. } => "ss_wall",
            Self::ClampedWall { .. } => "clamped_wall",
            Self::Cylinder { .. } => "cylinder",
        }
    }

    fn char_dim(self) -> Option<f64> {
        match self {
            Self::FreeWall => None,
            Self::SimplySupportedWall { length_m } | Self::ClampedWall { length_m } => {
                Some(length_m)
            }
            Self::Cylinder { radius_m } => Some(radius_m),
        }
    }
}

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

/// Classical linear-elastic axial buckling stress (Pa) for a thin circular cylinder
/// (`sigma_cr = E * (t / R) / sqrt(3 * (1 - nu^2))`; ~`0.605 * E * t / R` at `nu = 0.3`).
#[must_use]
pub fn shell_local_buckling_stress_pa(e_pa: f64, thickness_m: f64, radius_m: f64, nu: f64) -> f64 {
    if radius_m <= 0.0 || thickness_m <= 0.0 {
        return f64::INFINITY;
    }
    e_pa * (thickness_m / radius_m) / (3.0 * (1.0 - nu * nu)).sqrt()
}

fn validate_options(options: &BuildabilityOptions) -> Result<(), String> {
    if !(options.knockdown.is_finite() && options.knockdown > 0.0 && options.knockdown <= 1.0) {
        return Err("knockdown factor must be finite and in (0, 1]".into());
    }
    if !options.nozzle_drag_n_m.is_finite() || options.nozzle_drag_n_m < 0.0 {
        return Err("nozzle_drag_n_m must be finite and >= 0".into());
    }
    if let Some(len) = options.wall_length_m
        && (!len.is_finite() || len <= 0.0)
    {
        return Err("wall_length_m must be finite and > 0".into());
    }
    if let Some(rad) = options.wall_radius_m
        && (!rad.is_finite() || rad <= 0.0)
    {
        return Err("wall_radius_m must be finite and > 0".into());
    }
    Ok(())
}

fn resolve_boundary(
    options: &BuildabilityOptions,
    footprint: Option<&FootprintSummary>,
    layers: &[LayerSpec],
) -> Result<ResolvedBoundary, String> {
    let fallback_len = || {
        footprint
            .map(|fp| fp.wall_length_m)
            .filter(|&l| l > 1.0e-4)
            .or_else(|| layers.first().map(|l| l.print_length_m.max(0.05)))
            .ok_or_else(|| "cannot infer wall length; pass --wall-length-mm".to_string())
    };
    let fallback_rad = || {
        footprint
            .and_then(|fp| fp.mean_radius_m)
            .filter(|&r| r > 1.0e-4)
            .ok_or_else(|| "cannot infer cylinder radius; pass --wall-radius-mm".to_string())
    };

    match options.boundary {
        BoundaryCondition::FreeWall => Ok(ResolvedBoundary::FreeWall),
        BoundaryCondition::SimplySupportedWall => Ok(ResolvedBoundary::SimplySupportedWall {
            length_m: match options.wall_length_m {
                Some(len) => len,
                None => fallback_len()?,
            },
        }),
        BoundaryCondition::ClampedWall => Ok(ResolvedBoundary::ClampedWall {
            length_m: match options.wall_length_m {
                Some(len) => len,
                None => fallback_len()?,
            },
        }),
        BoundaryCondition::Cylinder => Ok(ResolvedBoundary::Cylinder {
            radius_m: match options.wall_radius_m {
                Some(rad) => rad,
                None => fallback_rad()?,
            },
        }),
        BoundaryCondition::Auto => {
            let Some(fp) = footprint else {
                return Ok(ResolvedBoundary::FreeWall);
            };
            match fp.geometry {
                GeometryClass::ClosedCylinder => Ok(ResolvedBoundary::Cylinder {
                    radius_m: options
                        .wall_radius_m
                        .or(fp.mean_radius_m)
                        .unwrap_or(0.5 * fp.wall_length_m),
                }),
                GeometryClass::ClosedBox | GeometryClass::ClosedPolygon => {
                    Ok(ResolvedBoundary::SimplySupportedWall {
                        length_m: options.wall_length_m.unwrap_or(fp.wall_length_m),
                    })
                }
                GeometryClass::OpenWall | GeometryClass::Unknown => Ok(ResolvedBoundary::FreeWall),
            }
        }
    }
}

/// Evaluates plastic collapse and elastic buckling across all build stages.
pub fn analyze_buildability(
    material: &Material,
    layers: &[LayerSpec],
    extra_dwell_before_layer_s: &[f64],
    target_sf: f64,
    options: &BuildabilityOptions,
    footprint: Option<&FootprintSummary>,
) -> Result<BuildabilityReport, String> {
    if layers.is_empty() {
        return Err("cannot evaluate buildability on zero layers".into());
    }
    validate_options(options)?;
    let props = material
        .buildability
        .as_ref()
        .ok_or("material does not define [buildability] properties")?;
    let resolved = resolve_boundary(options, footprint, layers)?;
    let rho = material.common.density_kg_m3;
    let nu = props.poisson_ratio;
    let n = layers.len();

    let (end_times, durations) = compute_schedule(layers, extra_dwell_before_layer_s);
    let cum_h = cumulative_heights(layers);

    let mut min_plastic_per_layer = vec![f64::INFINITY; n];
    let mut buckling_per_layer = vec![None; n];
    let stride = if n <= 80 { 1 } else { n.div_ceil(40) };

    for stage in 0..n {
        let t_now = end_times[stage];
        let total_h = cum_h[stage + 1];
        for i in 0..=stage {
            let sf = stage_plastic_sf(
                layers[i].width_m,
                total_h - cum_h[i],
                t_now - end_times[i],
                rho,
                props,
                options.nozzle_drag_n_m,
            );
            min_plastic_per_layer[i] = min_plastic_per_layer[i].min(sf);
        }

        if (stage + 1) % stride == 0 || stage + 1 == n {
            let bsf = stage_buckling_sf(
                layers,
                &end_times,
                &cum_h,
                stage,
                rho,
                nu,
                props,
                resolved,
                options.knockdown,
            )?;
            buckling_per_layer[stage] = Some(bsf);
        }
    }

    Ok(summarize_buildability(
        layers,
        &end_times,
        &durations,
        &cum_h,
        &min_plastic_per_layer,
        &buckling_per_layer,
        rho,
        props,
        target_sf,
        resolved,
        options,
    ))
}

/// Finds minimal pre-layer extra pauses (`1..N`) achieving `governing_sf >= target_sf`
/// (bounded by `max_dwell_s` per layer).
pub fn optimize_buildability_dwell(
    material: &Material,
    layers: &[LayerSpec],
    target_sf: f64,
    max_dwell_s: f64,
    options: &BuildabilityOptions,
    footprint: Option<&FootprintSummary>,
) -> Result<(Vec<f64>, BuildabilityReport), String> {
    let n = layers.len();
    let zeros = vec![0.0; n];
    let baseline = analyze_buildability(material, layers, &zeros, target_sf, options, footprint)?;
    if baseline.passed || n <= 1 {
        return Ok((zeros, baseline));
    }

    match options.dwell_strategy {
        DwellStrategy::Uniform => {
            optimize_uniform(material, layers, target_sf, max_dwell_s, options, footprint)
        }
        DwellStrategy::Adaptive => {
            optimize_adaptive(material, layers, target_sf, max_dwell_s, options, footprint)
        }
    }
}

fn optimize_uniform(
    material: &Material,
    layers: &[LayerSpec],
    target_sf: f64,
    max_dwell_s: f64,
    options: &BuildabilityOptions,
    footprint: Option<&FootprintSummary>,
) -> Result<(Vec<f64>, BuildabilityReport), String> {
    let n = layers.len();
    let make_dwells = |d: f64| {
        let mut v = vec![d; n];
        v[0] = 0.0;
        v
    };

    let upper_dwells = make_dwells(max_dwell_s);
    let upper_report = analyze_buildability(
        material,
        layers,
        &upper_dwells,
        target_sf,
        options,
        footprint,
    )?;
    if !upper_report.passed {
        return Ok((upper_dwells, upper_report));
    }

    let mut lo = 0.0_f64;
    let mut hi = max_dwell_s;
    for _ in 0..22 {
        let mid = f64::midpoint(lo, hi);
        let rep = analyze_buildability(
            material,
            layers,
            &make_dwells(mid),
            target_sf,
            options,
            footprint,
        )?;
        if rep.passed {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    let rounded = (hi * 100.0).ceil() / 100.0;
    let final_dwells = make_dwells(rounded.min(max_dwell_s));
    let final_report = analyze_buildability(
        material,
        layers,
        &final_dwells,
        target_sf,
        options,
        footprint,
    )?;
    Ok((final_dwells, final_report))
}

fn optimize_adaptive(
    material: &Material,
    layers: &[LayerSpec],
    target_sf: f64,
    max_dwell_s: f64,
    options: &BuildabilityOptions,
    footprint: Option<&FootprintSummary>,
) -> Result<(Vec<f64>, BuildabilityReport), String> {
    let props = material
        .buildability
        .as_ref()
        .ok_or("material does not define [buildability] properties")?;
    let resolved = resolve_boundary(options, footprint, layers)?;
    let rho = material.common.density_kg_m3;
    let nu = props.poisson_ratio;
    let n = layers.len();
    let cum_h = cumulative_heights(layers);
    let mut dwells = vec![0.0_f64; n];

    // Check every stage up to N so early plastic collapse and top-stage buckling are both caught.
    for stage in 1..n {
        let passes = |candidate: &[f64]| -> Result<bool, String> {
            stage_passes_at(
                layers, candidate, &cum_h, stage, rho, nu, props, target_sf, resolved, options,
            )
        };
        if passes(&dwells)? {
            continue;
        }
        // First try pausing right before `stage` (ages every earlier load-bearing layer equally).
        if let Some(needed) = search_slot_dwell(&mut dwells, stage, max_dwell_s, passes)? {
            dwells[stage] = needed;
            continue;
        }
        dwells[stage] = max_dwell_s;
        // Back-fill earlier layers only if the single-layer cap was reached.
        let mut solved = false;
        for prev in (1..stage).rev() {
            if dwells[prev] >= max_dwell_s {
                continue;
            }
            if let Some(needed) = search_slot_dwell(&mut dwells, prev, max_dwell_s, passes)? {
                dwells[prev] = needed;
                solved = true;
                break;
            }
            dwells[prev] = max_dwell_s;
        }
        if !solved {
            break;
        }
    }

    let final_report =
        analyze_buildability(material, layers, &dwells, target_sf, options, footprint)?;
    Ok((dwells, final_report))
}

fn search_slot_dwell<F>(
    dwells: &mut [f64],
    slot: usize,
    max_dwell_s: f64,
    passes: F,
) -> Result<Option<f64>, String>
where
    F: Fn(&[f64]) -> Result<bool, String>,
{
    let orig = dwells[slot];
    dwells[slot] = max_dwell_s;
    let hi_ok = passes(dwells)?;
    if !hi_ok {
        dwells[slot] = orig;
        return Ok(None);
    }
    let mut lo = orig;
    let mut hi = max_dwell_s;
    for _ in 0..20 {
        let mid = f64::midpoint(lo, hi);
        dwells[slot] = mid;
        if passes(dwells)? {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    dwells[slot] = orig;
    let rounded = ((hi * 100.0).ceil() / 100.0).min(max_dwell_s);
    Ok(Some(rounded))
}

#[allow(clippy::too_many_arguments)]
fn stage_passes_at(
    layers: &[LayerSpec],
    dwells: &[f64],
    cum_h: &[f64],
    stage: usize,
    rho: f64,
    nu: f64,
    props: &BuildabilityProperties,
    target_sf: f64,
    resolved: ResolvedBoundary,
    options: &BuildabilityOptions,
) -> Result<bool, String> {
    let (end_times, _) = compute_schedule(&layers[..=stage], &dwells[..=stage]);
    let t_now = end_times[stage];
    let total_h = cum_h[stage + 1];
    for i in 0..=stage {
        let sf = stage_plastic_sf(
            layers[i].width_m,
            total_h - cum_h[i],
            t_now - end_times[i],
            rho,
            props,
            options.nozzle_drag_n_m,
        );
        if sf < target_sf {
            return Ok(false);
        }
    }
    let bsf = stage_buckling_sf(
        layers,
        &end_times,
        cum_h,
        stage,
        rho,
        nu,
        props,
        resolved,
        options.knockdown,
    )?;
    Ok(bsf >= target_sf)
}

fn compute_schedule(
    layers: &[LayerSpec],
    extra_dwell_before_layer_s: &[f64],
) -> (Vec<f64>, Vec<f64>) {
    let n = layers.len();
    let mut end_times = Vec::with_capacity(n);
    let mut durations = Vec::with_capacity(n);
    let mut clock = 0.0;
    for (i, layer) in layers.iter().enumerate() {
        let extra = extra_dwell_before_layer_s.get(i).copied().unwrap_or(0.0);
        let pre_dwell = layer.existing_dwell_s + extra;
        clock += pre_dwell + layer.duration_s;
        end_times.push(clock);
        durations.push(pre_dwell + layer.duration_s);
    }
    (end_times, durations)
}

fn compressive_stress_pa(width_m: f64, overburden_h: f64, rho: f64, nozzle_drag_n_m: f64) -> f64 {
    let dead_load = rho * GRAVITY_M_S2 * overburden_h;
    if nozzle_drag_n_m <= 0.0 || width_m <= 0.0 {
        return dead_load;
    }
    // Overturning bending stress M / S with M = F_drag * overburden_h and S = w^2 / 6.
    dead_load + 6.0 * nozzle_drag_n_m * overburden_h / (width_m * width_m)
}

fn stage_plastic_sf(
    width_m: f64,
    overburden_h: f64,
    age_s: f64,
    rho: f64,
    props: &BuildabilityProperties,
    nozzle_drag_n_m: f64,
) -> f64 {
    let stress = compressive_stress_pa(width_m, overburden_h, rho, nozzle_drag_n_m);
    if stress > 0.0 {
        uniaxial_yield_pa(props, age_s) / stress
    } else {
        f64::INFINITY
    }
}

#[allow(clippy::too_many_arguments)]
fn stage_buckling_sf(
    layers: &[LayerSpec],
    end_times: &[f64],
    cum_h: &[f64],
    stage: usize,
    rho: f64,
    nu: f64,
    props: &BuildabilityProperties,
    resolved: ResolvedBoundary,
    knockdown: f64,
) -> Result<f64, String> {
    let raw_sf = match resolved {
        ResolvedBoundary::FreeWall => {
            let elems = build_wall_elements(layers, end_times, stage, rho, nu, props);
            buckling_load_factor(&elems)?
        }
        ResolvedBoundary::SimplySupportedWall { length_m } => {
            let elems = build_wall_elements(layers, end_times, stage, rho, nu, props);
            let mut best = f64::INFINITY;
            // Minimize over transverse half-wave count m = 1..=8.
            for m in 1..=8 {
                let ky = f64::from(m) * std::f64::consts::PI / length_m;
                let lam = plate_buckling_load_factor(
                    &elems,
                    ky * ky,
                    ky.powi(4),
                    nu,
                    VerticalSupport::Cantilever,
                )?;
                best = best.min(lam);
            }
            best
        }
        ResolvedBoundary::ClampedWall { length_m } => {
            let elems = build_wall_elements(layers, end_times, stage, rho, nu, props);
            // Timoshenko-Vlasov single-lobe clamped mode Y(y) = 0.5 * (1 - cos(2 pi y / L)):
            // int(Y'^2)/int(Y^2) = 4 pi^2 / (3 L^2), int(Y''^2)/int(Y^2) = 16 pi^4 / (3 L^4).
            let pi = std::f64::consts::PI;
            let a_y = 4.0 * pi * pi / (3.0 * length_m * length_m);
            let a_yy = 16.0 * pi.powi(4) / (3.0 * length_m.powi(4));
            plate_buckling_load_factor(&elems, a_y, a_yy, nu, VerticalSupport::Cantilever)?
        }
        ResolvedBoundary::Cylinder { radius_m } => {
            let tube_elems = build_tube_elements(layers, end_times, stage, rho, radius_m, props);
            let global_sf = buckling_load_factor(&tube_elems)?;
            let t_now = end_times[stage];
            let total_h = cum_h[stage + 1];
            let mut local_sf = f64::INFINITY;
            for i in 0..=stage {
                let sigma = rho * GRAVITY_M_S2 * (total_h - cum_h[i]);
                if sigma > 0.0 {
                    let e_pa = youngs_modulus_pa(props, t_now - end_times[i]);
                    let sigma_cr =
                        shell_local_buckling_stress_pa(e_pa, layers[i].width_m, radius_m, nu);
                    local_sf = local_sf.min(sigma_cr / sigma);
                }
            }
            global_sf.min(local_sf)
        }
    };
    Ok(raw_sf * knockdown)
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
    layers: &[LayerSpec],
    end_times: &[f64],
    durations: &[f64],
    cum_h: &[f64],
    min_plastic_per_layer: &[f64],
    buckling_per_layer: &[Option<f64>],
    rho: f64,
    props: &BuildabilityProperties,
    target_sf: f64,
    resolved: ResolvedBoundary,
    options: &BuildabilityOptions,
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
            stress_pa: compressive_stress_pa(
                layers[i].width_m,
                total_h_final - cum_h[i],
                rho,
                options.nozzle_drag_n_m,
            ),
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
        boundary_condition: resolved.label().into(),
        characteristic_dim_m: resolved.char_dim(),
        knockdown: options.knockdown,
        nozzle_drag_n_m: options.nozzle_drag_n_m,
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
    let mut raw = Vec::with_capacity(active);
    let mut cumulative_above = 0.0_f64;
    for i in (0..active).rev() {
        let layer = &layers[i];
        let e = youngs_modulus_pa(props, t_now - end_times[i]);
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
    coarsen_or_subdivide(raw)
}

fn build_tube_elements(
    layers: &[LayerSpec],
    end_times: &[f64],
    top_stage: usize,
    rho: f64,
    radius_m: f64,
    props: &BuildabilityProperties,
) -> Vec<WallElement> {
    let t_now = end_times[top_stage];
    let active = top_stage + 1;
    let mut raw = Vec::with_capacity(active);
    let mut cumulative_above = 0.0_f64;
    for i in (0..active).rev() {
        let layer = &layers[i];
        let e = youngs_modulus_pa(props, t_now - end_times[i]);
        // Thin-walled circular tube: I = pi * R^3 * w, A = 2 * pi * R * w.
        let ei = e * std::f64::consts::PI * radius_m.powi(3) * layer.width_m;
        let weight_n = rho
            * GRAVITY_M_S2
            * 2.0
            * std::f64::consts::PI
            * radius_m
            * layer.width_m
            * layer.height_m;
        let axial_top = cumulative_above;
        let axial_bot = cumulative_above + weight_n;
        cumulative_above = axial_bot;
        raw.push(WallElement {
            height_m: layer.height_m,
            bending_stiffness_nm: ei,
            axial_bottom_n_m: axial_bot,
            axial_top_n_m: axial_top,
        });
    }
    raw.reverse();
    coarsen_or_subdivide(raw)
}

fn coarsen_or_subdivide(raw: Vec<WallElement>) -> Vec<WallElement> {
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
        let flex_sum: f64 = chunk
            .iter()
            .map(|e| e.height_m / e.bending_stiffness_nm)
            .sum();
        merged.push(WallElement {
            height_m: h_sum,
            bending_stiffness_nm: h_sum / flex_sum,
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
    plate_buckling_load_factor(elements, 0.0, 0.0, 0.0, VerticalSupport::Cantilever)
}

/// Computes the lowest positive bifurcation buckling load factor for a Kirchhoff plate
/// reduced to 1D along height `z` using transverse modal ratios `a_y = int(Y'^2)/int(Y^2)`
/// and `a_yy = int(Y''^2)/int(Y^2)` (`0, 0` recovers the free-wall 1D beam).
pub fn plate_buckling_load_factor(
    elements: &[WallElement],
    a_y: f64,
    a_yy: f64,
    nu: f64,
    support: VerticalSupport,
) -> Result<f64, String> {
    if elements.is_empty() {
        return Err("buckling solver requires at least one element".into());
    }
    let n_elem = elements.len();
    let total_dof = 2 * (n_elem + 1);
    let mut active_map = vec![None; total_dof];
    let mut dof = 0usize;
    for (global_idx, slot) in active_map.iter_mut().enumerate() {
        let fixed = match support {
            VerticalSupport::Cantilever => global_idx < 2,
            VerticalSupport::SimplySupportedEnds => global_idx == 0 || global_idx == total_dof - 2,
        };
        if !fixed {
            *slot = Some(dof);
            dof += 1;
        }
    }

    let mut k = vec![0.0_f64; dof * dof];
    let mut kg = vec![0.0_f64; dof * dof];

    for (e_idx, elem) in elements.iter().enumerate() {
        let (ke, kge) = element_matrices(elem, a_y, a_yy, nu);
        let map = [2 * e_idx, 2 * e_idx + 1, 2 * e_idx + 2, 2 * e_idx + 3];
        for r in 0..4 {
            let Some(gr) = active_map[map[r]] else {
                continue;
            };
            for c in 0..4 {
                let Some(gc) = active_map[map[c]] else {
                    continue;
                };
                k[gr * dof + gc] += ke[r * 4 + c];
                kg[gr * dof + gc] += kge[r * 4 + c];
            }
        }
    }

    let chol = cholesky_decompose(&k, dof)?;
    let mut mode = initial_mode(elements, &active_map, dof, support);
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

fn element_matrices(elem: &WallElement, a_y: f64, a_yy: f64, nu: f64) -> ([f64; 16], [f64; 16]) {
    let l = elem.height_m;
    let d = elem.bending_stiffness_nm;
    let mut ke = [0.0_f64; 16];
    let mut kge = [0.0_f64; 16];

    for g in 0..4 {
        let xi = GAUSS_XI[g];
        let wt = GAUSS_W[g] * l;
        let n_axial = elem.axial_bottom_n_m + (elem.axial_top_n_m - elem.axial_bottom_n_m) * xi;

        // Cubic Hermite shape functions [w1, t1, w2, t2] and derivatives w.r.t. z.
        let xi2 = xi * xi;
        let xi3 = xi2 * xi;
        let shp = [
            2.0 * xi3 - 3.0 * xi2 + 1.0,
            (xi3 - 2.0 * xi2 + xi) * l,
            -2.0 * xi3 + 3.0 * xi2,
            (xi3 - xi2) * l,
        ];
        let dn = [
            (6.0 * xi2 - 6.0 * xi) / l,
            3.0 * xi2 - 4.0 * xi + 1.0,
            (-6.0 * xi2 + 6.0 * xi) / l,
            3.0 * xi2 - 2.0 * xi,
        ];
        let d2n = [
            (12.0 * xi - 6.0) / (l * l),
            (6.0 * xi - 4.0) / l,
            (-12.0 * xi + 6.0) / (l * l),
            (6.0 * xi - 2.0) / l,
        ];

        for r in 0..4 {
            for c in 0..4 {
                let bend = d2n[r] * d2n[c];
                let plate = if a_y > 0.0 || a_yy > 0.0 {
                    a_yy * shp[r] * shp[c] - nu * a_y * (shp[r] * d2n[c] + d2n[r] * shp[c])
                        + 2.0 * (1.0 - nu) * a_y * dn[r] * dn[c]
                } else {
                    0.0
                };
                ke[r * 4 + c] += d * (bend + plate) * wt;
                kge[r * 4 + c] += n_axial * dn[r] * dn[c] * wt;
            }
        }
    }
    (ke, kge)
}

fn initial_mode(
    elements: &[WallElement],
    active_map: &[Option<usize>],
    dof: usize,
    support: VerticalSupport,
) -> Vec<f64> {
    let mut mode = vec![0.0_f64; dof];
    let total_h: f64 = elements.iter().map(|e| e.height_m).sum();
    let mut z = 0.0_f64;
    for (node, pair) in active_map.as_chunks::<2>().0.iter().enumerate() {
        if node > 0 {
            z += elements[node - 1].height_m;
        }
        let (w_val, t_val) = match support {
            VerticalSupport::Cantilever => (z * z, 2.0 * z),
            VerticalSupport::SimplySupportedEnds => {
                let k = std::f64::consts::PI / total_h.max(1.0e-9);
                ((k * z).sin(), k * (k * z).cos())
            }
        };
        if let Some(idx) = pair[0] {
            mode[idx] = w_val;
        }
        if let Some(idx) = pair[1] {
            mode[idx] = t_val;
        }
    }
    mode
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
    for i in 0..n {
        let mut sum = b[i];
        for j in 0..i {
            sum -= l[i * n + j] * x[j];
        }
        x[i] = sum / l[i * n + i];
    }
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
