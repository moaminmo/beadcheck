//! Pre-print process-physics screening and dwell optimization for robotic and large-format 3D printing.

pub mod buildability;
pub mod calibrate;
pub mod material;
pub mod report;
pub mod thermal;
pub mod toolpath;

use buildability::{
    BuildabilityOptions, BuildabilityReport, analyze_buildability, optimize_buildability_dwell,
};
use material::{Material, MaterialFamily};
use serde::{Deserialize, Serialize};
use thermal::{ThermalOverrides, ThermalReport, analyze_thermal, optimize_thermal_dwell};
use toolpath::Toolpath;

/// Combined screening report emitted as JSON or rendered to HTML.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct AnalysisReport {
    /// Input file name or identifier.
    pub input_name: String,
    /// Material definition used for the run.
    pub material: Material,
    /// Normalized SI toolpath summary.
    pub toolpath: Toolpath,
    /// Cementitious/clay buildability results, when applicable.
    pub buildability: Option<BuildabilityReport>,
    /// Polymer/LFAM transient thermal results, when applicable.
    pub thermal: Option<ThermalReport>,
    /// Optional per-layer extra dwell seconds injected before each layer (`0..N`).
    pub injected_dwell_s: Option<Vec<f64>>,
    /// True when all applicable checks passed.
    pub passed: bool,
}

/// Evaluates the appropriate physics solver for the given material and toolpath.
pub fn analyze(
    input_name: impl Into<String>,
    material: &Material,
    toolpath: &Toolpath,
    target_sf: f64,
    build_options: &BuildabilityOptions,
    thermal_overrides: ThermalOverrides,
) -> Result<AnalysisReport, String> {
    if !target_sf.is_finite() || target_sf <= 0.0 {
        return Err("target_sf must be finite and > 0".into());
    }
    let zeros = vec![0.0; toolpath.layers.len()];
    match material.family {
        MaterialFamily::Cementitious => {
            let b = analyze_buildability(
                material,
                &toolpath.layers,
                &zeros,
                target_sf,
                build_options,
                toolpath.footprint.as_ref(),
            )?;
            let passed = b.passed;
            Ok(AnalysisReport {
                input_name: input_name.into(),
                material: material.clone(),
                toolpath: toolpath.clone(),
                buildability: Some(b),
                thermal: None,
                injected_dwell_s: None,
                passed,
            })
        }
        MaterialFamily::Polymer => {
            let merged = merge_gcode_temps(toolpath, thermal_overrides);
            let t = analyze_thermal(material, &toolpath.layers, &zeros, merged)?;
            let passed = t.passed;
            Ok(AnalysisReport {
                input_name: input_name.into(),
                material: material.clone(),
                toolpath: toolpath.clone(),
                buildability: None,
                thermal: Some(t),
                injected_dwell_s: None,
                passed,
            })
        }
    }
}

/// Computes minimal per-layer dwell pauses (`G4`) to meet buildability or slump thresholds.
pub fn optimize_schedule(
    input_name: impl Into<String>,
    material: &Material,
    toolpath: &Toolpath,
    target_sf: f64,
    max_dwell_s: f64,
    build_options: &BuildabilityOptions,
    thermal_overrides: ThermalOverrides,
) -> Result<(Vec<f64>, AnalysisReport), String> {
    if !max_dwell_s.is_finite() || max_dwell_s <= 0.0 {
        return Err("max_dwell_s must be finite and > 0".into());
    }
    match material.family {
        MaterialFamily::Cementitious => {
            let (dwells, b) = optimize_buildability_dwell(
                material,
                &toolpath.layers,
                target_sf,
                max_dwell_s,
                build_options,
                toolpath.footprint.as_ref(),
            )?;
            let passed = b.passed;
            let mut adjusted_tp = toolpath.clone();
            adjusted_tp.total_duration_s += dwells.iter().sum::<f64>();
            let report = AnalysisReport {
                input_name: input_name.into(),
                material: material.clone(),
                toolpath: adjusted_tp,
                buildability: Some(b),
                thermal: None,
                injected_dwell_s: Some(dwells.clone()),
                passed,
            };
            Ok((dwells, report))
        }
        MaterialFamily::Polymer => {
            let merged = merge_gcode_temps(toolpath, thermal_overrides);
            let (dwells, t) =
                optimize_thermal_dwell(material, &toolpath.layers, merged, max_dwell_s)?;
            let passed = t.passed;
            let mut adjusted_tp = toolpath.clone();
            adjusted_tp.total_duration_s += dwells.iter().sum::<f64>();
            let report = AnalysisReport {
                input_name: input_name.into(),
                material: material.clone(),
                toolpath: adjusted_tp,
                buildability: None,
                thermal: Some(t),
                injected_dwell_s: Some(dwells.clone()),
                passed,
            };
            Ok((dwells, report))
        }
    }
}

const fn merge_gcode_temps(tp: &Toolpath, overrides: ThermalOverrides) -> ThermalOverrides {
    ThermalOverrides {
        extrusion_temp_c: match overrides.extrusion_temp_c {
            Some(v) => Some(v),
            None => tp.extrusion_temp_c,
        },
        bed_temp_c: match overrides.bed_temp_c {
            Some(v) => Some(v),
            None => tp.bed_temp_c,
        },
        ambient_temp_c: overrides.ambient_temp_c,
        lateral_cells: overrides.lateral_cells,
    }
}
