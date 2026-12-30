//! Command-line entry point for `beadcheck`.

use beadcheck::buildability::{BoundaryCondition, BuildabilityOptions, DwellStrategy};
use beadcheck::calibrate::{calibrate_buildability_from_csv, calibrate_thermal_from_csv};
use beadcheck::material::{Material, MaterialFamily};
use beadcheck::report::render_html;
use beadcheck::thermal::ThermalOverrides;
use beadcheck::toolpath::{InputFormat, Toolpath, ToolpathOptions, inject_gcode_dwells};
use beadcheck::{AnalysisReport, analyze, optimize_schedule};
use clap::{Args, Parser, Subcommand, ValueEnum};
use std::fs;
use std::path::{Path, PathBuf};
use std::process::ExitCode;

#[derive(Parser)]
#[command(
    name = "beadcheck",
    version,
    about = "Pre-print buildability and thermal screening for robotic and large-format 3D printing."
)]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Clone, Copy, ValueEnum)]
enum BcArg {
    FreeWall,
    SsWall,
    ClampedWall,
    Cylinder,
    Auto,
}

impl From<BcArg> for BoundaryCondition {
    fn from(arg: BcArg) -> Self {
        match arg {
            BcArg::FreeWall => Self::FreeWall,
            BcArg::SsWall => Self::SimplySupportedWall,
            BcArg::ClampedWall => Self::ClampedWall,
            BcArg::Cylinder => Self::Cylinder,
            BcArg::Auto => Self::Auto,
        }
    }
}

#[derive(Clone, Copy, ValueEnum)]
enum DwellStrategyArg {
    Adaptive,
    Uniform,
}

impl From<DwellStrategyArg> for DwellStrategy {
    fn from(arg: DwellStrategyArg) -> Self {
        match arg {
            DwellStrategyArg::Adaptive => Self::Adaptive,
            DwellStrategyArg::Uniform => Self::Uniform,
        }
    }
}

#[derive(Args)]
struct SharedSolveArgs {
    /// Built-in preset name or path to a custom material TOML file.
    #[arg(long)]
    material: String,
    /// Target safety factor for cementitious/clay buildability checks.
    #[arg(long, default_value_t = 1.5)]
    target_sf: f64,
    /// Buckling boundary condition (`free-wall` is the strictest lower bound).
    #[arg(long, value_enum, default_value_t = BcArg::FreeWall)]
    bc: BcArg,
    /// Override wall panel length (mm) for `ss-wall` or `clamped-wall`.
    #[arg(long)]
    wall_length_mm: Option<f64>,
    /// Override mean shell radius (mm) for `cylinder`.
    #[arg(long)]
    wall_radius_mm: Option<f64>,
    /// Imperfection knockdown factor in `(0, 1]` applied to elastic buckling.
    #[arg(long, default_value_t = 1.0)]
    knockdown: f64,
    /// Optional lateral nozzle-drag line force at top layer (N/m).
    #[arg(long, default_value_t = 0.0)]
    nozzle_drag_n_m: f64,
    /// Override bead width in mm.
    #[arg(long)]
    bead_width_mm: Option<f64>,
    /// Override nominal layer height in mm.
    #[arg(long)]
    layer_height_mm: Option<f64>,
    /// Fallback motion speed in mm/s if the toolpath omits explicit speeds.
    #[arg(long)]
    fallback_speed_mm_s: Option<f64>,
    /// Override ambient air temperature (°C) for polymer thermal checks.
    #[arg(long)]
    ambient_c: Option<f64>,
    /// Override build-plate temperature (°C) for polymer thermal checks.
    #[arg(long)]
    bed_c: Option<f64>,
    /// Override extrusion temperature (°C) for polymer thermal checks.
    #[arg(long)]
    extrude_c: Option<f64>,
    /// Horizontal finite-volume cells across the symmetric half-bead `[0, w/2]` (`1` = lumped 1D).
    #[arg(long, default_value_t = 5)]
    lateral_cells: usize,
    /// Write machine-readable JSON report to this path.
    #[arg(long)]
    json: Option<PathBuf>,
    /// Write standalone HTML report with inline SVG plots to this path.
    #[arg(long)]
    html: Option<PathBuf>,
}

#[derive(Subcommand)]
enum Command {
    /// List bundled material presets and their literature sources.
    Materials,

    /// Screen a G-code, COMPAS FAB JSON, or `RoboDK` CSV toolpath.
    Check {
        /// Path to `.gcode`, COMPAS FAB `.json`, or `RoboDK` `.csv`.
        input: PathBuf,
        #[command(flatten)]
        args: SharedSolveArgs,
    },

    /// Insert minimal per-layer `G4 S...` dwells into a G-code file to fix buildability or slump flags.
    FixGcode {
        /// Input G-code file.
        input: PathBuf,
        /// Destination path for the adjusted G-code.
        #[arg(long, short)]
        output: PathBuf,
        /// Maximum pause allowed before any single layer (seconds).
        #[arg(long, default_value_t = 300.0)]
        max_dwell_s: f64,
        /// Dwell allocation strategy for cementitious/clay buildability.
        #[arg(long, value_enum, default_value_t = DwellStrategyArg::Adaptive)]
        dwell_strategy: DwellStrategyArg,
        #[command(flatten)]
        args: SharedSolveArgs,
    },

    /// Fit a material TOML preset from lab compression/shear tables or IR cooling curves.
    Calibrate {
        #[command(subcommand)]
        kind: CalibrateCommand,
    },
}

#[derive(Subcommand)]
enum CalibrateCommand {
    /// Fit early-age linear `E(t)` and `c(t)` / `tau_0(t)` from an `age_s,e_kpa,c_kpa` (or `yield_kpa`) CSV.
    Buildability {
        /// Input CSV measurement table.
        input: PathBuf,
        /// Base preset name or TOML file to clone and update.
        #[arg(long)]
        material: String,
        /// Output path for the calibrated material TOML.
        #[arg(long, short)]
        output: PathBuf,
    },

    /// Fit convection `h_conv` (and optionally `k_x`) from a single-bead `time_s,temp_c` IR cooling CSV.
    Thermal {
        /// Input CSV cooling curve (`time_s,temp_c`).
        input: PathBuf,
        /// Base polymer preset name or TOML file to clone and update.
        #[arg(long)]
        material: String,
        /// Output path for the calibrated material TOML.
        #[arg(long, short)]
        output: PathBuf,
        /// Measured bead width in mm (defaults to base preset).
        #[arg(long)]
        bead_width_mm: Option<f64>,
        /// Measured layer height in mm (defaults to base preset).
        #[arg(long)]
        layer_height_mm: Option<f64>,
        /// Override ambient temperature (°C).
        #[arg(long)]
        ambient_c: Option<f64>,
        /// Override bed temperature (°C).
        #[arg(long)]
        bed_c: Option<f64>,
        /// Override initial extrusion temperature (°C).
        #[arg(long)]
        extrude_c: Option<f64>,
        /// Horizontal half-bead cells used during fitting.
        #[arg(long, default_value_t = 5)]
        lateral_cells: usize,
        /// Fit only `h_conv` and hold `k_x` fixed.
        #[arg(long)]
        fit_h_only: bool,
    },
}

fn main() -> ExitCode {
    let cli = Cli::parse();
    match run(cli) {
        Ok(passed) => {
            if passed {
                ExitCode::SUCCESS
            } else {
                ExitCode::from(1)
            }
        }
        Err(msg) => {
            eprintln!("error: {msg}");
            ExitCode::from(2)
        }
    }
}

fn run(cli: Cli) -> Result<bool, String> {
    match cli.command {
        Command::Materials => {
            for m in Material::built_ins() {
                let family = match m.family {
                    MaterialFamily::Cementitious => "cementitious",
                    MaterialFamily::Polymer => "polymer",
                };
                let tag = if m.illustrative {
                    " [illustrative]"
                } else {
                    ""
                };
                println!("{:<22} {:<13} {}{tag}", m.name, family, m.display_name);
                println!("  source: {}", m.source);
            }
            Ok(true)
        }
        Command::Check { input, args } => run_check(&input, &args),
        Command::FixGcode {
            input,
            output,
            max_dwell_s,
            dwell_strategy,
            args,
        } => run_fix_gcode(&input, &output, max_dwell_s, dwell_strategy.into(), &args),
        Command::Calibrate { kind } => run_calibrate(kind),
    }
}

fn build_options_from_args(args: &SharedSolveArgs, strategy: DwellStrategy) -> BuildabilityOptions {
    BuildabilityOptions {
        boundary: args.bc.into(),
        wall_length_m: args.wall_length_mm.map(|v| v * 1.0e-3),
        wall_radius_m: args.wall_radius_mm.map(|v| v * 1.0e-3),
        knockdown: args.knockdown,
        nozzle_drag_n_m: args.nozzle_drag_n_m,
        dwell_strategy: strategy,
    }
}

fn toolpath_options_from_args(args: &SharedSolveArgs) -> ToolpathOptions {
    ToolpathOptions {
        bead_width_m: args.bead_width_mm.map(|v| v * 1.0e-3),
        layer_height_m: args.layer_height_mm.map(|v| v * 1.0e-3),
        fallback_speed_m_s: args.fallback_speed_mm_s.map(|v| v * 1.0e-3),
    }
}

fn thermal_overrides_from_args(args: &SharedSolveArgs) -> ThermalOverrides {
    ThermalOverrides {
        extrusion_temp_c: args.extrude_c,
        bed_temp_c: args.bed_c,
        ambient_temp_c: args.ambient_c,
        lateral_cells: Some(args.lateral_cells),
    }
}

fn run_check(input: &Path, args: &SharedSolveArgs) -> Result<bool, String> {
    let mat = Material::load(&args.material)?;
    let tp = Toolpath::load(
        input,
        mat.common.default_bead_width_m,
        mat.common.default_layer_height_m,
        toolpath_options_from_args(args),
    )?;
    let name = input
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("toolpath");
    let build_opts = build_options_from_args(args, DwellStrategy::Adaptive);
    let rep = analyze(
        name,
        &mat,
        &tp,
        args.target_sf,
        &build_opts,
        thermal_overrides_from_args(args),
    )?;
    write_outputs(&rep, args.json.as_ref(), args.html.as_ref())?;
    print_summary(&rep);
    Ok(rep.passed)
}

fn run_fix_gcode(
    input: &Path,
    output: &Path,
    max_dwell_s: f64,
    dwell_strategy: DwellStrategy,
    args: &SharedSolveArgs,
) -> Result<bool, String> {
    let mat = Material::load(&args.material)?;
    let raw = fs::read_to_string(input)
        .map_err(|err| format!("failed to read '{}': {err}", input.display()))?;
    let tp = Toolpath::load(
        input,
        mat.common.default_bead_width_m,
        mat.common.default_layer_height_m,
        toolpath_options_from_args(args),
    )?;
    if tp.format != InputFormat::Gcode {
        return Err("fix-gcode only supports G-code inputs".into());
    }
    let name = input
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("toolpath");
    let build_opts = build_options_from_args(args, dwell_strategy);
    let (dwells, rep) = optimize_schedule(
        name,
        &mat,
        &tp,
        args.target_sf,
        max_dwell_s,
        &build_opts,
        thermal_overrides_from_args(args),
    )?;
    let patched = inject_gcode_dwells(&raw, &tp, &dwells);
    fs::write(output, patched)
        .map_err(|err| format!("failed to write '{}': {err}", output.display()))?;
    let injected_count = dwells.iter().filter(|&&d| d > 1.0e-3).count();
    let added_total: f64 = dwells.iter().sum();
    println!(
        "Wrote {} ({injected_count} dwell insertions, +{added_total:.1} s total)",
        output.display()
    );
    write_outputs(&rep, args.json.as_ref(), args.html.as_ref())?;
    print_summary(&rep);
    Ok(rep.passed)
}

fn run_calibrate(kind: CalibrateCommand) -> Result<bool, String> {
    match kind {
        CalibrateCommand::Buildability {
            input,
            material,
            output,
        } => {
            let base = Material::load(&material)?;
            let csv = fs::read_to_string(&input)
                .map_err(|err| format!("failed to read '{}': {err}", input.display()))?;
            let (calibrated, summary) = calibrate_buildability_from_csv(&base, &csv)?;
            fs::write(&output, calibrated.to_toml_string()?)
                .map_err(|err| format!("failed to write '{}': {err}", output.display()))?;
            println!("Wrote {} ({} rows)", output.display(), summary.samples);
            for note in &summary.notes {
                println!("  {note}");
            }
            Ok(true)
        }
        CalibrateCommand::Thermal {
            input,
            material,
            output,
            bead_width_mm,
            layer_height_mm,
            ambient_c,
            bed_c,
            extrude_c,
            lateral_cells,
            fit_h_only,
        } => {
            let base = Material::load(&material)?;
            let csv = fs::read_to_string(&input)
                .map_err(|err| format!("failed to read '{}': {err}", input.display()))?;
            let width_m = bead_width_mm.map_or(base.common.default_bead_width_m, |v| v * 1.0e-3);
            let height_m =
                layer_height_mm.map_or(base.common.default_layer_height_m, |v| v * 1.0e-3);
            let overrides = ThermalOverrides {
                extrusion_temp_c: extrude_c,
                bed_temp_c: bed_c,
                ambient_temp_c: ambient_c,
                lateral_cells: Some(lateral_cells),
            };
            let (calibrated, summary) =
                calibrate_thermal_from_csv(&base, &csv, width_m, height_m, overrides, fit_h_only)?;
            fs::write(&output, calibrated.to_toml_string()?)
                .map_err(|err| format!("failed to write '{}': {err}", output.display()))?;
            println!("Wrote {} ({} points)", output.display(), summary.samples);
            for note in &summary.notes {
                println!("  {note}");
            }
            Ok(true)
        }
    }
}

fn write_outputs(
    rep: &AnalysisReport,
    json: Option<&PathBuf>,
    html: Option<&PathBuf>,
) -> Result<(), String> {
    if let Some(path) = json {
        let content = serde_json::to_string_pretty(rep)
            .map_err(|err| format!("failed to serialize JSON: {err}"))?;
        fs::write(path, content)
            .map_err(|err| format!("failed to write '{}': {err}", path.display()))?;
    }
    if let Some(path) = html {
        fs::write(path, render_html(rep))
            .map_err(|err| format!("failed to write '{}': {err}", path.display()))?;
    }
    Ok(())
}

fn print_summary(rep: &AnalysisReport) {
    let status = if rep.passed { "PASS" } else { "FLAGGED" };
    println!(
        "[{status}] {} | {} | {} layers | {:.1} mm | {:.1} s",
        rep.input_name,
        rep.material.name,
        rep.toolpath.layers.len(),
        rep.toolpath.total_height_m * 1000.0,
        rep.toolpath.total_duration_s,
    );
    if let Some(fp) = &rep.toolpath.footprint {
        let geom = format!("{:?}", fp.geometry);
        if let Some(rad) = fp.mean_radius_m
            && fp.geometry == beadcheck::toolpath::GeometryClass::ClosedCylinder
        {
            println!("  footprint:       {geom} (R={:.1} mm)", rad * 1000.0);
        } else {
            println!(
                "  footprint:       {geom} ({:.1} x {:.1} mm)",
                fp.bbox_size_m[0] * 1000.0,
                fp.bbox_size_m[1] * 1000.0,
            );
        }
    }
    if let Some(b) = &rep.buildability {
        println!(
            "  plastic SF min:  {:.2} (layer {})",
            b.min_plastic_sf,
            b.min_plastic_layer + 1
        );
        let dim = b
            .characteristic_dim_m
            .map_or_else(String::new, |d| format!(", dim={:.1} mm", d * 1000.0));
        println!(
            "  buckling SF min: {:.2} (layer {}, bc={}{dim}, k={:.2})",
            b.min_buckling_sf,
            b.min_buckling_layer + 1,
            b.boundary_condition,
            b.knockdown,
        );
        if b.nozzle_drag_n_m > 0.0 {
            println!("  nozzle drag:     {:.2} N/m", b.nozzle_drag_n_m);
        }
        if !b.passed {
            println!(
                "  governing mode:  {:?} (target SF {:.2})",
                b.governing_mode, b.target_sf
            );
        }
    }
    if let Some(t) = &rep.thermal {
        println!(
            "  2D thermal:      {} half-bead cells | core max {:.1} C | mean {:.1}..{:.1} C | surf min {:.1} C",
            t.lateral_cells,
            t.max_core_observed_c,
            t.min_substrate_observed_c,
            t.max_substrate_observed_c,
            t.min_surface_observed_c,
        );
        if t.cold_joint_layers > 0 {
            println!(
                "  cold-joint risk: {} layers (dwell cannot fix cooling; print faster, raise ambient, or lower layer height)",
                t.cold_joint_layers
            );
        }
        if t.slump_layers > 0 {
            println!(
                "  slump risk:      {} layers (run fix-gcode to insert cooling dwells)",
                t.slump_layers
            );
        }
    }
    for note in &rep.toolpath.notes {
        println!("  note: {note}");
    }
}
