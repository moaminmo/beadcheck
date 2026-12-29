//! Command-line entry point for `beadcheck`.

use beadcheck::material::{Material, MaterialFamily};
use beadcheck::report::render_html;
use beadcheck::thermal::ThermalOverrides;
use beadcheck::toolpath::{InputFormat, Toolpath, ToolpathOptions, inject_gcode_dwells};
use beadcheck::{AnalysisReport, analyze, optimize_schedule};
use clap::{Parser, Subcommand};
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

#[derive(Subcommand)]
enum Command {
    /// List bundled material presets and their literature sources.
    Materials,

    /// Screen a G-code, COMPAS FAB JSON, or `RoboDK` CSV toolpath.
    Check {
        /// Path to `.gcode`, COMPAS FAB `.json`, or `RoboDK` `.csv`.
        input: PathBuf,
        /// Built-in preset name or path to a custom material TOML file.
        #[arg(long)]
        material: String,
        /// Target safety factor for cementitious/clay buildability checks.
        #[arg(long, default_value_t = 1.5)]
        target_sf: f64,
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
        /// Write machine-readable JSON report to this path.
        #[arg(long)]
        json: Option<PathBuf>,
        /// Write standalone HTML report with inline SVG plots to this path.
        #[arg(long)]
        html: Option<PathBuf>,
    },

    /// Insert minimal per-layer `G4 S...` dwells into a G-code file to fix buildability or slump flags.
    FixGcode {
        /// Input G-code file.
        input: PathBuf,
        /// Built-in preset name or path to a custom material TOML file.
        #[arg(long)]
        material: String,
        /// Destination path for the adjusted G-code.
        #[arg(long, short)]
        output: PathBuf,
        /// Target safety factor for cementitious/clay buildability checks.
        #[arg(long, default_value_t = 1.5)]
        target_sf: f64,
        /// Maximum pause allowed before any single layer (seconds).
        #[arg(long, default_value_t = 300.0)]
        max_dwell_s: f64,
        /// Override bead width in mm.
        #[arg(long)]
        bead_width_mm: Option<f64>,
        /// Override nominal layer height in mm.
        #[arg(long)]
        layer_height_mm: Option<f64>,
        /// Fallback motion speed in mm/s if the toolpath omits explicit speeds.
        #[arg(long)]
        fallback_speed_mm_s: Option<f64>,
        /// Override ambient air temperature (°C).
        #[arg(long)]
        ambient_c: Option<f64>,
        /// Override build-plate temperature (°C).
        #[arg(long)]
        bed_c: Option<f64>,
        /// Override extrusion temperature (°C).
        #[arg(long)]
        extrude_c: Option<f64>,
        /// Write post-fix JSON report to this path.
        #[arg(long)]
        json: Option<PathBuf>,
        /// Write post-fix standalone HTML report to this path.
        #[arg(long)]
        html: Option<PathBuf>,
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
        Command::Check {
            input,
            material,
            target_sf,
            bead_width_mm,
            layer_height_mm,
            fallback_speed_mm_s,
            ambient_c,
            bed_c,
            extrude_c,
            json,
            html,
        } => {
            let opts = make_toolpath_options(bead_width_mm, layer_height_mm, fallback_speed_mm_s);
            let overrides = ThermalOverrides {
                extrusion_temp_c: extrude_c,
                bed_temp_c: bed_c,
                ambient_temp_c: ambient_c,
            };
            run_check(
                &input,
                &material,
                target_sf,
                opts,
                overrides,
                json.as_ref(),
                html.as_ref(),
            )
        }
        Command::FixGcode {
            input,
            material,
            output,
            target_sf,
            max_dwell_s,
            bead_width_mm,
            layer_height_mm,
            fallback_speed_mm_s,
            ambient_c,
            bed_c,
            extrude_c,
            json,
            html,
        } => {
            let opts = make_toolpath_options(bead_width_mm, layer_height_mm, fallback_speed_mm_s);
            let overrides = ThermalOverrides {
                extrusion_temp_c: extrude_c,
                bed_temp_c: bed_c,
                ambient_temp_c: ambient_c,
            };
            run_fix_gcode(
                &input,
                &material,
                &output,
                target_sf,
                max_dwell_s,
                opts,
                overrides,
                json.as_ref(),
                html.as_ref(),
            )
        }
    }
}

fn make_toolpath_options(
    bead_width_mm: Option<f64>,
    layer_height_mm: Option<f64>,
    fallback_speed_mm_s: Option<f64>,
) -> ToolpathOptions {
    ToolpathOptions {
        bead_width_m: bead_width_mm.map(|v| v * 1.0e-3),
        layer_height_m: layer_height_mm.map(|v| v * 1.0e-3),
        fallback_speed_m_s: fallback_speed_mm_s.map(|v| v * 1.0e-3),
    }
}

fn run_check(
    input: &Path,
    material: &str,
    target_sf: f64,
    opts: ToolpathOptions,
    overrides: ThermalOverrides,
    json: Option<&PathBuf>,
    html: Option<&PathBuf>,
) -> Result<bool, String> {
    let mat = Material::load(material)?;
    let tp = Toolpath::load(
        input,
        mat.common.default_bead_width_m,
        mat.common.default_layer_height_m,
        opts,
    )?;
    let name = input
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("toolpath");
    let rep = analyze(name, &mat, &tp, target_sf, overrides)?;
    write_outputs(&rep, json, html)?;
    print_summary(&rep);
    Ok(rep.passed)
}

#[allow(clippy::too_many_arguments)]
fn run_fix_gcode(
    input: &Path,
    material: &str,
    output: &Path,
    target_sf: f64,
    max_dwell_s: f64,
    opts: ToolpathOptions,
    overrides: ThermalOverrides,
    json: Option<&PathBuf>,
    html: Option<&PathBuf>,
) -> Result<bool, String> {
    let mat = Material::load(material)?;
    let raw = fs::read_to_string(input)
        .map_err(|err| format!("failed to read '{}': {err}", input.display()))?;
    let tp = Toolpath::load(
        input,
        mat.common.default_bead_width_m,
        mat.common.default_layer_height_m,
        opts,
    )?;
    if tp.format != InputFormat::Gcode {
        return Err("fix-gcode only supports G-code inputs".into());
    }
    let name = input
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("toolpath");
    let (dwells, rep) = optimize_schedule(name, &mat, &tp, target_sf, max_dwell_s, overrides)?;
    let patched = inject_gcode_dwells(&raw, &tp, &dwells);
    fs::write(output, patched)
        .map_err(|err| format!("failed to write '{}': {err}", output.display()))?;
    let injected_count = dwells.iter().filter(|&&d| d > 1.0e-3).count();
    let added_total: f64 = dwells.iter().sum();
    println!(
        "Wrote {} ({injected_count} dwell insertions, +{added_total:.1} s total)",
        output.display()
    );
    write_outputs(&rep, json, html)?;
    print_summary(&rep);
    Ok(rep.passed)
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
    if let Some(b) = &rep.buildability {
        println!(
            "  plastic SF min:  {:.2} (layer {})",
            b.min_plastic_sf,
            b.min_plastic_layer + 1
        );
        println!(
            "  buckling SF min: {:.2} (layer {}, bc={})",
            b.min_buckling_sf,
            b.min_buckling_layer + 1,
            b.boundary_condition
        );
        if !b.passed {
            println!(
                "  governing mode:  {:?} (target SF {:.2})",
                b.governing_mode, b.target_sf
            );
        }
    }
    if let Some(t) = &rep.thermal {
        println!(
            "  substrate T:     {:.1} .. {:.1} C (window [{:.0}, {:.0}] C, Tg={:.0} C)",
            t.min_substrate_observed_c,
            t.max_substrate_observed_c,
            t.min_substrate_temp_c,
            t.max_substrate_temp_c,
            t.glass_transition_c,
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
