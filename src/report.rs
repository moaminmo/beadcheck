//! Self-contained HTML and inline SVG report generation (no external dependencies or CDNs).

use crate::AnalysisReport;
use crate::buildability::BuildabilityReport;
use crate::thermal::ThermalReport;
use std::fmt::Write as _;

/// Renders an analysis report as a standalone HTML document with inline SVG plots.
#[must_use]
pub fn render_html(report: &AnalysisReport) -> String {
    let status_class = if report.passed { "pass" } else { "fail" };
    let status_text = if report.passed { "PASS" } else { "FLAGGED" };

    let mut out = String::with_capacity(16_384);
    out.push_str("<!doctype html><html lang=\"en\"><head><meta charset=\"utf-8\">");
    out.push_str("<meta name=\"viewport\" content=\"width=device-width,initial-scale=1\">");
    let _ = write!(
        out,
        "<title>beadcheck — {}</title>",
        esc(&report.input_name)
    );
    out.push_str(
        "<style>\
        :root{color-scheme:light dark;--bg:#f6f7f9;--card:#fff;--fg:#181c22;--muted:#5a6270;--border:#d8dde6;--ok:#157f4b;--warn:#b76e00;--bad:#b42318;--accent:#2563eb;--accent2:#7c3aed}\
        @media(prefers-color-scheme:dark){:root{--bg:#0f1216;--card:#171b22;--fg:#e6ebf2;--muted:#939ead;--border:#2b323e;--ok:#34c77b;--warn:#f5a623;--bad:#f97066;--accent:#60a5fa;--accent2:#a78bfa}}\
        *{box-sizing:border-box}body{margin:0;padding:24px;font:14px/1.5 ui-sans-serif,system-ui,-apple-system,sans-serif;background:var(--bg);color:var(--fg)}\
        main{max-width:1040px;margin:0 auto}header{display:flex;justify-content:space-between;align-items:baseline;gap:16px;flex-wrap:wrap;margin-bottom:18px}\
        h1{margin:0;font-size:20px;font-weight:650}.sub{color:var(--muted);font-size:13px}\
        .badge{padding:3px 10px;border-radius:4px;font-weight:700;font-size:12px;letter-spacing:.04em}\
        .badge.pass{background:color-mix(in srgb,var(--ok) 15%,transparent);color:var(--ok);border:1px solid var(--ok)}\
        .badge.fail{background:color-mix(in srgb,var(--bad) 15%,transparent);color:var(--bad);border:1px solid var(--bad)}\
        .grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(170px,1fr));gap:12px;margin-bottom:18px}\
        .card{background:var(--card);border:1px solid var(--border);border-radius:6px;padding:14px}\
        .k{color:var(--muted);font-size:12px;margin-bottom:4px}.v{font-size:18px;font-weight:650;font-variant-numeric:tabular-nums}\
        h2{margin:0 0 10px;font-size:15px;font-weight:600}svg{width:100%;height:auto;display:block}\
        table{width:100%;border-collapse:collapse;font-size:12.5px;font-variant-numeric:tabular-nums}\
        th,td{padding:6px 8px;border-bottom:1px solid var(--border);text-align:right}th:first-child,td:first-child,th:last-child,td:last-child{text-align:left}\
        th{color:var(--muted);font-weight:600}tr.flag td{background:color-mix(in srgb,var(--bad) 7%,transparent)}\
        footer{margin-top:18px;color:var(--muted);font-size:12px}\
        </style></head><body><main>",
    );

    let _ = write!(
        out,
        "<header><div><h1>beadcheck — {}</h1><div class=\"sub\">{} · {} layers · {:.1} mm tall · {:.1} s total</div></div><span class=\"badge {status_class}\">{status_text}</span></header>",
        esc(&report.input_name),
        esc(&report.material.display_name),
        report.toolpath.layers.len(),
        report.toolpath.total_height_m * 1000.0,
        report.toolpath.total_duration_s,
    );

    out.push_str("<section class=\"grid\">");
    if let Some(b) = &report.buildability {
        write_card(&mut out, "Governing SF", &format!("{:.2}", b.governing_sf));
        write_card(
            &mut out,
            "Min plastic SF",
            &format!("{:.2} (L{})", b.min_plastic_sf, b.min_plastic_layer + 1),
        );
        write_card(
            &mut out,
            "Min buckling SF",
            &format!("{:.2} (L{})", b.min_buckling_sf, b.min_buckling_layer + 1),
        );
        write_card(&mut out, "Target SF", &format!("{:.2}", b.target_sf));
    }
    if let Some(t) = &report.thermal {
        write_card(
            &mut out,
            "Max core T",
            &format!("{:.1} °C", t.max_core_observed_c),
        );
        write_card(
            &mut out,
            "Min mean T",
            &format!("{:.1} °C", t.min_substrate_observed_c),
        );
        write_card(
            &mut out,
            "Min surface T",
            &format!("{:.1} °C", t.min_surface_observed_c),
        );
        write_card(
            &mut out,
            "Cold / Slump",
            &format!("{} / {}", t.cold_joint_layers, t.slump_layers),
        );
    }
    out.push_str("</section>");

    if let Some(b) = &report.buildability {
        write_buildability_section(&mut out, b);
    }
    if let Some(t) = &report.thermal {
        write_thermal_section(&mut out, t);
    }

    let _ = write!(
        out,
        "<footer>Screening model only — not structural or physical-print certification. Source: {}</footer></main></body></html>",
        esc(&report.material.source),
    );
    out
}

fn write_buildability_section(out: &mut String, rep: &BuildabilityReport) {
    let _ = write!(
        out,
        "<section class=\"card\" style=\"margin-bottom:16px\"><h2>Safety Factor vs Layer (bc={}, knockdown={:.2})</h2>",
        esc(&rep.boundary_condition),
        rep.knockdown,
    );
    out.push_str(&svg_buildability(rep));
    out.push_str("</section>");
    out.push_str("<section class=\"card\"><h2>Layer Summary</h2><table><thead><tr><th>Layer</th><th>z (mm)</th><th>t (s)</th><th>E (kPa)</th><th>Yield (kPa)</th><th>Stress (kPa)</th><th>Min Plastic SF</th><th>Buckling SF</th><th>Status</th></tr></thead><tbody>");
    for layer in &rep.layers {
        let cls = if layer.flagged { " class=\"flag\"" } else { "" };
        let bsf = layer
            .buckling_sf
            .map_or_else(|| "—".to_string(), |v| format!("{v:.2}"));
        let status = if layer.flagged { "RISK" } else { "ok" };
        let _ = write!(
            out,
            "<tr{cls}><td>{}</td><td>{:.1}</td><td>{:.2}</td><td>{:.1}</td><td>{:.2}</td><td>{:.2}</td><td>{:.2}</td><td>{bsf}</td><td>{status}</td></tr>",
            layer.layer_index + 1,
            layer.z_m * 1000.0,
            layer.duration_s,
            layer.e_pa / 1000.0,
            layer.yield_strength_pa / 1000.0,
            layer.stress_pa / 1000.0,
            layer.min_plastic_sf,
        );
    }
    out.push_str("</tbody></table></section>");
}

fn write_thermal_section(out: &mut String, rep: &ThermalReport) {
    let _ = write!(
        out,
        "<section class=\"card\" style=\"margin-bottom:16px\"><h2>Substrate Temperatures Before Next Layer (°C, {} half-bead cells)</h2>",
        rep.lateral_cells
    );
    out.push_str(&svg_thermal(rep));
    out.push_str("</section>");
    out.push_str("<section class=\"card\"><h2>Layer Summary</h2><table><thead><tr><th>Layer</th><th>z (mm)</th><th>t (s)</th><th>T_core (°C)</th><th>T_mean (°C)</th><th>T_surf (°C)</th><th>T_int (°C)</th><th>t &gt; Tg (s)</th><th>Status</th></tr></thead><tbody>");
    for layer in &rep.layers {
        let is_flag = layer.status != crate::thermal::ThermalStatus::Ok;
        let cls = if is_flag { " class=\"flag\"" } else { "" };
        let tint = layer
            .interface_temp_c
            .map_or_else(|| "—".to_string(), |v| format!("{v:.1}"));
        let status = match layer.status {
            crate::thermal::ThermalStatus::Ok => "ok",
            crate::thermal::ThermalStatus::ColdJointRisk => "cold_joint_risk",
            crate::thermal::ThermalStatus::SlumpRisk => "slump_risk",
        };
        let _ = write!(
            out,
            "<tr{cls}><td>{}</td><td>{:.1}</td><td>{:.2}</td><td>{:.1}</td><td>{:.1}</td><td>{:.1}</td><td>{tint}</td><td>{:.1}</td><td>{status}</td></tr>",
            layer.layer_index + 1,
            layer.z_m * 1000.0,
            layer.duration_s,
            layer.substrate_core_temp_c,
            layer.substrate_temp_c,
            layer.substrate_surface_temp_c,
            layer.time_above_tg_s,
        );
    }
    out.push_str("</tbody></table></section>");
}

fn write_card(out: &mut String, label: &str, value: &str) {
    let _ = write!(
        out,
        "<div class=\"card\"><div class=\"k\">{}</div><div class=\"v\">{}</div></div>",
        esc(label),
        esc(value)
    );
}

fn svg_buildability(rep: &BuildabilityReport) -> String {
    let (width, height, pad_l, pad_r, pad_t, pad_b) =
        (960.0_f64, 280.0_f64, 56.0_f64, 20.0_f64, 18.0_f64, 34.0_f64);
    let plot_w = width - pad_l - pad_r;
    let plot_h = height - pad_t - pad_b;
    let count = rep.layers.len().max(1);
    let max_sf = (rep.target_sf * 2.5)
        .max(
            rep.layers
                .iter()
                .map(|layer| layer.min_plastic_sf.min(10.0))
                .fold(0.0_f64, f64::max),
        )
        .clamp(2.0, 12.0);
    let px = |idx: usize| {
        if count == 1 {
            pad_l + plot_w * 0.5
        } else {
            pad_l + (idx as f64 / (count - 1) as f64) * plot_w
        }
    };
    let py = |sf: f64| pad_t + plot_h - (sf.clamp(0.0, max_sf) / max_sf) * plot_h;

    let mut svg = format!(
        "<svg viewBox=\"0 0 {width} {height}\" role=\"img\" aria-label=\"Safety factor plot\">"
    );
    // Grid lines
    for step in 0..=4 {
        let val = max_sf * f64::from(step) / 4.0;
        let yy = py(val);
        let _ = write!(
            svg,
            "<line x1=\"{pad_l}\" y1=\"{yy:.1}\" x2=\"{}\" y2=\"{yy:.1}\" stroke=\"var(--border)\" stroke-width=\"1\"/>",
            width - pad_r
        );
        let _ = write!(
            svg,
            "<text x=\"{}\" y=\"{:.1}\" fill=\"var(--muted)\" font-size=\"11\" text-anchor=\"end\">{val:.1}</text>",
            pad_l - 8.0,
            yy + 4.0
        );
    }
    // Threshold lines
    let y_fail = py(1.0);
    let y_tgt = py(rep.target_sf);
    let _ = write!(
        svg,
        "<line x1=\"{pad_l}\" y1=\"{y_fail:.1}\" x2=\"{}\" y2=\"{y_fail:.1}\" stroke=\"var(--bad)\" stroke-dasharray=\"4 4\" stroke-width=\"1.2\"/>",
        width - pad_r
    );
    let _ = write!(
        svg,
        "<line x1=\"{pad_l}\" y1=\"{y_tgt:.1}\" x2=\"{}\" y2=\"{y_tgt:.1}\" stroke=\"var(--ok)\" stroke-dasharray=\"5 4\" stroke-width=\"1.2\"/>",
        width - pad_r
    );

    // Plastic SF curve
    let mut plastic_pts = String::new();
    let mut buckle_pts = String::new();
    for layer in &rep.layers {
        let _ = write!(
            plastic_pts,
            "{:.1},{:.1} ",
            px(layer.layer_index),
            py(layer.min_plastic_sf)
        );
        if let Some(bsf) = layer.buckling_sf {
            let _ = write!(buckle_pts, "{:.1},{:.1} ", px(layer.layer_index), py(bsf));
        }
    }
    let _ = write!(
        svg,
        "<polyline fill=\"none\" stroke=\"var(--accent)\" stroke-width=\"2\" points=\"{plastic_pts}\"/>"
    );
    if !buckle_pts.is_empty() {
        let _ = write!(
            svg,
            "<polyline fill=\"none\" stroke=\"var(--accent2)\" stroke-width=\"2\" points=\"{buckle_pts}\"/>"
        );
    }
    let _ = write!(
        svg,
        "<text x=\"{}\" y=\"{}\" fill=\"var(--muted)\" font-size=\"11\" text-anchor=\"middle\">Layer index (1..{count})</text>",
        pad_l + plot_w * 0.5,
        height - 8.0
    );
    let _ = write!(
        svg,
        "<g font-size=\"11\"><line x1=\"{pad_l}\" y1=\"10\" x2=\"{}\" y2=\"10\" stroke=\"var(--accent)\" stroke-width=\"2\"/><text x=\"{}\" y=\"13\" fill=\"var(--fg)\">Plastic SF</text><line x1=\"{}\" y1=\"10\" x2=\"{}\" y2=\"10\" stroke=\"var(--accent2)\" stroke-width=\"2\"/><text x=\"{}\" y=\"13\" fill=\"var(--fg)\">Buckling SF</text></g></svg>",
        pad_l + 18.0,
        pad_l + 24.0,
        pad_l + 100.0,
        pad_l + 118.0,
        pad_l + 124.0,
    );
    svg
}

fn svg_thermal(rep: &ThermalReport) -> String {
    let (width, height, pad_l, pad_r, pad_t, pad_b) =
        (960.0_f64, 280.0_f64, 56.0_f64, 20.0_f64, 18.0_f64, 34.0_f64);
    let plot_w = width - pad_l - pad_r;
    let plot_h = height - pad_t - pad_b;
    let count = rep.layers.len().max(1);
    let min_y = (rep
        .ambient_temp_c
        .min(rep.min_surface_observed_c)
        .min(rep.min_substrate_observed_c)
        - 10.0)
        .max(0.0);
    let max_y = rep
        .extrusion_temp_c
        .max(rep.max_core_observed_c)
        .max(rep.max_substrate_temp_c)
        + 15.0;
    let span = (max_y - min_y).max(1.0);
    let px = |idx: usize| {
        if count == 1 {
            pad_l + plot_w * 0.5
        } else {
            pad_l + (idx as f64 / (count - 1) as f64) * plot_w
        }
    };
    let py = |temp: f64| pad_t + plot_h - ((temp.clamp(min_y, max_y) - min_y) / span) * plot_h;

    let mut svg = format!(
        "<svg viewBox=\"0 0 {width} {height}\" role=\"img\" aria-label=\"Substrate temperature plot\">"
    );
    // Shaded safe thermal window
    let y_hi = py(rep.max_substrate_temp_c);
    let y_lo = py(rep.min_substrate_temp_c);
    let _ = write!(
        svg,
        "<rect x=\"{pad_l}\" y=\"{y_hi:.1}\" width=\"{plot_w:.1}\" height=\"{:.1}\" fill=\"var(--ok)\" opacity=\"0.12\"/>",
        (y_lo - y_hi).max(0.0)
    );
    for step in 0..=4 {
        let val = min_y + span * f64::from(step) / 4.0;
        let yy = py(val);
        let _ = write!(
            svg,
            "<line x1=\"{pad_l}\" y1=\"{yy:.1}\" x2=\"{}\" y2=\"{yy:.1}\" stroke=\"var(--border)\" stroke-width=\"1\"/>",
            width - pad_r
        );
        let _ = write!(
            svg,
            "<text x=\"{}\" y=\"{:.1}\" fill=\"var(--muted)\" font-size=\"11\" text-anchor=\"end\">{val:.0}</text>",
            pad_l - 8.0,
            yy + 4.0
        );
    }
    let _ = write!(
        svg,
        "<line x1=\"{pad_l}\" y1=\"{y_lo:.1}\" x2=\"{}\" y2=\"{y_lo:.1}\" stroke=\"var(--accent)\" stroke-dasharray=\"4 4\" stroke-width=\"1.2\"/>",
        width - pad_r
    );
    let _ = write!(
        svg,
        "<line x1=\"{pad_l}\" y1=\"{y_hi:.1}\" x2=\"{}\" y2=\"{y_hi:.1}\" stroke=\"var(--bad)\" stroke-dasharray=\"4 4\" stroke-width=\"1.2\"/>",
        width - pad_r
    );

    let core_pts = polyline_points(&rep.layers, &px, &py, |l| l.substrate_core_temp_c);
    let mean_pts = polyline_points(&rep.layers, &px, &py, |l| l.substrate_temp_c);
    let surf_pts = polyline_points(&rep.layers, &px, &py, |l| l.substrate_surface_temp_c);
    let _ = write!(
        svg,
        "<polyline fill=\"none\" stroke=\"var(--bad)\" stroke-dasharray=\"5 3\" stroke-width=\"1.8\" points=\"{core_pts}\"/>\
        <polyline fill=\"none\" stroke=\"var(--accent2)\" stroke-width=\"2\" points=\"{mean_pts}\"/>\
        <polyline fill=\"none\" stroke=\"var(--accent)\" stroke-width=\"1.8\" points=\"{surf_pts}\"/>\
        <text x=\"{}\" y=\"{}\" fill=\"var(--muted)\" font-size=\"11\" text-anchor=\"middle\">Layer index (1..{count}) · shaded band = [{:.0}, {:.0}] °C</text>\
        <g font-size=\"11\">\
        <line x1=\"{pad_l}\" y1=\"10\" x2=\"{}\" y2=\"10\" stroke=\"var(--bad)\" stroke-dasharray=\"5 3\" stroke-width=\"1.8\"/>\
        <text x=\"{}\" y=\"13\" fill=\"var(--fg)\">Core T</text>\
        <line x1=\"{}\" y1=\"10\" x2=\"{}\" y2=\"10\" stroke=\"var(--accent2)\" stroke-width=\"2\"/>\
        <text x=\"{}\" y=\"13\" fill=\"var(--fg)\">Mean T</text>\
        <line x1=\"{}\" y1=\"10\" x2=\"{}\" y2=\"10\" stroke=\"var(--accent)\" stroke-width=\"1.8\"/>\
        <text x=\"{}\" y=\"13\" fill=\"var(--fg)\">Surface T</text>\
        </g></svg>",
        pad_l + plot_w * 0.5,
        height - 8.0,
        rep.min_substrate_temp_c,
        rep.max_substrate_temp_c,
        pad_l + 18.0,
        pad_l + 24.0,
        pad_l + 78.0,
        pad_l + 96.0,
        pad_l + 102.0,
        pad_l + 160.0,
        pad_l + 178.0,
        pad_l + 184.0,
    );
    svg
}

fn polyline_points<FX, FY, FV>(
    layers: &[crate::thermal::ThermalLayerResult],
    px: &FX,
    py: &FY,
    val: FV,
) -> String
where
    FX: Fn(usize) -> f64,
    FY: Fn(f64) -> f64,
    FV: Fn(&crate::thermal::ThermalLayerResult) -> f64,
{
    let mut pts = String::new();
    for layer in layers {
        let _ = write!(pts, "{:.1},{:.1} ", px(layer.layer_index), py(val(layer)));
    }
    pts
}

fn esc(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for ch in s.chars() {
        match ch {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            '\'' => out.push_str("&#39;"),
            _ => out.push(ch),
        }
    }
    out
}
