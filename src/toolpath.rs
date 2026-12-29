//! Toolpath ingestion (G-code, COMPAS FAB JSON, `RoboDK` CSV) normalized to SI units.

use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::fs;
use std::path::Path;

/// Detected input format.
#[derive(Clone, Copy, Debug, Eq, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum InputFormat {
    /// Marlin / `RepRap` / Klipper style G-code.
    Gcode,
    /// `varjam-compas-fab-handoff/1` JSON frame stream.
    CompasFabJson,
    /// `RoboDK` CSV waypoint table as emitted by Varjam.
    RobodkCsv,
}

/// Summary of one printed layer in SI units.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct LayerSpec {
    /// Zero-based sequential layer index.
    pub index: usize,
    /// Layer top Z coordinate in metres.
    pub z_m: f64,
    /// Nominal layer height in metres.
    pub height_m: f64,
    /// Nominal bead width in metres.
    pub width_m: f64,
    /// Extrusion path length in metres.
    pub print_length_m: f64,
    /// Non-extruding travel length in metres.
    pub travel_length_m: f64,
    /// Active motion duration spent executing this layer (plus any mid-layer dwells) in seconds.
    pub duration_s: f64,
    /// Dwell time immediately preceding this layer's first extruding move in seconds.
    pub existing_dwell_s: f64,
    /// Cumulative clock time when this layer finishes depositing (seconds).
    pub end_time_s: f64,
    /// Zero-based source line index where the first extruding move of this layer appears (G-code only).
    pub start_line: Option<usize>,
}

/// Normalized toolpath summary used by both physics solvers.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Toolpath {
    /// Source file format.
    pub format: InputFormat,
    /// Ordered printed layers from bottom to top.
    pub layers: Vec<LayerSpec>,
    /// Total print height in metres.
    pub total_height_m: f64,
    /// Total duration including existing dwells in seconds.
    pub total_duration_s: f64,
    /// Extrusion temperature observed in toolpath metadata (°C), if present.
    pub extrusion_temp_c: Option<f64>,
    /// Bed temperature observed in toolpath metadata (°C), if present.
    pub bed_temp_c: Option<f64>,
    /// Parsing notes (for example fallback speed/dimension assumptions).
    pub notes: Vec<String>,
}

/// Optional overrides applied when normalizing a toolpath.
#[derive(Clone, Copy, Debug, Default)]
pub struct ToolpathOptions {
    /// Override bead width in metres.
    pub bead_width_m: Option<f64>,
    /// Override layer height in metres.
    pub layer_height_m: Option<f64>,
    /// Fallback motion speed in m/s when a toolpath lacks explicit speed values.
    pub fallback_speed_m_s: Option<f64>,
}

impl Toolpath {
    /// Loads and parses a toolpath from disk, inferring format from extension or content.
    pub fn load(
        path: &Path,
        default_width_m: f64,
        default_height_m: f64,
        options: ToolpathOptions,
    ) -> Result<Self, String> {
        let text = fs::read_to_string(path)
            .map_err(|err| format!("failed to read '{}': {err}", path.display()))?;
        let ext = path
            .extension()
            .and_then(|s| s.to_str())
            .map(str::to_ascii_lowercase);
        match ext.as_deref() {
            Some("json") => {
                parse_compas_fab_json(&text, default_width_m, default_height_m, options)
            }
            Some("csv") => parse_robodk_csv(&text, default_width_m, default_height_m, options),
            Some("gcode" | "gco" | "gc" | "nc") => {
                parse_gcode(&text, default_width_m, default_height_m, options)
            }
            _ => {
                let trimmed = text.trim_start();
                if trimmed.starts_with('{') {
                    parse_compas_fab_json(&text, default_width_m, default_height_m, options)
                } else if trimmed.starts_with("layer,stroke,waypoint") {
                    parse_robodk_csv(&text, default_width_m, default_height_m, options)
                } else {
                    parse_gcode(&text, default_width_m, default_height_m, options)
                }
            }
        }
    }
}

#[derive(Default)]
struct LayerAccum {
    z_m: f64,
    print_len: f64,
    travel_len: f64,
    duration_s: f64,
    dwell_s: f64,
    start_line: usize,
}

struct GcodeState {
    abs_xyz: bool,
    abs_e: bool,
    unit_to_m: f64,
    pos: [f64; 3],
    e_pos: f64,
    feed_m_s: Option<f64>,
    extrusion_temp_c: Option<f64>,
    bed_temp_c: Option<f64>,
    pending_dwell_s: f64,
    used_fallback_speed: bool,
    layers: Vec<LayerAccum>,
}

impl Default for GcodeState {
    fn default() -> Self {
        Self {
            abs_xyz: true,
            abs_e: true,
            unit_to_m: 1.0e-3_f64, // G21 mm by default
            pos: [0.0_f64; 3],
            e_pos: 0.0_f64,
            feed_m_s: None,
            extrusion_temp_c: None,
            bed_temp_c: None,
            pending_dwell_s: 0.0_f64,
            used_fallback_speed: false,
            layers: Vec::new(),
        }
    }
}

impl GcodeState {
    fn process_line(
        &mut self,
        line_idx: usize,
        tokens: &[&str],
        fallback_speed_m_s: Option<f64>,
    ) -> Result<(), String> {
        let cmd = tokens[0].to_ascii_uppercase();
        match cmd.as_str() {
            "G20" => self.unit_to_m = 0.0254,
            "G21" => self.unit_to_m = 1.0e-3,
            "G90" => self.abs_xyz = true,
            "G91" => self.abs_xyz = false,
            "M82" => self.abs_e = true,
            "M83" => self.abs_e = false,
            "G28" => self.handle_home(&tokens[1..]),
            "G92" => self.handle_set_pos(&tokens[1..]),
            "M104" | "M109" => {
                if let Some(temp) = find_word(&tokens[1..], 'S')
                    && temp > 0.0
                {
                    self.extrusion_temp_c = Some(temp);
                }
            }
            "M140" | "M190" => {
                if let Some(temp) = find_word(&tokens[1..], 'S')
                    && temp > 0.0
                {
                    self.bed_temp_c = Some(temp);
                }
            }
            "G4" => self.handle_dwell(&tokens[1..]),
            "G0" | "G1" => self.handle_move(line_idx, &tokens[1..], fallback_speed_m_s)?,
            _ => {}
        }
        Ok(())
    }

    fn handle_home(&mut self, args: &[&str]) {
        let mut specified = false;
        for tok in args {
            match first_letter_upper(tok) {
                Some('X') => {
                    self.pos[0] = 0.0;
                    specified = true;
                }
                Some('Y') => {
                    self.pos[1] = 0.0;
                    specified = true;
                }
                Some('Z') => {
                    self.pos[2] = 0.0;
                    specified = true;
                }
                _ => {}
            }
        }
        if !specified {
            self.pos = [0.0; 3];
        }
    }

    fn handle_set_pos(&mut self, args: &[&str]) {
        for tok in args {
            if let Some((axis, val)) = parse_word(tok) {
                match axis {
                    'X' => self.pos[0] = val,
                    'Y' => self.pos[1] = val,
                    'Z' => self.pos[2] = val,
                    'E' => self.e_pos = val,
                    _ => {}
                }
            }
        }
    }

    fn handle_dwell(&mut self, args: &[&str]) {
        let mut sec = 0.0;
        if let Some(p_ms) = find_word(args, 'P') {
            sec += p_ms.max(0.0) * 1.0e-3;
        }
        if let Some(s_sec) = find_word(args, 'S') {
            sec += s_sec.max(0.0);
        }
        if sec > 0.0 {
            // Buffer dwells until the next extruding move so a pause before layer i+1
            // is recorded as pre-layer dwell on layer i+1 rather than delaying layer i's end.
            self.pending_dwell_s += sec;
        }
    }

    fn handle_move(
        &mut self,
        line_idx: usize,
        args: &[&str],
        fallback_speed_m_s: Option<f64>,
    ) -> Result<(), String> {
        let z_tol_m = 1.0e-5; // 0.01 mm merge tolerance
        let mut next = self.pos;
        let mut next_e = self.e_pos;
        let mut has_e = false;
        for tok in args {
            if let Some((axis, val)) = parse_word(tok) {
                match axis {
                    'X' => next[0] = if self.abs_xyz { val } else { self.pos[0] + val },
                    'Y' => next[1] = if self.abs_xyz { val } else { self.pos[1] + val },
                    'Z' => next[2] = if self.abs_xyz { val } else { self.pos[2] + val },
                    'E' => {
                        has_e = true;
                        next_e = if self.abs_e { val } else { self.e_pos + val };
                    }
                    'F' if val > 0.0 => {
                        // G-code F is units per minute.
                        self.feed_m_s = Some((val / 60.0) * self.unit_to_m);
                    }
                    _ => {}
                }
            }
        }
        let dx = (next[0] - self.pos[0]) * self.unit_to_m;
        let dy = (next[1] - self.pos[1]) * self.unit_to_m;
        let dz = (next[2] - self.pos[2]) * self.unit_to_m;
        let dist = (dx * dx + dy * dy + dz * dz).sqrt();
        let is_extruding =
            has_e && (next_e - self.e_pos) > 1.0e-9 && (dx * dx + dy * dy).sqrt() > 1.0e-9;

        let move_time = if dist > 0.0 {
            let speed = if let Some(feed) = self.feed_m_s {
                feed
            } else if let Some(fb) = fallback_speed_m_s {
                self.used_fallback_speed = true;
                fb
            } else {
                return Err(format!(
                    "line {}: motion command encountered before any feedrate (F) was set; pass --fallback-speed-mm-s",
                    line_idx + 1
                ));
            };
            dist / speed
        } else {
            0.0
        };

        if is_extruding {
            let z_m = next[2] * self.unit_to_m;
            let needs_new_layer = self
                .layers
                .last()
                .is_none_or(|last| z_m > last.z_m + z_tol_m);
            if needs_new_layer {
                self.layers.push(LayerAccum {
                    z_m,
                    start_line: line_idx,
                    dwell_s: self.pending_dwell_s,
                    ..LayerAccum::default()
                });
                self.pending_dwell_s = 0.0;
            } else if self.pending_dwell_s > 0.0 {
                // Mid-layer dwell before resuming extrusion on the same layer.
                let last = self.layers.last_mut().expect("layer exists");
                last.duration_s += self.pending_dwell_s;
                self.pending_dwell_s = 0.0;
            }
            let last = self.layers.last_mut().expect("layer exists");
            last.print_len += dist;
            last.duration_s += move_time;
        } else if let Some(last) = self.layers.last_mut() {
            last.travel_len += dist;
            last.duration_s += move_time;
        }

        self.pos = next;
        self.e_pos = next_e;
        Ok(())
    }
}

/// Parses Marlin/`RepRap`/Klipper G-code into normalized SI layers.
pub fn parse_gcode(
    source: &str,
    default_width_m: f64,
    default_height_m: f64,
    options: ToolpathOptions,
) -> Result<Toolpath, String> {
    let mut state = GcodeState::default();
    for (line_idx, raw_line) in source.lines().enumerate() {
        let line = strip_gcode_comments(raw_line);
        if line.is_empty() {
            continue;
        }
        let tokens: Vec<&str> = line.split_whitespace().collect();
        state.process_line(line_idx, &tokens, options.fallback_speed_m_s)?;
    }

    if state.layers.is_empty() {
        return Err("no extruding layers found in G-code input".into());
    }
    if state.pending_dwell_s > 0.0
        && let Some(last) = state.layers.last_mut()
    {
        last.duration_s += state.pending_dwell_s;
        state.pending_dwell_s = 0.0;
    }
    let mut notes = Vec::new();
    if state.used_fallback_speed {
        notes.push("Used fallback speed for moves preceding the first F word.".into());
    }

    let width_m = options.bead_width_m.unwrap_or(default_width_m);
    let mut clock = 0.0;
    let mut prev_z = 0.0;
    let mut out = Vec::with_capacity(state.layers.len());
    for (idx, acc) in state.layers.into_iter().enumerate() {
        let inferred_h = acc.z_m - prev_z;
        let height_m = options.layer_height_m.unwrap_or(if inferred_h > 1.0e-5 {
            inferred_h
        } else {
            default_height_m
        });
        prev_z = acc.z_m;
        clock += acc.dwell_s + acc.duration_s;
        out.push(LayerSpec {
            index: idx,
            z_m: acc.z_m,
            height_m,
            width_m,
            print_length_m: acc.print_len,
            travel_length_m: acc.travel_len,
            duration_s: acc.duration_s,
            existing_dwell_s: acc.dwell_s,
            end_time_s: clock,
            start_line: Some(acc.start_line),
        });
    }

    let total_height_m = out.iter().map(|l| l.height_m).sum();
    Ok(Toolpath {
        format: InputFormat::Gcode,
        layers: out,
        total_height_m,
        total_duration_s: clock,
        extrusion_temp_c: state.extrusion_temp_c,
        bed_temp_c: state.bed_temp_c,
        notes,
    })
}

/// Injects `G4 S<dwell>` dwell lines directly before the start of each layer whose
/// predecessor requires additional cooling or curing time.
#[must_use]
pub fn inject_gcode_dwells(
    source: &str,
    toolpath: &Toolpath,
    extra_dwell_before_layer_s: &[f64],
) -> String {
    let mut insertions: BTreeMap<usize, f64> = BTreeMap::new();
    for (idx, &dwell_s) in extra_dwell_before_layer_s.iter().enumerate() {
        if dwell_s > 1.0e-3
            && let Some(layer) = toolpath.layers.get(idx)
            && let Some(line_idx) = layer.start_line
        {
            insertions.insert(line_idx, dwell_s);
        }
    }

    let mut out = String::with_capacity(source.len() + insertions.len() * 48);
    for (idx, line) in source.lines().enumerate() {
        if let Some(&dwell_s) = insertions.get(&idx) {
            let idx_label = toolpath
                .layers
                .iter()
                .find(|l| l.start_line == Some(idx))
                .map_or(0, |l| l.index + 1);
            let _ = writeln!(
                out,
                "G4 S{dwell_s:.2} ; beadcheck dwell before layer {idx_label}"
            );
        }
        out.push_str(line);
        out.push('\n');
    }
    out
}

#[derive(Deserialize)]
struct CompasFabHandoff {
    units: Option<String>,
    frames: Vec<CompasFabFrame>,
}

#[derive(Deserialize)]
struct CompasFabFrame {
    point: [f64; 3],
    layer: usize,
    extrusion: bool,
    speed: Option<f64>,
    bead_width: Option<f64>,
    bead_height: Option<f64>,
}

/// Parses a `varjam-compas-fab-handoff/1` JSON file into SI layers.
pub fn parse_compas_fab_json(
    source: &str,
    default_width_m: f64,
    default_height_m: f64,
    options: ToolpathOptions,
) -> Result<Toolpath, String> {
    let handoff: CompasFabHandoff =
        serde_json::from_str(source).map_err(|err| format!("invalid COMPAS FAB JSON: {err}"))?;
    let unit_to_m = units_scale(handoff.units.as_deref())?;
    let mut grouped: BTreeMap<usize, Vec<Waypoint>> = BTreeMap::new();
    for f in handoff.frames {
        grouped.entry(f.layer).or_default().push(Waypoint {
            point_m: [
                f.point[0] * unit_to_m,
                f.point[1] * unit_to_m,
                f.point[2] * unit_to_m,
            ],
            extrusion: f.extrusion,
            speed_m_s: f.speed.map(|s| s * unit_to_m),
            bead_width_m: f.bead_width.map(|w| w * unit_to_m),
            bead_height_m: f.bead_height.map(|h| h * unit_to_m),
        });
    }
    build_from_grouped_waypoints(
        InputFormat::CompasFabJson,
        grouped,
        default_width_m,
        default_height_m,
        options,
    )
}

/// Parses a Varjam `RoboDK` CSV table into SI layers.
pub fn parse_robodk_csv(
    source: &str,
    default_width_m: f64,
    default_height_m: f64,
    options: ToolpathOptions,
) -> Result<Toolpath, String> {
    let mut lines = source.lines().filter(|l| !l.trim().is_empty());
    let header = lines
        .next()
        .ok_or("RoboDK CSV is empty")?
        .split(',')
        .map(str::trim)
        .collect::<Vec<_>>();
    let col = |name: &str| {
        header
            .iter()
            .position(|h| h.eq_ignore_ascii_case(name))
            .ok_or_else(|| format!("RoboDK CSV missing required column '{name}'"))
    };
    let c_layer = col("layer")?;
    let c_x = col("x")?;
    let c_y = col("y")?;
    let c_z = col("z")?;
    let c_ext = col("extrusion")?;
    let c_speed = header.iter().position(|h| h.eq_ignore_ascii_case("speed"));
    let col_width = header
        .iter()
        .position(|h| h.eq_ignore_ascii_case("bead_width"));
    let col_height = header
        .iter()
        .position(|h| h.eq_ignore_ascii_case("bead_height"));

    let mut notes = Vec::new();
    // Varjam RoboDK CSV emits coordinates in mm when exported from default mm documents.
    let unit_to_m = 1.0e-3;
    notes.push("Assumed millimetres for RoboDK CSV coordinates/speeds (override bead width/height in metres via flags if different).".into());

    let mut grouped: BTreeMap<usize, Vec<Waypoint>> = BTreeMap::new();
    for (row_i, row) in lines.enumerate() {
        let fields: Vec<&str> = row.split(',').map(str::trim).collect();
        if fields.len() <= c_ext.max(c_z) {
            return Err(format!("RoboDK CSV row {} has too few columns", row_i + 2));
        }
        let layer: usize = fields[c_layer]
            .parse()
            .map_err(|_| format!("invalid layer at CSV row {}", row_i + 2))?;
        let parse_f = |i: usize| {
            fields[i]
                .parse::<f64>()
                .map_err(|_| format!("invalid number at CSV row {}, column {}", row_i + 2, i + 1))
        };
        let extrusion = matches!(
            fields[c_ext].to_ascii_lowercase().as_str(),
            "true" | "1" | "yes"
        );
        let opt_f = |idx: Option<usize>| -> Option<f64> {
            idx.and_then(|i| fields.get(i))
                .filter(|s| !s.is_empty())
                .and_then(|s| s.parse::<f64>().ok())
                .filter(|v| *v > 0.0)
        };
        grouped.entry(layer).or_default().push(Waypoint {
            point_m: [
                parse_f(c_x)? * unit_to_m,
                parse_f(c_y)? * unit_to_m,
                parse_f(c_z)? * unit_to_m,
            ],
            extrusion,
            speed_m_s: opt_f(c_speed).map(|s| s * unit_to_m),
            bead_width_m: opt_f(col_width).map(|w| w * unit_to_m),
            bead_height_m: opt_f(col_height).map(|h| h * unit_to_m),
        });
    }

    let mut tp = build_from_grouped_waypoints(
        InputFormat::RobodkCsv,
        grouped,
        default_width_m,
        default_height_m,
        options,
    )?;
    tp.notes.extend(notes);
    Ok(tp)
}

struct Waypoint {
    point_m: [f64; 3],
    extrusion: bool,
    speed_m_s: Option<f64>,
    bead_width_m: Option<f64>,
    bead_height_m: Option<f64>,
}

fn build_from_grouped_waypoints(
    format: InputFormat,
    grouped: BTreeMap<usize, Vec<Waypoint>>,
    default_width_m: f64,
    default_height_m: f64,
    options: ToolpathOptions,
) -> Result<Toolpath, String> {
    if grouped.is_empty() {
        return Err("toolpath contains no waypoints".into());
    }
    let fallback_speed = options.fallback_speed_m_s.unwrap_or(0.05);
    let mut used_fallback = false;
    let mut prev_pt: Option<[f64; 3]> = None;
    let mut prev_z = 0.0;
    let mut clock = 0.0;
    let mut layers = Vec::with_capacity(grouped.len());

    for (seq_idx, (_raw_layer, wps)) in grouped.into_iter().enumerate() {
        let mut print_len = 0.0;
        let mut travel_len = 0.0;
        let mut duration = 0.0;
        let mut z_m = 0.0_f64;
        let mut bw = None;
        let mut bh = None;

        for wp in &wps {
            if let Some(p) = prev_pt {
                let d = ((wp.point_m[0] - p[0]).powi(2)
                    + (wp.point_m[1] - p[1]).powi(2)
                    + (wp.point_m[2] - p[2]).powi(2))
                .sqrt();
                let speed = if let Some(s) = wp.speed_m_s.filter(|s| *s > 0.0) {
                    s
                } else {
                    used_fallback = true;
                    fallback_speed
                };
                if wp.extrusion {
                    print_len += d;
                } else {
                    travel_len += d;
                }
                duration += d / speed;
            }
            prev_pt = Some(wp.point_m);
            z_m = z_m.max(wp.point_m[2]);
            if bw.is_none() {
                bw = wp.bead_width_m;
            }
            if bh.is_none() {
                bh = wp.bead_height_m;
            }
        }
        let dz = z_m - prev_z;
        let height_m = options.layer_height_m.or(bh).unwrap_or(if dz > 1.0e-5 {
            dz
        } else {
            default_height_m
        });
        let width_m = options.bead_width_m.or(bw).unwrap_or(default_width_m);
        prev_z = z_m;
        clock += duration;
        layers.push(LayerSpec {
            index: seq_idx,
            z_m,
            height_m,
            width_m,
            print_length_m: print_len,
            travel_length_m: travel_len,
            duration_s: duration,
            existing_dwell_s: 0.0,
            end_time_s: clock,
            start_line: None,
        });
    }

    let mut notes = Vec::new();
    if used_fallback {
        notes.push(format!(
            "Missing waypoint speeds defaulted to {fallback_speed:.4} m/s."
        ));
    }
    let total_height_m = layers.iter().map(|l| l.height_m).sum();
    Ok(Toolpath {
        format,
        layers,
        total_height_m,
        total_duration_s: clock,
        extrusion_temp_c: None,
        bed_temp_c: None,
        notes,
    })
}

fn units_scale(units: Option<&str>) -> Result<f64, String> {
    match units.unwrap_or("millimeters").to_ascii_lowercase().as_str() {
        "m" | "meter" | "meters" | "metre" | "metres" => Ok(1.0),
        "cm" | "centimeter" | "centimeters" => Ok(1.0e-2),
        "mm" | "millimeter" | "millimeters" | "millimetre" | "millimetres" => Ok(1.0e-3),
        "in" | "inch" | "inches" => Ok(0.0254),
        other => Err(format!("unsupported units '{other}' in COMPAS FAB JSON")),
    }
}

fn strip_gcode_comments(raw: &str) -> &str {
    let no_semi = raw.split(';').next().unwrap_or("");
    let no_paren = no_semi.split('(').next().unwrap_or("");
    no_paren.trim()
}

fn first_letter_upper(token: &str) -> Option<char> {
    token.chars().next().map(|c| c.to_ascii_uppercase())
}

fn parse_word(token: &str) -> Option<(char, f64)> {
    let mut chars = token.chars();
    let letter = chars.next()?.to_ascii_uppercase();
    let value: f64 = chars.as_str().parse().ok()?;
    if value.is_finite() {
        Some((letter, value))
    } else {
        None
    }
}

fn find_word(tokens: &[&str], letter: char) -> Option<f64> {
    for tok in tokens {
        if let Some((l, v)) = parse_word(tok)
            && l == letter
        {
            return Some(v);
        }
    }
    None
}
