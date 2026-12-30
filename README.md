# beadcheck

Pre-print process-physics screening and G-code dwell optimization for robotic and large-format 3D printing.

`beadcheck` is a single, offline Rust CLI and library (`unsafe_code = "forbid"`, four runtime dependencies: `clap`, `serde`, `serde_json`, `toml`). Before sending a toolpath to a concrete pump, clay extruder, or BAAM/LFAM polymer head, it evaluates layer-by-layer buildability or 2D transient cross-section cooling, classifies XY toolpath geometry, fits custom material TOMLs from small lab CSVs, and injects minimal `G4 S...` pauses directly into G-code.

## Supported inputs

- **G-code** (`.gcode`, `.gco`, `.gc`, `.nc`) — Marlin, RepRap, and Klipper syntax (`G0`/`G1`/`G4`/`G20`/`G21`/`G28`/`G90`/`G91`/`G92`, `M82`/`M83`, `M104`/`M109`, `M140`/`M190`, modal `F`, Z-hop filtering so non-extruding travels do not spawn false layers).
- **COMPAS FAB handoff JSON** (`.json`) — `varjam-compas-fab-handoff/1` frame streams emitted by [Varjam](https://github.com/moaminmo/Varjam).
- **RoboDK CSV** (`.csv`) — waypoint tables with `layer,stroke,waypoint,x,y,z,...,extrusion,seam,speed,bead_width,bead_height,flow_proxy` columns (assumed millimetres).

Representative layer XY coordinates are classified into `OpenWall`, `ClosedBox`, `ClosedCylinder` (with mean radius), or `ClosedPolygon`. Pre-layer `G4` pauses are buffered until the next extruding move so buildability curing timestamps and thermal cooling intervals match verbatim on re-parse.

## Build and install

Requires Rust (edition 2024; tested with `rustc 1.96.0` locally and `1.101.0` in CI).

```sh
git clone https://github.com/moaminmo/beadcheck.git
cd beadcheck
cargo build --release --locked
```

Install the binary onto your `PATH`:

```sh
cargo install --path . --locked
```

## Quickstart

List built-in material presets and their literature sources:

```sh
beadcheck materials
```

### Cementitious / clay buildability

Screen a 16-layer straight concrete wall (`examples/concrete_wall.gcode`, 600 mm long, 40 mm bead, 9.5 mm layer height) with the conservative `free-wall` lower bound:

```sh
beadcheck check examples/concrete_wall.gcode --material concrete-wolfs2018 --html wall.html --json wall.json
```

```text
[FLAGGED] concrete_wall.gcode | concrete-wolfs2018 | 16 layers | 152.0 mm | 193.4 s
  footprint:       OpenWall (600.0 x 0.0 mm)
  plastic SF min:  2.99 (layer 1)
  buckling SF min: 1.30 (layer 16, bc=free_wall, k=1.00)
  governing mode:  ElasticBuckling (target SF 1.50)
```

Compare against laterally braced vertical edges (`--bc ss-wall`):

```sh
beadcheck check examples/concrete_wall.gcode --material concrete-wolfs2018 --bc ss-wall
```

```text
[PASS] concrete_wall.gcode | concrete-wolfs2018 | 16 layers | 152.0 mm | 193.4 s
  footprint:       OpenWall (600.0 x 0.0 mm)
  plastic SF min:  2.99 (layer 1)
  buckling SF min: 1.74 (layer 16, bc=ss_wall, dim=600.0 mm, k=1.00)
```

Fix the unbraced wall with adaptive dwell allocation (default) vs uniform dwell:

```sh
beadcheck fix-gcode examples/concrete_wall.gcode --material concrete-wolfs2018 --dwell-strategy uniform --max-dwell-s 600 -o wall_u.gcode
# Wrote wall_u.gcode (15 dwell insertions, +762.8 s total) -> 956.2 s, plastic SF 3.67, buckling SF 1.50

beadcheck fix-gcode examples/concrete_wall.gcode --material concrete-wolfs2018 --dwell-strategy adaptive --max-dwell-s 600 -o wall_a.gcode
# Wrote wall_a.gcode (2 dwell insertions, +609.9 s total) -> 803.3 s, plastic SF 3.18, buckling SF 1.50
```

Re-checking `wall_a.gcode` reproduces `plastic SF min: 3.18`, `buckling SF min: 1.50`, and `803.3 s`.

### Polymer / LFAM 2D cross-section thermal cooling

`cf-abs-baam` uses a symmetric half-bead 2D finite-volume grid (default 5 cells across `[0, w/2]`) separating centerline `T_core` (slump limit), width-averaged `T_mean` (cold-joint limit), and outer face `T_surf` (comparable to IR camera readings):

```sh
beadcheck check examples/cf_abs_box.gcode --material cf-abs-baam --html box.html
```

```text
[FLAGGED] cf_abs_box.gcode | cf-abs-baam | 20 layers | 100.0 mm | 268.2 s
  footprint:       ClosedBox (200.0 x 200.0 mm)
  2D thermal:      5 half-bead cells | core max 232.5 C | mean 216.2..229.4 C | surf min 188.9 C
  slump risk:      19 layers (run fix-gcode to insert cooling dwells)
```

```sh
beadcheck fix-gcode examples/cf_abs_box.gcode --material cf-abs-baam -o box_fixed.gcode
```

```text
Wrote box_fixed.gcode (19 dwell insertions, +1814.2 s total)
[PASS] cf_abs_box.gcode | cf-abs-baam | 20 layers | 100.0 mm | 2082.5 s
  footprint:       ClosedBox (200.0 x 200.0 mm)
  2D thermal:      5 half-bead cells | core max 175.0 C | mean 162.3..168.8 C | surf min 130.7 C
```

Because a 20 mm CF/ABS bead has a cross-width Biot number near `1`, the core stays substantially hotter than the outer skin (~40 °C spread across the wall); the 2D solver catches that hot core rather than stopping early when only the width-averaged temperature hits 175 °C.

### Calibrating custom material TOMLs

Fit early-age linear `E(t)` and `c(t)` (or `tau_0(t)` / `yield_kpa`) from UCT or shear-vane tests:

```sh
beadcheck calibrate buildability uct.csv --material clay-extrusion -o my_mix.toml
```

Fit convection `h_conv` (and optionally lateral conductivity `k_x`) against a single-bead `time_s,temp_c` IR cooling curve:

```sh
beadcheck calibrate thermal ir_curve.csv --material cf-abs-baam -o my_cf_abs.toml
```

Both emit validated TOML presets marked `illustrative = false` with fit diagnostics (`RMSE`, `R²`), ready to pass via `--material my_mix.toml`.

### Exit codes

- `0` — all enabled checks passed.
- `1` — one or more buildability or thermal thresholds were flagged (including when `fix-gcode` hits `--max-dwell-s` without clearing the flag).
- `2` — invalid input, missing feedrate without `--fallback-speed-mm-s`, or unknown material.

### Useful flags

| Flag | Purpose |
| --- | --- |
| `--material <name\|path>` | Built-in preset name or custom TOML file. |
| `--target-sf <f64>` | Minimum safety factor for plastic collapse and buckling (default `1.5`). |
| `--bc <mode>` | `free-wall` (default), `ss-wall`, `clamped-wall`, `cylinder`, or `auto` (inferred from XY footprint). |
| `--wall-length-mm <f64>` | Override panel length `L` for `ss-wall` / `clamped-wall`. |
| `--wall-radius-mm <f64>` | Override mean radius `R` for `cylinder`. |
| `--knockdown <f64>` | Imperfection knockdown multiplier in `(0, 1]` for elastic buckling (default `1.0`). |
| `--nozzle-drag-n-m <f64>` | Optional horizontal top-edge drag line load contributing bending stress `6 F H / w²`. |
| `--dwell-strategy <mode>` | `adaptive` (default) or `uniform` for buildability `fix-gcode`. |
| `--max-dwell-s <f64>` | Per-layer pause cap for `fix-gcode` (default `300.0`). |
| `--lateral-cells <usize>` | Half-bead horizontal cells for 2D thermal solver (default `5`; `1` = lumped 1D). |
| `--bead-width-mm`, `--layer-height-mm`, `--fallback-speed-mm-s` | Override toolpath geometry or missing feedrates. |
| `--ambient-c`, `--bed-c`, `--extrude-c` | Override thermal boundary temperatures (polymer checks). |
| `--json <path>`, `--html <path>` | Write machine-readable JSON or offline HTML/SVG report (no external assets). |

## Built-in materials

| Name | Family | Reference |
| --- | --- | --- |
| `concrete-wolfs2018` | Cementitious | Wolfs, Bos & Salet (2018), *Cement and Concrete Research* 106, 103–116 (`rho = 2070 kg/m³`, `nu = 0.30`, `phi = 20°`, `E(t) = 78 + 1.2t kPa`, `c(t) = 3.05 + 0.058t kPa`). |
| `concrete-perrot2016` | Cementitious | Illustrative preset following Perrot, Rangeard & Pierre (2016), *Mater. Struct.* 49, 1213–1220, and Roussel (2018), *CCR* 112, 76–85. |
| `clay-extrusion` | Cementitious | Illustrative template for stiff earthenware paste; replace with shear-vane and compression tests or `beadcheck calibrate buildability`. |
| `cf-abs-baam` | Polymer | Compton et al. (2017), *Additive Manufacturing* 17, 77–86 (`rho = 1140 kg/m³`, `cp = 1640 J/(kg·K)`, `eps = 0.87`, `T_ext = 240 °C`, `T_bed = 105 °C`, `T_g = 105 °C`). Through-layer `k_z` and window thresholds are screening values. |
| `neat-abs-lfam` | Polymer | Illustrative unfilled ABS template (`eps = 0.92`, `k_z = 0.17 W/(m·K)`, `T_g = 105 °C`). |

Optional TOML keys under `[thermal]` support anisotropic lateral conductivity (`conductivity_x_w_m_k`, defaulting to `conductivity_z_w_m_k`) and build-plate thermal contact resistance (`bed_contact_resistance_m2_k_w`, default `0.0`).

## Physics and governing equations

### Buildability (`src/buildability.rs`)

- **Peak compressive stress** at the base of layer `i` at build stage `s`:
  $\sigma = \rho g \sum_{k=i}^{s} h_k + \frac{6 F_\text{drag} H_{i,s}}{w_i^2}$.
- **Uniaxial yield strength**:
  - Linear Mohr-Coulomb: $\sigma_y(t) = \frac{2 c(t) \cos\phi}{1 - \sin\phi}$.
  - Exponential von Mises (Perrot 2016 / Roussel 2018): $\tau_0(t) = \tau_0 + A_\text{thix} t_c (e^{t/t_c} - 1)$, $\sigma_y = \sqrt{3}\,\tau_0(t)$.
- **Elastic buckling**:
  - `free-wall`: 1D fixed-base, free-top Euler-Bernoulli FE with heterogeneous $D_k = E(t_k) w_k^3 / (12 (1 - \nu^2))$, 4-point Gauss-Legendre quadrature, Cholesky factorization, and inverse power iteration.
  - `ss-wall`: Kirchhoff plate variational reduction with transverse modes $\sin(m\pi y/L)$, minimized over $m = 1 \dots 8$ (following Suiker 2018).
  - `clamped-wall`: Kirchhoff plate reduction with single-lobe clamped transverse mode $\frac{1}{2}(1 - \cos(2\pi y/L))$.
  - `cylinder`: minimum of global heterogeneous hollow-tube Euler buckling ($EI_k = E_k \pi R^3 w_k$) and local thin-shell buckling $\sigma_\text{cr} = \frac{E_k}{\sqrt{3(1-\nu^2)}} \frac{w_k}{R}$.
  - Multiplied by `--knockdown` (`1.0` default; reduce for imperfection sensitivity in thin shells or eccentric prints).
- **Adaptive dwell optimization**: marches stage by stage, inserting the minimum pause only when a stage drops below `target_sf`, with back-filling onto earlier layers if a single layer hits `--max-dwell-s`.

### 2D transient thermal (`src/thermal.rs`)

- Symmetric half-bead `[0, w/2]` finite-volume grid per layer with implicit backward-Euler stepping ($\Delta t \le 0.5\text{ s}$), 3 Picard iterations for linearized Stefan-Boltzmann radiation, and column-Thomas Gauss-Seidel sweeps converging to `< 1e-6 K`.
- Robin half-cell conduction series at the outer wall face (`x = w/2`) recovers `T_surf` accurately even at Biot numbers around `1`.
- Bed boundary includes `bed_contact_resistance_m2_k_w` in series with half-cell vertical conduction when `heated_bed = true`.

## Verification

```sh
cargo fmt --all -- --check
cargo clippy --all-targets --locked -- -D warnings
cargo test --all-targets --locked
```

[`tests/physics_validation.rs`](tests/physics_validation.rs) runs 16 tests:

- Euler cantilever tip-load buckling vs $\pi^2 D / (4 H^2 P)$ (`rel_err < 1e-4`).
- Greenhill (1881) uniform self-weight buckling vs `7.8373474` (`rel_err < 1e-4`).
- Timoshenko simply-supported square plate buckling vs `k = 4.0` (`rel_err < 1e-4`).
- Classical cylindrical shell stress vs `0.605 E (t/R)` and bracing monotonicity (`free < ss < clamped`), knockdown scaling, and nozzle-drag bending stress.
- Stiffer-base buckling monotonicity and Wolfs (2018) overburden stress check.
- Mohr-Coulomb Tresca limit and Perrot large-$t_c$ linear asymptote.
- 1D lumped-capacitance exponential cooling (`< 0.25 °C`).
- 2D slab transient cooling vs exact Heisler / Fourier series at `Bi = 1.0` (`< 0.5 °C` for both `T_core` and `T_surf`).
- Bed thermal contact resistance monotonicity and radiative cooling monotonicity.
- G-code mode handling, Z-hop filtering, and XY footprint classification (`OpenWall`, `ClosedBox`, `ClosedCylinder`).
- End-to-end `fix-gcode` round-trips for concrete (`adaptive` strictly shorter than `uniform`) and CF/ABS 2D thermal, plus offline HTML/SVG check confirming `Core T`, `Surface T`, and zero external URLs.
- `calibrate buildability` and `calibrate thermal` parameter recovery (`R² > 0.999`, IR RMSE `< 0.5 °C`).
- `varjam-compas-fab-handoff/1` JSON and RoboDK CSV interop.

## Limitations

- **Screening tool, not certification.** Does not replace structural engineering review, pump calibration, or coupon testing.
- **No full 3D nonlinear FEM.** Large-strain creep, shrinkage cracking, residual warpage, pump pulsation, 3D fiber-orientation tensors, and coupled thermo-mechanical distortion are intentionally out of scope for a fast pre-print CLI.
- **Plate/shell boundary idealizations.** `clamped-wall` uses a single-lobe horizontal mode; thin shells are sensitive to geometric imperfections (set `--knockdown` conservatively for real prints).
- **2D bead cross-section assumptions.** Lateral heat flow along the print path, IR heater lamps, nozzle radiative preheating, and void-dependent conductivity gradients are not modeled.
- **Illustrative presets.** Presets marked `[illustrative]` are starting templates only; calibrate against your own material with `beadcheck calibrate` before production runs.

## License

MIT — see [LICENSE](LICENSE).
