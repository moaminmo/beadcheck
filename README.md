# beadcheck

Pre-print process-physics screening and G-code dwell optimization for robotic and large-format 3D printing.

`beadcheck` is a single, offline Rust CLI and library (`unsafe_code = "forbid"`, four runtime dependencies: `clap`, `serde`, `serde_json`, `toml`). Before sending a toolpath to a concrete pump, clay extruder, or BAAM/LFAM polymer head, it evaluates layer-by-layer buildability or transient cooling and can insert minimal `G4 S...` pauses directly into G-code to clear plastic collapse, free-wall buckling, or polymer slump flags.

## Supported inputs

- **G-code** (`.gcode`, `.gco`, `.gc`, `.nc`) — Marlin, RepRap, and Klipper syntax (`G0`/`G1`/`G4`/`G20`/`G21`/`G28`/`G90`/`G91`/`G92`, `M82`/`M83`, `M104`/`M109`, `M140`/`M190`, modal `F`, Z-hop filtering so non-extruding travels do not spawn false layers).
- **COMPAS FAB handoff JSON** (`.json`) — `varjam-compas-fab-handoff/1` frame streams emitted by [Varjam](https://github.com/moaminmo/Varjam).
- **RoboDK CSV** (`.csv`) — waypoint tables with `layer,stroke,waypoint,x,y,z,...,extrusion,seam,speed,bead_width,bead_height,flow_proxy` columns (assumed millimetres).

Pre-layer `G4` pauses are attributed to the start of the upcoming layer so `buildability` curing timestamps and `thermal` cooling intervals match verbatim on re-parse. Mid-layer `G4` pauses fold into the active layer duration.

## Build and install

Requires Rust (edition 2024; tested with `rustc 1.96.0`).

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

List built-in material presets and their sources:

```sh
beadcheck materials
```

Screen a straight concrete wall (`examples/concrete_wall.gcode`, 16 layers, 40 mm bead, 9.5 mm height):

```sh
beadcheck check examples/concrete_wall.gcode --material concrete-wolfs2018 --html wall.html --json wall.json
```

```text
[FLAGGED] concrete_wall.gcode | concrete-wolfs2018 | 16 layers | 152.0 mm | 193.4 s
  plastic SF min:  2.99 (layer 1)
  buckling SF min: 1.30 (layer 16, bc=free_wall)
  governing mode:  ElasticBuckling (target SF 1.50)
```

Insert the smallest uniform pre-layer curing pauses needed to hit `target_sf = 1.50`:

```sh
beadcheck fix-gcode examples/concrete_wall.gcode --material concrete-wolfs2018 -o wall_fixed.gcode
```

```text
Wrote wall_fixed.gcode (15 dwell insertions, +762.8 s total)
[PASS] concrete_wall.gcode | concrete-wolfs2018 | 16 layers | 152.0 mm | 956.2 s
  plastic SF min:  3.67 (layer 1)
  buckling SF min: 1.50 (layer 16, bc=free_wall)
```

Re-checking `wall_fixed.gcode` returns the same `plastic SF min: 3.67`, `buckling SF min: 1.50`, and `956.2 s` total duration.

Screen and patch a fast CF/ABS large-format loop (`examples/cf_abs_box.gcode`):

```sh
beadcheck check examples/cf_abs_box.gcode --material cf-abs-baam --html box.html
```

```text
[FLAGGED] cf_abs_box.gcode | cf-abs-baam | 20 layers | 100.0 mm | 268.2 s
  substrate T:     215.8 .. 228.8 C (window [105, 175] C, Tg=105 C)
  slump risk:      19 layers (run fix-gcode to insert cooling dwells)
```

```sh
beadcheck fix-gcode examples/cf_abs_box.gcode --material cf-abs-baam -o box_fixed.gcode
```

```text
Wrote box_fixed.gcode (19 dwell insertions, +1298.9 s total)
[PASS] cf_abs_box.gcode | cf-abs-baam | 20 layers | 100.0 mm | 1567.2 s
  substrate T:     175.0 .. 175.0 C (window [105, 175] C, Tg=105 C)
```

Check a `varjam-compas-fab-handoff/1` JSON file:

```sh
beadcheck check examples/varjam_handoff.compas.json --material concrete-wolfs2018
```

```text
[PASS] varjam_handoff.compas.json | concrete-wolfs2018 | 3 layers | 28.5 mm | 18.2 s
  plastic SF min:  15.12 (layer 1)
  buckling SF min: 191.14 (layer 3, bc=free_wall)
```

### Exit codes

- `0` — all enabled checks passed.
- `1` — one or more buildability or thermal thresholds were flagged (including when `fix-gcode` hits `--max-dwell-s` without clearing the flag).
- `2` — invalid input, missing feedrate without `--fallback-speed-mm-s`, or unknown material.

### Useful flags

| Flag | Purpose |
| --- | --- |
| `--material <name\|path>` | Built-in preset name or custom TOML file. |
| `--target-sf <f64>` | Minimum safety factor for plastic collapse and buckling (default `1.5`). |
| `--max-dwell-s <f64>` | Per-layer pause cap for `fix-gcode` (default `300.0`). |
| `--bead-width-mm <f64>` | Override nominal bead width. |
| `--layer-height-mm <f64>` | Override nominal layer height. |
| `--fallback-speed-mm-s <f64>` | Speed assumed when a toolpath omits explicit feedrates. |
| `--ambient-c`, `--bed-c`, `--extrude-c` | Override thermal boundary temperatures (polymer checks). |
| `--json <path>` | Write full per-layer results as JSON. |
| `--html <path>` | Write a self-contained HTML report with inline SVG plots (no external assets or CDNs). |

## Built-in materials

| Name | Family | Reference |
| --- | --- | --- |
| `concrete-wolfs2018` | Cementitious | Wolfs, Bos & Salet (2018), *Cement and Concrete Research* 106, 103–116 (`rho = 2070 kg/m³`, `nu = 0.30`, `phi = 20°`, `E(t) = 78 + 1.2t kPa`, `c(t) = 3.05 + 0.058t kPa`). |
| `concrete-perrot2016` | Cementitious | Illustrative preset following Perrot, Rangeard & Pierre (2016), *Mater. Struct.* 49, 1213–1220, and Roussel (2018), *CCR* 112, 76–85. |
| `clay-extrusion` | Cementitious | Illustrative template for stiff earthenware paste; replace with shear-vane and compression tests. |
| `cf-abs-baam` | Polymer | Compton et al. (2017), *Additive Manufacturing* 17, 77–86 (`rho = 1140 kg/m³`, `cp = 1640 J/(kg·K)`, `eps = 0.87`, `T_ext = 240 °C`, `T_bed = 105 °C`, `T_g = 105 °C`). |
| `neat-abs-lfam` | Polymer | Illustrative unfilled ABS template (`eps = 0.92`, `k_z = 0.17 W/(m·K)`, `T_g = 105 °C`). |

Pass any custom TOML file matching the structure in [`materials/`](materials/) via `--material path/to/mix.toml`.

## Physics and governing equations

### Cementitious / clay buildability (`src/buildability.rs`)

- **Vertical overburden stress** at the base of layer `i` at build stage `s`:
  $\sigma_v = \rho g \sum_{k=i}^{s} h_k$.
- **Uniaxial yield strength**:
  - Linear Mohr-Coulomb: $\sigma_y(t) = \frac{2 c(t) \cos\phi}{1 - \sin\phi}$, with $c(t) = c_0 + \dot{c} t$ and $E(t) = E_0 + \dot{E} t$.
  - Exponential von Mises (Perrot 2016 / Roussel 2018): $\tau_0(t) = \tau_0 + A_\text{thix} t_c (e^{t/t_c} - 1)$ and $\sigma_y = \sqrt{3}\,\tau_0(t)$ (converging smoothly to linear as $t_c \to \infty$).
- **Free-wall elastic buckling**: 1D fixed-base, free-top Euler-Bernoulli column with heterogeneous layer bending stiffness $D_k = E(t_k) w_k^3 / (12 (1 - \nu^2))$ and piecewise-linear self-weight axial load. Cubic Hermite elements are integrated with 4-point Gauss-Legendre quadrature (exact up to degree 7); the lowest positive load factor $\lambda_\text{cr}$ is found via Cholesky factorization and inverse power iteration on $K^{-1} K_g$. Stacks taller than 60 layers are coarsened with series bending-flexibility averaging to keep solves fast.
- **Dwell optimization**: binary search for the smallest uniform pause inserted before layers `1..N` meeting `governing_sf >= target_sf` within `max_dwell_s`.

### Polymer / LFAM transient cooling (`src/thermal.rs`)

- **1D vertical finite-volume stack** with implicit backward-Euler stepping ($\Delta t \le 0.5\text{ s}$) and Thomas tridiagonal solves.
- **Heat-transfer terms per unit plan area**:
  - Through-layer conduction: $g = 2 k_z / (h_j + h_{j\pm 1})$.
  - Side-wall cooling: $(2 h_j / w_j)(h_\text{conv} + h_\text{rad})$.
  - Top face: $h_\text{conv} + h_\text{rad}$ to $T_\infty$; bottom face: half-cell conduction $k_z / (0.5 h_0)$ to $T_\text{bed}$ when `heated_bed = true`, else convection and radiation to $T_\infty$.
  - Nonlinear Stefan-Boltzmann radiation linearized via 3 Picard iterations per substep using $h_\text{rad} = \varepsilon \sigma (T^2 + T_\infty^2)(T + T_\infty)$.
- **Dwell optimization**: per-layer binary search inserting `G4 S...` before layer `i+1` only when substrate temperature exceeds `max_substrate_temp_c` (slump risk). Cold-joint flags cannot be resolved by waiting longer and are reported unchanged.

## Verification

Run the suite locally:

```sh
cargo fmt --all -- --check
cargo clippy --all-targets --locked -- -D warnings
cargo test --all-targets --locked
```

[`tests/physics_validation.rs`](tests/physics_validation.rs) covers 10 tests:

- Euler cantilever tip-load buckling vs $\pi^2 D / (4 H^2 P)$ (`rel_err < 1e-4`).
- Greenhill (1881) uniform self-weight buckling constant vs `7.8373474` (`rel_err < 1e-4`).
- Stiffer-base buckling monotonicity.
- Mohr-Coulomb Tresca limit ($\phi = 0 \Rightarrow \sigma_y = 2c$) and Perrot large-$t_c$ linear asymptote.
- Single-layer lumped-capacitance exponential cooling (`< 0.25 °C`).
- Radiative cooling monotonicity with no undershoot below ambient temperature.
- G-code mode handling (`G21`, `G90`, `M82`, `M104`/`M140`, `G4 S`/`P`, Z-hop filtering).
- End-to-end `fix-gcode` round-trip (generate, inject `G4`, re-parse, re-analyze) for both `concrete-wolfs2018` and `cf-abs-baam`, plus offline HTML/SVG check confirming zero `http://`/`https://` URLs.
- `varjam-compas-fab-handoff/1` JSON and RoboDK CSV parsing.
- Wolfs (2018) overburden stress check and invalid-input error paths.

## Limitations

- **Screening tool, not certification.** `beadcheck` does not replace structural engineering analysis, pump/extruder calibration, or physical coupon testing.
- **Free-wall lower bound.** Straight-wall 1D buckling ignores lateral bracing from corners, closed loops, curvature, or infill. A tall unbraced straight wall in fresh mortar (for instance 35 layers / 332.5 mm at 40 mm width using `concrete-wolfs2018`) will remain flagged even under long pauses; closed shapes resist buckling significantly better in practice.
- **1D vertical thermal assumption.** Lateral heat conduction along the bead, bed-to-part contact resistance, infrared heater lamps, nozzle radiative preheating, and anisotropic $k_z$ variation across partially fused voids are omitted.
- **Illustrative presets.** Presets marked `[illustrative]` are representative starting points only. Measure your own mix or feedstock before using dwell schedules on real hardware.
- **Uniform dwell strategy.** For buildability, `fix-gcode` currently searches a uniform pause before layers `1..N` rather than variable per-layer pauses.

## License

MIT — see [LICENSE](LICENSE).
