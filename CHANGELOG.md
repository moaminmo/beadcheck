# Changelog

## 0.2.0 — 2026-12-30

- **2D symmetric half-bead thermal solver (`src/thermal.rs`):** discretizes `[0, w/2]` across `--lateral-cells` (default `5`; `1` recovers lumped 1D) with anisotropic `(k_x, k_z)`, Robin half-cell surface extrapolation, and optional `bed_contact_resistance_m2_k_w`. Separates centerline core temperature (slump risk), width-averaged interface temperature (cold-joint risk), and outer wall surface temperature (IR camera parity).
- **XY footprint classification (`src/toolpath.rs`):** extracts representative layer geometry (`OpenWall`, `ClosedBox`, `ClosedCylinder`, `ClosedPolygon`) from G-code, COMPAS FAB JSON, and RoboDK CSV inputs.
- **Braced wall and cylindrical shell buckling (`src/buildability.rs`):** adds `--bc ss-wall`, `--bc clamped-wall` (Kirchhoff plate variational reduction following Suiker 2018), `--bc cylinder` (minimum of global tube Euler buckling and classical local shell buckling), `--bc auto`, `--knockdown`, and `--nozzle-drag-n-m`.
- **Adaptive dwell scheduling (`--dwell-strategy adaptive|uniform`):** places pauses only where growing stages approach `target_sf` (with back-fill if a single layer hits `--max-dwell-s`), reducing total added print time relative to uniform dwell.
- **Calibration CLI (`beadcheck calibrate`):** fits early-age linear `E(t)` / `c(t)` / `tau_0(t)` from UCT/shear CSVs and `(h_conv, k_x)` from single-bead IR cooling curves into ready-to-use TOML presets.
- **3-curve offline HTML/SVG thermal plots (`src/report.rs`):** displays `Core T`, `Mean T`, and `Surface T` alongside the safe thermal band.

## 0.1.0 — 2026-12-30

- Initial release of `beadcheck` CLI and Rust library (`#![forbid(unsafe_code)]`).
- Parsers for Marlin/RepRap/Klipper G-code (with Z-hop handling, `G90`/`G91`, `M82`/`M83`, `G92`, `G20`/`G21`, `G4`, `M104`/`M140`), `varjam-compas-fab-handoff/1` JSON, and RoboDK CSV tables.
- Cementitious/clay buildability screening: Mohr-Coulomb (linear) and von Mises (Perrot exponential) plastic collapse plus a 1D cubic Hermite FE heterogeneous self-weight buckling solver verified against Euler and Greenhill (1881) analytical solutions.
- Polymer/LFAM transient cooling screening: 1D vertical implicit backward-Euler finite-volume solver with Picard-linearized radiation and heated/unheated bed boundary conditions (Compton et al. 2017).
- `fix-gcode` dwell injector (`G4 S...`), JSON output, and self-contained offline HTML/SVG reports.
