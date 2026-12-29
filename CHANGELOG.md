# Changelog

## 0.1.0 — 2026-12-30

- Initial release of `beadcheck` CLI and Rust library (`#![forbid(unsafe_code)]`).
- Parsers for Marlin/RepRap/Klipper G-code (with Z-hop handling, `G90`/`G91`, `M82`/`M83`, `G92`, `G20`/`G21`, `G4`, `M104`/`M140`), `varjam-compas-fab-handoff/1` JSON, and RoboDK CSV tables.
- Cementitious/clay buildability screening: Mohr-Coulomb (linear) and von Mises (Perrot exponential) plastic collapse plus a 1D cubic Hermite FE heterogeneous self-weight buckling solver verified against Euler and Greenhill (1881) analytical solutions.
- Polymer/LFAM transient cooling screening: 1D vertical implicit backward-Euler finite-volume solver with Picard-linearized radiation and heated/unheated bed boundary conditions (Compton et al. 2017).
- `fix-gcode` dwell injector (`G4 S...`), JSON output, and self-contained offline HTML/SVG reports.
