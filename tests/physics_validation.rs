//! Physics verification and end-to-end toolpath tests for `beadcheck`.

use beadcheck::buildability::{
    BoundaryCondition, BuildabilityOptions, DwellStrategy, GRAVITY_M_S2, VerticalSupport,
    WallElement, analyze_buildability, buckling_load_factor, plate_buckling_load_factor,
    shell_local_buckling_stress_pa, uniaxial_yield_pa,
};
use beadcheck::calibrate::{calibrate_buildability_from_csv, calibrate_thermal_from_csv};
use beadcheck::material::{BuildabilityProperties, CuringModel, Material};
use beadcheck::report::render_html;
use beadcheck::thermal::{ThermalOverrides, ThermalStatus, analyze_thermal};
use beadcheck::toolpath::{
    GeometryClass, LayerSpec, ToolpathOptions, inject_gcode_dwells, parse_compas_fab_json,
    parse_gcode, parse_robodk_csv,
};
use beadcheck::{analyze, optimize_schedule};
use std::fmt::Write as _;

#[test]
fn euler_cantilever_buckling_matches_exact_formula() {
    let h = 2.0_f64;
    let d = 1500.0_f64;
    let p_tip = 100.0_f64;
    let n = 16;
    let dh = h / f64::from(n);
    let elems: Vec<WallElement> = (0..n)
        .map(|_| WallElement {
            height_m: dh,
            bending_stiffness_nm: d,
            axial_bottom_n_m: p_tip,
            axial_top_n_m: p_tip,
        })
        .collect();
    let lambda = buckling_load_factor(&elems).expect("buckling solve");
    let expected = std::f64::consts::PI.powi(2) * d / (4.0 * h * h * p_tip);
    let rel_err = (lambda - expected).abs() / expected;
    assert!(
        rel_err < 1.0e-4,
        "Euler cantilever mismatch: got {lambda}, expected {expected} (rel_err={rel_err})"
    );
}

#[test]
fn greenhill_self_weight_buckling_matches_7_837347() {
    let h = 1.5_f64;
    let d = 250.0_f64;
    let w_per_m = 200.0_f64;
    let n = 20;
    let dh = h / f64::from(n);
    let elems: Vec<WallElement> = (0..n)
        .map(|i| {
            let z0 = f64::from(i) * dh;
            let z1 = z0 + dh;
            WallElement {
                height_m: dh,
                bending_stiffness_nm: d,
                axial_bottom_n_m: w_per_m * (h - z0),
                axial_top_n_m: w_per_m * (h - z1),
            }
        })
        .collect();
    let lambda = buckling_load_factor(&elems).expect("greenhill solve");
    let coeff = lambda * w_per_m * h.powi(3) / d;
    let exact = 7.837_347_4;
    let rel_err = (coeff - exact).abs() / exact;
    assert!(
        rel_err < 1.0e-4,
        "Greenhill constant mismatch: got {coeff}, expected {exact} (rel_err={rel_err})"
    );
}

#[test]
fn timoshenko_square_plate_buckling_matches_4_0() {
    let side = 1.2_f64;
    let d = 400.0_f64;
    let n_load = 100.0_f64;
    let nu = 0.30_f64;
    let n = 16;
    let dh = side / f64::from(n);
    let elems: Vec<WallElement> = (0..n)
        .map(|_| WallElement {
            height_m: dh,
            bending_stiffness_nm: d,
            axial_bottom_n_m: n_load,
            axial_top_n_m: n_load,
        })
        .collect();
    let ky = std::f64::consts::PI / side;
    let lambda = plate_buckling_load_factor(
        &elems,
        ky * ky,
        ky.powi(4),
        nu,
        VerticalSupport::SimplySupportedEnds,
    )
    .expect("plate solve");
    let k_plate = lambda * n_load * side * side / (std::f64::consts::PI.powi(2) * d);
    let rel_err = (k_plate - 4.0).abs() / 4.0;
    assert!(
        rel_err < 1.0e-4,
        "Timoshenko square plate k mismatch: got {k_plate}, expected 4.0 (rel_err={rel_err})"
    );
}

#[test]
fn cylindrical_shell_and_bracing_ordering() {
    // Classical thin cylinder stress ~0.605 * E * (t / R) at nu = 0.30.
    let e_pa = 100_000.0_f64;
    let t = 0.04_f64;
    let r = 0.50_f64;
    let sigma_cr = shell_local_buckling_stress_pa(e_pa, t, r, 0.30);
    let approx = 0.605_227_5 * e_pa * (t / r);
    assert!((sigma_cr - approx).abs() / approx < 1.0e-3);

    let mat = Material::load("concrete-wolfs2018").unwrap();
    let layers: Vec<LayerSpec> = (0..20)
        .map(|i| LayerSpec {
            index: i,
            z_m: (i + 1) as f64 * 0.0095,
            height_m: 0.0095,
            width_m: 0.040,
            print_length_m: 0.6,
            travel_length_m: 0.0,
            duration_s: 12.0,
            existing_dwell_s: 0.0,
            end_time_s: (i + 1) as f64 * 12.0,
            start_line: None,
        })
        .collect();
    let zeros = [0.0; 20];
    let free = analyze_buildability(
        &mat,
        &layers,
        &zeros,
        1.5,
        &BuildabilityOptions {
            boundary: BoundaryCondition::FreeWall,
            ..BuildabilityOptions::default()
        },
        None,
    )
    .unwrap();
    let ss = analyze_buildability(
        &mat,
        &layers,
        &zeros,
        1.5,
        &BuildabilityOptions {
            boundary: BoundaryCondition::SimplySupportedWall,
            wall_length_m: Some(0.6),
            ..BuildabilityOptions::default()
        },
        None,
    )
    .unwrap();
    let clamped = analyze_buildability(
        &mat,
        &layers,
        &zeros,
        1.5,
        &BuildabilityOptions {
            boundary: BoundaryCondition::ClampedWall,
            wall_length_m: Some(0.6),
            ..BuildabilityOptions::default()
        },
        None,
    )
    .unwrap();
    let knocked = analyze_buildability(
        &mat,
        &layers,
        &zeros,
        1.5,
        &BuildabilityOptions {
            boundary: BoundaryCondition::FreeWall,
            knockdown: 0.5,
            nozzle_drag_n_m: 20.0,
            ..BuildabilityOptions::default()
        },
        None,
    )
    .unwrap();

    assert!(ss.min_buckling_sf > free.min_buckling_sf);
    assert!(clamped.min_buckling_sf > ss.min_buckling_sf);
    assert!((knocked.min_buckling_sf - 0.5 * free.min_buckling_sf).abs() < 1.0e-9);
    let expected_drag_stress = 6.0 * 20.0 * (20.0 * 0.0095) / (0.040_f64.powi(2));
    assert!(
        (knocked.layers[0].stress_pa - (free.layers[0].stress_pa + expected_drag_stress)).abs()
            < 1.0e-6
    );
}

#[test]
fn stiffer_base_raises_buckling_factor() {
    let n = 16;
    let dh = 0.05;
    let w = 800.0;
    let uniform: Vec<WallElement> = (0..n)
        .map(|i| WallElement {
            height_m: dh,
            bending_stiffness_nm: 100.0,
            axial_bottom_n_m: w * (n - i) as f64 * dh,
            axial_top_n_m: w * (n - i - 1) as f64 * dh,
        })
        .collect();
    let mut cured = uniform.clone();
    for (i, elem) in cured.iter_mut().enumerate() {
        elem.bending_stiffness_nm = 100.0 * (1.0 + (n - i) as f64 * 0.25);
    }
    let l_unif = buckling_load_factor(&uniform).unwrap();
    let l_cured = buckling_load_factor(&cured).unwrap();
    assert!(l_cured > l_unif, "expected {l_cured} > {l_unif}");
}

#[test]
fn mohr_coulomb_and_perrot_asymptote() {
    let tresca = BuildabilityProperties {
        curing_model: CuringModel::LinearMohrCoulomb,
        poisson_ratio: 0.3,
        e0_pa: 50_000.0,
        e_rate_pa_s: 10.0,
        c0_pa: 2000.0,
        c_rate_pa_s: 1.0,
        friction_angle_deg: 0.0,
        tau0_pa: 0.0,
        a_thix_pa_s: 0.0,
        t_c_s: 0.0,
    };
    assert!((uniaxial_yield_pa(&tresca, 100.0) - 2.0 * 2100.0).abs() < 1.0e-9);

    let perrot_large_tc = BuildabilityProperties {
        curing_model: CuringModel::ExponentialVonMises,
        poisson_ratio: 0.3,
        e0_pa: 50_000.0,
        e_rate_pa_s: 10.0,
        c0_pa: 0.0,
        c_rate_pa_s: 0.0,
        friction_angle_deg: 0.0,
        tau0_pa: 1500.0,
        a_thix_pa_s: 2.0,
        t_c_s: 1.0e7,
    };
    let expected = 3.0_f64.sqrt() * (1500.0 + 2.0 * 100.0);
    assert!((uniaxial_yield_pa(&perrot_large_tc, 100.0) - expected).abs() < 0.05);
}

#[test]
fn thermal_lumped_capacitance_matches_exponential_decay() {
    let mut mat = Material::load("cf-abs-baam").unwrap();
    let t = mat.thermal.as_mut().unwrap();
    t.conductivity_z_w_m_k = 0.0;
    t.conductivity_x_w_m_k = Some(0.0);
    t.emissivity = 0.0;
    t.heated_bed = false;
    t.convection_w_m2_k = 15.0;
    t.extrusion_temp_c = 240.0;
    t.ambient_temp_c = 20.0;

    let h = 0.01;
    let w = 0.02;
    let dt = 30.0;
    let layers = vec![LayerSpec {
        index: 0,
        z_m: h,
        height_m: h,
        width_m: w,
        print_length_m: 1.0,
        travel_length_m: 0.0,
        duration_s: dt,
        existing_dwell_s: 0.0,
        end_time_s: dt,
        start_line: None,
    }];
    let ov = ThermalOverrides {
        lateral_cells: Some(1),
        ..ThermalOverrides::default()
    };
    let rep = analyze_thermal(&mat, &layers, &[0.0], ov).unwrap();
    let got = rep.layers[0].substrate_temp_c;
    let h_eff = 15.0 * (2.0 + 2.0 * h / w);
    let tau = mat.common.density_kg_m3 * 1640.0 * h / h_eff;
    let expected = 20.0 + (240.0 - 20.0) * (-dt / tau).exp();
    assert!(
        (got - expected).abs() < 0.25,
        "lumped cooling mismatch: got {got} C, expected {expected} C"
    );
}

#[test]
fn thermal_2d_slab_matches_heisler_series_at_biot_1() {
    let mut mat = Material::load("cf-abs-baam").unwrap();
    let t = mat.thermal.as_mut().unwrap();
    let half_w = 0.01_f64; // full bead width = 20 mm
    let k_x = 0.20_f64;
    let h_conv = 20.0_f64; // Bi = h * L / k = 20 * 0.01 / 0.20 = 1.0 exactly
    t.conductivity_z_w_m_k = 0.0;
    t.conductivity_x_w_m_k = Some(k_x);
    t.emissivity = 0.0;
    t.heated_bed = false;
    t.convection_w_m2_k = h_conv;
    t.extrusion_temp_c = 220.0;
    t.ambient_temp_c = 20.0;

    let dt = 60.0_f64;
    // Tall single strip makes top/bottom convection < 0.2% of side cooling (adiabatic slab limit).
    let layers = vec![LayerSpec {
        index: 0,
        z_m: 10.0,
        height_m: 10.0,
        width_m: 2.0 * half_w,
        print_length_m: 1.0,
        travel_length_m: 0.0,
        duration_s: dt,
        existing_dwell_s: 0.0,
        end_time_s: dt,
        start_line: None,
    }];
    let ov = ThermalOverrides {
        lateral_cells: Some(12),
        ..ThermalOverrides::default()
    };
    let rep = analyze_thermal(&mat, &layers, &[0.0], ov).unwrap();
    let got_core = rep.layers[0].substrate_core_temp_c;
    let got_surf = rep.layers[0].substrate_surface_temp_c;
    let got_mean = rep.layers[0].substrate_temp_c;
    assert!(got_surf < got_mean && got_mean < got_core);

    let alpha = k_x / (mat.common.density_kg_m3 * 1640.0);
    let fo = alpha * dt / (half_w * half_w);
    let (exact_core, exact_surf) = exact_slab_temps(220.0, 20.0, 1.0, fo);

    assert!(
        (got_core - exact_core).abs() < 0.5,
        "2D core mismatch at Bi=1: got {got_core:.2} C, exact {exact_core:.2} C"
    );
    assert!(
        (got_surf - exact_surf).abs() < 0.5,
        "2D surface mismatch at Bi=1: got {got_surf:.2} C, exact {exact_surf:.2} C"
    );
}

fn exact_slab_temps(t0: f64, t_inf: f64, biot: f64, fo: f64) -> (f64, f64) {
    let mut theta_core = 0.0_f64;
    let mut theta_surf = 0.0_f64;
    for mode in 0..8 {
        let base = f64::from(mode) * std::f64::consts::PI;
        let mut lo = base + 1.0e-9;
        let mut hi = base + std::f64::consts::FRAC_PI_2 - 1.0e-9;
        for _ in 0..50 {
            let mid = f64::midpoint(lo, hi);
            if mid * mid.tan() < biot {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let z = f64::midpoint(lo, hi);
        let c_n = 4.0 * z.sin() / (2.0 * z + (2.0 * z).sin());
        let decay = (-z * z * fo).exp();
        theta_core += c_n * decay;
        theta_surf += c_n * decay * z.cos();
    }
    (
        t_inf + (t0 - t_inf) * theta_core,
        t_inf + (t0 - t_inf) * theta_surf,
    )
}

#[test]
fn bed_contact_resistance_slows_cooling_to_cold_bed() {
    let mut ideal = Material::load("cf-abs-baam").unwrap();
    ideal.thermal.as_mut().unwrap().bed_temp_c = 20.0;
    let mut resistive = ideal.clone();
    resistive
        .thermal
        .as_mut()
        .unwrap()
        .bed_contact_resistance_m2_k_w = 0.05;

    let layers = vec![LayerSpec {
        index: 0,
        z_m: 0.005,
        height_m: 0.005,
        width_m: 0.020,
        print_length_m: 1.0,
        travel_length_m: 0.0,
        duration_s: 10.0,
        existing_dwell_s: 0.0,
        end_time_s: 10.0,
        start_line: None,
    }];
    let r_ideal = analyze_thermal(&ideal, &layers, &[0.0], ThermalOverrides::default()).unwrap();
    let r_res = analyze_thermal(&resistive, &layers, &[0.0], ThermalOverrides::default()).unwrap();
    assert!(r_res.layers[0].substrate_temp_c > r_ideal.layers[0].substrate_temp_c + 5.0);
}

#[test]
fn thermal_radiation_cools_faster_without_overshoot() {
    let mut no_rad = Material::load("cf-abs-baam").unwrap();
    no_rad.thermal.as_mut().unwrap().emissivity = 0.0;
    let with_rad = Material::load("cf-abs-baam").unwrap();

    let layers: Vec<LayerSpec> = (0..5)
        .map(|i| LayerSpec {
            index: i,
            z_m: (i + 1) as f64 * 0.005,
            height_m: 0.005,
            width_m: 0.020,
            print_length_m: 1.0,
            travel_length_m: 0.0,
            duration_s: 40.0,
            existing_dwell_s: 0.0,
            end_time_s: (i + 1) as f64 * 40.0,
            start_line: None,
        })
        .collect();
    let r0 = analyze_thermal(&no_rad, &layers, &[0.0; 5], ThermalOverrides::default()).unwrap();
    let r1 = analyze_thermal(&with_rad, &layers, &[0.0; 5], ThermalOverrides::default()).unwrap();
    assert!(r1.layers[4].substrate_temp_c < r0.layers[4].substrate_temp_c);
    for l in &r1.layers {
        assert!(l.substrate_surface_temp_c >= 23.0 - 1.0e-5);
        assert!(l.substrate_core_temp_c >= l.substrate_temp_c - 1.0e-9);
    }
}

#[test]
fn gcode_parser_ignores_zhops_and_classifies_footprints() {
    let gcode = "\
G21
G90
M82
M104 S240
M140 S105
G0 F3000 X0 Y0 Z5
G1 Z0.5 F600
G1 X100 Y0 E10
G0 Z2.5 ; z-hop up during travel
G0 X0 Y0
G1 Z0.5
G1 X100 Y0 E20
G4 S5
G1 Z1.0
G1 X100 Y100 E30
G4 P2000
";
    let tp = parse_gcode(gcode, 0.02, 0.005, ToolpathOptions::default()).unwrap();
    assert_eq!(tp.layers.len(), 2, "z-hop must not create an extra layer");
    assert_eq!(tp.extrusion_temp_c, Some(240.0));
    assert_eq!(tp.bed_temp_c, Some(105.0));
    assert!((tp.layers[1].existing_dwell_s - 5.0).abs() < 1.0e-9);
    assert!((tp.layers[0].print_length_m - 0.2).abs() < 1.0e-9);
    assert!(tp.layers[1].duration_s > 2.0);
    assert_eq!(
        tp.footprint.as_ref().unwrap().geometry,
        GeometryClass::OpenWall
    );

    // 36-segment circular cylinder of radius 200 mm.
    let mut cyl = String::from("G21\nG90\nM83\nG1 F3000\n");
    for layer in 1..=3 {
        let z = f64::from(layer) * 10.0;
        let _ = writeln!(cyl, "G0 X200 Y0 Z{z:.2}");
        for seg in 1..=36 {
            let ang = f64::from(seg) * std::f64::consts::TAU / 36.0;
            let _ = writeln!(
                cyl,
                "G1 X{:.3} Y{:.3} E2",
                200.0 * ang.cos(),
                200.0 * ang.sin()
            );
        }
    }
    let tp_cyl = parse_gcode(&cyl, 0.04, 0.01, ToolpathOptions::default()).unwrap();
    let fp = tp_cyl.footprint.unwrap();
    assert_eq!(fp.geometry, GeometryClass::ClosedCylinder);
    assert!((fp.mean_radius_m.unwrap() - 0.200).abs() < 0.002);
}

#[test]
fn adaptive_dwell_beats_uniform_and_round_trips_both_solvers() {
    let mut concrete_gcode = String::from("G21\nG90\nM83\nG1 F6000\n");
    for layer in 1..=16 {
        let z = f64::from(layer) * 9.5;
        let _ = writeln!(
            concrete_gcode,
            "G1 X0 Y0 Z{z:.2}\nG1 X500 Y0 E10\nG1 X0 Y0 E10"
        );
    }
    let concrete = Material::load("concrete-wolfs2018").unwrap();
    let tp_c = parse_gcode(&concrete_gcode, 0.04, 0.0095, ToolpathOptions::default()).unwrap();
    let opts_unif = BuildabilityOptions {
        dwell_strategy: DwellStrategy::Uniform,
        ..BuildabilityOptions::default()
    };
    let opts_adap = BuildabilityOptions {
        dwell_strategy: DwellStrategy::Adaptive,
        ..BuildabilityOptions::default()
    };
    let before_c = analyze(
        "wall.gcode",
        &concrete,
        &tp_c,
        1.5,
        &opts_adap,
        ThermalOverrides::default(),
    )
    .unwrap();
    assert!(!before_c.passed);

    let (dwells_u, after_u) = optimize_schedule(
        "wall.gcode",
        &concrete,
        &tp_c,
        1.5,
        600.0,
        &opts_unif,
        ThermalOverrides::default(),
    )
    .unwrap();
    let (dwells_a, after_a) = optimize_schedule(
        "wall.gcode",
        &concrete,
        &tp_c,
        1.5,
        600.0,
        &opts_adap,
        ThermalOverrides::default(),
    )
    .unwrap();
    assert!(after_u.passed && after_a.passed);
    let total_u: f64 = dwells_u.iter().sum();
    let total_a: f64 = dwells_a.iter().sum();
    assert!(
        total_a < total_u,
        "adaptive dwell ({total_a:.1} s) should be shorter than uniform ({total_u:.1} s)"
    );

    let patched_c = inject_gcode_dwells(&concrete_gcode, &tp_c, &dwells_a);
    let tp_c2 = parse_gcode(&patched_c, 0.04, 0.0095, ToolpathOptions::default()).unwrap();
    let recheck_c = analyze(
        "fixed.gcode",
        &concrete,
        &tp_c2,
        1.5,
        &opts_adap,
        ThermalOverrides::default(),
    )
    .unwrap();
    assert!(
        recheck_c.passed,
        "re-parsed concrete G-code must pass, got SF {:?}",
        recheck_c.buildability.as_ref().map(|b| b.governing_sf)
    );
}

#[test]
fn polymer_2d_thermal_fix_round_trip_and_html() {
    let mut abs_gcode = String::from("G21\nG90\nM83\nM104 S240\nM140 S105\nG1 F3600\n");
    for layer in 1..=12 {
        let z = f64::from(layer) * 5.0;
        let _ = writeln!(
            abs_gcode,
            "G1 X0 Y0 Z{z:.2}\nG1 X120 Y0 E4\nG1 X120 Y120 E4\nG1 X0 Y120 E4\nG1 X0 Y0 E4"
        );
    }
    let abs = Material::load("cf-abs-baam").unwrap();
    let tp_a = parse_gcode(&abs_gcode, 0.02, 0.005, ToolpathOptions::default()).unwrap();
    assert_eq!(
        tp_a.footprint.as_ref().unwrap().geometry,
        GeometryClass::ClosedBox
    );

    let before_a = analyze(
        "box.gcode",
        &abs,
        &tp_a,
        1.5,
        &BuildabilityOptions::default(),
        ThermalOverrides::default(),
    )
    .unwrap();
    assert!(before_a.thermal.as_ref().unwrap().slump_layers > 0);
    assert_eq!(
        before_a.thermal.as_ref().unwrap().layers[0].status,
        ThermalStatus::SlumpRisk
    );

    let (dwells_abs, after_a) = optimize_schedule(
        "box.gcode",
        &abs,
        &tp_a,
        1.5,
        240.0,
        &BuildabilityOptions::default(),
        ThermalOverrides::default(),
    )
    .unwrap();
    assert_eq!(after_a.thermal.as_ref().unwrap().slump_layers, 0);
    let patched_a = inject_gcode_dwells(&abs_gcode, &tp_a, &dwells_abs);
    let reparsed_abs = parse_gcode(&patched_a, 0.02, 0.005, ToolpathOptions::default()).unwrap();
    let recheck_a = analyze(
        "fixed_box.gcode",
        &abs,
        &reparsed_abs,
        1.5,
        &BuildabilityOptions::default(),
        ThermalOverrides::default(),
    )
    .unwrap();
    assert_eq!(recheck_a.thermal.as_ref().unwrap().slump_layers, 0);

    let html = render_html(&recheck_a);
    assert!(html.contains("<svg") && html.contains("Core T") && html.contains("Surface T"));
    assert!(!html.contains("http://") && !html.contains("https://"));
}

#[test]
fn calibrate_buildability_and_thermal_recover_parameters() {
    let base_c = Material::load("clay-extrusion").unwrap();
    let uct_csv = "\
age_s,e_kpa,c_kpa
0,80.0,2.50
300,86.0,2.80
600,92.0,3.10
900,98.0,3.40
";
    let (cal_c, sum_c) = calibrate_buildability_from_csv(&base_c, uct_csv).unwrap();
    let props = cal_c.buildability.as_ref().unwrap();
    assert!(!cal_c.illustrative);
    assert!((props.e0_pa - 80_000.0).abs() < 1.0);
    assert!((props.e_rate_pa_s - 20.0).abs() < 1.0e-3);
    assert!((props.c0_pa - 2500.0).abs() < 1.0);
    assert!((props.c_rate_pa_s - 1.0).abs() < 1.0e-3);
    assert!(sum_c.r_squared.unwrap() > 0.999);
    let toml_out = cal_c.to_toml_string().unwrap();
    let reloaded: Material = toml::from_str(&toml_out).unwrap();
    reloaded.validate().unwrap();

    // Generate synthetic IR surface cooling curve from h=28, k_x=0.45, fit starting from h=10, k_x=0.20.
    let mut truth = Material::load("cf-abs-baam").unwrap();
    truth.thermal.as_mut().unwrap().convection_w_m2_k = 28.0;
    truth.thermal.as_mut().unwrap().conductivity_x_w_m_k = Some(0.45);
    let mut ir_csv = String::from("time_s,temp_c\n");
    for &t_s in &[10.0, 25.0, 50.0, 90.0, 140.0] {
        let layer = vec![LayerSpec {
            index: 0,
            z_m: 0.005,
            height_m: 0.005,
            width_m: 0.020,
            print_length_m: 1.0,
            travel_length_m: 0.0,
            duration_s: t_s,
            existing_dwell_s: 0.0,
            end_time_s: t_s,
            start_line: None,
        }];
        let rep = analyze_thermal(&truth, &layer, &[0.0], ThermalOverrides::default()).unwrap();
        let _ = writeln!(
            ir_csv,
            "{t_s:.1},{:.3}",
            rep.layers[0].substrate_surface_temp_c
        );
    }
    let base_p = Material::load("cf-abs-baam").unwrap();
    let (cal_p, sum_p) = calibrate_thermal_from_csv(
        &base_p,
        &ir_csv,
        0.020,
        0.005,
        ThermalOverrides::default(),
        false,
    )
    .unwrap();
    assert!(!cal_p.illustrative);
    assert!(
        sum_p.rmse < 0.5,
        "expected calibrated IR RMSE < 0.5 C, got {:.3} C",
        sum_p.rmse
    );
    assert!(sum_p.rmse < sum_p.initial_rmse.unwrap());
}

#[test]
fn varjam_compas_fab_and_robodk_interop() {
    let json = r#"{
      "schema": "varjam-compas-fab-handoff/1",
      "units": "millimeters",
      "frames": [
        {"point": [0,0,9.5], "xaxis": [1,0,0], "yaxis": [0,1,0], "layer": 0, "extrusion": false, "seam": true, "speed": 100, "bead_width": 40, "bead_height": 9.5},
        {"point": [500,0,9.5], "xaxis": [1,0,0], "yaxis": [0,1,0], "layer": 0, "extrusion": true, "seam": false, "speed": 100, "bead_width": 40, "bead_height": 9.5},
        {"point": [500,0,19.0], "xaxis": [1,0,0], "yaxis": [0,1,0], "layer": 1, "extrusion": false, "seam": true, "speed": 100, "bead_width": 40, "bead_height": 9.5},
        {"point": [0,0,19.0], "xaxis": [-1,0,0], "yaxis": [0,-1,0], "layer": 1, "extrusion": true, "seam": false, "speed": 100, "bead_width": 40, "bead_height": 9.5}
      ]
    }"#;
    let tp = parse_compas_fab_json(json, 0.04, 0.0095, ToolpathOptions::default()).unwrap();
    assert_eq!(tp.layers.len(), 2);
    assert!((tp.layers[0].print_length_m - 0.5).abs() < 1.0e-9);
    assert!((tp.layers[0].duration_s - 5.0).abs() < 1.0e-9);

    let csv = "\
layer,stroke,waypoint,x,y,z,xx,xy,xz,yx,yy,yz,zx,zy,zz,extrusion,seam,speed,bead_width,bead_height,flow_proxy
0,0,0,0,0,10,1,0,0,0,1,0,0,0,1,false,true,100,40,10,0
0,0,1,400,0,10,1,0,0,0,1,0,0,0,1,true,false,100,40,10,1
1,0,0,400,0,20,1,0,0,0,1,0,0,0,1,false,true,100,40,10,0
1,0,1,0,0,20,1,0,0,0,1,0,0,0,1,true,false,100,40,10,1
";
    let tp_csv = parse_robodk_csv(csv, 0.04, 0.01, ToolpathOptions::default()).unwrap();
    assert_eq!(tp_csv.layers.len(), 2);
    assert!((tp_csv.layers[1].print_length_m - 0.4).abs() < 1.0e-9);
}

#[test]
fn wolfs2018_sanity_check_and_invalid_inputs() {
    let mat = Material::load("concrete-wolfs2018").unwrap();
    let layers: Vec<LayerSpec> = (0..30)
        .map(|i| LayerSpec {
            index: i,
            z_m: (i + 1) as f64 * 0.0095,
            height_m: 0.0095,
            width_m: 0.040,
            print_length_m: 1.5,
            travel_length_m: 0.0,
            duration_s: 9.0,
            existing_dwell_s: 0.0,
            end_time_s: (i + 1) as f64 * 9.0,
            start_line: None,
        })
        .collect();
    let rep = analyze_buildability(
        &mat,
        &layers,
        &[0.0; 30],
        1.0,
        &BuildabilityOptions::default(),
        None,
    )
    .unwrap();
    let expected_stress_base = 2070.0 * GRAVITY_M_S2 * 30.0 * 0.0095;
    let expected_stress_l1 = 2070.0 * GRAVITY_M_S2 * 29.0 * 0.0095;
    assert!((rep.layers[0].stress_pa - expected_stress_base).abs() < 1.0e-6);
    assert!((rep.layers[1].stress_pa - expected_stress_l1).abs() < 1.0e-6);
    assert!(rep.min_buckling_sf > 0.0 && rep.min_buckling_sf.is_finite());

    assert!(Material::load("does-not-exist").is_err());
    assert!(parse_gcode("G1 X10 Y0 E1\n", 0.02, 0.005, ToolpathOptions::default()).is_err());
}
