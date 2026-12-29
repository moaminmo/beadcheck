//! Physics verification and end-to-end toolpath tests for `beadcheck`.

use beadcheck::buildability::{
    GRAVITY_M_S2, WallElement, analyze_buildability, buckling_load_factor, uniaxial_yield_pa,
};
use beadcheck::material::{BuildabilityProperties, CuringModel, Material};
use beadcheck::report::render_html;
use beadcheck::thermal::{ThermalOverrides, ThermalStatus, analyze_thermal};
use beadcheck::toolpath::{
    LayerSpec, ToolpathOptions, inject_gcode_dwells, parse_compas_fab_json, parse_gcode,
    parse_robodk_csv,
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
    let w_per_m = 200.0_f64; // rho * g * b (N/m²)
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
        // Older lower layers are stiffer.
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
    t.emissivity = 0.0;
    t.heated_bed = false;
    t.convection_w_m2_k = 15.0;
    t.extrusion_temp_c = 240.0;
    t.ambient_temp_c = 20.0;

    // Single cell with total exposed area per plan area: top(1) + bot(1) + 2*h/w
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
    let rep = analyze_thermal(&mat, &layers, &[0.0], ThermalOverrides::default()).unwrap();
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
        assert!(l.substrate_temp_c >= 23.0 - 1.0e-6);
    }
}

#[test]
fn gcode_parser_ignores_zhops_and_handles_modes() {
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
    assert!(
        (tp.layers[1].existing_dwell_s - 5.0).abs() < 1.0e-9,
        "G4 S5 before layer 2 should be recorded as layer 2 pre-layer dwell"
    );
    assert!((tp.layers[0].print_length_m - 0.2).abs() < 1.0e-9);
    // Trailing G4 P2000 (2.0 s) is folded into the last layer's duration.
    assert!(tp.layers[1].duration_s > 2.0);
}

#[test]
fn fix_gcode_round_trip_passes_concrete_and_polymer() {
    // 1. Fast 16-layer concrete wall (152 mm tall, 40 mm wide) buckles without dwells,
    //    then passes once uniform curing pauses are injected and re-parsed.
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
    let before_c = analyze(
        "wall.gcode",
        &concrete,
        &tp_c,
        1.5,
        ThermalOverrides::default(),
    )
    .unwrap();
    assert!(!before_c.passed, "fast 16-layer wall should flag risk");

    let (dwells_c, after_c) = optimize_schedule(
        "wall.gcode",
        &concrete,
        &tp_c,
        1.5,
        180.0,
        ThermalOverrides::default(),
    )
    .unwrap();
    assert!(
        after_c.passed,
        "16-layer wall should pass with dwell: {:?}",
        after_c.buildability.as_ref().map(|b| b.governing_sf)
    );
    let patched_c = inject_gcode_dwells(&concrete_gcode, &tp_c, &dwells_c);
    let tp_c2 = parse_gcode(&patched_c, 0.04, 0.0095, ToolpathOptions::default()).unwrap();
    let recheck_c = analyze(
        "fixed.gcode",
        &concrete,
        &tp_c2,
        1.5,
        ThermalOverrides::default(),
    )
    .unwrap();
    assert!(
        recheck_c.passed,
        "re-parsed concrete G-code must pass, got SF {:?}",
        recheck_c.buildability.as_ref().map(|b| b.governing_sf)
    );

    // 2. Fast small CF/ABS loop that flags slump risk unless cooling dwells are added.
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
    let before_a = analyze("box.gcode", &abs, &tp_a, 1.5, ThermalOverrides::default()).unwrap();
    assert!(before_a.thermal.as_ref().unwrap().slump_layers > 0);
    assert_eq!(
        before_a.thermal.as_ref().unwrap().layers[0].status,
        ThermalStatus::SlumpRisk
    );

    let (dwells_a, after_a) = optimize_schedule(
        "box.gcode",
        &abs,
        &tp_a,
        1.5,
        180.0,
        ThermalOverrides::default(),
    )
    .unwrap();
    assert_eq!(after_a.thermal.as_ref().unwrap().slump_layers, 0);
    let patched_a = inject_gcode_dwells(&abs_gcode, &tp_a, &dwells_a);
    let reparsed_abs = parse_gcode(&patched_a, 0.02, 0.005, ToolpathOptions::default()).unwrap();
    let recheck_a = analyze(
        "fixed_box.gcode",
        &abs,
        &reparsed_abs,
        1.5,
        ThermalOverrides::default(),
    )
    .unwrap();
    assert_eq!(recheck_a.thermal.as_ref().unwrap().slump_layers, 0);

    // Ensure HTML report renders cleanly with inline SVG and no external URLs.
    let html = render_html(&recheck_a);
    assert!(html.contains("<svg"));
    assert!(!html.contains("http://") && !html.contains("https://"));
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
    // Thin wall of 40 mm width, 9.5 mm layer height, 9 s per layer.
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
    let rep = analyze_buildability(&mat, &layers, &[0.0; 30], 1.0).unwrap();
    // Base of layer 0 supports all 30 layers; base of layer 1 supports 29 layers.
    let expected_stress_base = 2070.0 * GRAVITY_M_S2 * 30.0 * 0.0095;
    let expected_stress_l1 = 2070.0 * GRAVITY_M_S2 * 29.0 * 0.0095;
    assert!((rep.layers[0].stress_pa - expected_stress_base).abs() < 1.0e-6);
    assert!((rep.layers[1].stress_pa - expected_stress_l1).abs() < 1.0e-6);
    assert!(rep.min_buckling_sf > 0.0 && rep.min_buckling_sf.is_finite());

    assert!(Material::load("does-not-exist").is_err());
    assert!(parse_gcode("G1 X10 Y0 E1\n", 0.02, 0.005, ToolpathOptions::default()).is_err());
}
