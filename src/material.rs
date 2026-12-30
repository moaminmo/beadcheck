//! Material presets and TOML loading for process-physics screening.

use serde::{Deserialize, Serialize};
use std::fs;
use std::path::Path;

const PRESETS: &[(&str, &str)] = &[
    (
        "concrete-wolfs2018",
        include_str!("../materials/concrete-wolfs2018.toml"),
    ),
    (
        "concrete-perrot2016",
        include_str!("../materials/concrete-perrot2016.toml"),
    ),
    (
        "clay-extrusion",
        include_str!("../materials/clay-extrusion.toml"),
    ),
    ("cf-abs-baam", include_str!("../materials/cf-abs-baam.toml")),
    (
        "neat-abs-lfam",
        include_str!("../materials/neat-abs-lfam.toml"),
    ),
];

/// Material process family selecting the active physics solver.
#[derive(Clone, Copy, Debug, Eq, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum MaterialFamily {
    /// Early-age thixotropic or curing paste/mortar/clay checked for plastic collapse and buckling.
    Cementitious,
    /// Molten thermoplastic bead checked for transient cooling, cold joints, and slump risk.
    Polymer,
}

/// Strength and stiffness build-up law for cementitious or clay extrusion.
#[derive(Clone, Copy, Debug, Eq, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum CuringModel {
    /// Linear `E(t)` and `c(t)` with Mohr-Coulomb uniaxial yield strength (Wolfs et al. 2018).
    LinearMohrCoulomb,
    /// Exponential Perrot et al. (2016) `tau_0(t)` with von Mises yield strength (Roussel 2018).
    ExponentialVonMises,
}

/// Shared physical and default geometric properties.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct CommonProperties {
    /// Bulk density in kg/m³.
    pub density_kg_m3: f64,
    /// Default bead width in metres when the input toolpath does not specify one.
    pub default_bead_width_m: f64,
    /// Default layer height in metres when the input toolpath does not specify one.
    pub default_layer_height_m: f64,
}

/// Early-age mechanical properties for buildability screening.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct BuildabilityProperties {
    /// Active strength build-up law.
    pub curing_model: CuringModel,
    /// Poisson's ratio for plate bending stiffness (`0 <= nu < 0.5`).
    pub poisson_ratio: f64,
    /// Initial Young's modulus `E_0` in Pa.
    pub e0_pa: f64,
    /// Linear Young's modulus growth rate `dE/dt` in Pa/s.
    pub e_rate_pa_s: f64,
    /// Initial cohesion `c_0` in Pa (used by `LinearMohrCoulomb`).
    #[serde(default)]
    pub c0_pa: f64,
    /// Linear cohesion growth rate `dc/dt` in Pa/s (used by `LinearMohrCoulomb`).
    #[serde(default)]
    pub c_rate_pa_s: f64,
    /// Angle of internal friction in degrees (used by `LinearMohrCoulomb`).
    #[serde(default)]
    pub friction_angle_deg: f64,
    /// Initial static shear yield stress `tau_0,0` in Pa (used by `ExponentialVonMises`).
    #[serde(default)]
    pub tau0_pa: f64,
    /// Structuration rate `A_thix` in Pa/s (used by `ExponentialVonMises`).
    #[serde(default)]
    pub a_thix_pa_s: f64,
    /// Characteristic transition time `t_c` in seconds (used by `ExponentialVonMises`).
    #[serde(default)]
    pub t_c_s: f64,
}

/// Transient heat-transfer properties for polymer / LFAM extrusion.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ThermalProperties {
    /// Specific heat capacity `c_p` in J/(kg·K).
    pub specific_heat_j_kg_k: f64,
    /// Through-layer thermal conductivity `k_z` in W/(m·K).
    pub conductivity_z_w_m_k: f64,
    /// Cross-bead lateral thermal conductivity `k_x` in W/(m·K); defaults to `k_z` when omitted.
    #[serde(default)]
    pub conductivity_x_w_m_k: Option<f64>,
    /// Thermal contact resistance between layer 0 and the build plate in m²·K/W (0 = ideal contact).
    #[serde(default)]
    pub bed_contact_resistance_m2_k_w: f64,
    /// Surface emissivity `epsilon` (`0..=1`).
    pub emissivity: f64,
    /// Convective heat transfer coefficient `h` in W/(m²·K).
    pub convection_w_m2_k: f64,
    /// Extruded bead temperature in °C.
    pub extrusion_temp_c: f64,
    /// Build plate temperature in °C.
    pub bed_temp_c: f64,
    /// Ambient air temperature in °C.
    pub ambient_temp_c: f64,
    /// Glass transition temperature `T_g` in °C.
    pub glass_transition_c: f64,
    /// Minimum acceptable substrate temperature before deposition in °C.
    pub min_substrate_temp_c: f64,
    /// Maximum acceptable substrate temperature before deposition in °C.
    pub max_substrate_temp_c: f64,
    /// When true, `z = 0` is clamped to `bed_temp_c`; otherwise it convects/radiates to ambient.
    #[serde(default = "default_true")]
    pub heated_bed: bool,
}

const fn default_true() -> bool {
    true
}

/// Complete material specification.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Material {
    /// Machine-friendly preset identifier.
    pub name: String,
    /// Human-readable label.
    pub display_name: String,
    /// Active physics family.
    pub family: MaterialFamily,
    /// Literature source and calibration note.
    pub source: String,
    /// True when the values are illustrative screening defaults rather than a single lab mix.
    #[serde(default)]
    pub illustrative: bool,
    /// Shared bulk density and default bead dimensions.
    pub common: CommonProperties,
    /// Mechanical parameters (required for `cementitious`).
    pub buildability: Option<BuildabilityProperties>,
    /// Thermal parameters (required for `polymer`).
    pub thermal: Option<ThermalProperties>,
}

impl Material {
    /// Returns all bundled material presets.
    #[must_use]
    pub fn built_ins() -> Vec<Self> {
        PRESETS
            .iter()
            .map(|(name, raw)| {
                let mat: Self = toml::from_str(raw)
                    .unwrap_or_else(|err| panic!("invalid bundled preset {name}: {err}"));
                mat.validate()
                    .unwrap_or_else(|err| panic!("invalid bundled preset {name}: {err}"));
                mat
            })
            .collect()
    }

    /// Loads a material either by built-in preset name or from a TOML file path.
    pub fn load(name_or_path: &str) -> Result<Self, String> {
        let raw = if let Some((_, preset)) = PRESETS.iter().find(|(n, _)| *n == name_or_path) {
            (*preset).to_owned()
        } else {
            let path = Path::new(name_or_path);
            fs::read_to_string(path).map_err(|err| {
                format!("unknown preset '{name_or_path}' and failed to read file: {err}")
            })?
        };
        let mat: Self =
            toml::from_str(&raw).map_err(|err| format!("failed to parse material TOML: {err}"))?;
        mat.validate()?;
        Ok(mat)
    }

    /// Serializes this material specification as valid TOML.
    pub fn to_toml_string(&self) -> Result<String, String> {
        toml::to_string_pretty(self).map_err(|err| format!("failed to serialize material: {err}"))
    }

    /// Validates physical bounds and family-specific sections.
    pub fn validate(&self) -> Result<(), String> {
        let c = &self.common;
        check_positive("density_kg_m3", c.density_kg_m3)?;
        check_positive("default_bead_width_m", c.default_bead_width_m)?;
        check_positive("default_layer_height_m", c.default_layer_height_m)?;

        match self.family {
            MaterialFamily::Cementitious => {
                let b = self
                    .buildability
                    .as_ref()
                    .ok_or("cementitious material requires [buildability] section")?;
                if !b.poisson_ratio.is_finite() || !(0.0..0.5).contains(&b.poisson_ratio) {
                    return Err("poisson_ratio must be finite and in [0, 0.5)".into());
                }
                check_positive("e0_pa", b.e0_pa)?;
                check_non_negative("e_rate_pa_s", b.e_rate_pa_s)?;
                match b.curing_model {
                    CuringModel::LinearMohrCoulomb => {
                        check_positive("c0_pa", b.c0_pa)?;
                        check_non_negative("c_rate_pa_s", b.c_rate_pa_s)?;
                        if !b.friction_angle_deg.is_finite()
                            || !(0.0..90.0).contains(&b.friction_angle_deg)
                        {
                            return Err("friction_angle_deg must be in [0, 90)".into());
                        }
                    }
                    CuringModel::ExponentialVonMises => {
                        check_positive("tau0_pa", b.tau0_pa)?;
                        check_non_negative("a_thix_pa_s", b.a_thix_pa_s)?;
                        if !b.t_c_s.is_finite() || b.t_c_s < 0.0 {
                            return Err("t_c_s must be finite and >= 0".into());
                        }
                    }
                }
            }
            MaterialFamily::Polymer => {
                let t = self
                    .thermal
                    .as_ref()
                    .ok_or("polymer material requires [thermal] section")?;
                check_positive("specific_heat_j_kg_k", t.specific_heat_j_kg_k)?;
                check_non_negative("conductivity_z_w_m_k", t.conductivity_z_w_m_k)?;
                if let Some(kx) = t.conductivity_x_w_m_k {
                    check_non_negative("conductivity_x_w_m_k", kx)?;
                }
                check_non_negative(
                    "bed_contact_resistance_m2_k_w",
                    t.bed_contact_resistance_m2_k_w,
                )?;
                if !t.emissivity.is_finite() || !(0.0..=1.0).contains(&t.emissivity) {
                    return Err("emissivity must be in [0, 1]".into());
                }
                check_non_negative("convection_w_m2_k", t.convection_w_m2_k)?;
                for (label, value) in [
                    ("extrusion_temp_c", t.extrusion_temp_c),
                    ("bed_temp_c", t.bed_temp_c),
                    ("ambient_temp_c", t.ambient_temp_c),
                    ("glass_transition_c", t.glass_transition_c),
                    ("min_substrate_temp_c", t.min_substrate_temp_c),
                    ("max_substrate_temp_c", t.max_substrate_temp_c),
                ] {
                    if !value.is_finite() || value <= -273.15 {
                        return Err(format!("{label} must be finite and > -273.15 C"));
                    }
                }
                if t.min_substrate_temp_c > t.max_substrate_temp_c {
                    return Err("min_substrate_temp_c must be <= max_substrate_temp_c".into());
                }
            }
        }
        Ok(())
    }
}

fn check_positive(name: &str, value: f64) -> Result<(), String> {
    if !value.is_finite() || value <= 0.0 {
        return Err(format!("{name} must be finite and > 0"));
    }
    Ok(())
}

fn check_non_negative(name: &str, value: f64) -> Result<(), String> {
    if !value.is_finite() || value < 0.0 {
        return Err(format!("{name} must be finite and >= 0"));
    }
    Ok(())
}
