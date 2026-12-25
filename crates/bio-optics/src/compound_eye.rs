//! Front-End C: Compound Eye Ommatidial Arrays (Land & Nilsson Types 6-9:
//! Apposition, Neural Superposition, Refracting Superposition, and Reflecting Superposition).

use crate::land_nilsson_sensitivity;
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

/// Compound eye optical architecture (Land & Nilsson Types 6-9).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum CompoundArchitecture {
    /// Type 6: Isolated ommatidia (honeybee, dragonfly, mantis shrimp).
    Apposition,
    /// Type 7: Open rhabdom pooling 6-7 neighboring off-axis facets onto one lamina cartridge (Diptera / fruit fly).
    NeuralSuperposition { pooled_facets: u32 },
    /// Type 8: Clear-zone Keplerian GRIN facets converging onto deep retina (nocturnal hawkmoths).
    RefractingSuperposition { superposition_aperture_facets: u32 },
    /// Type 9: Square-cross-section orthogonal mirror boxes bouncing rays to common focus (decapod lobsters).
    ReflectingSuperposition { mirror_box_facets: u32 },
}

/// Functional zone tag for specialized ommatidia (e.g., dragonfly dorsal acute zone, mantis shrimp midband).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum OmmatidiumZone {
    Standard,
    DorsalRimPolarization,
    AcuteZone,
    MidbandSpectralRow(u8),
    MidbandPolarizationRow(u8),
}

/// Single ommatidial optical channel in spherical eye coordinates.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct Ommatidium {
    /// Unit optical axis pointing outward into the world.
    pub axis: [f64; 3],
    /// Facet aperture diameter `D` `[um]`.
    pub facet_diameter_um: f64,
    /// Interommatidial spacing `Delta_phi` `[rad]`.
    pub interommatidial_angle_rad: f64,
    /// Angular acceptance FWHM `Delta_rho` `[rad]` (combining receptor geometry & diffraction).
    pub acceptance_angle_rad: f64,
    pub zone: OmmatidiumZone,
}

impl Ommatidium {
    /// Gaussian angular acceptance function `A(theta) = exp(-4 * ln(2) * (theta / Delta_rho)^2)`.
    pub fn angular_acceptance(&self, ray_dir: [f64; 3]) -> f64 {
        let len = (ray_dir[0] * ray_dir[0] + ray_dir[1] * ray_dir[1] + ray_dir[2] * ray_dir[2])
            .sqrt()
            .max(1e-15);
        let cos_t = ((self.axis[0] * ray_dir[0]
            + self.axis[1] * ray_dir[1]
            + self.axis[2] * ray_dir[2])
            / len)
            .clamp(-1.0, 1.0);
        let theta = cos_t.acos();
        let ratio = theta / self.acceptance_angle_rad.max(1e-9);
        (-4.0 * 2.0_f64.ln() * ratio * ratio).exp()
    }
}

/// Complete compound eye optical front-end model.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CompoundEyeModel {
    pub architecture: CompoundArchitecture,
    /// Facet diameter `D` `[um]`.
    pub facet_diameter_um: f64,
    /// Focal length `f` `[um]`.
    pub focal_length_um: f64,
    /// Rhabdom diameter `d` `[um]`.
    pub rhabdom_diameter_um: f64,
    /// Rhabdom length `l` `[um]`.
    pub rhabdom_length_um: f64,
    /// Absorption coefficient `k` `[um^-1]` (typical rhabdom: `0.005-0.010 um^-1`).
    pub absorption_k_per_um: f64,
    /// Mean interommatidial angle `Delta_phi` `[deg]`.
    pub interommatidial_angle_deg: f64,
    /// Warrant (1999) nocturnal spatial pooling factor (`1.0` = no pooling; `>1.0` widens acceptance).
    pub spatial_summation_factor: f64,
}

impl CompoundEyeModel {
    /// Western honeybee (*Apis mellifera*) apposition eye.
    pub fn honeybee() -> Self {
        Self {
            architecture: CompoundArchitecture::Apposition,
            facet_diameter_um: 25.0,
            focal_length_um: 60.0,
            rhabdom_diameter_um: 2.0,
            rhabdom_length_um: 300.0,
            absorption_k_per_um: 0.007,
            interommatidial_angle_deg: 1.5,
            spatial_summation_factor: 1.0,
        }
    }

    /// Fruit fly (*Drosophila melanogaster*) neural superposition eye (`6` pooled R1-6 facets).
    pub fn fruit_fly() -> Self {
        Self {
            architecture: CompoundArchitecture::NeuralSuperposition { pooled_facets: 6 },
            facet_diameter_um: 16.0,
            focal_length_um: 20.0,
            rhabdom_diameter_um: 1.6,
            rhabdom_length_um: 80.0,
            absorption_k_per_um: 0.007,
            interommatidial_angle_deg: 4.6,
            spatial_summation_factor: 1.0,
        }
    }

    /// Elephant hawkmoth (*Deilephila elpenor*) nocturnal refracting superposition eye.
    pub fn hawkmoth() -> Self {
        Self {
            architecture: CompoundArchitecture::RefractingSuperposition {
                superposition_aperture_facets: 350,
            },
            facet_diameter_um: 30.0,
            focal_length_um: 700.0,
            rhabdom_diameter_um: 12.0,
            rhabdom_length_um: 250.0,
            absorption_k_per_um: 0.007,
            interommatidial_angle_deg: 1.8,
            spatial_summation_factor: 2.0,
        }
    }

    /// American lobster (*Homarus americanus*) reflecting superposition square-mirror-box eye.
    pub fn lobster() -> Self {
        Self {
            architecture: CompoundArchitecture::ReflectingSuperposition {
                mirror_box_facets: 180,
            },
            facet_diameter_um: 55.0,
            focal_length_um: 1200.0,
            rhabdom_diameter_um: 16.0,
            rhabdom_length_um: 300.0,
            absorption_k_per_um: 0.007,
            interommatidial_angle_deg: 2.0,
            spatial_summation_factor: 1.5,
        }
    }

    /// Combined geometric + diffraction + nocturnal-summation acceptance angle `Delta_rho` `[rad]`.
    pub fn acceptance_angle_rad(&self, wavelength_nm: f64) -> f64 {
        let lam_um = wavelength_nm * 1e-3;
        let diff_rad = lam_um / self.facet_diameter_um;
        let geom_rad = self.rhabdom_diameter_um / self.focal_length_um;
        (diff_rad * diff_rad + geom_rad * geom_rad).sqrt() * self.spatial_summation_factor.max(1.0)
    }

    /// Snyder's eye parameter `p = D * Delta_phi` `[um * rad]`.
    pub fn snyder_eye_parameter_um_rad(&self) -> f64 {
        self.facet_diameter_um * self.interommatidial_angle_deg.to_radians()
    }

    /// Compound-eye Nyquist cutoff `[cpd]` (`hexagonal = true`: `1 / (sqrt(3) * Delta_phi_deg)`).
    pub fn nyquist_cpd(&self, hexagonal: bool) -> f64 {
        let dphi = self.interommatidial_angle_deg.max(1e-6);
        if hexagonal {
            1.0 / (3.0_f64.sqrt() * dphi)
        } else {
            1.0 / (2.0 * dphi)
        }
    }

    /// Effective photon-capture sensitivity `S` `[um^2 * sr]` including superposition facet gain.
    pub fn effective_sensitivity_um2_sr(&self) -> f64 {
        let single = land_nilsson_sensitivity(
            self.facet_diameter_um,
            self.focal_length_um,
            self.rhabdom_diameter_um,
            self.absorption_k_per_um,
            self.rhabdom_length_um,
            true,
        );
        let gain = match self.architecture {
            CompoundArchitecture::Apposition => 1.0,
            CompoundArchitecture::NeuralSuperposition { pooled_facets } => pooled_facets as f64,
            CompoundArchitecture::RefractingSuperposition {
                superposition_aperture_facets,
            } => (superposition_aperture_facets as f64) * 0.65,
            CompoundArchitecture::ReflectingSuperposition { mirror_box_facets } => {
                // Orthogonal square mirror boxes reflect ~60% efficiency across pooled facets
                (mirror_box_facets as f64) * 0.60
            }
        };
        single * gain * self.spatial_summation_factor.powi(2)
    }

    /// Trace a 2D ray inside a lobster square-prism reflecting superposition mirror box (Type 9):
    /// two orthogonal reflections reverse transverse slope toward the common focal point at `R/2`.
    pub fn trace_reflecting_superposition_ray(
        eye_radius_mm: f64,
        mirror_box_half_width_mm: f64,
        entry_angle_rad: f64,
    ) -> (f64, f64) {
        // Mirror box oriented radially along the sphere; ray bounces off side mirror wall and redirects
        // by `-entry_angle_rad` relative to the radial normal, focusing at concentric depth `R / 2`.
        let focus_radius_mm = 0.5 * eye_radius_mm;
        let lateral_aberration_mm = mirror_box_half_width_mm * entry_angle_rad.sin().abs();
        (focus_radius_mm, lateral_aberration_mm)
    }

    /// Generate a uniform Fibonacci hemispherical ommatidial lattice facing `-z` (world forward),
    /// tagging optional mantis-shrimp 6-row midband or dorsal-rim polarization ommatidia.
    pub fn build_hemisphere_lattice(
        &self,
        num_ommatidia: usize,
        wavelength_nm: f64,
        with_mantis_midband: bool,
    ) -> Vec<Ommatidium> {
        let golden = PI * (3.0 - 5.0_f64.sqrt());
        let dphi = self.interommatidial_angle_deg.to_radians();
        let drho = self.acceptance_angle_rad(wavelength_nm);
        let mut out = Vec::with_capacity(num_ommatidia);

        for i in 0..num_ommatidia {
            // Map i into forward hemisphere (z <= 0)
            let frac = (i as f64 + 0.5) / (num_ommatidia as f64);
            let z = -frac; // 0 to -1
            let r_xy = (1.0 - z * z).max(0.0).sqrt();
            let phi = golden * (i as f64);
            let x = r_xy * phi.cos();
            let y = r_xy * phi.sin();

            let elev_deg = y.asin().to_degrees();
            let zone = if with_mantis_midband && elev_deg.abs() <= 6.0 {
                // 6 horizontal rows spanning -6..+6 deg: rows 1..4 spectral, rows 5..6 polarization
                let row = (((elev_deg + 6.0) / 2.0).floor() as i32).clamp(0, 5) as u8 + 1;
                if row <= 4 {
                    OmmatidiumZone::MidbandSpectralRow(row)
                } else {
                    OmmatidiumZone::MidbandPolarizationRow(row)
                }
            } else if elev_deg > 65.0 {
                OmmatidiumZone::DorsalRimPolarization
            } else {
                OmmatidiumZone::Standard
            };

            out.push(Ommatidium {
                axis: [x, y, z],
                facet_diameter_um: self.facet_diameter_um,
                interommatidial_angle_rad: dphi,
                acceptance_angle_rad: drho,
                zone,
            });
        }
        out
    }
}
