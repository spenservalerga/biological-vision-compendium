//! Compiles any schema-validated `SpeciesProfile` from `data/species_visual_catalog.json`
//! into an executable optical + pre-receptor + polarization + photoreceptor pipeline (`SpeciesEyeRig`).

use bio_optics::{
    mantis_shrimp_circular_analyzer, stokes_mueller_linear_analyzer,
    watson_yellott_2012_pupil_diameter, ApertureMask, OpticalFrontEnd, StokesVec,
};
use bio_retina::{
    Chromophore, OcularMediaFilter, OilDropletType, PreReceptorStack, HUMAN_CONE_DARK_RATE_HZ,
    HUMAN_ROD_DARK_RATE_HZ,
};
use bio_schema::{
    ChromophoreType, OpticalArchitecture, PolarizationVision, PupilShape, SpeciesProfile,
};
use serde::{Deserialize, Serialize};
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};

/// Polarization analyzer attached to a single biological channel.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub enum ChannelPolarization {
    /// Vertebrate rods/cones: insensitive to polarization (`returns S0`).
    None,
    /// Rhabdomeric microvillar linear analyzer at angle `phi_rad` with dichroic ratio `D`.
    Linear { phi_rad: f64, dichroic_ratio: f64 },
    /// Mantis shrimp midband rows 5/6 R8 quarter-wave retarder + R1-7 analyzer (`handedness = +1` RCP, `-1` LCP).
    Circular {
        r8_fast_axis_rad: f64,
        r17_axis_rad: f64,
        dichroic_ratio: f64,
    },
}

impl ChannelPolarization {
    /// Return relative photon transmission factor for a Stokes vector (normalized to `S0` when unpolarized).
    pub fn analyze_photon_flux(&self, stokes: StokesVec) -> f64 {
        match *self {
            ChannelPolarization::None => stokes.s[0].max(0.0),
            ChannelPolarization::Linear {
                phi_rad,
                dichroic_ratio,
            } => stokes_mueller_linear_analyzer(stokes, phi_rad, dichroic_ratio).max(0.0),
            ChannelPolarization::Circular {
                r8_fast_axis_rad,
                r17_axis_rad,
                dichroic_ratio,
            } => mantis_shrimp_circular_analyzer(
                stokes,
                r8_fast_axis_rad,
                r17_axis_rad,
                FRAC_PI_2,
                dichroic_ratio,
            )
            .max(0.0),
        }
    }
}

/// Complete executable specification for a single receptor channel inside a `SpeciesEyeRig`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ReceptorChannelSpec {
    pub name: String,
    pub is_rod: bool,
    pub is_polarization_channel: bool,
    pub lambda_max_nm: f64,
    pub axial_od: f64,
    pub chromophore: Chromophore,
    pub pre_receptor: PreReceptorStack,
    pub polarization: ChannelPolarization,
    pub collecting_area_um2: f64,
    pub dark_rate_hz: f64,
    pub weber_noise_e: f64,
}

/// User/experiment overrides layered on top of a base `SpeciesProfile`.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct EyeRigOverrides {
    /// Observer age in years (drives human van de Kraats media yellowing, CIE glare, Watson-Yellott pupil, and Hofstetter presbyopia).
    pub age_years: f64,
    /// Adapting scene luminance `[cd/m^2]` (used for human Watson-Yellott pupil sizing & mesopic weighting).
    pub adapting_luminance_cd_m2: f64,
    /// Optional explicit pupil diameter override `[mm]`.
    pub pupil_diameter_override_mm: Option<f64>,
    /// Cataract / media haze glare multiplier (`1.0` = healthy clear eye).
    pub cataract_multiplier: f64,
}

impl Default for EyeRigOverrides {
    fn default() -> Self {
        Self {
            age_years: 25.0,
            adapting_luminance_cd_m2: 100.0,
            pupil_diameter_override_mm: None,
            cataract_multiplier: 1.0,
        }
    }
}

/// Compiled species optical + retinal rendering rig ready for Tier 2 path tracing.
#[derive(Debug, Clone)]
pub struct SpeciesEyeRig {
    pub species_id: String,
    pub common_name: String,
    pub is_human: bool,
    pub is_mantis_shrimp: bool,
    pub has_blind_spot: bool,
    pub age_years: f64,
    pub cataract_multiplier: f64,
    pub front_end: OpticalFrontEnd,
    pub aperture: ApertureMask,
    pub focal_length_mm: f64,
    pub pupil_diameter_mm: f64,
    pub peak_acuity_cpd: f64,
    pub spectral_range_nm: [f64; 2],
    pub integration_time_ms: f64,
    pub channels: Vec<ReceptorChannelSpec>,
}

impl SpeciesEyeRig {
    /// Compile any `SpeciesProfile` from `data/species_visual_catalog.json` into a `SpeciesEyeRig`.
    pub fn from_profile(profile: &SpeciesProfile, overrides: EyeRigOverrides) -> Self {
        let is_human = profile.species_id == "homo_sapiens";
        let is_mantis_shrimp = profile.species_id == "odontodactylus_scyllarus";

        let arch_slug = serde_json::to_value(profile.optical_system.architecture)
            .ok()
            .and_then(|v| v.as_str().map(String::from))
            .unwrap_or_else(|| "corneal_camera".into());
        let front_end = OpticalFrontEnd::from_architecture_slug(&arch_slug);

        // Determine effective pupil diameter [mm]
        let pupil_diameter_mm = if let Some(d) = overrides.pupil_diameter_override_mm {
            d.max(0.02)
        } else if is_human {
            let area_60 = PI * 30.0 * 30.0;
            watson_yellott_2012_pupil_diameter(
                overrides.adapting_luminance_cd_m2,
                area_60,
                overrides.age_years,
                true,
            )
        } else {
            let d_min = profile.pupil.min_diameter_mm.unwrap_or(1.0);
            let d_max = profile.pupil.max_diameter_mm.unwrap_or(d_min.max(2.0));
            // Dim adapting luminance opens pupil toward max; bright stops down toward min
            let t = ((overrides.adapting_luminance_cd_m2.max(1e-4).log10() + 4.0) / 8.0)
                .clamp(0.0, 1.0);
            d_max * (1.0 - t) + d_min * t
        };
        let r_pup = 0.5 * pupil_diameter_mm;

        let aperture = match profile.pupil.shape {
            PupilShape::VerticalSlit => ApertureMask::VerticalSlit {
                half_width_mm: (r_pup * 0.25).max(0.15),
                half_height_mm: profile.pupil.max_diameter_mm.unwrap_or(pupil_diameter_mm) * 0.45,
            },
            PupilShape::HorizontalSlit => ApertureMask::HorizontalSlit {
                half_width_mm: profile.pupil.max_diameter_mm.unwrap_or(pupil_diameter_mm) * 0.45,
                half_height_mm: (r_pup * 0.30).max(0.20),
                cyclovergence_rad: 0.0,
            },
            PupilShape::FourPinholeStenopeic => ApertureMask::FourPinholeStenopeic {
                vertical_spacing_mm: 0.65,
                pinhole_radius_mm: 0.22,
            },
            PupilShape::WShaped | PupilShape::UShaped => ApertureMask::WShaped {
                outer_radius_mm: r_pup.max(0.5),
                lobe_depth: 0.7,
            },
            PupilShape::SplitAirWater => ApertureMask::SplitAirWater {
                radius_mm: r_pup.max(0.5),
                divider_half_width_mm: r_pup * 0.12,
            },
            _ => ApertureMask::Circular {
                radius_mm: r_pup.max(0.02),
                nasal_decentration_mm: if is_human { 0.50 } else { 0.0 },
            },
        };

        let focal_length_mm = profile
            .optical_system
            .focal_length_mm
            .unwrap_or(if is_human { 16.68 } else { 5.0 })
            .max(0.05);

        let integration_time_ms = profile
            .temporal_and_adaptation
            .integration_time_ms
            .unwrap_or_else(|| (1000.0 / profile.temporal_and_adaptation.cff_photopic_hz).clamp(3.0, 80.0));

        // Base ocular media filter
        let base_media = if is_human {
            OcularMediaFilter::HumanAged {
                age_years: overrides.age_years,
            }
        } else if profile.pre_receptor_filters.media_uv_transmitting {
            let cut = profile.pre_receptor_filters.media_cutoff_50_nm.unwrap_or(310.0);
            OcularMediaFilter::SpeciesCutoff {
                cutoff_50_nm: cut,
                slope_nm: 8.0,
            }
        } else {
            let cut = profile.pre_receptor_filters.media_cutoff_50_nm.unwrap_or(405.0);
            OcularMediaFilter::SpeciesCutoff {
                cutoff_50_nm: cut,
                slope_nm: 10.0,
            }
        };

        let default_chromo = match profile.photoreceptors.chromophore {
            ChromophoreType::A2 => Chromophore::A2,
            ChromophoreType::A1A2Mix => Chromophore::A2,
            _ => Chromophore::A1,
        };

        let mut channels = Vec::new();
        for cls in &profile.photoreceptors.classes {
            let is_rod = cls.receptor_type.to_lowercase().contains("rod");
            let oil_droplet = if profile.pre_receptor_filters.has_oil_droplets && !is_rod {
                let n = cls.name.to_uppercase();
                if n.contains("UV") || n.contains("VS") || cls.lambda_max_nm < 425.0 {
                    OilDropletType::TransparentT
                } else if n.contains("SWS2") || cls.lambda_max_nm < 475.0 {
                    OilDropletType::standard_c()
                } else if n.contains("DOUBLE") {
                    OilDropletType::standard_p()
                } else if n.contains("MWS") || cls.lambda_max_nm < 535.0 {
                    OilDropletType::standard_y()
                } else {
                    OilDropletType::standard_r()
                }
            } else {
                OilDropletType::None
            };

            let intrarhabdomal = if profile.pre_receptor_filters.has_intrarhabdomal_filters {
                // Mantis shrimp carotenoid intrarhabdomal filters narrow each spectral tier to ~25 nm FWHM
                Some((cls.lambda_max_nm, 26.0))
            } else {
                None
            };

            let stack = PreReceptorStack {
                media: base_media,
                mpod_peak_460: if profile.pre_receptor_filters.has_macular_pigment {
                    profile.pre_receptor_filters.mpod_peak_460.unwrap_or(0.35)
                } else {
                    0.0
                },
                mpod_e0_deg: 1.7,
                oil_droplet,
                intrarhabdomal_bandpass: intrarhabdomal,
                has_tapetum_double_pass: profile.pre_receptor_filters.has_tapetum_lucidum,
            };

            let area_um2 = if is_rod { 4.0 } else { 5.0 };
            let dark_rate = if is_rod {
                HUMAN_ROD_DARK_RATE_HZ
            } else {
                HUMAN_CONE_DARK_RATE_HZ
            };
            let frac = cls.fraction.unwrap_or(0.25).clamp(0.02, 1.0);
            let weber_noise_e = 0.05 / frac.sqrt();

            channels.push(ReceptorChannelSpec {
                name: cls.name.clone(),
                is_rod,
                is_polarization_channel: false,
                lambda_max_nm: cls.lambda_max_nm,
                axial_od: cls.axial_od.unwrap_or(0.35),
                chromophore: default_chromo,
                pre_receptor: stack,
                polarization: ChannelPolarization::None,
                collecting_area_um2: area_um2,
                dark_rate_hz: dark_rate,
                weber_noise_e,
            });
        }

        // Append dedicated rhabdomeric polarization analyzer channels for polarization-sensitive taxa
        let dichroic = profile.photoreceptors.dichroic_ratio.unwrap_or(6.0);
        let pol_stack = PreReceptorStack {
            media: base_media,
            mpod_peak_460: 0.0,
            mpod_e0_deg: 1.7,
            oil_droplet: OilDropletType::None,
            intrarhabdomal_bandpass: None,
            has_tapetum_double_pass: false,
        };
        let pol_lambda = match profile.optical_system.architecture {
            OpticalArchitecture::AquaticGrinCamera => 485.0,
            _ => 500.0,
        };

        match profile.photoreceptors.polarization_vision {
            PolarizationVision::None => {}
            PolarizationVision::LinearOrthogonal => {
                for (name, phi) in [("Pol_0", 0.0), ("Pol_90", FRAC_PI_2)] {
                    channels.push(ReceptorChannelSpec {
                        name: name.into(),
                        is_rod: false,
                        is_polarization_channel: true,
                        lambda_max_nm: pol_lambda,
                        axial_od: 0.40,
                        chromophore: Chromophore::A1,
                        pre_receptor: pol_stack,
                        polarization: ChannelPolarization::Linear {
                            phi_rad: phi,
                            dichroic_ratio: dichroic,
                        },
                        collecting_area_um2: 12.0,
                        dark_rate_hz: 1.0,
                        weber_noise_e: 0.05,
                    });
                }
            }
            PolarizationVision::LinearMultichannel => {
                for (name, deg) in [("Pol_0", 0.0_f64), ("Pol_60", 60.0), ("Pol_120", 120.0)] {
                    channels.push(ReceptorChannelSpec {
                        name: name.into(),
                        is_rod: false,
                        is_polarization_channel: true,
                        lambda_max_nm: pol_lambda,
                        axial_od: 0.40,
                        chromophore: Chromophore::A1,
                        pre_receptor: pol_stack,
                        polarization: ChannelPolarization::Linear {
                            phi_rad: deg.to_radians(),
                            dichroic_ratio: dichroic,
                        },
                        collecting_area_um2: 12.0,
                        dark_rate_hz: 1.0,
                        weber_noise_e: 0.05,
                    });
                }
            }
            PolarizationVision::LinearAndCircular => {
                // Mantis shrimp midband rows 5 & 6: 4 linear + 2 circular (RCP / LCP) channels
                for (name, phi) in [
                    ("Pol_0", 0.0),
                    ("Pol_45", FRAC_PI_4),
                    ("Pol_90", FRAC_PI_2),
                    ("Pol_135", 3.0 * FRAC_PI_4),
                ] {
                    channels.push(ReceptorChannelSpec {
                        name: name.into(),
                        is_rod: false,
                        is_polarization_channel: true,
                        lambda_max_nm: 500.0,
                        axial_od: 0.45,
                        chromophore: Chromophore::A1,
                        pre_receptor: pol_stack,
                        polarization: ChannelPolarization::Linear {
                            phi_rad: phi,
                            dichroic_ratio: dichroic,
                        },
                        collecting_area_um2: 14.0,
                        dark_rate_hz: 1.0,
                        weber_noise_e: 0.05,
                    });
                }
                for (name, r17_axis) in [("Pol_RCP", FRAC_PI_4), ("Pol_LCP", -FRAC_PI_4)] {
                    channels.push(ReceptorChannelSpec {
                        name: name.into(),
                        is_rod: false,
                        is_polarization_channel: true,
                        lambda_max_nm: 500.0,
                        axial_od: 0.45,
                        chromophore: Chromophore::A1,
                        pre_receptor: pol_stack,
                        polarization: ChannelPolarization::Circular {
                            r8_fast_axis_rad: 0.0,
                            r17_axis_rad: r17_axis,
                            dichroic_ratio: dichroic,
                        },
                        collecting_area_um2: 14.0,
                        dark_rate_hz: 1.0,
                        weber_noise_e: 0.05,
                    });
                }
            }
        }

        Self {
            species_id: profile.species_id.clone(),
            common_name: profile.common_name.clone(),
            is_human,
            is_mantis_shrimp,
            has_blind_spot: profile.retinal_topography.has_blind_spot.unwrap_or(false),
            age_years: overrides.age_years,
            cataract_multiplier: overrides.cataract_multiplier,
            front_end,
            aperture,
            focal_length_mm,
            pupil_diameter_mm,
            peak_acuity_cpd: profile.optical_system.peak_acuity_cpd,
            spectral_range_nm: profile.optical_system.spectral_range_nm,
            integration_time_ms,
            channels,
        }
    }

    /// Retinal solid angle factor `(pi / 4) * (D / f)^2` converting scene radiance `[sr^-1]` to retinal irradiance.
    pub fn retinal_solid_angle_sr(&self) -> f64 {
        let ratio = self.pupil_diameter_mm / self.focal_length_mm.max(0.05);
        (PI / 4.0) * ratio * ratio
    }

    /// Eccentricity-dependent optical angular blur sigma `(sigma_x_deg, sigma_y_deg)`
    /// capturing species peak acuity, human Watson (2014) foveation falloff, and slit-pupil astigmatism.
    pub fn angular_blur_sigma_deg(&self, x_deg: f64, y_deg: f64) -> (f64, f64) {
        let base_sigma = (0.45 / self.peak_acuity_cpd.max(0.05)).clamp(0.005, 4.0);
        let ecc = x_deg.hypot(y_deg);
        let ecc_scale = if self.is_human {
            // Watson (2014) resolution falls off ~1 + ecc / 2.2 deg
            1.0 + ecc / 2.2
        } else {
            1.0 + ecc / 25.0
        };
        let s = base_sigma * ecc_scale;
        match self.aperture {
            // Vertical slit: sharper horizontal (vertical contours) than vertical (Banks et al. 2015)
            ApertureMask::VerticalSlit { .. } => (s * 0.75, s * 1.35),
            ApertureMask::HorizontalSlit { .. } => (s * 1.35, s * 0.75),
            _ => (s, s),
        }
    }
}
