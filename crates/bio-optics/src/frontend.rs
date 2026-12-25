//! Unified pluggable optical front-end abstraction dispatching Front-Ends A, B, C, and D.

use crate::aperture::ApertureMask;
use crate::aquatic_eye::{AnablepsDualZoneEye, Matthiessen3DEye, MultifocalLensModel};
use crate::camera_eye::{Atchison2006Eye, GullstrandExactEye, LiouBrennan3DEye, NavarroAccommodatingEye};
use crate::catadioptric_eye::{JumpingSpiderTelephotoEye, ScallopBraggMirrorEye, SpookfishHybridEye};
use crate::compound_eye::CompoundEyeModel;
use serde::{Deserialize, Serialize};

/// Unified pluggable optical front-end covering all 4 architectural families from `docs/05`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub enum OpticalFrontEnd {
    /// Front-End A: Vertebrate corneal camera & GRIN schematic eyes.
    VertebrateLiouBrennan(LiouBrennan3DEye),
    VertebrateNavarro(NavarroAccommodatingEye),
    VertebrateAtchison(Atchison2006Eye),
    VertebrateGullstrand(GullstrandExactEye),
    /// Front-End B: Aquatic spherical GRIN, multifocal, and dual-zone air/water eyes.
    AquaticMatthiessen(Matthiessen3DEye),
    MultifocalVertebrate(MultifocalLensModel),
    AnablepsDualZone(AnablepsDualZoneEye),
    /// Front-End C: Compound eye ommatidial arrays (Types 6-9).
    CompoundArray(CompoundEyeModel),
    /// Front-End D: Catadioptric Bragg-mirror & Galilean telephoto eyes.
    ScallopBraggMirror(ScallopBraggMirrorEye),
    SpookfishHybrid(SpookfishHybridEye),
    JumpingSpiderTelephoto(JumpingSpiderTelephotoEye),
}

impl OpticalFrontEnd {
    /// Short human-readable architectural category (`"Front-End A"` .. `"Front-End D"`).
    pub const fn family_name(&self) -> &'static str {
        match self {
            OpticalFrontEnd::VertebrateLiouBrennan(_)
            | OpticalFrontEnd::VertebrateNavarro(_)
            | OpticalFrontEnd::VertebrateAtchison(_)
            | OpticalFrontEnd::VertebrateGullstrand(_) => "Front-End A (Vertebrate Camera / GRIN)",
            OpticalFrontEnd::AquaticMatthiessen(_)
            | OpticalFrontEnd::MultifocalVertebrate(_)
            | OpticalFrontEnd::AnablepsDualZone(_) => "Front-End B (Aquatic & Multifocal GRIN)",
            OpticalFrontEnd::CompoundArray(_) => "Front-End C (Compound Ommatidial Array)",
            OpticalFrontEnd::ScallopBraggMirror(_)
            | OpticalFrontEnd::SpookfishHybrid(_)
            | OpticalFrontEnd::JumpingSpiderTelephoto(_) => {
                "Front-End D (Catadioptric & Exotic Telephoto)"
            }
        }
    }

    /// Build a representative optical front-end from an architectural slug (matching `eye_model_schema.json`).
    pub fn from_architecture_slug(slug: &str) -> Self {
        match slug {
            "corneal_camera" => OpticalFrontEnd::VertebrateLiouBrennan(LiouBrennan3DEye::default()),
            "corneal_galilean_telephoto" => {
                OpticalFrontEnd::JumpingSpiderTelephoto(JumpingSpiderTelephotoEye::default())
            }
            "aquatic_grin_camera" => OpticalFrontEnd::AquaticMatthiessen(Matthiessen3DEye::default()),
            "dual_zone_aquatic_aerial" => {
                OpticalFrontEnd::AnablepsDualZone(AnablepsDualZoneEye::default())
            }
            "concave_bragg_mirror" => {
                OpticalFrontEnd::ScallopBraggMirror(ScallopBraggMirrorEye::default())
            }
            "hybrid_tubular_mirror" => {
                OpticalFrontEnd::SpookfishHybrid(SpookfishHybridEye::default())
            }
            "apposition_compound" => OpticalFrontEnd::CompoundArray(CompoundEyeModel::honeybee()),
            "neural_superposition" => OpticalFrontEnd::CompoundArray(CompoundEyeModel::fruit_fly()),
            "refracting_superposition" => {
                OpticalFrontEnd::CompoundArray(CompoundEyeModel::hawkmoth())
            }
            "reflecting_superposition" => {
                OpticalFrontEnd::CompoundArray(CompoundEyeModel::lobster())
            }
            _ => OpticalFrontEnd::VertebrateNavarro(NavarroAccommodatingEye::new(
                0.0,
                25.0,
                ApertureMask::Circular {
                    radius_mm: 2.0,
                    nasal_decentration_mm: 0.0,
                },
            )),
        }
    }
}
