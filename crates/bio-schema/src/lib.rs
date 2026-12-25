//! Strongly typed schema loaders and semantic validators for the Biological Vision Compendium.

use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::fmt;
use std::fs;
use std::path::Path;

/// Errors produced when loading or semantically validating compendium datasets.
#[derive(Debug)]
pub enum SchemaError {
    Io { path: String, source: std::io::Error },
    Json { path: String, source: serde_json::Error },
    Csv { path: String, source: csv::Error },
    Validation(String),
}

impl fmt::Display for SchemaError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            SchemaError::Io { path, source } => write!(f, "I/O error reading '{path}': {source}"),
            SchemaError::Json { path, source } => write!(f, "JSON parse error in '{path}': {source}"),
            SchemaError::Csv { path, source } => write!(f, "CSV parse error in '{path}': {source}"),
            SchemaError::Validation(msg) => write!(f, "Schema validation error: {msg}"),
        }
    }
}

impl std::error::Error for SchemaError {}

// ---------------------------------------------------------------------------
// 1. Comparative Species Visual Catalog (`data/species_visual_catalog.json`)
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SpeciesCatalog {
    pub catalog_version: String,
    pub schema: String,
    pub species: Vec<SpeciesProfile>,
}

impl SpeciesCatalog {
    /// Look up a species profile by its snake_case `species_id`.
    pub fn find(&self, species_id: &str) -> Option<&SpeciesProfile> {
        self.species.iter().find(|s| s.species_id == species_id)
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SpeciesProfile {
    pub species_id: String,
    pub common_name: String,
    pub scientific_name: String,
    pub taxonomic_group: TaxonomicGroup,
    #[serde(default)]
    pub habitat_medium: Option<HabitatMedium>,
    #[serde(default)]
    pub activity_pattern: Option<ActivityPattern>,
    pub optical_system: OpticalSystem,
    pub pupil: PupilSpec,
    pub pre_receptor_filters: PreReceptorFilters,
    pub photoreceptors: PhotoreceptorSystem,
    pub retinal_topography: RetinalTopography,
    pub temporal_and_adaptation: TemporalAndAdaptation,
    pub oculomotor_and_binocular: OculomotorAndBinocular,
    pub references: Vec<String>,
}

impl SpeciesProfile {
    /// Validate scientific invariants beyond JSON syntax.
    pub fn validate(&self) -> Result<(), SchemaError> {
        if self.species_id.is_empty()
            || !self
                .species_id
                .chars()
                .all(|c| c.is_ascii_lowercase() || c.is_ascii_digit() || c == '_')
        {
            return Err(SchemaError::Validation(format!(
                "Invalid species_id '{}' (must be non-empty snake_case)",
                self.species_id
            )));
        }
        let lnt = self.optical_system.land_nilsson_type;
        if !(1..=10).contains(&lnt) {
            return Err(SchemaError::Validation(format!(
                "{}: land_nilsson_type {} out of range 1..=10",
                self.species_id, lnt
            )));
        }
        let [lam_min, lam_max] = self.optical_system.spectral_range_nm;
        if !(lam_min > 0.0 && lam_min < lam_max) {
            return Err(SchemaError::Validation(format!(
                "{}: invalid spectral_range_nm [{}, {}]",
                self.species_id, lam_min, lam_max
            )));
        }
        if self.optical_system.peak_acuity_cpd < 0.0 {
            return Err(SchemaError::Validation(format!(
                "{}: negative peak_acuity_cpd",
                self.species_id
            )));
        }
        if self.photoreceptors.color_channels == 0 {
            return Err(SchemaError::Validation(format!(
                "{}: color_channels must be >= 1",
                self.species_id
            )));
        }
        if self.photoreceptors.classes.is_empty() {
            return Err(SchemaError::Validation(format!(
                "{}: photoreceptors.classes must be non-empty",
                self.species_id
            )));
        }
        for cls in &self.photoreceptors.classes {
            if !(280.0..=750.0).contains(&cls.lambda_max_nm) {
                return Err(SchemaError::Validation(format!(
                    "{}: photoreceptor '{}' lambda_max_nm={} out of [280, 750]",
                    self.species_id, cls.name, cls.lambda_max_nm
                )));
            }
        }
        if self.retinal_topography.retina_layers == 0 {
            return Err(SchemaError::Validation(format!(
                "{}: retina_layers must be >= 1",
                self.species_id
            )));
        }
        if self.temporal_and_adaptation.cff_photopic_hz < 1.0 {
            return Err(SchemaError::Validation(format!(
                "{}: cff_photopic_hz must be >= 1",
                self.species_id
            )));
        }
        if self.references.is_empty() {
            return Err(SchemaError::Validation(format!(
                "{}: references must be non-empty",
                self.species_id
            )));
        }
        Ok(())
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum TaxonomicGroup {
    Mammal,
    Bird,
    Reptile,
    Amphibian,
    Fish,
    Cephalopod,
    Mollusk,
    Arachnid,
    Insect,
    Crustacean,
    Cnidarian,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum HabitatMedium {
    Air,
    Freshwater,
    Marine,
    Amphibious,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ActivityPattern {
    Diurnal,
    Nocturnal,
    Crepuscular,
    Arrhythmic,
    DeepSea,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum OpticalArchitecture {
    PinholeCamera,
    CornealCamera,
    CornealGalileanTelephoto,
    AquaticGrinCamera,
    DualZoneAquaticAerial,
    ConcaveBraggMirror,
    HybridTubularMirror,
    AppositionCompound,
    NeuralSuperposition,
    RefractingSuperposition,
    ReflectingSuperposition,
    ParabolicSuperposition,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct OpticalSystem {
    pub land_nilsson_type: u8,
    pub architecture: OpticalArchitecture,
    #[serde(default)]
    pub axial_length_mm: Option<f64>,
    #[serde(default)]
    pub focal_length_mm: Option<f64>,
    #[serde(default)]
    pub matthiessen_ratio: Option<f64>,
    #[serde(default)]
    pub multifocal_lens: Option<bool>,
    #[serde(default)]
    pub accommodation_mechanism: Option<String>,
    #[serde(default)]
    pub accommodation_range_d: Option<f64>,
    pub peak_acuity_cpd: f64,
    #[serde(default)]
    pub interommatidial_angle_deg: Option<f64>,
    #[serde(default)]
    pub eye_parameter_um_rad: Option<f64>,
    pub spectral_range_nm: [f64; 2],
    #[serde(default)]
    pub notes: Option<String>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum PupilShape {
    Circular,
    VerticalSlit,
    HorizontalSlit,
    FourPinholeStenopeic,
    WShaped,
    UShaped,
    SplitAirWater,
    FixedPinhole,
    OmmatidialAperture,
    None,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PupilSpec {
    pub shape: PupilShape,
    #[serde(default)]
    pub min_diameter_mm: Option<f64>,
    #[serde(default)]
    pub max_diameter_mm: Option<f64>,
    #[serde(default)]
    pub area_dynamic_range_fold: Option<f64>,
    #[serde(default)]
    pub cyclovergence_deg: Option<f64>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PreReceptorFilters {
    pub media_uv_transmitting: bool,
    #[serde(default)]
    pub media_cutoff_50_nm: Option<f64>,
    pub has_macular_pigment: bool,
    #[serde(default)]
    pub mpod_peak_460: Option<f64>,
    pub has_oil_droplets: bool,
    #[serde(default)]
    pub oil_droplet_types: Vec<String>,
    pub has_tapetum_lucidum: bool,
    #[serde(default)]
    pub tapetum_material: Option<String>,
    pub has_intrarhabdomal_filters: bool,
    #[serde(default)]
    pub notes: Option<String>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum ChromophoreType {
    #[serde(rename = "A1")]
    A1,
    #[serde(rename = "A2")]
    A2,
    #[serde(rename = "A1_A2_mix")]
    A1A2Mix,
    #[serde(rename = "A1_invertebrate")]
    A1Invertebrate,
    #[serde(rename = "A3_A4_mixed")]
    A3A4Mixed,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum PolarizationVision {
    None,
    LinearOrthogonal,
    LinearMultichannel,
    LinearAndCircular,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PhotoreceptorClass {
    pub name: String,
    #[serde(rename = "type")]
    pub receptor_type: String,
    pub lambda_max_nm: f64,
    #[serde(default)]
    pub axial_od: Option<f64>,
    #[serde(default)]
    pub fraction: Option<f64>,
    #[serde(default)]
    pub filter_cut_nm: Option<f64>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PhotoreceptorSystem {
    pub color_channels: u32,
    pub has_rods: bool,
    pub chromophore: ChromophoreType,
    pub polarization_vision: PolarizationVision,
    #[serde(default)]
    pub dichroic_ratio: Option<f64>,
    pub classes: Vec<PhotoreceptorClass>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum SpecializationType {
    SingleFovea,
    Bifoveate,
    AreaCentralis,
    VisualStreak,
    TieredScanningStrip,
    MidbandPlusHemispheres,
    AcuteZone,
    DualRetinaMirror,
    DualRetinaAirWater,
    UniformCup,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RetinalTopography {
    pub specialization_type: SpecializationType,
    pub retina_layers: u32,
    #[serde(default)]
    pub peak_receptor_density_mm2: Option<f64>,
    #[serde(default)]
    pub has_blind_spot: Option<bool>,
    #[serde(default)]
    pub notes: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TemporalAndAdaptation {
    pub cff_photopic_hz: f64,
    #[serde(default)]
    pub cff_scotopic_hz: Option<f64>,
    #[serde(default)]
    pub integration_time_ms: Option<f64>,
    #[serde(default)]
    pub nocturnal_summation: Option<bool>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct OculomotorAndBinocular {
    #[serde(default)]
    pub eye_count: Option<u32>,
    pub monocular_fov_deg: f64,
    #[serde(default)]
    pub total_horizontal_fov_deg: Option<f64>,
    pub binocular_overlap_deg: f64,
    pub eye_movement_mode: String,
    #[serde(default)]
    pub depth_mechanisms: Vec<String>,
}

// ---------------------------------------------------------------------------
// 2. Human Schematic Eyes Dataset (`data/human_schematic_eyes.json`)
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct HumanSchematicEyesDataset {
    pub schema_version: String,
    pub units: BTreeMap<String, String>,
    pub schematic_eyes: SchematicEyesCollection,
    pub thibos_1992_chromatic_eye: ThibosChromaticEye,
    pub van_de_kraats_van_norren_2007_templates: VanDeKraatsTemplates,
    pub watson_2014_rgcf_parameters: Watson2014Parameters,
    pub human_photopigments: HumanPhotopigments,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SchematicEyesCollection {
    pub liou_brennan_1997: LiouBrennanModel,
    pub atchison_2006_model_1: AtchisonModel,
    pub navarro_1985_accommodating: NavarroModel,
    pub gullstrand_no1_exact: GullstrandModel,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GrinCoeffs {
    pub n00: f64,
    pub n01: f64,
    pub n02: f64,
    pub n10: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct OpticalSurface {
    pub name: String,
    #[serde(default)]
    pub radius_mm: Option<f64>,
    #[serde(default)]
    pub radius_x_mm: Option<f64>,
    #[serde(default)]
    pub radius_y_mm: Option<f64>,
    #[serde(default)]
    pub conic_q: Option<f64>,
    #[serde(default)]
    pub conic_q_x: Option<f64>,
    #[serde(default)]
    pub conic_q_y: Option<f64>,
    pub thickness_mm: f64,
    #[serde(default)]
    pub medium: Option<String>,
    #[serde(default)]
    pub n_555: Option<f64>,
    #[serde(default)]
    pub n: Option<f64>,
    #[serde(default)]
    pub grin_coeffs: Option<GrinCoeffs>,
    #[serde(default)]
    pub grin_formula: Option<String>,
    #[serde(default)]
    pub local_z_range_mm: Option<[f64; 2]>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DispersionFormula {
    pub equation: String,
    pub c0: f64,
    pub c1: f64,
    pub c2: f64,
    pub valid_range_nm: [f64; 2],
    #[serde(default)]
    pub warning: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct LiouBrennanModel {
    pub reference: String,
    pub reference_age_years: f64,
    pub reference_wavelength_nm: f64,
    pub axial_length_mm: f64,
    pub pupil_nasal_decentration_mm: f64,
    pub visual_axis_angle_alpha_deg: f64,
    pub surfaces: Vec<OpticalSurface>,
    pub dispersion_formula: DispersionFormula,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AtchisonModel {
    pub reference: String,
    pub refractive_error_d: f64,
    pub reference_wavelength_nm: f64,
    pub axial_length_mm: f64,
    pub surfaces: Vec<OpticalSurface>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct NavarroModel {
    pub reference: String,
    pub reference_wavelength_nm: f64,
    pub axial_length_mm: f64,
    pub surfaces_relaxed: Vec<OpticalSurface>,
    #[serde(rename = "accommodation_equations_D")]
    pub accommodation_equations_d: BTreeMap<String, String>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GullstrandModel {
    pub reference: String,
    pub equivalent_power_d: f64,
    pub anterior_focal_length_mm: f64,
    pub posterior_focal_length_mm: f64,
    pub axial_length_mm: f64,
    pub surfaces: Vec<OpticalSurface>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ThibosCoeffs {
    pub a: f64,
    pub b: f64,
    pub c: f64,
    pub p: f64,
    pub q: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ThibosChromaticEye {
    pub reference: String,
    pub n_formula: String,
    pub rx_formula: String,
    pub coefficients: ThibosCoeffs,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MediaTemplateEntry {
    #[serde(rename = "type")]
    pub template_type: String,
    pub norm_nm: f64,
    #[serde(default)]
    pub formula: Option<String>,
    #[serde(default)]
    pub peak_nm: Option<f64>,
    #[serde(default)]
    pub width_nm_inv: Option<f64>,
    #[serde(default)]
    pub amplitude: Option<f64>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct VanDeKraatsTemplates {
    pub reference: String,
    pub range_nm: [f64; 2],
    pub templates: BTreeMap<String, MediaTemplateEntry>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct WatsonMeridianParams {
    pub k: u8,
    pub retina: String,
    pub a: f64,
    pub r2_deg: f64,
    pub re_deg: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Watson2014Parameters {
    pub reference: String,
    pub foveal_peak_cone_deg2: f64,
    pub foveal_peak_rgcf_deg2: f64,
    pub midget_f0: f64,
    pub midget_rm_deg: f64,
    pub meridians_visual_field: BTreeMap<String, WatsonMeridianParams>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct HumanPigmentEntry {
    pub opsin_lambda_max_nm: f64,
    pub corneal_lambda_max_nm: f64,
    #[serde(default)]
    pub axial_od_fovea: Option<f64>,
    #[serde(default)]
    pub axial_od: Option<f64>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct HumanPhotopigments {
    pub reference: String,
    #[serde(rename = "L_cone")]
    pub l_cone: HumanPigmentEntry,
    #[serde(rename = "M_cone")]
    pub m_cone: HumanPigmentEntry,
    #[serde(rename = "S_cone")]
    pub s_cone: HumanPigmentEntry,
    pub rod: HumanPigmentEntry,
    pub melanopsin_iprgc: HumanPigmentEntry,
}

// ---------------------------------------------------------------------------
// 3. Human Retinal Topography CSV (`data/human_retinal_topography.csv`)
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RetinalTopographyRow {
    pub eccentricity_deg: f64,
    pub vf_meridian: String,
    pub retina_meridian: String,
    pub cone_density_mm2_approx: f64,
    pub rod_density_mm2_approx: f64,
    pub rgcf_deg2: f64,
    pub mrgcf_deg2: f64,
    pub mrgcf_nyquist_sq_cpd: f64,
    pub mrgcf_nyquist_hex_cpd: f64,
    pub mpod_peak_460: f64,
}

// ---------------------------------------------------------------------------
// 4. Loaders with Semantic Validation
// ---------------------------------------------------------------------------

/// Load and semantically validate `species_visual_catalog.json`.
pub fn load_species_catalog<P: AsRef<Path>>(path: P) -> Result<SpeciesCatalog, SchemaError> {
    let path_ref = path.as_ref();
    let raw = fs::read_to_string(path_ref).map_err(|source| SchemaError::Io {
        path: path_ref.display().to_string(),
        source,
    })?;
    let catalog: SpeciesCatalog = serde_json::from_str(&raw).map_err(|source| SchemaError::Json {
        path: path_ref.display().to_string(),
        source,
    })?;
    if catalog.species.is_empty() {
        return Err(SchemaError::Validation("Species catalog is empty".into()));
    }
    let mut seen = std::collections::BTreeSet::new();
    for sp in &catalog.species {
        sp.validate()?;
        if !seen.insert(&sp.species_id) {
            return Err(SchemaError::Validation(format!(
                "Duplicate species_id '{}'",
                sp.species_id
            )));
        }
    }
    Ok(catalog)
}

/// Load and validate `human_schematic_eyes.json`.
pub fn load_human_schematic_eyes<P: AsRef<Path>>(
    path: P,
) -> Result<HumanSchematicEyesDataset, SchemaError> {
    let path_ref = path.as_ref();
    let raw = fs::read_to_string(path_ref).map_err(|source| SchemaError::Io {
        path: path_ref.display().to_string(),
        source,
    })?;
    let dataset: HumanSchematicEyesDataset =
        serde_json::from_str(&raw).map_err(|source| SchemaError::Json {
            path: path_ref.display().to_string(),
            source,
        })?;
    if dataset.schematic_eyes.liou_brennan_1997.surfaces.is_empty()
        || dataset.schematic_eyes.atchison_2006_model_1.surfaces.is_empty()
        || dataset
            .schematic_eyes
            .navarro_1985_accommodating
            .surfaces_relaxed
            .is_empty()
        || dataset.schematic_eyes.gullstrand_no1_exact.surfaces.is_empty()
    {
        return Err(SchemaError::Validation(
            "One or more human schematic eye models has empty surfaces".into(),
        ));
    }
    Ok(dataset)
}

/// Load and validate `human_retinal_topography.csv`.
pub fn load_human_retinal_topography<P: AsRef<Path>>(
    path: P,
) -> Result<Vec<RetinalTopographyRow>, SchemaError> {
    let path_ref = path.as_ref();
    let mut rdr = csv::Reader::from_path(path_ref).map_err(|source| SchemaError::Csv {
        path: path_ref.display().to_string(),
        source,
    })?;
    let mut rows = Vec::new();
    for rec in rdr.deserialize() {
        let row: RetinalTopographyRow = rec.map_err(|source| SchemaError::Csv {
            path: path_ref.display().to_string(),
            source,
        })?;
        if row.eccentricity_deg < 0.0 || row.rgcf_deg2 < 0.0 || row.mrgcf_deg2 < 0.0 {
            return Err(SchemaError::Validation(format!(
                "Invalid negative topography value at eccentricity {}",
                row.eccentricity_deg
            )));
        }
        rows.push(row);
    }
    if rows.is_empty() {
        return Err(SchemaError::Validation(
            "Retinal topography CSV is empty".into(),
        ));
    }
    Ok(rows)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::PathBuf;

    fn data_dir() -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("..")
            .join("..")
            .join("data")
    }

    #[test]
    fn loads_all_24_species_profiles() {
        let catalog =
            load_species_catalog(data_dir().join("species_visual_catalog.json")).unwrap();
        assert_eq!(catalog.species.len(), 24);
        let human = catalog.find("homo_sapiens").expect("homo_sapiens missing");
        assert_eq!(human.photoreceptors.color_channels, 3);
        let mantis = catalog
            .find("odontodactylus_scyllarus")
            .expect("mantis shrimp missing");
        assert_eq!(
            mantis.photoreceptors.polarization_vision,
            PolarizationVision::LinearAndCircular
        );
    }

    #[test]
    fn loads_all_4_human_schematic_eyes() {
        let ds = load_human_schematic_eyes(data_dir().join("human_schematic_eyes.json")).unwrap();
        assert_eq!(ds.schematic_eyes.liou_brennan_1997.surfaces.len(), 7);
        assert_eq!(ds.schematic_eyes.atchison_2006_model_1.surfaces.len(), 7);
        assert_eq!(
            ds.schematic_eyes
                .navarro_1985_accommodating
                .surfaces_relaxed
                .len(),
            5
        );
        assert_eq!(ds.schematic_eyes.gullstrand_no1_exact.surfaces.len(), 6);
        assert_eq!(
            ds.watson_2014_rgcf_parameters.meridians_visual_field.len(),
            4
        );
    }

    #[test]
    fn loads_52_retinal_topography_rows() {
        let rows =
            load_human_retinal_topography(data_dir().join("human_retinal_topography.csv")).unwrap();
        assert_eq!(rows.len(), 52);
        assert!((rows[0].rgcf_deg2 - 33163.2).abs() < 1e-6);
    }
}
