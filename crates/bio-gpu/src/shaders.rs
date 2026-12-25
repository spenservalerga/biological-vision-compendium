//! Embedded WGSL compute shaders and strict Naga validation + reflection.

use naga::front::wgsl;
use naga::valid::{Capabilities, ValidationFlags, Validator};
use serde::{Deserialize, Serialize};

pub const WGSL_SPECTRAL_GBUFFER: &str = include_str!("../shaders/spectral_gbuffer.wgsl");
pub const WGSL_FOVEATION_GLARE: &str = include_str!("../shaders/foveation_glare.wgsl");
pub const WGSL_CLARK_ADAPTATION: &str = include_str!("../shaders/clark_adaptation.wgsl");
pub const WGSL_RNL_JND_POL: &str = include_str!("../shaders/rnl_jnd_pol.wgsl");

/// Static metadata returned after validating a WGSL compute shader with `naga`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ValidatedShaderInfo {
    pub name: String,
    pub entry_point: String,
    pub workgroup_size: [u32; 3],
    pub num_bindings: usize,
    pub source_bytes: usize,
}

/// Parse and validate a single WGSL compute shader using Naga's full validator.
pub fn validate_wgsl_shader(name: &str, source: &str) -> Result<ValidatedShaderInfo, String> {
    let module = wgsl::parse_str(source)
        .map_err(|e| format!("WGSL parse error in '{name}': {}", e.emit_to_string(source)))?;
    let mut validator = Validator::new(ValidationFlags::all(), Capabilities::all());
    validator
        .validate(&module)
        .map_err(|e| format!("WGSL validation error in '{name}': {e}"))?;

    let ep = module
        .entry_points
        .first()
        .ok_or_else(|| format!("Shader '{name}' has no entry point"))?;
    let num_bindings = module
        .global_variables
        .iter()
        .filter(|(_, gv)| gv.binding.is_some())
        .count();

    Ok(ValidatedShaderInfo {
        name: name.to_string(),
        entry_point: ep.name.clone(),
        workgroup_size: ep.workgroup_size,
        num_bindings,
        source_bytes: source.len(),
    })
}

/// Validate all 4 Tier 1 real-time biological vision WGSL compute shaders.
pub fn validate_all_tier1_shaders() -> Result<Vec<ValidatedShaderInfo>, String> {
    let list = [
        ("spectral_gbuffer.wgsl", WGSL_SPECTRAL_GBUFFER),
        ("foveation_glare.wgsl", WGSL_FOVEATION_GLARE),
        ("clark_adaptation.wgsl", WGSL_CLARK_ADAPTATION),
        ("rnl_jnd_pol.wgsl", WGSL_RNL_JND_POL),
    ];
    let mut out = Vec::with_capacity(list.len());
    for (name, src) in list {
        out.push(validate_wgsl_shader(name, src)?);
    }
    Ok(out)
}
