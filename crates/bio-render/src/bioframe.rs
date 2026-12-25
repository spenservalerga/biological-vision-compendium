//! Stage 1 scientific output contract: raw biological photoreceptor/neural tensors,
//! `.bioframe.json` metadata, and zero-dependency NumPy `.npy` v1.0 binary I/O.
//!
//! Strictly contains linear physical quantal catches (`R*`), adapted responses, polarization
//! observables, and RNL JND maps — never display-referred sRGB or tone-mapped pixels.

use serde::{Deserialize, Serialize};
use std::fs::{self, File};
use std::io::{Read, Write};
use std::path::Path;

/// Machine-readable summary statistics for a single biological photoreceptor channel.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ChannelStats {
    pub name: String,
    pub lambda_max_nm: f64,
    pub mean_r_star: f64,
    pub min_r_star: f64,
    pub max_r_star: f64,
    pub mean_adapted: f64,
}

/// Complete provenance metadata accompanying every Stage 1 `.bioframe` tensor export.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BioFrameMetadata {
    pub format_version: String,
    /// Explicitly tags output as Stage 1 scientific data (never Stage 2 display sRGB).
    pub stage: String,
    pub units: String,
    pub species_id: String,
    pub common_name: String,
    pub scene_name: String,
    pub optical_family: String,
    pub width: usize,
    pub height: usize,
    pub num_channels: usize,
    pub fov_deg: f64,
    pub age_years: f64,
    pub seed: u64,
    pub samples_per_pixel: u32,
    pub integration_time_ms: f64,
    pub channel_stats: Vec<ChannelStats>,
    pub mean_dolp: f64,
    pub mean_docp: f64,
    pub mean_jnd_vs_center: f64,
}

/// Stage 1 raw scientific output tensor produced by Tier 2 offline biological rendering.
#[derive(Debug, Clone)]
pub struct Stage1BioFrame {
    pub metadata: BioFrameMetadata,
    /// Shape `[height, width, num_channels]` noiseless expected isomerizations `R*`.
    pub expected_r_star: Vec<f64>,
    /// Shape `[height, width, num_channels]` noisy isomerizations (`Poisson(R* + R_dark * dt)`).
    pub noisy_r_star: Vec<f64>,
    /// Shape `[height, width, num_channels]` adapted photoreceptor signal in `[0, 1]`.
    pub adapted_response: Vec<f64>,
    /// Shape `[height, width]` mean scene degree of linear polarization (`DoLP`).
    pub polarization_dolp: Vec<f64>,
    /// Shape `[height, width]` mean scene degree of circular polarization (`DoCP`).
    pub polarization_docp: Vec<f64>,
    /// Shape `[height, width]` Vorobyev-Osorio RNL chromatic JND contrast relative to frame center.
    pub jnd_vs_center: Vec<f64>,
    /// Optional Thoen et al. (2014) binned spectral barcode winner index per pixel (mantis shrimp).
    pub mantis_barcode_winner: Option<Vec<u8>>,
}

impl Stage1BioFrame {
    /// Return slice of expected `R*` channel catches at pixel `(x, y)`.
    pub fn pixel_r_star(&self, x: usize, y: usize) -> &[f64] {
        let c = self.metadata.num_channels;
        let idx = (y * self.metadata.width + x) * c;
        &self.expected_r_star[idx..idx + c]
    }

    /// Return slice of adapted channel responses at pixel `(x, y)`.
    pub fn pixel_adapted(&self, x: usize, y: usize) -> &[f64] {
        let c = self.metadata.num_channels;
        let idx = (y * self.metadata.width + x) * c;
        &self.adapted_response[idx..idx + c]
    }

    /// Export this Stage 1 frame to `out_dir`:
    /// - `<stem>.bioframe.json` (metadata + channel statistics)
    /// - `<stem>_r_star.npy` (`float64`, shape `(H, W, C)`)
    /// - `<stem>_adapted.npy` (`float64`, shape `(H, W, C)`)
    /// - `<stem>_jnd.npy` (`float64`, shape `(H, W)`)
    pub fn save_bioframe<P: AsRef<Path>>(&self, out_dir: P, stem: &str) -> Result<(), String> {
        let dir = out_dir.as_ref();
        fs::create_dir_all(dir).map_err(|e| format!("Failed creating {}: {e}", dir.display()))?;

        let meta_path = dir.join(format!("{stem}.bioframe.json"));
        let json = serde_json::to_string_pretty(&self.metadata).map_err(|e| e.to_string())?;
        fs::write(&meta_path, json).map_err(|e| e.to_string())?;

        let shape_hwc = [
            self.metadata.height,
            self.metadata.width,
            self.metadata.num_channels,
        ];
        let shape_hw = [self.metadata.height, self.metadata.width];

        write_npy_f64(
            dir.join(format!("{stem}_r_star.npy")),
            &shape_hwc,
            &self.expected_r_star,
        )?;
        write_npy_f64(
            dir.join(format!("{stem}_adapted.npy")),
            &shape_hwc,
            &self.adapted_response,
        )?;
        write_npy_f64(
            dir.join(format!("{stem}_jnd.npy")),
            &shape_hw,
            &self.jnd_vs_center,
        )?;
        Ok(())
    }
}

/// Write a C-contiguous little-endian `<f8` (`float64`) NumPy `.npy` v1.0 file with zero external deps.
pub fn write_npy_f64<P: AsRef<Path>>(
    path: P,
    shape: &[usize],
    data: &[f64],
) -> Result<(), String> {
    let expected_len: usize = shape.iter().product();
    if data.len() != expected_len {
        return Err(format!(
            "NPY shape {:?} expects {} elements, got {}",
            shape,
            expected_len,
            data.len()
        ));
    }

    let shape_str = match shape.len() {
        0 => "()".to_string(),
        1 => format!("({},)", shape[0]),
        _ => {
            let parts: Vec<String> = shape.iter().map(|d| d.to_string()).collect();
            format!("({})", parts.join(", "))
        }
    };
    let mut header = format!(
        "{{'descr': '<f8', 'fortran_order': False, 'shape': {shape_str}, }}"
    );
    // Align total preamble (6 magic + 2 version + 2 header_len + header_bytes) to 64-byte boundary
    let preamble_len = 10usize;
    let unpadded = preamble_len + header.len() + 1; // +1 for trailing '\n'
    let pad = (64 - (unpadded % 64)) % 64;
    for _ in 0..pad {
        header.push(' ');
    }
    header.push('\n');

    let header_bytes = header.as_bytes();
    let header_len: u16 = header_bytes
        .len()
        .try_into()
        .map_err(|_| "NPY header exceeds v1.0 u16 limit".to_string())?;

    let mut file = File::create(path.as_ref()).map_err(|e| e.to_string())?;
    file.write_all(b"\x93NUMPY").map_err(|e| e.to_string())?;
    file.write_all(&[1u8, 0u8]).map_err(|e| e.to_string())?;
    file.write_all(&header_len.to_le_bytes())
        .map_err(|e| e.to_string())?;
    file.write_all(header_bytes).map_err(|e| e.to_string())?;

    let mut raw = Vec::with_capacity(data.len() * 8);
    for &v in data {
        raw.extend_from_slice(&v.to_le_bytes());
    }
    file.write_all(&raw).map_err(|e| e.to_string())?;
    Ok(())
}

/// Read back a `<f8` NumPy `.npy` v1.0 file (used for verification & round-trip tests).
pub fn read_npy_f64<P: AsRef<Path>>(path: P) -> Result<(Vec<usize>, Vec<f64>), String> {
    let mut bytes = Vec::new();
    File::open(path.as_ref())
        .map_err(|e| e.to_string())?
        .read_to_end(&mut bytes)
        .map_err(|e| e.to_string())?;
    if bytes.len() < 10 || &bytes[0..6] != b"\x93NUMPY" {
        return Err("Invalid NPY magic header".into());
    }
    let header_len = u16::from_le_bytes([bytes[8], bytes[9]]) as usize;
    let data_start = 10 + header_len;
    if bytes.len() < data_start {
        return Err("Truncated NPY header".into());
    }
    let header_str = std::str::from_utf8(&bytes[10..data_start]).map_err(|e| e.to_string())?;
    let shape_idx = header_str
        .find("'shape': (")
        .ok_or_else(|| "Missing shape field in NPY header".to_string())?;
    let rest = &header_str[shape_idx + 10..];
    let end_paren = rest
        .find(')')
        .ok_or_else(|| "Malformed shape tuple in NPY header".to_string())?;
    let shape: Vec<usize> = rest[..end_paren]
        .split(',')
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<usize>().map_err(|e| e.to_string()))
        .collect::<Result<_, _>>()?;

    let payload = &bytes[data_start..];
    if payload.len() % 8 != 0 {
        return Err("NPY payload byte length is not a multiple of 8".into());
    }
    let values: Vec<f64> = payload
        .as_chunks::<8>()
        .0
        .iter()
        .map(|&ch| f64::from_le_bytes(ch))
        .collect();
    Ok((shape, values))
}
