//! Retinal Ganglion Cell (RGC) pathways, Difference-of-Gaussians (DoG) receptive fields,
//! LNP/GLM spiking encoder, mantis shrimp binned barcode classifier (Thoen et al. 2014),
//! and Vorobyev-Osorio RNL JND discriminability maps.

use crate::mosaic::SplitMix64;
use crate::transduction::sample_poisson;
use crate::vorobyev_osorio_rnl_jnd;
use serde::{Deserialize, Serialize};

// ---------------------------------------------------------------------------
// 1. Difference-of-Gaussians (DoG) Spatial Receptive Field
// ---------------------------------------------------------------------------

/// Center-surround Difference-of-Gaussians RGC spatial filter (Pillow et al., 2008).
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct DogReceptiveField {
    pub sigma_center_px: f64,
    pub sigma_surround_px: f64,
    pub weight_center: f64,
    pub weight_surround: f64,
}

impl DogReceptiveField {
    /// Foveal Midget (P) high-acuity RF: compact center, strong lateral inhibition (`sigma_s / sigma_c = 4`).
    pub const fn midget_p() -> Self {
        Self {
            sigma_center_px: 0.8,
            sigma_surround_px: 3.2,
            weight_center: 1.0,
            weight_surround: 0.85,
        }
    }

    /// Parasol (M) broadband motion/luminance RF: broader center, strong surround (`sigma_s / sigma_c = 5`).
    pub const fn parasol_m() -> Self {
        Self {
            sigma_center_px: 1.6,
            sigma_surround_px: 8.0,
            weight_center: 1.0,
            weight_surround: 0.90,
        }
    }

    /// Convolve a 2D retinal signal array with this center-surround DoG filter.
    pub fn convolve_2d(&self, input: &[f64], width: usize, height: usize) -> Vec<f64> {
        assert_eq!(input.len(), width * height);
        let blur = |sigma: f64| -> Vec<f64> {
            let rad = (sigma * 3.0).ceil().max(1.0) as isize;
            let inv_2s2 = 1.0 / (2.0 * sigma * sigma);
            let mut k1d = Vec::with_capacity((2 * rad + 1) as usize);
            let mut ksum = 0.0;
            for d in -rad..=rad {
                let w = (-((d * d) as f64) * inv_2s2).exp();
                k1d.push(w);
                ksum += w;
            }
            for w in &mut k1d {
                *w /= ksum;
            }

            // Separable horizontal then vertical pass
            let mut tmp = vec![0.0_f64; width * height];
            for y in 0..height {
                for x in 0..width {
                    let mut acc = 0.0;
                    for (idx, d) in (-rad..=rad).enumerate() {
                        let xx = (x as isize + d).clamp(0, (width - 1) as isize) as usize;
                        acc += input[y * width + xx] * k1d[idx];
                    }
                    tmp[y * width + x] = acc;
                }
            }
            let mut out = vec![0.0_f64; width * height];
            for y in 0..height {
                for x in 0..width {
                    let mut acc = 0.0;
                    for (idx, d) in (-rad..=rad).enumerate() {
                        let yy = (y as isize + d).clamp(0, (height - 1) as isize) as usize;
                        acc += tmp[yy * width + x] * k1d[idx];
                    }
                    out[y * width + x] = acc;
                }
            }
            out
        };

        let center = blur(self.sigma_center_px);
        let surround = blur(self.sigma_surround_px);
        center
            .into_iter()
            .zip(surround)
            .map(|(c, s)| self.weight_center * c - self.weight_surround * s)
            .collect()
    }
}

// ---------------------------------------------------------------------------
// 2. Primate 4-Pathway RGC Encoder (P / M / K / ipRGC)
// ---------------------------------------------------------------------------

/// Stage 1 opponent & non-image-forming neural drives of the four primary primate RGC pathways.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct PrimateRgcChannels {
    /// Parvocellular / Midget (`L - M`) red-green opponency + high-acuity form.
    pub parvo_p_rg: f64,
    /// Magnocellular / Parasol (`L + M`) achromatic fast luminance & motion.
    pub magno_m_lum: f64,
    /// Koniocellular / Small Bistratified (`S - (L + M)/2`) blue-yellow opponency.
    pub konio_k_by: f64,
    /// Intrinsically photosensitive RGC (`ipRGC`, melanopsin + rod/cone steady irradiance drive).
    pub iprgc_drive: f64,
}

/// Encode adapted photoreceptor signals `(l, m, s, rod, melanopsin)` into primate M/P/K/ipRGC pathways.
pub fn encode_primate_rgc_pathways(
    l_signal: f64,
    m_signal: f64,
    s_signal: f64,
    rod_signal: f64,
    melanopsin_signal: f64,
    mesopic_weight_m: f64,
) -> PrimateRgcChannels {
    let m = mesopic_weight_m.clamp(0.0, 1.0);
    let cone_lum = 0.65 * l_signal + 0.35 * m_signal;
    // Rods inject into cone bipolars via AII amacrine pathway during mesopic/scotopic regimes
    let magno_m_lum = m * cone_lum + (1.0 - m) * rod_signal;
    let parvo_p_rg = m * (l_signal - m_signal);
    let konio_k_by = m * (s_signal - 0.5 * (l_signal + m_signal));
    let iprgc_drive = 0.70 * melanopsin_signal + 0.20 * rod_signal + 0.10 * cone_lum;
    PrimateRgcChannels {
        parvo_p_rg,
        magno_m_lum,
        konio_k_by,
        iprgc_drive,
    }
}

// ---------------------------------------------------------------------------
// 3. LNP / GLM Spiking Retinal Ganglion Cell (Pillow et al., 2008)
// ---------------------------------------------------------------------------

/// Linear-Nonlinear-Poisson / Generalized Linear Model (LNP/GLM) spiking RGC with refractory feedback.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct LnpGlmNeuron {
    /// Baseline log firing drive `b_j` (sets spontaneous rate `exp(b_j)` `[Hz]`).
    pub baseline_drive: f64,
    /// Gain multiplier on incoming synaptic generator potential.
    pub drive_gain: f64,
    /// Exponential spike-history refractory trace `h_ref` (`<= 0`, suppresses immediate re-firing).
    pub refractory_state: f64,
    /// Refractory inhibition magnitude injected per spike (negative).
    pub refractory_strength: f64,
    /// Refractory decay time constant `[s]` (typically `0.005-0.015 s`).
    pub refractory_tau_s: f64,
    /// Maximum physiological firing rate clamp `[Hz]` (~300 Hz).
    pub max_rate_hz: f64,
}

impl Default for LnpGlmNeuron {
    fn default() -> Self {
        Self {
            baseline_drive: 1.5, // ~4.5 Hz spontaneous rate
            drive_gain: 3.0,
            refractory_state: 0.0,
            refractory_strength: -3.5,
            refractory_tau_s: 0.008,
            max_rate_hz: 300.0,
        }
    }
}

impl LnpGlmNeuron {
    /// Advance the GLM RGC by `dt_s`, returning `(instantaneous_rate_hz, spikes_emitted)`.
    pub fn step(&mut self, synaptic_drive: f64, dt_s: f64, rng: &mut SplitMix64) -> (f64, u64) {
        let decay = (-dt_s / self.refractory_tau_s.max(1e-5)).exp();
        self.refractory_state *= decay;

        let linear_drive =
            self.baseline_drive + self.drive_gain * synaptic_drive + self.refractory_state;
        let rate_hz = linear_drive.clamp(-20.0, 10.0).exp().min(self.max_rate_hz);
        let spikes = sample_poisson(rate_hz * dt_s.max(0.0), rng);
        if spikes > 0 {
            self.refractory_state += (spikes as f64) * self.refractory_strength;
        }
        (rate_hz, spikes)
    }
}

// ---------------------------------------------------------------------------
// 4. Mantis Shrimp Binned Spectral Barcode Classifier (Thoen et al., 2014)
// ---------------------------------------------------------------------------

/// Output of the Thoen et al. (2014) fast binned spectral barcode decoder for *Odontodactylus*.
///
/// Reflects the empirical discovery that mantis shrimp do NOT perform fine 12D opponent hue
/// discrimination (`Delta_lambda ~ 12-25 nm`), instead outputting a fast winner-take-all / top-k
/// spectral bin code across their 12 narrow midband channels.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MantisBarcodeOutput {
    pub winner_channel_idx: usize,
    pub secondary_channel_idx: usize,
    pub winner_confidence: f64,
    /// Normalized activation barcode across all spectral channels (`sum = 1.0`).
    pub normalized_barcode: Vec<f64>,
}

pub fn mantis_shrimp_barcode_classify(channel_catches: &[f64]) -> Result<MantisBarcodeOutput, String> {
    if channel_catches.len() < 2 {
        return Err("Mantis barcode requires at least 2 spectral channels".into());
    }
    let total: f64 = channel_catches.iter().map(|&v| v.max(0.0)).sum();
    let normalized_barcode: Vec<f64> = if total > 0.0 {
        channel_catches.iter().map(|&v| v.max(0.0) / total).collect()
    } else {
        vec![0.0; channel_catches.len()]
    };

    let mut ranked: Vec<(usize, f64)> = normalized_barcode.iter().copied().enumerate().collect();
    ranked.sort_by(|a, b| b.1.total_cmp(&a.1));
    let winner_channel_idx = ranked[0].0;
    let secondary_channel_idx = ranked[1].0;
    let winner_confidence = (ranked[0].1 - ranked[1].1).max(0.0);

    Ok(MantisBarcodeOutput {
        winner_channel_idx,
        secondary_channel_idx,
        winner_confidence,
        normalized_barcode,
    })
}

// ---------------------------------------------------------------------------
// 5. Vorobyev-Osorio RNL Dim+Bright Noise & JND Contrast Map
// ---------------------------------------------------------------------------

/// Compute RNL receptor noise `e_i = sqrt(omega^2 / eta_i + 1 / Q_i)` incorporating both
/// bright-light Weber noise (`omega / sqrt(eta_i)`) and dim-light Poisson shot noise (`1 / Q_i`).
pub fn rnl_receptor_noise_dim_bright(
    weber_omega: f64,
    relative_abundance_eta: f64,
    mean_quantum_catch_q: f64,
) -> f64 {
    let weber_var = (weber_omega * weber_omega) / relative_abundance_eta.max(1e-6);
    let shot_var = 1.0 / mean_quantum_catch_q.max(1e-6);
    (weber_var + shot_var).sqrt()
}

/// Compute a 2D Stage 1 Vorobyev-Osorio RNL JND discriminability map comparing every pixel's
/// `n`-channel receptor catch vector against a reference target/background catch vector `q_ref`.
pub fn compute_rnl_jnd_map(
    pixel_catches: &[Vec<f64>],
    q_ref: &[f64],
    noise_e: &[f64],
) -> Result<Vec<f64>, String> {
    let mut out = Vec::with_capacity(pixel_catches.len());
    for q in pixel_catches {
        let jnd = vorobyev_osorio_rnl_jnd(q, q_ref, noise_e)?;
        out.push(jnd);
    }
    Ok(out)
}
