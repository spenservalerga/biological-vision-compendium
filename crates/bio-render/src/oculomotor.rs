//! Oculomotor state machine (fixational drift, microsaccades, Bahill main-sequence saccadic
//! suppression) and temporal Clark (2013) dynamical adaptation sequence renderer.

use crate::renderer::{render_stage1_frame, RenderConfig};
use crate::species_rig::SpeciesEyeRig;
use bio_retina::{clark_photoreceptor_step, ClarkPhotoreceptorState, SplitMix64};
use bio_scene::Scene;
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

/// Parameters governing fixational eye movements and saccadic suppression (Rucci & Victor 2015; Bahill 1975).
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct OculomotorConfig {
    /// Brownian ocular drift diffusion coefficient `D` `[arcmin^2 / s]` (human typical: `15-30`).
    pub drift_diffusion_arcmin2_s: f64,
    /// Mean microsaccade rate `[Hz]` (human typical: `1.5-2.5 Hz`).
    pub microsaccade_rate_hz: f64,
    /// Typical microsaccade amplitude `[arcmin]` (`10-40 arcmin`).
    pub microsaccade_amplitude_arcmin: f64,
    /// Saccadic suppression gain multiplier applied during an active saccade (`~0.2 = -0.7 log units`).
    pub saccadic_suppression_gain: f64,
}

impl Default for OculomotorConfig {
    fn default() -> Self {
        Self {
            drift_diffusion_arcmin2_s: 20.0,
            microsaccade_rate_hz: 2.0,
            microsaccade_amplitude_arcmin: 20.0,
            saccadic_suppression_gain: 0.25,
        }
    }
}

/// Instantaneous eye pose & suppression state at a single simulation timestamp.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct OculomotorPose {
    pub time_ms: f64,
    pub yaw_deg: f64,
    pub pitch_deg: f64,
    pub roll_deg: f64,
    pub is_saccading: bool,
    pub suppression_gain: f64,
}

/// Bahill et al. (1975) saccadic main-sequence duration `D(ms) = 2.2 * amplitude_deg + 21`.
pub fn bahill_saccade_duration_ms(amplitude_deg: f64) -> f64 {
    2.2 * amplitude_deg.abs() + 21.0
}

/// Stateful oculomotor trajectory generator combining Brownian drift and microsaccades.
#[derive(Debug, Clone)]
pub struct OculomotorController {
    pub cfg: OculomotorConfig,
    rng: SplitMix64,
    time_ms: f64,
    yaw_deg: f64,
    pitch_deg: f64,
    roll_deg: f64,
    saccade_remaining_ms: f64,
    saccade_vel_yaw_deg_ms: f64,
    saccade_vel_pitch_deg_ms: f64,
}

impl OculomotorController {
    pub fn new(cfg: OculomotorConfig, seed: u64) -> Self {
        Self {
            cfg,
            rng: SplitMix64::new(seed),
            time_ms: 0.0,
            yaw_deg: 0.0,
            pitch_deg: 0.0,
            roll_deg: 0.0,
            saccade_remaining_ms: 0.0,
            saccade_vel_yaw_deg_ms: 0.0,
            saccade_vel_pitch_deg_ms: 0.0,
        }
    }

    /// Advance ocular kinematics by `dt_ms` and return the updated `OculomotorPose`.
    pub fn step(&mut self, dt_ms: f64) -> OculomotorPose {
        let dt_s = dt_ms * 1e-3;
        self.time_ms += dt_ms;

        if self.saccade_remaining_ms > 0.0 {
            let step_ms = dt_ms.min(self.saccade_remaining_ms);
            self.yaw_deg += self.saccade_vel_yaw_deg_ms * step_ms;
            self.pitch_deg += self.saccade_vel_pitch_deg_ms * step_ms;
            self.saccade_remaining_ms -= step_ms;
        } else {
            // Check stochastic microsaccade trigger (Poisson hazard rate * dt_s)
            if self.rng.next_f64() < self.cfg.microsaccade_rate_hz * dt_s {
                let amp_deg = self.cfg.microsaccade_amplitude_arcmin / 60.0;
                // Bias microsaccade gently back toward fixation origin (0, 0)
                let angle = if self.yaw_deg.hypot(self.pitch_deg) > 0.35 {
                    (-self.pitch_deg).atan2(-self.yaw_deg) + (self.rng.next_f64() - 0.5) * 0.5
                } else {
                    self.rng.next_f64() * 2.0 * PI
                };
                let dur_ms = bahill_saccade_duration_ms(amp_deg);
                self.saccade_remaining_ms = dur_ms;
                self.saccade_vel_yaw_deg_ms = (amp_deg * angle.cos()) / dur_ms;
                self.saccade_vel_pitch_deg_ms = (amp_deg * angle.sin()) / dur_ms;
            } else {
                // Brownian ocular drift: std = sqrt(2 * D * dt) in arcmin -> deg
                let sigma_deg =
                    (2.0 * self.cfg.drift_diffusion_arcmin2_s * dt_s).sqrt() / 60.0;
                let u1 = self.rng.next_f64().max(1e-15);
                let u2 = self.rng.next_f64();
                let rad = (-2.0 * u1.ln()).sqrt();
                self.yaw_deg += rad * (2.0 * PI * u2).cos() * sigma_deg;
                self.pitch_deg += rad * (2.0 * PI * u2).sin() * sigma_deg;
            }
        }

        let is_saccading = self.saccade_remaining_ms > 0.0;
        let suppression_gain = if is_saccading {
            self.cfg.saccadic_suppression_gain
        } else {
            1.0
        };

        OculomotorPose {
            time_ms: self.time_ms,
            yaw_deg: self.yaw_deg,
            pitch_deg: self.pitch_deg,
            roll_deg: self.roll_deg,
            is_saccading,
            suppression_gain,
        }
    }
}

/// Summary of a temporal oculomotor + Clark (2013) dynamical adaptation render sequence.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TemporalSequenceSummary {
    pub species_id: String,
    pub scene_name: String,
    pub num_frames: usize,
    pub dt_ms: f64,
    pub poses: Vec<OculomotorPose>,
    /// Mean spatial contrast (std dev of adapted response) per frame, showing drift edge-maintenance.
    pub frame_adapted_spatial_std: Vec<f64>,
    pub total_saccade_frames: usize,
}

/// Render a multi-frame temporal sequence with continuous fixational drift / microsaccades
/// driving per-pixel, per-channel Clark (2013) dynamical photoreceptor adaptation ODEs.
pub fn render_temporal_sequence(
    scene: &Scene,
    rig: &SpeciesEyeRig,
    base_cfg: RenderConfig,
    oculomotor_cfg: OculomotorConfig,
    num_frames: usize,
    dt_ms: f64,
) -> Result<TemporalSequenceSummary, String> {
    let n_px = base_cfg.width * base_cfg.height;
    let n_ch = rig.channels.len();
    let mut clark_states = vec![ClarkPhotoreceptorState::default(); n_px * n_ch];
    let mut controller = OculomotorController::new(oculomotor_cfg, base_cfg.seed ^ 0xDEAD_BEEF);

    let mut poses = Vec::with_capacity(num_frames);
    let mut frame_adapted_spatial_std = Vec::with_capacity(num_frames);
    let mut total_saccade_frames = 0usize;
    let dt_s = dt_ms * 1e-3;

    for f_idx in 0..num_frames {
        let pose = controller.step(dt_ms);
        if pose.is_saccading {
            total_saccade_frames += 1;
        }
        poses.push(pose);

        let mut frame_cfg = base_cfg;
        frame_cfg.seed = base_cfg.seed.wrapping_add(f_idx as u64 * 997);
        frame_cfg.pose = base_cfg
            .pose
            .with_angular_offset(pose.yaw_deg, pose.pitch_deg, pose.roll_deg);

        let stage1 = render_stage1_frame(scene, rig, frame_cfg)?;

        // Normalize stimulus rate so Clark ODE operates in its physiological contrast-adapting regime
        let mut resp_ch0 = Vec::with_capacity(n_px);
        for px_idx in 0..n_px {
            for (ci, ch) in rig.channels.iter().enumerate() {
                let idx = px_idx * n_ch + ci;
                let stim = stage1.noisy_r_star[idx] * pose.suppression_gain;
                let (tau_y, tau_z) = if ch.is_rod {
                    (0.060, 0.300)
                } else {
                    (0.010, 0.060)
                };
                clark_states[idx] =
                    clark_photoreceptor_step(clark_states[idx], stim, dt_s, tau_y, tau_z, 1.0, 0.05);
                if ci == 0 {
                    resp_ch0.push(clark_states[idx].response);
                }
            }
        }

        let mean = resp_ch0.iter().sum::<f64>() / (resp_ch0.len().max(1) as f64);
        let var = resp_ch0
            .iter()
            .map(|&v| (v - mean) * (v - mean))
            .sum::<f64>()
            / (resp_ch0.len().max(1) as f64);
        frame_adapted_spatial_std.push(var.sqrt());
    }

    Ok(TemporalSequenceSummary {
        species_id: rig.species_id.clone(),
        scene_name: scene.name.clone(),
        num_frames,
        dt_ms,
        poses,
        frame_adapted_spatial_std,
        total_saccade_frames,
    })
}
