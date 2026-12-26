//! Wide-angle CIE 146:2002 / Vos & van den Berg (1999) disability glare PSF kernel
//! and FFT-accelerated 2D linear-radiance convolution.
//!
//! IMPORTANT: Always apply glare convolution to **linear physical radiance** (never sRGB/tone-mapped buffers).

use crate::cie_disability_glare_psf;
use crate::wavefront::{fft_2d_inplace, Complex64};
use serde::{Deserialize, Serialize};

/// Parameters controlling the CIE 146:2002 intraocular straylight kernel.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct CieGlareConfig {
    pub age_years: f64,
    /// Ocular pigmentation factor `p`: `0.0` very dark, `0.5` brown, `1.0` blue-green, `1.2` light blue.
    pub pigment_factor: f64,
    /// Cataract / corneal haze multiplier (`1.0` = healthy clear eye, `5.0..40.0` = cataract).
    pub cataract_multiplier: f64,
    /// Angular size per image pixel `[deg]`.
    pub pixel_deg: f64,
    /// Fraction of total energy distributed into the wide-angle glare skirt vs central unscattered core.
    /// Automatically scales physically with age and `cataract_multiplier`.
    pub base_glare_fraction_at_age25: f64,
}

impl Default for CieGlareConfig {
    fn default() -> Self {
        Self {
            age_years: 25.0,
            pigment_factor: 0.5,
            cataract_multiplier: 1.0,
            pixel_deg: 0.5,
            base_glare_fraction_at_age25: 0.04,
        }
    }
}

/// Build a unit-sum, DC-centered-at-(0,0) (wrap-around FFT layout) 2D CIE 146:2002 glare PSF kernel
/// of size `size x size` (`size` must be a power of 2).
pub fn build_cie_glare_kernel_fft_layout(size: usize, cfg: CieGlareConfig) -> Vec<f64> {
    assert!(size.is_power_of_two() && size >= 8);
    let mut kernel = vec![0.0_f64; size * size];
    let mut skirt_sum = 0.0;

    // Evaluate CIE 146:2002 glare skirt for every off-center pixel
    for iy in 0..size {
        let dy = if iy <= size / 2 {
            iy as f64
        } else {
            (iy as isize - size as isize) as f64
        };
        for ix in 0..size {
            if ix == 0 && iy == 0 {
                continue;
            }
            let dx = if ix <= size / 2 {
                ix as f64
            } else {
                (ix as isize - size as isize) as f64
            };
            let theta_deg = (dx.hypot(dy) * cfg.pixel_deg).clamp(0.1, 100.0);
            let val = cie_disability_glare_psf(theta_deg, cfg.age_years, cfg.pigment_factor);
            kernel[iy * size + ix] = val;
            skirt_sum += val;
        }
    }

    // Scale glare energy fraction physically with age ratio at 10 deg and cataract multiplier
    let ref_10 = cie_disability_glare_psf(10.0, 25.0, cfg.pigment_factor).max(1e-9);
    let cur_10 = cie_disability_glare_psf(10.0, cfg.age_years, cfg.pigment_factor);
    let glare_frac = (cfg.base_glare_fraction_at_age25 * (cur_10 / ref_10) * cfg.cataract_multiplier)
        .clamp(0.0, 0.85);

    if skirt_sum > 0.0 {
        let scale = glare_frac / skirt_sum;
        for v in &mut kernel {
            *v *= scale;
        }
    }
    kernel[0] = 1.0 - glare_frac;
    kernel
}

/// Apply energy-conserving 2D CIE 146:2002 glare convolution to a linear radiance image (`size x size`, power of 2)
/// via zero-dependency 2D Radix-2 FFT.
pub fn apply_cie_glare_2d(linear_image: &[f64], size: usize, cfg: CieGlareConfig) -> Vec<f64> {
    assert!(size.is_power_of_two() && linear_image.len() == size * size);
    let kernel = build_cie_glare_kernel_fft_layout(size, cfg);

    let mut img_c: Vec<Complex64> = linear_image
        .iter()
        .map(|&v| Complex64::new(v, 0.0))
        .collect();
    let mut ker_c: Vec<Complex64> = kernel.iter().map(|&v| Complex64::new(v, 0.0)).collect();

    fft_2d_inplace(&mut img_c, size, size, false);
    fft_2d_inplace(&mut ker_c, size, size, false);

    for i in 0..(size * size) {
        img_c[i] = img_c[i] * ker_c[i];
    }

    fft_2d_inplace(&mut img_c, size, size, true);
    img_c.into_iter().map(|c| c.re.max(0.0)).collect()
}

/// Apply energy-conserving 2D CIE 146:2002 disability glare convolution to an arbitrary `(width, height)`
/// linear physical radiance image by mirror-padding to a power-of-2 square FFT grid and cropping back.
pub fn apply_cie_glare_rect(
    linear_image: &[f64],
    width: usize,
    height: usize,
    cfg: CieGlareConfig,
) -> Vec<f64> {
    assert_eq!(linear_image.len(), width * height);
    if width == height && width.is_power_of_two() && width >= 8 {
        return apply_cie_glare_2d(linear_image, width, cfg);
    }
    let max_dim = width.max(height);
    // Pad generously so wide-angle headlight glare never wraps around FFT boundaries
    let pad_size = (max_dim + max_dim / 2).next_power_of_two().max(16);
    let ox = (pad_size - width) / 2;
    let oy = (pad_size - height) / 2;

    let mut padded = vec![0.0_f64; pad_size * pad_size];
    for py in 0..pad_size {
        let sy = (py as isize - oy as isize).clamp(0, (height - 1) as isize) as usize;
        for px in 0..pad_size {
            let sx = (px as isize - ox as isize).clamp(0, (width - 1) as isize) as usize;
            padded[py * pad_size + px] = linear_image[sy * width + sx];
        }
    }

    let glared = apply_cie_glare_2d(&padded, pad_size, cfg);
    let mut out = vec![0.0_f64; width * height];
    for y in 0..height {
        let src_start = (oy + y) * pad_size + ox;
        out[y * width..(y + 1) * width].copy_from_slice(&glared[src_start..src_start + width]);
    }
    out
}
