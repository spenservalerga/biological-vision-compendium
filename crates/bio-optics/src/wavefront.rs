//! Wavefront optics: OSA/ANSI Z80.28 Zernike aberrations, zero-dependency 2D Radix-2 FFT,
//! incoherent Point Spread Function (PSF), MTF, Strehl ratio, and diffraction cutoff.

use crate::aperture::ApertureMask;
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

/// Complex number in `f64` for Fourier optics and FFT diffraction calculations.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Complex64 {
    pub re: f64,
    pub im: f64,
}

impl Complex64 {
    pub const ZERO: Self = Self { re: 0.0, im: 0.0 };

    pub const fn new(re: f64, im: f64) -> Self {
        Self { re, im }
    }

    pub fn from_polar(r: f64, theta: f64) -> Self {
        Self {
            re: r * theta.cos(),
            im: r * theta.sin(),
        }
    }

    pub fn norm_sq(self) -> f64 {
        self.re * self.re + self.im * self.im
    }

    pub fn norm(self) -> f64 {
        self.re.hypot(self.im)
    }

    pub fn scale(self, s: f64) -> Self {
        Self::new(self.re * s, self.im * s)
    }
}

impl std::ops::Add for Complex64 {
    type Output = Self;
    fn add(self, rhs: Self) -> Self {
        Self::new(self.re + rhs.re, self.im + rhs.im)
    }
}

impl std::ops::Sub for Complex64 {
    type Output = Self;
    fn sub(self, rhs: Self) -> Self {
        Self::new(self.re - rhs.re, self.im - rhs.im)
    }
}

impl std::ops::Mul for Complex64 {
    type Output = Self;
    fn mul(self, rhs: Self) -> Self {
        Self::new(
            self.re * rhs.re - self.im * rhs.im,
            self.re * rhs.im + self.im * rhs.re,
        )
    }
}

/// In-place 1D Cooley-Tukey Radix-2 FFT (`len` must be a power of 2).
/// `inverse = false` computes forward DFT (`exp(-2*pi*i*k*n/N)`).
/// `inverse = true` computes inverse DFT scaled by `1/N`.
pub fn fft_1d_inplace(buf: &mut [Complex64], inverse: bool) {
    let n = buf.len();
    assert!(n.is_power_of_two(), "FFT length must be a power of 2");

    // Bit-reversal permutation
    let mut j = 0usize;
    for i in 1..n {
        let mut bit = n >> 1;
        while (j & bit) != 0 {
            j ^= bit;
            bit >>= 1;
        }
        j ^= bit;
        if i < j {
            buf.swap(i, j);
        }
    }

    let sign = if inverse { 1.0 } else { -1.0 };
    let mut len = 2usize;
    while len <= n {
        let half = len >> 1;
        let angle = sign * 2.0 * PI / (len as f64);
        let wlen = Complex64::new(angle.cos(), angle.sin());
        for start in (0..n).step_by(len) {
            let mut w = Complex64::new(1.0, 0.0);
            for k in 0..half {
                let u = buf[start + k];
                let v = buf[start + k + half] * w;
                buf[start + k] = u + v;
                buf[start + k + half] = u - v;
                w = w * wlen;
            }
        }
        len <<= 1;
    }

    if inverse {
        let inv_n = 1.0 / (n as f64);
        for x in buf.iter_mut() {
            *x = x.scale(inv_n);
        }
    }
}

/// In-place 2D Radix-2 FFT on a row-major `width x height` complex buffer (both powers of 2).
pub fn fft_2d_inplace(buf: &mut [Complex64], width: usize, height: usize, inverse: bool) {
    assert_eq!(buf.len(), width * height);
    // Transform rows
    for y in 0..height {
        fft_1d_inplace(&mut buf[y * width..(y + 1) * width], inverse);
    }
    // Transform columns
    let mut col = vec![Complex64::ZERO; height];
    for x in 0..width {
        for y in 0..height {
            col[y] = buf[y * width + x];
        }
        fft_1d_inplace(&mut col, inverse);
        for y in 0..height {
            buf[y * width + x] = col[y];
        }
    }
}

/// Center zero-frequency DC component in a 2D `width x height` array (`fftshift`).
pub fn fftshift_2d<T: Copy>(data: &[T], width: usize, height: usize) -> Vec<T> {
    let mut out = data.to_vec();
    let hw = width / 2;
    let hh = height / 2;
    for y in 0..height {
        let sy = (y + hh) % height;
        for x in 0..width {
            let sx = (x + hw) % width;
            out[sy * width + sx] = data[y * width + x];
        }
    }
    out
}

// ---------------------------------------------------------------------------
// OSA/ANSI Z80.28 Zernike Wavefront Aberrations (up to radial order n = 4)
// ---------------------------------------------------------------------------

/// Evaluate normalized OSA/ANSI Z80.28 Zernike polynomial `Z_n^m(rho, theta)` for `n <= 4`.
pub fn zernike_osa(n: u8, m: i8, rho: f64, theta: f64) -> f64 {
    let r2 = rho * rho;
    let r3 = r2 * rho;
    let r4 = r2 * r2;
    match (n, m) {
        (0, 0) => 1.0,
        (1, -1) => 2.0 * rho * theta.sin(),
        (1, 1) => 2.0 * rho * theta.cos(),
        (2, -2) => 6.0_f64.sqrt() * r2 * (2.0 * theta).sin(),
        (2, 0) => 3.0_f64.sqrt() * (2.0 * r2 - 1.0),
        (2, 2) => 6.0_f64.sqrt() * r2 * (2.0 * theta).cos(),
        (3, -3) => 8.0_f64.sqrt() * r3 * (3.0 * theta).sin(),
        (3, -1) => 8.0_f64.sqrt() * (3.0 * r3 - 2.0 * rho) * theta.sin(),
        (3, 1) => 8.0_f64.sqrt() * (3.0 * r3 - 2.0 * rho) * theta.cos(),
        (3, 3) => 8.0_f64.sqrt() * r3 * (3.0 * theta).cos(),
        (4, -4) => 10.0_f64.sqrt() * r4 * (4.0 * theta).sin(),
        (4, -2) => 10.0_f64.sqrt() * (4.0 * r4 - 3.0 * r2) * (2.0 * theta).sin(),
        (4, 0) => 5.0_f64.sqrt() * (6.0 * r4 - 6.0 * r2 + 1.0),
        (4, 2) => 10.0_f64.sqrt() * (4.0 * r4 - 3.0 * r2) * (2.0 * theta).cos(),
        (4, 4) => 10.0_f64.sqrt() * r4 * (4.0 * theta).cos(),
        _ => 0.0,
    }
}

/// OSA/ANSI Zernike wavefront coefficients in micrometers RMS (`um`) over the reference pupil radius.
#[derive(Debug, Clone, Copy, Default, Serialize, Deserialize)]
pub struct ZernikeWavefront {
    pub c2_m2_astig_oblique: f64,
    pub c2_0_defocus: f64,
    pub c2_2_astig_vertical: f64,
    pub c3_m3_trefoil_y: f64,
    pub c3_m1_coma_y: f64,
    pub c3_1_coma_x: f64,
    pub c3_3_trefoil_x: f64,
    pub c4_0_spherical: f64,
}

impl ZernikeWavefront {
    /// Diffraction-limited unaberrated wavefront (`W = 0`).
    pub const fn diffraction_limited() -> Self {
        Self {
            c2_m2_astig_oblique: 0.0,
            c2_0_defocus: 0.0,
            c2_2_astig_vertical: 0.0,
            c3_m3_trefoil_y: 0.0,
            c3_m1_coma_y: 0.0,
            c3_1_coma_x: 0.0,
            c3_3_trefoil_x: 0.0,
            c4_0_spherical: 0.0,
        }
    }

    /// Population-mean human eye higher-order wavefront at `6 mm` pupil (Thibos et al. 2002),
    /// with optional dioptric defocus `defocus_d` converted via `c_2^0 = defocus_d * R_mm^2 / (4 * sqrt(3))` `[um]`.
    pub fn human_population_mean(pupil_radius_mm: f64, defocus_d: f64) -> Self {
        let scale_r3 = (pupil_radius_mm / 3.0).powi(3);
        let scale_r4 = (pupil_radius_mm / 3.0).powi(4);
        // Defocus Z_2^0 in um: W_defocus(r) = 0.5 * D * r^2 (in um for r in mm, D in diopters = m^-1 -> 1000 * 0.5 * D * (r*1e-3)^2 * 1e6 = 0.5 * D * r_mm^2 * 1e3? Wait: 1e-3^2 * 1e6 = 1.0! So 0.5 * D * r_mm^2 is EXACTLY in um!)
        // Since Z_2^0(rho) = sqrt(3)*(2*rho^2 - 1), coefficient of rho^2 is 2*sqrt(3)*c2_0 = 0.5 * D * R_mm^2
        // => c2_0 [um] = D * R_mm^2 / (4 * sqrt(3))
        let c2_0 = defocus_d * pupil_radius_mm * pupil_radius_mm / (4.0 * 3.0_f64.sqrt());
        Self {
            c2_m2_astig_oblique: 0.0,
            c2_0_defocus: c2_0,
            c2_2_astig_vertical: 0.0,
            c3_m3_trefoil_y: -0.02 * scale_r3,
            c3_m1_coma_y: 0.05 * scale_r3,
            c3_1_coma_x: 0.02 * scale_r3,
            c3_3_trefoil_x: 0.01 * scale_r3,
            c4_0_spherical: 0.12 * scale_r4,
        }
    }

    /// Evaluate optical path difference `W(rho, theta)` `[um]`.
    pub fn eval_um(&self, rho: f64, theta: f64) -> f64 {
        self.c2_m2_astig_oblique * zernike_osa(2, -2, rho, theta)
            + self.c2_0_defocus * zernike_osa(2, 0, rho, theta)
            + self.c2_2_astig_vertical * zernike_osa(2, 2, rho, theta)
            + self.c3_m3_trefoil_y * zernike_osa(3, -3, rho, theta)
            + self.c3_m1_coma_y * zernike_osa(3, -1, rho, theta)
            + self.c3_1_coma_x * zernike_osa(3, 1, rho, theta)
            + self.c3_3_trefoil_x * zernike_osa(3, 3, rho, theta)
            + self.c4_0_spherical * zernike_osa(4, 0, rho, theta)
    }

    /// Total higher-order aberration (HOA, `n >= 3`) RMS `[um]`.
    pub fn hoa_rms_um(&self) -> f64 {
        (self.c3_m3_trefoil_y.powi(2)
            + self.c3_m1_coma_y.powi(2)
            + self.c3_1_coma_x.powi(2)
            + self.c3_3_trefoil_x.powi(2)
            + self.c4_0_spherical.powi(2))
        .sqrt()
    }
}

/// Incoherent optical diffraction cutoff frequency `f_c = D / lambda` `[cycles / deg]`.
pub fn incoherent_diffraction_cutoff_cpd(pupil_diameter_mm: f64, wavelength_nm: f64) -> f64 {
    let d_m = pupil_diameter_mm * 1e-3;
    let lam_m = wavelength_nm * 1e-9;
    let cycles_per_rad = d_m / lam_m;
    cycles_per_rad * (PI / 180.0)
}

/// Computed 2D incoherent Point Spread Function (PSF) and derived MTF / Strehl metrics.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct WavefrontPsf {
    pub grid_size: usize,
    pub wavelength_nm: f64,
    /// Angular sampling pitch per PSF pixel `[arcmin]`.
    pub pixel_arcmin: f64,
    /// Centered, unit-sum 2D incoherent PSF (row-major `grid_size x grid_size`).
    pub psf: Vec<f64>,
    /// Strehl ratio (`peak_psf / peak_diffraction_limited_psf`, `<= 1.0`).
    pub strehl_ratio: f64,
    /// Theoretical incoherent diffraction cutoff `[cpd]`.
    pub diffraction_cutoff_cpd: f64,
}

impl WavefrontPsf {
    /// Compute horizontal 1D MTF slice (`|OTF(f_x, 0)|`) via inverse FFT of the PSF.
    /// Returns `(freq_cpd, mtf_val)` pairs from DC up to Nyquist.
    pub fn horizontal_mtf(&self) -> Vec<(f64, f64)> {
        let n = self.grid_size;
        let unshifted = fftshift_2d(&self.psf, n, n);
        let mut buf: Vec<Complex64> = unshifted.into_iter().map(|v| Complex64::new(v, 0.0)).collect();
        fft_2d_inplace(&mut buf, n, n, false);
        let dc = buf[0].norm().max(1e-15);
        let fov_deg = (n as f64) * (self.pixel_arcmin / 60.0);
        (0..=n / 2)
            .map(|k| ((k as f64) / fov_deg, buf[k].norm() / dc))
            .collect()
    }
}

/// Compute the 2D incoherent wavefront PSF via generalized pupil FFT:
/// `P(u, v) = A(u, v) * exp(i * 2*pi * W(u, v) / lambda)`, `PSF = |FFT(P)|^2`.
///
/// `grid_size` must be a power of 2 (e.g., `64` or `128`).
/// `pupil_extent_mm` sets the full physical side length of the padded pupil canvas (`>= 4 * R` recommended).
pub fn compute_wavefront_psf(
    aperture: ApertureMask,
    wavefront: ZernikeWavefront,
    wavelength_nm: f64,
    sce_rho_per_mm2: f64,
    grid_size: usize,
    pupil_extent_mm: f64,
) -> WavefrontPsf {
    assert!(grid_size.is_power_of_two() && grid_size >= 16);
    let r_norm = aperture.bounding_radius_mm().max(1e-6);
    let step_mm = pupil_extent_mm / (grid_size as f64);
    let lam_um = wavelength_nm * 1e-3;
    let phase_k = 2.0 * PI / lam_um;

    let mut pupil_aber = vec![Complex64::ZERO; grid_size * grid_size];
    let mut pupil_ideal = vec![Complex64::ZERO; grid_size * grid_size];

    for iy in 0..grid_size {
        let y_mm = ((iy as f64) - 0.5 * (grid_size as f64)) * step_mm;
        for ix in 0..grid_size {
            let x_mm = ((ix as f64) - 0.5 * (grid_size as f64)) * step_mm;
            let amp = aperture.amplitude_apodization(x_mm, y_mm, sce_rho_per_mm2);
            if amp > 0.0 {
                let rho = (x_mm.hypot(y_mm) / r_norm).min(1.0);
                let theta = y_mm.atan2(x_mm);
                let w_um = wavefront.eval_um(rho, theta);
                pupil_aber[iy * grid_size + ix] = Complex64::from_polar(amp, phase_k * w_um);
                pupil_ideal[iy * grid_size + ix] = Complex64::new(amp, 0.0);
            }
        }
    }

    fft_2d_inplace(&mut pupil_aber, grid_size, grid_size, false);
    fft_2d_inplace(&mut pupil_ideal, grid_size, grid_size, false);

    let mut psf_raw: Vec<f64> = pupil_aber.iter().map(|c| c.norm_sq()).collect();
    let mut ideal_raw: Vec<f64> = pupil_ideal.iter().map(|c| c.norm_sq()).collect();
    let sum_aber: f64 = psf_raw.iter().sum::<f64>().max(1e-30);
    let sum_ideal: f64 = ideal_raw.iter().sum::<f64>().max(1e-30);
    for v in &mut psf_raw {
        *v /= sum_aber;
    }
    for v in &mut ideal_raw {
        *v /= sum_ideal;
    }

    let peak_aber = psf_raw.iter().copied().fold(0.0_f64, f64::max);
    let peak_ideal = ideal_raw.iter().copied().fold(1e-30_f64, f64::max);
    let strehl_ratio = (peak_aber / peak_ideal).clamp(0.0, 1.0);
    let psf = fftshift_2d(&psf_raw, grid_size, grid_size);

    // Angular pitch per PSF pixel: dtheta = lambda / L_pupil [rad]
    let dtheta_rad = (wavelength_nm * 1e-9) / (pupil_extent_mm * 1e-3);
    let pixel_arcmin = dtheta_rad.to_degrees() * 60.0;
    let cutoff_cpd = incoherent_diffraction_cutoff_cpd(aperture.equivalent_diameter_mm(), wavelength_nm);

    WavefrontPsf {
        grid_size,
        wavelength_nm,
        pixel_arcmin,
        psf,
        strehl_ratio,
        diffraction_cutoff_cpd: cutoff_cpd,
    }
}
