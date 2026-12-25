// Pass 1: Tier 1 Real-Time 12-Band Spectral + Stokes-Mueller Photoreceptor Catch Kernel
// Strictly operates in linear photon-flux radiometry (300-750 nm) — never sRGB.

struct GBufferParams {
    width: u32,
    height: u32,
    num_channels: u32,
    num_bands: u32,
    fov_x_deg: f32,
    fov_y_deg: f32,
    omega_dt_gamma: f32,
    mpod_peak_460: f32,
    mpod_e0_deg: f32,
    enable_blind_spot: u32,
    _pad0: u32,
    _pad1: u32,
};

struct ChannelConfig {
    // First row of the channel's Mueller analyzer [a0, a1, a2, a3] acting on normalized Stokes [1, q, u, v]
    stokes_row: vec4<f32>,
    collecting_area_m2: f32,
    is_mpod_sensitive: f32,
    _pad0: f32,
    _pad1: f32,
};

@group(0) @binding(0) var<uniform> params: GBufferParams;
// Packed 12-band photon radiance G-buffer: index = (px * num_bands + b)
@group(0) @binding(1) var<storage, read> spectral_gbuffer: array<f32>;
// Packed normalized polarization per pixel: vec4(q_over_i, u_over_i, v_over_i, unused)
@group(0) @binding(2) var<storage, read> stokes_gbuffer: array<vec4<f32>>;
// Pre-integrated spectral sensitivity weights (media * oil_droplet * absorptance * d_lambda): index = (ch * num_bands + b)
@group(0) @binding(3) var<storage, read> receptor_weights: array<f32>;
// Normalized macular pigment spectrum per spectral band [0..1]
@group(0) @binding(4) var<storage, read> mpod_band_profile: array<f32>;
@group(0) @binding(5) var<storage, read> channels: array<ChannelConfig>;
// Stage 1 linear expected isomerizations R* output: index = (px * num_channels + ch)
@group(0) @binding(6) var<storage, read_write> r_star_out: array<f32>;

fn in_human_blind_spot(x_deg: f32, y_deg: f32) -> bool {
    let dx = (x_deg - 15.0) / 2.5;
    let dy = (y_deg + 1.5) / 3.5;
    return (dx * dx + dy * dy) <= 1.0;
}

@compute @workgroup_size(16, 16, 1)
fn main(@builtin(global_invocation_id) gid: vec3<u32>) {
    if (gid.x >= params.width || gid.y >= params.height) {
        return;
    }
    let px = gid.y * params.width + gid.x;
    let u_norm = ((f32(gid.x) + 0.5) / f32(params.width)) * 2.0 - 1.0;
    let v_norm = 1.0 - ((f32(gid.y) + 0.5) / f32(params.height)) * 2.0;
    let x_deg = u_norm * 0.5 * params.fov_x_deg;
    let y_deg = v_norm * 0.5 * params.fov_y_deg;
    let ecc_deg = sqrt(x_deg * x_deg + y_deg * y_deg);

    if (params.enable_blind_spot != 0u && in_human_blind_spot(x_deg, y_deg)) {
        for (var ch: u32 = 0u; ch < params.num_channels; ch = ch + 1u) {
            r_star_out[px * params.num_channels + ch] = 0.0;
        }
        return;
    }

    let pol = stokes_gbuffer[px];
    let stokes_norm = vec4<f32>(1.0, pol.x, pol.y, pol.z);
    let mpod_ecc = params.mpod_peak_460 * exp(-ecc_deg / max(params.mpod_e0_deg, 0.1));

    for (var ch: u32 = 0u; ch < params.num_channels; ch = ch + 1u) {
        let cfg = channels[ch];
        let pol_factor = max(dot(cfg.stokes_row, stokes_norm), 0.0);
        var catch_sum: f32 = 0.0;
        for (var b: u32 = 0u; b < params.num_bands; b = b + 1u) {
            let l_q = spectral_gbuffer[px * params.num_bands + b];
            let w = receptor_weights[ch * params.num_bands + b];
            var t_mpod: f32 = 1.0;
            if (cfg.is_mpod_sensitive > 0.5 && mpod_ecc > 1e-5) {
                let od = mpod_ecc * mpod_band_profile[b];
                t_mpod = pow(10.0, -od);
            }
            catch_sum = catch_sum + l_q * w * t_mpod;
        }
        let r_star = max(catch_sum * pol_factor * params.omega_dt_gamma * cfg.collecting_area_m2, 0.0);
        r_star_out[px * params.num_channels + ch] = r_star;
    }
}
