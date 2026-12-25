// Pass 2: Eccentricity-Dependent Foveation (Watson 2014) + Chromatic LCA Blur +
// Multi-Scale CIE 146:2002 Wide-Angle Disability Glare Bloom (strictly linear radiance).

struct FoveationGlareParams {
    width: u32,
    height: u32,
    num_channels: u32,
    is_human: u32,
    fov_x_deg: f32,
    fov_y_deg: f32,
    age_years: f32,
    cataract_multiplier: f32,
    glare_base_fraction: f32,
    // Channel index of S-cone (or 0xFFFFFFFF if none) to apply extra LCA defocus blur
    s_cone_channel: u32,
    _pad0: u32,
    _pad1: u32,
};

@group(0) @binding(0) var<uniform> params: FoveationGlareParams;
// Full-resolution sharp linear R* buffer
@group(0) @binding(1) var<storage, read> sharp_in: array<f32>;
// Mid-scale mip-filtered linear R* buffer (peripheral foveation + LCA)
@group(0) @binding(2) var<storage, read> blur_mid_in: array<f32>;
// Wide-scale mip-filtered linear R* buffer (far periphery + CIE 146 veiling glare skirt)
@group(0) @binding(3) var<storage, read> blur_wide_in: array<f32>;
// Output foveated + glared linear R* buffer
@group(0) @binding(4) var<storage, read_write> optical_out: array<f32>;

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

    // Watson (2014) eccentricity blur weight: sharp at fovea, progressive low-pass in periphery
    var fov_t: f32 = 0.0;
    if (params.is_human != 0u) {
        fov_t = clamp(ecc_deg / 18.0, 0.0, 1.0);
    } else {
        fov_t = clamp(ecc_deg / 45.0, 0.0, 0.5);
    }

    // CIE 146:2002 age-dependent glare fraction: scales with (1 + (age / 62.5)^4)
    let age_ratio_25 = 1.0 + pow(25.0 / 62.5, 4.0);
    let age_ratio_cur = 1.0 + pow(params.age_years / 62.5, 4.0);
    var glare_frac: f32 = 0.0;
    if (params.is_human != 0u) {
        glare_frac = clamp(
            params.glare_base_fraction * (age_ratio_cur / age_ratio_25) * params.cataract_multiplier,
            0.0,
            0.75
        );
    }

    for (var ch: u32 = 0u; ch < params.num_channels; ch = ch + 1u) {
        let idx = px * params.num_channels + ch;
        let v_sharp = sharp_in[idx];
        let v_mid = blur_mid_in[idx];
        let v_wide = blur_wide_in[idx];

        // Extra longitudinal chromatic aberration (LCA) blur on short-wavelength S-cone (~1.2 D defocus)
        var local_t = fov_t;
        if (ch == params.s_cone_channel) {
            local_t = clamp(local_t + 0.35, 0.0, 1.0);
        }

        let foveated = mix(v_sharp, v_mid, local_t);
        let glared = (1.0 - glare_frac) * foveated + glare_frac * v_wide;
        optical_out[idx] = max(glared, 0.0);
    }
}
