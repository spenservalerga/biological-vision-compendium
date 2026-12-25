// Pass 3: Per-Pixel Clark et al. (2013) Dynamical Photoreceptor Adaptation ODE +
// Poisson/Thermal Dark Noise Injection + CIE 191:2010 Mesopic Purkinje Blending.

struct AdaptationParams {
    width: u32,
    height: u32,
    num_channels: u32,
    frame_index: u32,
    dt_s: f32,
    alpha: f32,
    beta: f32,
    enable_noise: u32,
    mesopic_weight_m: f32,
    rod_channel_index: u32,
    _pad0: u32,
    _pad1: u32,
};

struct ChannelKinetics {
    tau_y_s: f32,
    tau_z_s: f32,
    dark_rate_hz: f32,
    semi_sat_sigma: f32,
};

@group(0) @binding(0) var<uniform> params: AdaptationParams;
@group(0) @binding(1) var<storage, read> r_star_in: array<f32>;
@group(0) @binding(2) var<storage, read> kinetics: array<ChannelKinetics>;
// Persistent per-pixel Clark ODE state: vec2(y, z)
@group(0) @binding(3) var<storage, read_write> clark_state: array<vec2<f32>>;
// Output adapted photoreceptor response in [0, 1+]
@group(0) @binding(4) var<storage, read_write> adapted_out: array<f32>;

fn pcg_hash(v: u32) -> u32 {
    let state = v * 747796405u + 2891336453u;
    let word = ((state >> ((state >> 28u) + 4u)) ^ state) * 277803737u;
    return (word >> 22u) ^ word;
}

fn rand_uniform(seed: u32) -> f32 {
    return f32(pcg_hash(seed)) * (1.0 / 4294967296.0);
}

fn rand_normal(seed_a: u32, seed_b: u32) -> f32 {
    let u1 = max(rand_uniform(seed_a), 1e-6);
    let u2 = rand_uniform(seed_b);
    return sqrt(-2.0 * log(u1)) * cos(6.2831853 * u2);
}

@compute @workgroup_size(16, 16, 1)
fn main(@builtin(global_invocation_id) gid: vec3<u32>) {
    if (gid.x >= params.width || gid.y >= params.height) {
        return;
    }
    let px = gid.y * params.width + gid.x;

    for (var ch: u32 = 0u; ch < params.num_channels; ch = ch + 1u) {
        let idx = px * params.num_channels + ch;
        let kin = kinetics[ch];
        let r_expected = max(r_star_in[idx], 0.0);
        let mean_total = r_expected + kin.dark_rate_hz * params.dt_s;

        var noisy = r_expected;
        if (params.enable_noise != 0u) {
            let s0 = idx * 1664525u + params.frame_index * 1013904223u + 17u;
            let z = rand_normal(s0, s0 ^ 0x9E3779B9u);
            noisy = max(mean_total + z * sqrt(max(mean_total, 0.0)), 0.0);
        }

        // Exact exponential integration of Clark et al. (2013) adaptation ODE
        let prev = clark_state[idx];
        let ey = exp(-params.dt_s / max(kin.tau_y_s, 1e-4));
        let ez = exp(-params.dt_s / max(kin.tau_z_s, 1e-4));
        let stim_norm = noisy / max(kin.semi_sat_sigma, 1e-3);
        let y_new = prev.x * ey + stim_norm * (1.0 - ey);
        let z_new = prev.y * ez + stim_norm * (1.0 - ez);
        clark_state[idx] = vec2<f32>(y_new, z_new);

        var resp = (params.alpha * y_new) / (1.0 + params.beta * z_new);
        // Weight rod vs cone channels smoothly by CIE 191:2010 mesopic factor
        if (ch == params.rod_channel_index) {
            resp = resp * (1.0 - params.mesopic_weight_m);
        }
        adapted_out[idx] = resp;
    }
}
