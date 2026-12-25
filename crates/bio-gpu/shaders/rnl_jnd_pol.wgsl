// Pass 4: GPU Vorobyev-Osorio (1998) RNL Chromatic JND Map + Polarization Overlay Telemetry
// Uses cancellation-free centered weighted variance across n color channels (2 <= n <= 12).

struct RnlPolParams {
    width: u32,
    height: u32,
    num_channels: u32,
    num_color_channels: u32,
};

@group(0) @binding(0) var<uniform> params: RnlPolParams;
@group(0) @binding(1) var<storage, read> r_star_in: array<f32>;
@group(0) @binding(2) var<storage, read> stokes_gbuffer: array<vec4<f32>>;
// Indices of color channels (excluding rods and polarization channels)
@group(0) @binding(3) var<storage, read> color_channel_indices: array<u32>;
// Reference target/background catch q_ref[k] for each color channel k
@group(0) @binding(4) var<storage, read> q_ref: array<f32>;
// Receptor noise Weber fraction e[k] for each color channel k
@group(0) @binding(5) var<storage, read> noise_e: array<f32>;
// Output packed telemetry per pixel: vec4(rnl_jnd, dolp, aop_rad, docp)
@group(0) @binding(6) var<storage, read_write> telemetry_out: array<vec4<f32>>;

@compute @workgroup_size(16, 16, 1)
fn main(@builtin(global_invocation_id) gid: vec3<u32>) {
    if (gid.x >= params.width || gid.y >= params.height) {
        return;
    }
    let px = gid.y * params.width + gid.x;

    var jnd: f32 = 0.0;
    if (params.num_color_channels >= 2u) {
        var proj_num: f32 = 0.0;
        var proj_den: f32 = 0.0;
        for (var k: u32 = 0u; k < params.num_color_channels; k = k + 1u) {
            let ci = color_channel_indices[k];
            let q = max(r_star_in[px * params.num_channels + ci], 1e-6);
            let qr = max(q_ref[k], 1e-6);
            let df = log(q / qr);
            let e = max(noise_e[k], 1e-5);
            let w = 1.0 / (e * e);
            proj_num = proj_num + w * df;
            proj_den = proj_den + w;
        }
        let mean_df = proj_num / max(proj_den, 1e-12);
        var ds2: f32 = 0.0;
        for (var k: u32 = 0u; k < params.num_color_channels; k = k + 1u) {
            let ci = color_channel_indices[k];
            let q = max(r_star_in[px * params.num_channels + ci], 1e-6);
            let qr = max(q_ref[k], 1e-6);
            let centered = log(q / qr) - mean_df;
            let e = max(noise_e[k], 1e-5);
            let w = 1.0 / (e * e);
            ds2 = ds2 + w * centered * centered;
        }
        jnd = sqrt(max(ds2, 0.0));
    }

    let pol = stokes_gbuffer[px];
    let dolp = sqrt(pol.x * pol.x + pol.y * pol.y);
    let aop_rad = 0.5 * atan2(pol.y, pol.x);
    let docp = pol.z;
    telemetry_out[px] = vec4<f32>(jnd, dolp, aop_rad, docp);
}
