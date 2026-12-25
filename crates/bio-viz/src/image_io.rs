//! Zero-dependency Stage 2 PNG (RFC 2083) and PPM (P6) encoders, side-by-side comparison
//! compositing ("Human vs. Target Species"), and mandatory `.stage2.json` legend export.

use crate::projections::{ProjectionMode, Stage2Image, Stage2Legend};
use std::fs::{self, File};
use std::io::Write;
use std::path::Path;

/// Compose two equal-height Stage 2 images horizontally with a `gap_px` neutral divider
/// (e.g., left = Human Reference, right = Target Species).
pub fn compose_side_by_side(left: &Stage2Image, right: &Stage2Image, gap_px: usize) -> Result<Stage2Image, String> {
    if left.height != right.height {
        return Err(format!(
            "Side-by-side images must have identical height ({} vs {})",
            left.height, right.height
        ));
    }
    let h = left.height;
    let w = left.width + gap_px + right.width;
    let mut rgb8 = vec![36u8; w * h * 3];

    for y in 0..h {
        let l_src = &left.rgb8[y * left.width * 3..(y + 1) * left.width * 3];
        let l_dst = &mut rgb8[y * w * 3..(y * w + left.width) * 3];
        l_dst.copy_from_slice(l_src);

        let r_start = left.width + gap_px;
        let r_src = &right.rgb8[y * right.width * 3..(y + 1) * right.width * 3];
        let r_dst = &mut rgb8[(y * w + r_start) * 3..(y * w + r_start + right.width) * 3];
        r_dst.copy_from_slice(r_src);
    }

    Ok(Stage2Image {
        width: w,
        height: h,
        rgb8,
        legend: Stage2Legend {
            stage: "stage2_side_by_side_comparison".into(),
            species_id: format!("{}__vs__{}", left.legend.species_id, right.legend.species_id),
            scene_name: left.legend.scene_name.clone(),
            projection_mode: ProjectionMode::UvFalseColor,
            display_gamut: "sRGB (IEC 61966-2-1)".into(),
            channel_mapping: format!(
                "LEFT [{}]: {} || RIGHT [{}]: {}",
                left.legend.species_id,
                left.legend.channel_mapping,
                right.legend.species_id,
                right.legend.channel_mapping
            ),
            scientific_disclaimer:
                "Side-by-side Stage 2 display comparison. Always consult Stage 1 .npy tensors for quantitative metrics."
                    .into(),
        },
    })
}

/// Write a binary PPM (`P6`) image file.
pub fn write_ppm<P: AsRef<Path>>(path: P, img: &Stage2Image) -> Result<(), String> {
    let mut file = File::create(path.as_ref()).map_err(|e| e.to_string())?;
    write!(file, "P6\n{} {}\n255\n", img.width, img.height).map_err(|e| e.to_string())?;
    file.write_all(&img.rgb8).map_err(|e| e.to_string())?;
    Ok(())
}

/// Write a valid RFC 2083 8-bit RGB PNG file with zero external dependencies (uncompressed zlib store blocks).
pub fn write_png<P: AsRef<Path>>(path: P, img: &Stage2Image) -> Result<(), String> {
    let bytes = encode_png_bytes(img.width, img.height, &img.rgb8)?;
    fs::write(path.as_ref(), bytes).map_err(|e| e.to_string())
}

/// Save both `<stem>.png` and its mandatory `<stem>.stage2.json` legend to `out_dir`.
pub fn save_stage2_with_legend<P: AsRef<Path>>(
    out_dir: P,
    stem: &str,
    img: &Stage2Image,
) -> Result<(), String> {
    let dir = out_dir.as_ref();
    fs::create_dir_all(dir).map_err(|e| e.to_string())?;
    write_png(dir.join(format!("{stem}.png")), img)?;
    let legend_json = serde_json::to_string_pretty(&img.legend).map_err(|e| e.to_string())?;
    fs::write(dir.join(format!("{stem}.stage2.json")), legend_json).map_err(|e| e.to_string())?;
    Ok(())
}

/// Encode raw RGB8 pixels into a standard RFC 2083 PNG byte buffer.
pub fn encode_png_bytes(width: usize, height: usize, rgb8: &[u8]) -> Result<Vec<u8>, String> {
    if rgb8.len() != width * height * 3 {
        return Err("RGB8 buffer length does not match width * height * 3".into());
    }
    let w32: u32 = width.try_into().map_err(|_| "PNG width overflow")?;
    let h32: u32 = height.try_into().map_err(|_| "PNG height overflow")?;

    let mut out = Vec::new();
    // PNG signature
    out.extend_from_slice(&[137, 80, 78, 71, 13, 10, 26, 10]);

    // IHDR chunk: 8-bit RGB (color type 2)
    let mut ihdr = Vec::with_capacity(13);
    ihdr.extend_from_slice(&w32.to_be_bytes());
    ihdr.extend_from_slice(&h32.to_be_bytes());
    ihdr.extend_from_slice(&[8, 2, 0, 0, 0]);
    write_png_chunk(&mut out, b"IHDR", &ihdr);

    // Build raw scanlines (filter byte 0 per row)
    let row_bytes = width * 3;
    let mut raw = Vec::with_capacity(height * (row_bytes + 1));
    for y in 0..height {
        raw.push(0u8);
        raw.extend_from_slice(&rgb8[y * row_bytes..(y + 1) * row_bytes]);
    }

    // Wrap raw scanlines in valid zlib (RFC 1950) + DEFLATE stored blocks (RFC 1951)
    let mut zlib = Vec::with_capacity(raw.len() + 64);
    zlib.push(0x78); // CMF: DEFLATE, 32K window
    zlib.push(0x01); // FLG: no dict, check bits valid (0x7801 % 31 == 0)
    let mut pos = 0usize;
    while pos < raw.len() {
        let chunk_len = (raw.len() - pos).min(65535);
        let is_final = pos + chunk_len >= raw.len();
        zlib.push(if is_final { 0x01 } else { 0x00 });
        let len16 = chunk_len as u16;
        zlib.extend_from_slice(&len16.to_le_bytes());
        zlib.extend_from_slice(&(!len16).to_le_bytes());
        zlib.extend_from_slice(&raw[pos..pos + chunk_len]);
        pos += chunk_len;
    }
    let adler = adler32(&raw);
    zlib.extend_from_slice(&adler.to_be_bytes());

    write_png_chunk(&mut out, b"IDAT", &zlib);
    write_png_chunk(&mut out, b"IEND", &[]);
    Ok(out)
}

fn write_png_chunk(out: &mut Vec<u8>, chunk_type: &[u8; 4], data: &[u8]) {
    out.extend_from_slice(&(data.len() as u32).to_be_bytes());
    out.extend_from_slice(chunk_type);
    out.extend_from_slice(data);
    let mut crc_input = Vec::with_capacity(4 + data.len());
    crc_input.extend_from_slice(chunk_type);
    crc_input.extend_from_slice(data);
    out.extend_from_slice(&crc32(&crc_input).to_be_bytes());
}

fn crc32(bytes: &[u8]) -> u32 {
    let mut crc = 0xFFFF_FFFFu32;
    for &b in bytes {
        crc ^= b as u32;
        for _ in 0..8 {
            if (crc & 1) != 0 {
                crc = (crc >> 1) ^ 0xEDB8_8320;
            } else {
                crc >>= 1;
            }
        }
    }
    !crc
}

fn adler32(bytes: &[u8]) -> u32 {
    const MOD: u32 = 65521;
    let mut a = 1u32;
    let mut b = 0u32;
    for &byte in bytes {
        a = (a + byte as u32) % MOD;
        b = (b + a) % MOD;
    }
    (b << 16) | a
}
