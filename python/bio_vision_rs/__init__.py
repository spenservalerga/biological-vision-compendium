"""`bio_vision_rs` — Python 3.12 bindings to the Rust Biological Vision Rendering System (`libbio_py`).

Provides zero-dependency access (pure Python 3.12 stdlib `ctypes` + native Rust `cdylib`, with
optional NumPy interoperability) to:
  - Optical physics kernels (`bio-optics`): photon flux, van de Kraats media OD, macular pigment,
    CIE 146:2002 glare, Watson–Yellott pupil, Stiles–Crawford I, Stokes–Mueller circular analyzers,
    Liou–Brennan GRIN raytracing, Matthiessen spherical aquatic GRIN raytracing.
  - Retinal kernels (`bio-retina`): Govardovskii A1/A2 opsins, Beer–Lambert self-screening,
    Hart–Vorobyev oil droplets, Watson (2014) RGCf topography & Nyquist limits, Vorobyev–Osorio
    RNL JND, and Clark (2013) dynamical photoreceptor adaptation ODE.
  - 24-species catalog queries, Tier 2 Stage 1 `.bioframe`/`.npy` rendering, Tier 1 parity checks,
    and Stage 2 labeled PNG + `.stage2.json` projection exports.
"""

from __future__ import annotations

import ast
import ctypes
import json
import math
import os
import pathlib
import struct
import sys
from dataclasses import dataclass
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

_REPO_ROOT = pathlib.Path(__file__).resolve().parent.parent.parent
_DEFAULT_DATA_DIR = _REPO_ROOT / "data"

_MERIDIAN_CODES = {
    "temporal": 0,
    "superior": 1,
    "nasal": 2,
    "inferior": 3,
}


def _shared_lib_filename() -> str:
    if sys.platform == "darwin":
        return "libbio_py.dylib"
    if os.name == "nt":
        return "bio_py.dll"
    return "libbio_py.so"


def _find_library() -> pathlib.Path:
    env_path = os.environ.get("BIO_VISION_LIB")
    if env_path:
        p = pathlib.Path(env_path)
        if p.is_file():
            return p
        raise FileNotFoundError(f"BIO_VISION_LIB points to missing file: {p}")

    fname = _shared_lib_filename()
    candidates = [
        _REPO_ROOT / "target" / "release" / fname,
        _REPO_ROOT / "target" / "debug" / fname,
        pathlib.Path(__file__).resolve().parent / fname,
    ]
    for cand in candidates:
        if cand.is_file():
            return cand
    raise FileNotFoundError(
        f"Could not find {fname}. Build it first with `cargo build --release -p bio-py` "
        f"(searched: {[str(c) for c in candidates]})"
    )


class BioVisionError(RuntimeError):
    """Error raised when the native Rust engine reports a failure."""


@dataclass
class ClarkState:
    y: float = 0.0
    z: float = 0.0
    response: float = 0.0


@dataclass
class Stage1BioFrameData:
    metadata: Dict[str, Any]
    r_star_shape: Tuple[int, ...]
    r_star: List[float]
    adapted_shape: Tuple[int, ...]
    adapted: List[float]
    jnd_shape: Tuple[int, ...]
    jnd: List[float]


def read_npy_f64(path: Union[str, pathlib.Path]) -> Tuple[Tuple[int, ...], List[float]]:
    """Read a C-contiguous little-endian `<f8` NumPy `.npy` v1.0 file using Python stdlib only."""
    p = pathlib.Path(path)
    raw = p.read_bytes()
    if len(raw) < 10 or raw[:6] != b"\x93NUMPY":
        raise ValueError(f"Not a valid .npy file: {p}")
    major, minor = raw[6], raw[7]
    if major == 1 and minor == 0:
        header_len = struct.unpack("<H", raw[8:10])[0]
        header_start = 10
    elif major == 2 and minor == 0:
        header_len = struct.unpack("<I", raw[8:12])[0]
        header_start = 12
    else:
        raise ValueError(f"Unsupported .npy version {major}.{minor}")

    header_str = raw[header_start : header_start + header_len].decode("latin1").strip()
    header = ast.literal_eval(header_str)
    if header.get("descr") != "<f8" or header.get("fortran_order"):
        raise ValueError(f"Unsupported .npy layout: {header}")
    shape = tuple(int(d) for d in header["shape"])
    count = 1
    for d in shape:
        count *= d
    payload = raw[header_start + header_len :]
    if len(payload) != count * 8:
        raise ValueError(f"NPY payload size mismatch: expected {count * 8} bytes, got {len(payload)}")
    values = list(struct.unpack(f"<{count}d", payload))
    return shape, values


def load_stage1_bioframe(out_dir: Union[str, pathlib.Path], stem: str) -> Stage1BioFrameData:
    """Load `.bioframe.json` + `_r_star.npy`, `_adapted.npy`, and `_jnd.npy` exported by Stage 1."""
    d = pathlib.Path(out_dir)
    meta = json.loads((d / f"{stem}.bioframe.json").read_text(encoding="utf-8"))
    r_shape, r_vals = read_npy_f64(d / f"{stem}_r_star.npy")
    a_shape, a_vals = read_npy_f64(d / f"{stem}_adapted.npy")
    j_shape, j_vals = read_npy_f64(d / f"{stem}_jnd.npy")
    return Stage1BioFrameData(
        metadata=meta,
        r_star_shape=r_shape,
        r_star=r_vals,
        adapted_shape=a_shape,
        adapted=a_vals,
        jnd_shape=j_shape,
        jnd=j_vals,
    )


class BioVisionEngine:
    """Pythonic interface to the native Rust `libbio_py` biological vision shared library."""

    def __init__(self, lib_path: Optional[Union[str, pathlib.Path]] = None, data_dir: Optional[Union[str, pathlib.Path]] = None) -> None:
        self.lib_path = pathlib.Path(lib_path) if lib_path is not None else _find_library()
        self.data_dir = pathlib.Path(data_dir) if data_dir is not None else _DEFAULT_DATA_DIR
        self._lib = ctypes.CDLL(str(self.lib_path))
        self._bind_signatures()

    def _bind_signatures(self) -> None:
        L = self._lib
        c_d = ctypes.c_double
        c_u8 = ctypes.c_uint8
        c_sz = ctypes.c_size_t
        c_u64 = ctypes.c_uint64
        c_cp = ctypes.c_char_p
        c_vp = ctypes.c_void_p

        L.bio_version.argtypes = []
        L.bio_version.restype = c_vp
        L.bio_free_string.argtypes = [c_vp]
        L.bio_free_string.restype = None

        L.bio_energy_to_photon_flux.argtypes = [c_d, c_d]
        L.bio_energy_to_photon_flux.restype = c_d
        L.bio_van_de_kraats_media_od.argtypes = [c_d, c_d]
        L.bio_van_de_kraats_media_od.restype = c_d
        L.bio_macular_pigment_od.argtypes = [c_d, c_d, c_d]
        L.bio_macular_pigment_od.restype = c_d
        L.bio_cie_disability_glare_psf.argtypes = [c_d, c_d, c_d]
        L.bio_cie_disability_glare_psf.restype = c_d
        L.bio_watson_yellott_pupil.argtypes = [c_d, c_d, c_d, c_u8]
        L.bio_watson_yellott_pupil.restype = c_d
        L.bio_stiles_crawford_efficiency.argtypes = [c_d, c_d]
        L.bio_stiles_crawford_efficiency.restype = c_d
        L.bio_mantis_circular_analyzer.argtypes = [c_d, c_d, c_d, c_d, c_d, c_d, c_d, c_d]
        L.bio_mantis_circular_analyzer.restype = c_d
        L.bio_trace_liou_brennan_json.argtypes = [c_d, c_d, c_d, c_d]
        L.bio_trace_liou_brennan_json.restype = c_vp
        L.bio_trace_matthiessen_json.argtypes = [c_d, c_d, c_d, c_d, c_d, c_d, c_d]
        L.bio_trace_matthiessen_json.restype = c_vp

        L.bio_govardovskii_a1.argtypes = [c_d, c_d, c_u8]
        L.bio_govardovskii_a1.restype = c_d
        L.bio_govardovskii_a2.argtypes = [c_d, c_d, c_u8]
        L.bio_govardovskii_a2.restype = c_d
        L.bio_absorptance_beer_lambert.argtypes = [c_d, c_d, c_u8]
        L.bio_absorptance_beer_lambert.restype = c_d
        L.bio_oil_droplet_transmittance.argtypes = [c_d, c_d, c_d]
        L.bio_oil_droplet_transmittance.restype = c_d
        L.bio_watson_rgcf_density.argtypes = [c_d, c_u8]
        L.bio_watson_rgcf_density.restype = c_d
        L.bio_watson_mrgcf_nyquist_cpd.argtypes = [c_d, c_u8, c_u8]
        L.bio_watson_mrgcf_nyquist_cpd.restype = c_d
        L.bio_vorobyev_osorio_rnl_jnd.argtypes = [
            ctypes.POINTER(c_d),
            ctypes.POINTER(c_d),
            ctypes.POINTER(c_d),
            c_sz,
        ]
        L.bio_vorobyev_osorio_rnl_jnd.restype = c_d
        L.bio_clark_step_json.argtypes = [c_d, c_d, c_d, c_d, c_d, c_d, c_d, c_d, c_d]
        L.bio_clark_step_json.restype = c_vp

        L.bio_list_species_json.argtypes = [c_cp]
        L.bio_list_species_json.restype = c_vp
        L.bio_inspect_species_json.argtypes = [c_cp, c_cp]
        L.bio_inspect_species_json.restype = c_vp
        L.bio_render_stage1_json.argtypes = [c_cp, c_cp, c_cp, c_cp, c_sz, c_sz, c_sz, c_u64, c_d, c_d]
        L.bio_render_stage1_json.restype = c_vp
        L.bio_tier1_parity_json.argtypes = [c_cp, c_cp, c_cp, c_sz, c_sz]
        L.bio_tier1_parity_json.restype = c_vp
        L.bio_export_stage2_png_json.argtypes = [c_cp, c_cp, c_cp, c_cp, c_cp, c_sz, c_sz, c_sz, c_u64]
        L.bio_export_stage2_png_json.restype = c_vp

    def _take_c_str(self, ptr: int) -> str:
        if not ptr:
            raise BioVisionError("Native library returned a NULL pointer")
        try:
            return ctypes.string_at(ptr).decode("utf-8")
        finally:
            self._lib.bio_free_string(ptr)

    def _take_json(self, ptr: int) -> Any:
        payload = json.loads(self._take_c_str(ptr))
        if not payload.get("ok"):
            raise BioVisionError(payload.get("error", "Unknown native Rust error"))
        return payload["data"]

    def version(self) -> str:
        return self._take_c_str(self._lib.bio_version())

    # -- Optical kernels --
    def energy_to_photon_flux(self, irradiance_w_m2_nm: float, wavelength_nm: float) -> float:
        return float(self._lib.bio_energy_to_photon_flux(irradiance_w_m2_nm, wavelength_nm))

    def van_de_kraats_media_od(self, wavelength_nm: float, age_years: float = 25.0) -> float:
        return float(self._lib.bio_van_de_kraats_media_od(wavelength_nm, age_years))

    def macular_pigment_od(self, eccentricity_deg: float, peak_od: float = 0.35, e0_deg: float = 1.7) -> float:
        return float(self._lib.bio_macular_pigment_od(eccentricity_deg, peak_od, e0_deg))

    def cie_disability_glare_psf(self, theta_deg: float, age_years: float = 25.0, pigment_factor: float = 0.5) -> float:
        return float(self._lib.bio_cie_disability_glare_psf(theta_deg, age_years, pigment_factor))

    def watson_yellott_2012_pupil_diameter(
        self, luminance_cd_m2: float, field_area_deg2: float, age_years: float = 25.0, binocular: bool = True
    ) -> float:
        return float(
            self._lib.bio_watson_yellott_pupil(luminance_cd_m2, field_area_deg2, age_years, int(binocular))
        )

    def stiles_crawford_efficiency(self, r_mm: float, rho_per_mm2: float = 0.05) -> float:
        return float(self._lib.bio_stiles_crawford_efficiency(r_mm, rho_per_mm2))

    def mantis_shrimp_circular_analyzer(
        self,
        stokes: Sequence[float],
        r8_fast_axis_rad: float = 0.0,
        r17_axis_rad: float = math.pi / 4.0,
        retardance_rad: float = math.pi / 2.0,
        dichroic_ratio: float = 1e9,
    ) -> float:
        if len(stokes) != 4:
            raise ValueError("Stokes vector must have 4 components [S0, S1, S2, S3]")
        return float(
            self._lib.bio_mantis_circular_analyzer(
                stokes[0], stokes[1], stokes[2], stokes[3],
                r8_fast_axis_rad, r17_axis_rad, retardance_rad, dichroic_ratio,
            )
        )

    def trace_liou_brennan_ray(
        self, y0_mm: float, slope0: float = 0.0, wavelength_nm: float = 555.0, z_start_mm: float = -2.0
    ) -> Dict[str, float]:
        return self._take_json(self._lib.bio_trace_liou_brennan_json(y0_mm, slope0, wavelength_nm, z_start_mm))

    def trace_matthiessen_fish_lens(
        self,
        y0_mm: float,
        radius_mm: float = 1.0,
        n_center: float = 1.51,
        n_edge: float = 1.38,
        n_water: float = 1.333,
        c2: float = -0.13,
        c4: float = 0.0,
    ) -> Dict[str, float]:
        return self._take_json(
            self._lib.bio_trace_matthiessen_json(y0_mm, radius_mm, n_center, n_edge, n_water, c2, c4)
        )

    # -- Retinal kernels --
    def govardovskii_a1(self, wavelength_nm: float, lambda_max_nm: float, include_beta: bool = True) -> float:
        return float(self._lib.bio_govardovskii_a1(wavelength_nm, lambda_max_nm, int(include_beta)))

    def govardovskii_a2(self, wavelength_nm: float, lambda_max_nm: float, include_beta: bool = True) -> float:
        return float(self._lib.bio_govardovskii_a2(wavelength_nm, lambda_max_nm, int(include_beta)))

    def absorptance_beer_lambert(self, rel_absorbance: float, axial_od: float, double_pass: bool = False) -> float:
        return float(self._lib.bio_absorptance_beer_lambert(rel_absorbance, axial_od, int(double_pass)))

    def oil_droplet_transmittance(self, wavelength_nm: float, lambda_0: float, b_mid: float) -> float:
        return float(self._lib.bio_oil_droplet_transmittance(wavelength_nm, lambda_0, b_mid))

    def watson_2014_rgcf_density(self, eccentricity_deg: float, meridian: str = "temporal") -> float:
        code = _MERIDIAN_CODES[meridian.lower()]
        return float(self._lib.bio_watson_rgcf_density(eccentricity_deg, code))

    def mrgcf_nyquist_cpd(self, eccentricity_deg: float, meridian: str = "temporal", hexagonal: bool = True) -> float:
        code = _MERIDIAN_CODES[meridian.lower()]
        return float(self._lib.bio_watson_mrgcf_nyquist_cpd(eccentricity_deg, code, int(hexagonal)))

    def vorobyev_osorio_rnl_jnd(
        self, q1: Sequence[float], q2: Sequence[float], receptor_noise_e: Sequence[float]
    ) -> float:
        n = len(q1)
        if n != len(q2) or n != len(receptor_noise_e) or n < 2:
            raise ValueError("q1, q2, and receptor_noise_e must have equal length >= 2")
        arr = ctypes.c_double * n
        val = float(self._lib.bio_vorobyev_osorio_rnl_jnd(arr(*q1), arr(*q2), arr(*receptor_noise_e), n))
        if math.isnan(val):
            raise BioVisionError("Invalid inputs to vorobyev_osorio_rnl_jnd")
        return val

    def clark_photoreceptor_step(
        self,
        state: ClarkState,
        stimulus_rate: float,
        dt_s: float,
        tau_y_s: float = 0.01,
        tau_z_s: float = 0.06,
        alpha: float = 1.0,
        beta: float = 1.0,
    ) -> ClarkState:
        d = self._take_json(
            self._lib.bio_clark_step_json(
                state.y, state.z, state.response, stimulus_rate, dt_s, tau_y_s, tau_z_s, alpha, beta
            )
        )
        return ClarkState(y=d["y"], z=d["z"], response=d["response"])

    # -- Catalog & Full Rendering Pipelines --
    def list_species(self) -> List[Dict[str, Any]]:
        return self._take_json(self._lib.bio_list_species_json(str(self.data_dir).encode("utf-8")))

    def inspect_species(self, species_id: str) -> Dict[str, Any]:
        return self._take_json(
            self._lib.bio_inspect_species_json(str(self.data_dir).encode("utf-8"), species_id.encode("utf-8"))
        )

    def render_stage1(
        self,
        species_id: str,
        scene_name: str,
        out_dir: Union[str, pathlib.Path],
        *,
        width: int = 24,
        height: int = 24,
        spp: int = 4,
        seed: int = 42,
        age_years: float = 25.0,
        luminance_cd_m2: float = 100.0,
    ) -> Tuple[Dict[str, Any], Stage1BioFrameData]:
        res = self._take_json(
            self._lib.bio_render_stage1_json(
                str(self.data_dir).encode("utf-8"),
                species_id.encode("utf-8"),
                scene_name.encode("utf-8"),
                str(out_dir).encode("utf-8"),
                width,
                height,
                spp,
                seed,
                age_years,
                luminance_cd_m2,
            )
        )
        frame = load_stage1_bioframe(out_dir, res["stem"])
        return res, frame

    def tier1_parity(
        self, species_id: str, scene_name: str = "flower", width: int = 16, height: int = 16
    ) -> Dict[str, Any]:
        return self._take_json(
            self._lib.bio_tier1_parity_json(
                str(self.data_dir).encode("utf-8"),
                species_id.encode("utf-8"),
                scene_name.encode("utf-8"),
                width,
                height,
            )
        )

    def export_stage2_png(
        self,
        species_id: str,
        scene_name: str,
        projection_mode: str,
        out_dir: Union[str, pathlib.Path],
        *,
        width: int = 24,
        height: int = 24,
        spp: int = 4,
        seed: int = 42,
    ) -> Dict[str, Any]:
        return self._take_json(
            self._lib.bio_export_stage2_png_json(
                str(self.data_dir).encode("utf-8"),
                species_id.encode("utf-8"),
                scene_name.encode("utf-8"),
                projection_mode.encode("utf-8"),
                str(out_dir).encode("utf-8"),
                width,
                height,
                spp,
                seed,
            )
        )


__all__ = [
    "BioVisionEngine",
    "BioVisionError",
    "ClarkState",
    "Stage1BioFrameData",
    "read_npy_f64",
    "load_stage1_bioframe",
]
