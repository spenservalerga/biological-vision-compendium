"""End-to-end tests for `bio_vision_rs` Python bindings backed by Rust `libbio_py`."""

from __future__ import annotations

import math
import pathlib
import sys
import tempfile
import unittest

ROOT = pathlib.Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(ROOT / "python"))
sys.path.insert(0, str(ROOT / "reference_models"))

import bio_vision_kernels as oracle  # noqa: E402
from bio_vision_rs import BioVisionEngine, BioVisionError, ClarkState  # noqa: E402


class TestBioVisionRsBindings(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.eng = BioVisionEngine()

    def test_version_and_24_species_catalog(self) -> None:
        self.assertEqual(self.eng.version(), "0.1.0")
        species = self.eng.list_species()
        self.assertEqual(len(species), 24)
        ids = {s["species_id"] for s in species}
        self.assertIn("homo_sapiens", ids)
        self.assertIn("odontodactylus_scyllarus", ids)
        self.assertIn("apis_mellifera", ids)

        mantis = self.eng.inspect_species("odontodactylus_scyllarus")
        self.assertEqual(mantis["photoreceptors"]["color_channels"], 12)

        with self.assertRaises(BioVisionError):
            self.eng.inspect_species("nonexistent_species")

    def test_exact_rust_vs_python_oracle_parity_over_ffi(self) -> None:
        self.assertAlmostEqual(
            self.eng.energy_to_photon_flux(1.25, 555.0),
            oracle.energy_to_photon_flux(1.25, 555.0),
            delta=1e-9,
        )
        self.assertAlmostEqual(
            self.eng.govardovskii_a1(530.3, 558.9, True),
            oracle.govardovskii_a1(530.3, 558.9, True),
            delta=1e-12,
        )
        self.assertAlmostEqual(
            self.eng.govardovskii_a2(450.0, 620.0, True),
            oracle.govardovskii_a2(450.0, 620.0, True),
            delta=1e-12,
        )
        self.assertAlmostEqual(
            self.eng.van_de_kraats_media_od(420.0, 75.0),
            oracle.van_de_kraats_media_od(420.0, 75.0),
            delta=1e-12,
        )
        self.assertAlmostEqual(
            self.eng.cie_disability_glare_psf(10.0, 65.0, 0.5),
            oracle.cie_disability_glare_psf(10.0, 65.0, 0.5),
            delta=1e-12,
        )
        area60 = math.pi * 30.0 * 30.0
        self.assertAlmostEqual(
            self.eng.watson_yellott_2012_pupil_diameter(10.0, area60, 25.0, True),
            oracle.watson_yellott_2012_pupil_diameter(10.0, area60, 25.0, True),
            delta=1e-12,
        )
        self.assertAlmostEqual(
            self.eng.watson_2014_rgcf_density(0.0, "temporal"),
            oracle.watson_2014_rgcf_density(0.0, "temporal"),
            delta=1e-12,
        )
        self.assertAlmostEqual(
            self.eng.mrgcf_nyquist_cpd(30.0, "nasal", True),
            oracle.mrgcf_nyquist_cpd(30.0, "nasal", True),
            delta=1e-12,
        )
        self.assertAlmostEqual(
            self.eng.vorobyev_osorio_rnl_jnd([1.0, 1.2, 0.8], [1.0, 1.0, 1.0], [0.02, 0.02, 0.08]),
            oracle.vorobyev_osorio_rnl_jnd([1.0, 1.2, 0.8], [1.0, 1.0, 1.0], [0.02, 0.02, 0.08]),
            delta=1e-11,
        )
        lb_rs = self.eng.trace_liou_brennan_ray(0.5, 0.0, 555.0)
        lb_py = oracle.trace_liou_brennan_ray(0.5, 0.0, 555.0)
        self.assertAlmostEqual(lb_rs["z_focus_mm"], lb_py["z_focus_mm"], delta=1e-6)

        fish_rs = self.eng.trace_matthiessen_fish_lens(0.2, 1.0, 1.51, 1.38, 1.333, -0.13, 0.0)
        fish_py = oracle.trace_matthiessen_fish_lens(0.2, 1.0, 1.51, 1.38, 1.333, -0.13, 0.0)
        self.assertAlmostEqual(fish_rs["matthiessen_ratio"], fish_py["matthiessen_ratio"], delta=1e-6)

        st_rs = self.eng.clark_photoreceptor_step(ClarkState(), 100.0, 0.005, 0.01, 0.06, 1.0, 1.0)
        st_py = oracle.clark_photoreceptor_step(oracle.ClarkPhotoreceptorState(), 100.0, 0.005, 0.01, 0.06, 1.0, 1.0)
        self.assertAlmostEqual(st_rs.response, st_py.response, delta=1e-12)

    def test_stage1_render_npy_load_and_stage2_png_export(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            res, frame = self.eng.render_stage1(
                "apis_mellifera", "flower", tmp, width=12, height=12, spp=2, seed=7
            )
            self.assertEqual(res["metadata"]["species_id"], "apis_mellifera")
            self.assertEqual(frame.r_star_shape[:2], (12, 12))
            self.assertEqual(frame.jnd_shape, (12, 12))
            self.assertGreater(max(frame.r_star), 0.0)

            s2 = self.eng.export_stage2_png(
                "apis_mellifera", "flower", "uv_false_color", tmp, width=12, height=12, spp=2, seed=7
            )
            png_bytes = pathlib.Path(s2["png_path"]).read_bytes()
            self.assertEqual(png_bytes[:8], b"\x89PNG\r\n\x1a\n")
            self.assertEqual(s2["legend"]["stage"], "stage2_human_viewable_projection")

    def test_tier1_vs_tier2_parity_from_python(self) -> None:
        rep = self.eng.tier1_parity("homo_sapiens", "flower", width=16, height=16)
        self.assertTrue(rep["passes_2pct_and_05jnd_gate"])
        self.assertLess(rep["mean_rel_r_star_error_pct"], 2.0)
        self.assertLess(rep["mean_abs_jnd_error"], 0.5)


if __name__ == "__main__":
    unittest.main()
