"""Benchmark metric checks plus archived real-spectrum regressions."""

import contextlib
import io
import json
import math
import os
import unittest

from benchmark import run as structure
from benchmark import spectra
from nmranalyzer import analysis, nmr2d, nmrio


class TestMetrics(unittest.TestCase):
    def test_position_matching_is_one_to_one(self):
        result = spectra.match_positions([1.0, 2.0], [1.001, 1.002, 3.0],
                                         tolerance=0.01)
        self.assertEqual(result["true_positives"], 1)
        self.assertEqual(result["false_positives"], 2)
        self.assertEqual(result["false_negatives"], 1)
        self.assertAlmostEqual(result["precision"], 1 / 3)
        self.assertAlmostEqual(result["recall"], 1 / 2)

    def test_position_matching_maximises_true_positives_before_distance(self):
        # Nearest-first would consume 0.09 with 0.00 and leave 0.20 unmatched.
        result = spectra.match_positions(
            [0.00, 0.20], [-0.12, 0.09], tolerance=0.13)
        self.assertEqual(result["true_positives"], 2)
        self.assertAlmostEqual(result["position_mae_ppm"], 0.115)

    def test_high_snr_synthetic_peaks_are_recovered(self):
        spec, _clean, _sigma = spectra.make_synthetic(100, 1000000)
        found = analysis.pick_peaks(spec, sensitivity=spectra.SENSITIVITY)
        result = spectra.match_positions(
            [line[0] for line in spectra.SYNTHETIC_LINES],
            [peak.ppm for peak in found], spectra.MATCH_TOLERANCE_PPM)
        self.assertGreaterEqual(result["recall"], 0.8)


class TestArchivedRealData(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with open(spectra.REAL_MANIFEST, encoding="utf-8") as fh:
            cls.manifest = json.load(fh)

    def test_real_1d_axis_and_dominant_lines(self):
        definition = self.manifest["one_dimensional"]
        path = os.path.join(spectra.REAL_ROOT, definition["file"])
        spec = nmrio.load(path)[0]
        self.assertAlmostEqual(spec.ppm(0), 16.45296, places=4)
        peaks = []
        for bounds in definition["line_windows_ppm"]:
            peaks.extend(analysis.pick_peaks(spec, *bounds, sensitivity=8.0))
        result = spectra.match_positions(
            definition["line_annotations_ppm"], [peak.ppm for peak in peaks],
            definition["match_tolerance_ppm"])
        self.assertEqual(result["recall"], 1.0)
        metrics = spectra.run_real_1d(self.manifest)
        self.assertAlmostEqual(metrics["precision"], 0.7)
        self.assertLess(metrics["integration_mape"], 0.03)
        self.assertLess(metrics["fit_relative_rmse"], 0.02)

    def test_real_cosy_and_hsqc_metadata_and_axes(self):
        root = os.path.join(spectra.REAL_ROOT,
                            self.manifest["two_dimensional"]["root"])
        found = {spec.meta["Experiment"]: spec
                 for spec in nmr2d.read_bruker_ser(root)}
        self.assertEqual(set(found), {"2", "3"})
        definitions = self.manifest["two_dimensional"]["experiments"]
        for expno, expected in definitions.items():
            spec = found[expno]
            with self.subTest(experiment=expno):
                self.assertEqual(spec.f2.nucleus, expected["f2_nucleus"])
                self.assertEqual(spec.f1.nucleus, expected["f1_nucleus"])
                self.assertEqual(spec.meta["Detection (FnMODE)"],
                                 expected["detection"])
                self.assertAlmostEqual(spec.f2.offset_ppm,
                                       expected["f2_offset_ppm"], delta=0.02)
                self.assertAlmostEqual(spec.f1.offset_ppm,
                                       expected["f1_offset_ppm"], delta=0.02)
                self.assertAlmostEqual(spec.f2.sw_hz,
                                       expected["f2_sweep_hz"], places=1)
                self.assertAlmostEqual(spec.f1.sw_hz,
                                       expected["f1_sweep_hz"], places=1)
                self.assertTrue(all(math.isfinite(value)
                                    for row in spec.data for value in row))
                peaks = nmr2d.pick_peaks_2d(
                    spec, sensitivity=12.0, max_peaks=400,
                    skip_diagonal_ppm=(0.08 if spec.is_homonuclear() else 0.0))
                self.assertGreater(len(peaks), 0)
                if expected["kind"] == "HSQC":
                    self.assertLess(min(min(row) for row in spec.data), 0.0)
                    self.assertGreater(max(max(row) for row in spec.data), 0.0)


class TestPublishedNumbers(unittest.TestCase):
    """The numbers in the documentation must be what the code produces."""

    @staticmethod
    def stored(name):
        path = os.path.join(spectra.HERE, "results", name)
        with open(path, encoding="utf-8") as fh:
            return json.load(fh)

    def test_structure_results_are_current(self):
        stored = self.stored("structure.json")
        with contextlib.redirect_stdout(io.StringIO()):
            fresh = structure.evaluate()
        for key in ("compounds", "true_accepted", "decoys", "decoys_accepted"):
            self.assertEqual(fresh["binary"][key], stored["binary"][key], key)
        for key in ("all_same_formula_decoys", "different_environment_counts"):
            self.assertEqual(fresh["ranking"][key]["pairs"],
                             stored["ranking"][key]["pairs"])
            self.assertAlmostEqual(fresh["ranking"][key]["auc"],
                                   stored["ranking"][key]["auc"], delta=0.002)

    def test_synthetic_results_are_current(self):
        # The full series takes several seconds; five replicates of one level
        # are enough to notice a changed algorithm.
        stored = [row for row in self.stored("spectra.json")
                  ["synthetic_1d"]["replicates"]
                  if row["requested_snr"] == 20][:5]
        fresh = spectra.run_synthetic((20,), 5)["replicates"]
        for old, new in zip(stored, fresh):
            self.assertEqual(old["seed"], new["seed"])
            self.assertEqual(old["true_positives"], new["true_positives"])
            self.assertEqual(old["false_positives"], new["false_positives"])
            self.assertAlmostEqual(old["integration_mape"],
                                   new["integration_mape"], places=6)
            self.assertAlmostEqual(old["fit_area_mape"],
                                   new["fit_area_mape"], places=4)

    def test_readme_quotes_the_stored_results(self):
        structure_result = self.stored("structure.json")
        ranking = structure_result["ranking"]
        values = [
            "%.3f" % ranking["all_same_formula_decoys"]["auc"],
            "%.3f" % ranking["different_environment_counts"]["auc"],
            "%.1f %%" % (100 * structure_result["binary"]["sensitivity"]),
        ]
        root = os.path.dirname(spectra.HERE)
        for name in ("README.md", "README.ko.md"):
            with open(os.path.join(root, name), encoding="utf-8") as fh:
                text = fh.read()
            for value in values:
                self.assertIn(value, text, name)


if __name__ == "__main__":
    unittest.main()
