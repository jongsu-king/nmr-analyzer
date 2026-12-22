#!/usr/bin/env python3
"""Reproducible 1D accuracy/SNR and real 1D/2D validation benchmark.

    python3 benchmark/spectra.py

The synthetic benchmark has exact line and noiseless-region ground truth. The
real benchmark uses the archived NMRium v0.45.0 subset and the annotations in
its manifest. Results are written to ``benchmark/results/spectra.json``.
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
import math
import os
import platform
import random
import statistics
import subprocess
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from nmranalyzer import __version__, analysis, dsp, fitting, nmr2d, nmrio  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
REAL_ROOT = os.path.join(HERE, "data", "nmrium-v0.45.0")
REAL_MANIFEST = os.path.join(REAL_ROOT, "manifest.json")
DEFAULT_OUTPUT = os.path.join(HERE, "results", "spectra.json")

SF = 500.0
SW_HZ = 5000.0
OFFSET_PPM = 10.0
POINTS = 8192
SENSITIVITY = 8.0
MATCH_TOLERANCE_PPM = 0.003
SNR_LEVELS = (5, 10, 20, 50, 100)
REPLICATES = 20

SYNTHETIC_LINES = (
    (7.250, 1.00, 2.5),
    (4.120, 0.80, 2.4),
    (4.106, 0.55, 2.4),
    (2.030, 0.65, 4.0),
    (1.010, 0.40, 2.0),
)
SYNTHETIC_REGIONS = (
    (7.20, 7.30),
    (4.07, 4.16),
    (1.96, 2.10),
    (0.97, 1.05),
)
FIT_REGION = (4.07, 4.16)


def file_sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def git_revision():
    try:
        return subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=ROOT, text=True,
            stderr=subprocess.DEVNULL).strip()
    except (OSError, subprocess.CalledProcessError):
        return "unknown"


def git_working_tree_dirty():
    try:
        return bool(subprocess.check_output(
            ["git", "status", "--porcelain"], cwd=ROOT, text=True,
            stderr=subprocess.DEVNULL).strip())
    except (OSError, subprocess.CalledProcessError):
        return None


def match_positions(expected, observed, tolerance):
    """Maximum-cardinality one-to-one matching, then minimum total error.

    Sorting makes an optimal absolute-distance assignment order preserving. A
    dynamic program first maximizes the number of matches inside ``tolerance``
    and only then minimizes their summed position error. This avoids the rare
    undercount that a globally nearest-first greedy assignment can produce.
    """
    truths = sorted(expected)
    found = sorted(observed)
    table = [[None] * (len(found) + 1) for _ in range(len(truths) + 1)]
    table[0][0] = (0, 0.0, [])

    def keep(i, j, candidate):
        current = table[i][j]
        if (current is None or candidate[0] > current[0]
                or (candidate[0] == current[0] and candidate[1] < current[1])):
            table[i][j] = candidate

    for i in range(len(truths) + 1):
        for j in range(len(found) + 1):
            state = table[i][j]
            if state is None:
                continue
            if i < len(truths):
                keep(i + 1, j, state)
            if j < len(found):
                keep(i, j + 1, state)
            if i < len(truths) and j < len(found):
                distance = abs(truths[i] - found[j])
                if distance <= tolerance:
                    keep(i + 1, j + 1,
                         (state[0] + 1, state[1] + distance,
                          state[2] + [distance]))

    distances = table[-1][-1][2]

    tp = len(distances)
    fp = len(observed) - tp
    fn = len(expected) - tp
    precision = tp / (tp + fp) if tp + fp else 0.0
    recall = tp / (tp + fn) if tp + fn else 0.0
    f1 = (2.0 * precision * recall / (precision + recall)
          if precision + recall else 0.0)
    return {
        "true_positives": tp,
        "false_positives": fp,
        "false_negatives": fn,
        "precision": precision,
        "recall": recall,
        "f1": f1,
        "position_mae_ppm": (sum(distances) / tp if tp else None),
        "position_max_error_ppm": (max(distances) if distances else None),
    }


def _lorentzian(ppm, centre, height, width_hz):
    u = 2.0 * (ppm - centre) * SF / width_hz
    return height / (1.0 + u * u)


def make_synthetic(snr, seed):
    rng = random.Random(seed)
    step = (SW_HZ / SF) / POINTS
    clean = []
    for index in range(POINTS):
        ppm = OFFSET_PPM - index * step
        clean.append(sum(_lorentzian(ppm, *line) for line in SYNTHETIC_LINES))
    scale = max(clean)
    sigma = scale / snr
    observed = []
    for index, signal in enumerate(clean):
        x = index / (POINTS - 1)
        baseline = sigma * (0.35 * (x - 0.5)
                            + 0.20 * math.sin(2.0 * math.pi * x))
        observed.append(signal + baseline + rng.gauss(0.0, sigma))
    spec = nmrio.Spectrum("synthetic-snr-%s" % snr, observed, SF, SW_HZ,
                          OFFSET_PPM)
    clean_spec = nmrio.Spectrum("synthetic-clean", clean, SF, SW_HZ,
                                OFFSET_PPM)
    return spec, clean_spec, sigma


def _mean_absolute_relative_error(observed, expected):
    errors = [abs(value - truth) / abs(truth)
              for value, truth in zip(observed, expected) if truth]
    return sum(errors) / len(errors) if errors else 0.0


def _fit_synthetic(spec):
    lines = [line for line in SYNTHETIC_LINES
             if FIT_REGION[0] <= line[0] <= FIT_REGION[1]]
    seeds = []
    for position, _height, _width in lines:
        index = spec.clamp(spec.index(position))
        seeds.append(analysis.Peak(index, position, spec.real[index]))
    result = fitting.fit_region(spec, FIT_REGION[0], FIT_REGION[1],
                                seed_peaks=seeds, fit_shape=False)
    if result is None:
        return {
            "fit_relative_rmse": None,
            "fit_position_mae_ppm": None,
            "fit_area_mape": None,
            "fit_converged": False,
        }
    fitted = sorted(result.peaks, key=lambda peak: peak.ppm, reverse=True)
    truth = sorted(lines, key=lambda line: line[0], reverse=True)
    position_error = sum(abs(peak.ppm - line[0])
                         for peak, line in zip(fitted, truth)) / len(truth)
    expected_areas = [math.pi * height * width / 2.0
                      for _ppm, height, width in truth]
    fitted_areas = [peak.area for peak in fitted]
    return {
        "fit_relative_rmse": result.rel_rms,
        "fit_position_mae_ppm": position_error,
        "fit_area_mape": _mean_absolute_relative_error(
            fitted_areas, expected_areas),
        "fit_converged": result.converged,
    }


def run_synthetic(snr_levels=SNR_LEVELS, replicates=REPLICATES):
    rows = []
    expected_positions = [line[0] for line in SYNTHETIC_LINES]
    for snr in snr_levels:
        for replicate in range(replicates):
            seed = 10000 * int(snr) + replicate
            generated = time.perf_counter()
            spec, clean_spec, sigma = make_synthetic(snr, seed)
            generation_seconds = time.perf_counter() - generated

            started = time.perf_counter()
            peaks = analysis.pick_peaks(spec, sensitivity=SENSITIVITY)
            detected = [peak.ppm for peak in peaks]
            metrics = match_positions(expected_positions, detected,
                                      MATCH_TOLERANCE_PPM)
            observed_areas = [analysis.integrate(spec, *bounds)
                              for bounds in SYNTHETIC_REGIONS]
            expected_areas = [analysis.integrate(clean_spec, *bounds)
                              for bounds in SYNTHETIC_REGIONS]
            metrics["integration_mape"] = _mean_absolute_relative_error(
                observed_areas, expected_areas)
            metrics.update(_fit_synthetic(spec))
            metrics["analysis_seconds"] = time.perf_counter() - started
            metrics["generation_seconds"] = generation_seconds
            metrics["requested_snr"] = snr
            metrics["estimated_snr"] = max(clean_spec.real) / max(
                dsp.noise_level(spec.real), 1e-30)
            metrics["seed"] = seed
            metrics["detected_peaks"] = len(detected)
            metrics["noise_sigma"] = sigma
            rows.append(metrics)

    metric_names = (
        "precision", "recall", "f1", "position_mae_ppm",
        "position_max_error_ppm", "integration_mape", "fit_relative_rmse",
        "fit_position_mae_ppm", "fit_area_mape", "analysis_seconds",
        "generation_seconds", "estimated_snr", "detected_peaks",
    )
    summary = []
    for snr in snr_levels:
        selected = [row for row in rows if row["requested_snr"] == snr]
        record = {"snr": snr, "replicates": len(selected), "metrics": {}}
        for name in metric_names:
            values = [row[name] for row in selected if row[name] is not None]
            record["metrics"][name] = summarise(values)
        record["fit_convergence_rate"] = (
            sum(bool(row["fit_converged"]) for row in selected) / len(selected))
        summary.append(record)
    return {"summary_by_snr": summary, "replicates": rows}


def summarise(values):
    if not values:
        return {"mean": None, "sd": None, "ci95": [None, None], "n": 0}
    mean = statistics.mean(values)
    sd = statistics.stdev(values) if len(values) > 1 else 0.0
    half = 1.96 * sd / math.sqrt(len(values))
    return {"mean": mean, "sd": sd, "ci95": [mean - half, mean + half],
            "n": len(values)}


def run_real_1d(manifest):
    definition = manifest["one_dimensional"]
    path = os.path.join(REAL_ROOT, definition["file"])
    started = time.perf_counter()
    spec = nmrio.load(path)[0]
    load_seconds = time.perf_counter() - started

    started = time.perf_counter()
    peaks = []
    for bounds in definition["line_windows_ppm"]:
        peaks.extend(analysis.pick_peaks(spec, bounds[0], bounds[1],
                                         sensitivity=SENSITIVITY))
    metrics = match_positions(definition["line_annotations_ppm"],
                              [peak.ppm for peak in peaks],
                              definition["match_tolerance_ppm"])

    regions = definition["integration_regions"]
    raw_areas = [analysis.integrate(spec, *region["bounds_ppm"])
                 for region in regions]
    expected_counts = [region["protons"] for region in regions]
    denominator = sum(area * area for area in raw_areas)
    scale = (sum(area * count for area, count in zip(raw_areas, expected_counts))
             / denominator if denominator else 0.0)
    measured_counts = [area * scale for area in raw_areas]
    metrics["integration_mape"] = _mean_absolute_relative_error(
        measured_counts, expected_counts)
    metrics["integrals"] = [
        {"label": region["label"], "raw_area": area,
         "expected_protons": count, "estimated_protons": measured}
        for region, area, count, measured in zip(
            regions, raw_areas, expected_counts, measured_counts)
    ]

    quartet = [position for position in definition["line_annotations_ppm"]
               if 2.54 <= position <= 2.67]
    seeds = [analysis.Peak(spec.clamp(spec.index(position)), position,
                          spec.real[spec.clamp(spec.index(position))])
             for position in quartet]
    fit = fitting.fit_region(spec, 2.54, 2.67, seed_peaks=seeds)
    metrics["fit_relative_rmse"] = fit.rel_rms if fit else None
    metrics["fit_converged"] = bool(fit and fit.converged)
    metrics["analysis_seconds"] = time.perf_counter() - started
    metrics["load_seconds"] = load_seconds
    metrics["estimated_snr"] = max(spec.real) / max(dsp.noise_level(spec.real),
                                               1e-30)
    metrics["axis_ppm"] = list(spec.limits)
    metrics["points"] = spec.npoints
    metrics["file"] = os.path.relpath(path, ROOT)
    metrics["sha256"] = file_sha256(path)
    metrics["scope"] = definition["annotation_method"]
    return metrics


def run_real_2d(manifest):
    definition = manifest["two_dimensional"]
    path = os.path.join(REAL_ROOT, definition["root"])
    started = time.perf_counter()
    spectra = nmr2d.read_bruker_ser(path)
    load_seconds = time.perf_counter() - started
    results = []
    for spec in spectra:
        expected = definition["experiments"][str(spec.meta["Experiment"])]
        started = time.perf_counter()
        peaks = nmr2d.pick_peaks_2d(
            spec, sensitivity=12.0, max_peaks=400,
            skip_diagonal_ppm=0.08 if spec.is_homonuclear() else 0.0)
        pick_seconds = time.perf_counter() - started
        smallest = min(min(row) for row in spec.data)
        largest = max(max(row) for row in spec.data)
        finite = all(math.isfinite(value) for row in spec.data for value in row)
        results.append({
            "experiment": str(spec.meta["Experiment"]),
            "kind": expected["kind"],
            "pulse_program": spec.meta["Pulse program"],
            "detection": spec.meta["Detection (FnMODE)"],
            "f2_nucleus": spec.f2.nucleus,
            "f1_nucleus": spec.f1.nucleus,
            "rows": spec.rows,
            "columns": spec.cols,
            "f2_offset_error_ppm": abs(
                spec.f2.offset_ppm - expected["f2_offset_ppm"]),
            "f1_offset_error_ppm": abs(
                spec.f1.offset_ppm - expected["f1_offset_ppm"]),
            "f2_sweep_error_hz": abs(spec.f2.sw_hz - expected["f2_sweep_hz"]),
            "f1_sweep_error_hz": abs(spec.f1.sw_hz - expected["f1_sweep_hz"]),
            "metadata_matches_manifest": (
                spec.meta["Pulse program"] == expected["pulse_program"]
                and spec.meta["Detection (FnMODE)"] == expected["detection"]
                and spec.f2.nucleus == expected["f2_nucleus"]
                and spec.f1.nucleus == expected["f1_nucleus"]),
            "all_values_finite": finite,
            "minimum_intensity": smallest,
            "maximum_intensity": largest,
            "has_positive_and_negative_intensity": smallest < 0.0 < largest,
            "noise": spec.noise(),
            "picked_peaks": len(peaks),
            "peak_limit_reached": len(peaks) == 400,
            "pick_seconds": pick_seconds,
        })
    return {
        "load_seconds": load_seconds,
        "experiments": results,
        "scope": definition["validation_scope"],
    }


def run(snr_levels=SNR_LEVELS, replicates=REPLICATES):
    with open(REAL_MANIFEST, encoding="utf-8") as fh:
        manifest = json.load(fh)
    return {
        "schema_version": 1,
        "benchmark": "1D spectral accuracy, SNR robustness, and real 2D loading",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "software": {
            "version": __version__,
            "git_revision": git_revision(),
            "working_tree_dirty": git_working_tree_dirty(),
        },
        "runtime": {
            "python": platform.python_version(),
            "platform": platform.platform(),
            "processor": platform.processor() or "unknown",
            "cpu_count": os.cpu_count(),
        },
        "parameters": {
            "sensitivity": SENSITIVITY,
            "match_tolerance_ppm": MATCH_TOLERANCE_PPM,
            "synthetic_points": POINTS,
            "synthetic_frequency_mhz": SF,
            "synthetic_snr_levels": list(snr_levels),
            "synthetic_replicates": replicates,
            "fit_seed_policy": "known component count and annotated centres",
        },
        "real_data": {
            "manifest": os.path.relpath(REAL_MANIFEST, ROOT),
            "manifest_sha256": file_sha256(REAL_MANIFEST),
            "source_tag": manifest["source_tag"],
            "source_commit": manifest["source_commit"],
            "archive_doi": manifest["archive_doi"],
            "license": manifest["license"],
        },
        "synthetic_1d": run_synthetic(snr_levels, replicates),
        "real_1d": run_real_1d(manifest),
        "real_2d": run_real_2d(manifest),
    }


def report(result):
    print("\nSynthetic 1D (means; errors are fractions, not percentages)")
    print(" SNR   precision recall   F1    pos MAE/ppm  integral MAPE  fit RMSE  ms")
    for row in result["synthetic_1d"]["summary_by_snr"]:
        metrics = row["metrics"]
        mean = lambda name: metrics[name]["mean"]
        print("%4s   %8.3f %6.3f %6.3f   %10.6f   %12.4f  %8.4f %6.2f" % (
            row["snr"], mean("precision"), mean("recall"), mean("f1"),
            mean("position_mae_ppm") or 0.0, mean("integration_mape"),
            mean("fit_relative_rmse"), mean("analysis_seconds") * 1000.0))

    real = result["real_1d"]
    print("\nReal 1D ethylbenzene")
    print(" precision %.3f  recall %.3f  F1 %.3f  position MAE %.6f ppm"
          % (real["precision"], real["recall"], real["f1"],
             real["position_mae_ppm"]))
    print(" integration MAPE %.3f  fit relative RMSE %.4f"
          % (real["integration_mape"], real["fit_relative_rmse"]))

    print("\nReal Bruker 2D")
    for row in result["real_2d"]["experiments"]:
        print(" %(kind)s exp %(experiment)s  %(f2_nucleus)s-%(f1_nucleus)s  "
              "%(rows)dx%(columns)d  peaks %(picked_peaks)d  metadata %(metadata_matches_manifest)s"
              % row)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", default=DEFAULT_OUTPUT)
    parser.add_argument("--replicates", type=int, default=REPLICATES)
    parser.add_argument("--snr", default=",".join(str(value) for value in SNR_LEVELS),
                        help="comma-separated SNR levels")
    parser.add_argument("--quick", action="store_true",
                        help="three replicates at SNR 10 and 50")
    args = parser.parse_args()
    snr_levels = (10, 50) if args.quick else tuple(
        int(value) for value in args.snr.split(",") if value.strip())
    replicates = 3 if args.quick else args.replicates
    result = run(snr_levels, replicates)
    report(result)
    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
    with open(args.output, "w", encoding="utf-8") as fh:
        json.dump(result, fh, indent=2)
        fh.write("\n")
    print("\nwrote %s" % args.output)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
