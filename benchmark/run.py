#!/usr/bin/env python3
"""Benchmark the 1H integral/shift structure check on nmrshiftdb2.

For every testable compound this evaluates the true structure and up to five
same-formula decoys. It reports both the conservative binary verdict and the
continuous mismatch score used for pairwise ranking/AUC.

    python3 benchmark/run.py

The default input and output are ``benchmark/data/nmrshiftdb2/structures.json``
and ``benchmark/results/structure.json``.
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
import platform
import random
import subprocess
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from nmranalyzer import __version__, smiles, verify                 # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_DATASET = os.path.join(HERE, "data", "nmrshiftdb2", "structures.json")
DEFAULT_OUTPUT = os.path.join(HERE, "results", "structure.json")
DECOYS_PER_COMPOUND = 5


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


def load(path=DEFAULT_DATASET):
    with open(path, encoding="utf-8") as fh:
        payload = json.load(fh)
    if isinstance(payload, dict):
        return payload.get("entries", [])
    return payload


def by_formula(entries):
    groups = {}
    for entry in entries:
        groups.setdefault(entry["formula"], []).append(entry)
    return groups


def _rank_value(true_score, decoy_score):
    if true_score < decoy_score:
        return 1.0
    if true_score == decoy_score:
        return 0.5
    return 0.0


def _ranking_summary(pairs, informative_only=False):
    selected = [pair for pair in pairs
                if not informative_only or not pair["identical_environment_counts"]]
    wins = sum(pair["rank_value"] for pair in selected)
    return {
        "pairs": len(selected),
        "wins_with_half_credit_for_ties": wins,
        "auc": wins / len(selected) if selected else 0.0,
    }


def evaluate(dataset=DEFAULT_DATASET, limit=0, ignore_exchangeable=False,
             seed=0, decoys_per_compound=DECOYS_PER_COMPOUND):
    entries = load(dataset)
    groups = by_formula(entries)
    rng = random.Random(seed)

    testable = [entry for entry in entries
                if len(groups[entry["formula"]]) > 1]
    if limit:
        testable = testable[:limit]

    parsed = {}

    def molecule(text):
        if text not in parsed:
            try:
                parsed[text] = smiles.parse(text)
            except Exception:
                parsed[text] = None
        return parsed[text]

    true_pass = true_total = 0
    decoy_pass = decoy_total = 0
    per_compound = []
    pairs = []
    started = time.perf_counter()

    for index, entry in enumerate(testable):
        signals = [(shift, count) for shift, count in entry["signals"]]
        mol = molecule(entry["smiles"])
        if mol is None:
            continue

        verdict = verify.check(mol, signals, ignore_exchangeable)
        true_score = verify.score(mol, signals, ignore_exchangeable)
        true_signature = verify.environment_signature(mol, ignore_exchangeable)
        true_total += 1
        accepted = verdict.consistent
        true_pass += accepted

        pool = [candidate for candidate in groups[entry["formula"]]
                if candidate["smiles"] != entry["smiles"]]
        rng.shuffle(pool)
        decoy_results = []
        for decoy in pool[:decoys_per_compound]:
            dmol = molecule(decoy["smiles"])
            if dmol is None:
                continue
            dverdict = verify.check(dmol, signals, ignore_exchangeable)
            decoy_score = verify.score(dmol, signals, ignore_exchangeable)
            identical = (verify.environment_signature(
                dmol, ignore_exchangeable) == true_signature)
            rank_value = _rank_value(true_score, decoy_score)
            decoy_total += 1
            decoy_pass += dverdict.consistent
            pair = {
                "true_name": entry["name"][:80],
                "decoy_name": decoy["name"][:80],
                "formula": entry["formula"],
                "true_score": round(true_score, 8),
                "decoy_score": round(decoy_score, 8),
                "rank_value": rank_value,
                "identical_environment_counts": identical,
            }
            pairs.append(pair)
            decoy_results.append({
                "name": decoy["name"][:80],
                "accepted": dverdict.consistent,
                "score": round(decoy_score, 8),
                "rank_value": rank_value,
                "identical_environment_counts": identical,
            })

        per_compound.append({
            "name": entry["name"][:80],
            "formula": entry["formula"],
            "signals": len(signals),
            "protons": entry["protons"],
            "true_accepted": accepted,
            "true_score": round(true_score, 8),
            "decoys": decoy_results,
            "summary": verdict.summary(),
        })

        if index and index % 100 == 0:
            print("   ... %d/%d" % (index, len(testable)), flush=True)

    elapsed = time.perf_counter() - started
    return {
        "schema_version": 1,
        "benchmark": "1H structure consistency and same-formula ranking",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "software": {
            "version": __version__,
            "git_revision": git_revision(),
            "working_tree_dirty": git_working_tree_dirty(),
        },
        "dataset": {
            "path": os.path.relpath(dataset, ROOT),
            "sha256": file_sha256(dataset),
            "entries": len(entries),
            "license": "nmrshiftdb2 Database License",
            "license_url": (
                "https://nmrshiftdb.nmr.uni-koeln.de/nmrshiftdbhtml/"
                "nmrshiftdb2datalicense.txt"),
        },
        "parameters": {
            "seed": seed,
            "decoys_per_compound": decoys_per_compound,
            "ignore_exchangeable": ignore_exchangeable,
            "limit": limit,
        },
        "binary": {
            "compounds": true_total,
            "true_accepted": true_pass,
            "sensitivity": true_pass / true_total if true_total else 0.0,
            "decoys": decoy_total,
            "decoys_accepted": decoy_pass,
            "specificity": (1.0 - decoy_pass / decoy_total
                            if decoy_total else 0.0),
        },
        "ranking": {
            "all_same_formula_decoys": _ranking_summary(pairs),
            "different_environment_counts": _ranking_summary(
                pairs, informative_only=True),
            "interpretation": (
                "Pairwise probability that the true structure has a lower "
                "mismatch score than a same-formula decoy; ties count 0.5."),
        },
        "runtime": {
            "seconds": round(elapsed, 6),
            "python": platform.python_version(),
            "platform": platform.platform(),
            "processor": platform.processor() or "unknown",
            "cpu_count": os.cpu_count(),
        },
        "per_compound": per_compound,
        "pairs": pairs,
    }


def report(result):
    binary = result["binary"]
    ranking = result["ranking"]
    print("\n" + "=" * 68)
    print("  compounds tested            %6d" % binary["compounds"])
    print("  true structure accepted     %6d   sensitivity %.3f"
          % (binary["true_accepted"], binary["sensitivity"]))
    print("  same-formula decoys tested  %6d" % binary["decoys"])
    print("  decoys wrongly accepted     %6d   specificity %.3f"
          % (binary["decoys_accepted"], binary["specificity"]))
    all_pairs = ranking["all_same_formula_decoys"]
    informative = ranking["different_environment_counts"]
    print("  ranking, all pairs          %6d   AUC %.3f"
          % (all_pairs["pairs"], all_pairs["auc"]))
    print("  ranking, different counts   %6d   AUC %.3f"
          % (informative["pairs"], informative["auc"]))
    print("  elapsed                     %6.2f s"
          % result["runtime"]["seconds"])
    print("=" * 68)

    rows = result["per_compound"]
    missed = [row for row in rows if not row["true_accepted"]]
    if missed:
        print("\n  why true structures were rejected (top reasons):")
        reasons = {}
        for row in missed:
            reasons[row["summary"]] = reasons.get(row["summary"], 0) + 1
        for reason, count in sorted(reasons.items(), key=lambda item: -item[1])[:6]:
            print("    %5d  %s" % (count, reason))

    by_signals = {}
    for row in rows:
        bucket = min(row["signals"], 10)
        hit, total = by_signals.get(bucket, (0, 0))
        by_signals[bucket] = (hit + row["true_accepted"], total + 1)
    print("\n  sensitivity by number of signals:")
    for bucket in sorted(by_signals):
        hit, total = by_signals[bucket]
        label = "%d" % bucket if bucket < 10 else "10+"
        print("    %-4s n=%-5d %.3f" % (label, total, hit / total))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--dataset", default=DEFAULT_DATASET)
    parser.add_argument("--output", default=DEFAULT_OUTPUT)
    parser.add_argument("--limit", type=int, default=0)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--decoys", type=int, default=DECOYS_PER_COMPOUND)
    parser.add_argument("--exchangeable", action="store_true",
                        help="ignore OH/NH protons")
    args = parser.parse_args()

    result = evaluate(args.dataset, args.limit, args.exchangeable,
                      args.seed, args.decoys)
    report(result)
    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
    with open(args.output, "w", encoding="utf-8") as fh:
        json.dump(result, fh, indent=2)
        fh.write("\n")
    print("\nwrote %s" % args.output)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
