"""Replay the archive's paired 61c77130 inputs as a negative control."""

import argparse
from fractions import Fraction
import hashlib
import importlib.util
import json
from math import comb
from pathlib import Path
import sqlite3
import sys
import zlib

import kickmix as km
import numpy as np
from norm_phase import CLASSES, FIBER, POINTS


PARENT = "61c7713015369f36f30b464253113cb68a5405c0d5a75efe8926db049ac82f85"
VERIFIER = "f14274bc0943fb9769ddb01131be6063191a15009fe1caf1d4bdd9fd25194e65"


def pinned_verifier(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest() == VERIFIER
    spec = importlib.util.spec_from_file_location("pinned_dqi_verifier", path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def audit_budget(base):
    report = json.loads((base / "official-61c.json").read_text())
    extra_normal = {"default": Fraction("288.074"), "notebook": Fraction("282.439")}
    result = {}
    for name, salt in report["salts"].items():
        total, short = salt["counts"], salt["by_cost"]["under_10k"]
        assert short["paid"] == 5176 * short["shots"]
        probability = Fraction(short["shots"], total["shots"])
        mean = Fraction(total["paid"], total["shots"])
        targets = {cap: float(5176 + (cap - mean - extra_normal[name]) / probability)
                   for cap in (315000, 290000, 285000)}
        result[name] = dict(total_shots=total["shots"], short_shots=short["shots"],
                            short_phase_errors=short["raw_phase"], mean_paid=float(mean),
                            pooled_normal_increment_assumption=float(extra_normal[name]),
                            short_paid_cap=targets)
    return result


def lane_classes(task, spec, prob):
    # Draw in precisely the official order: all weights, all masks, and
    # only then the support and amplitudes for every nonzero lane.
    rng = np.random.default_rng(task[1])
    weights = rng.choice(len(prob), size=256, p=prob)
    rng.integers(0, 4095, size=(256, spec.m), endpoint=True, dtype=np.int64)
    common = [True] * 256
    for i, w in enumerate(weights):
        if w:
            locations = rng.choice(spec.m, size=w, replace=False)
            rng.integers(1, 4095, size=w, endpoint=True, dtype=np.int64)
            common[i] = len(set(locations % CLASSES)) == 1
    return np.array(common), weights


def native_mask(circuit, official, spec, syndromes, masks, expected, seed):
    syndrome, public, workspace = official.validate_registers(circuit, spec)
    qs, bs = km.array(syndrome), km.array(public)
    qin, binp = official.to_bits(syndromes, spec.degree), official.to_bits(masks, spec.degree)
    sim = km.Simulator(batch_size=len(expected), seed=seed, counting_operations=True)
    sim.use_same_registers_as(circuit)
    sim.write_across_shots(qs, qin)
    sim.write_across_shots(bs, binp)
    sim.do(circuit)
    assert np.array_equal(sim.read_across_shots(qs), qin)
    assert np.array_equal(sim.read_across_shots(bs), binp)
    assert not np.any(sim.read_across_shots(workspace))
    return sim.read_phase_flipped_across_shots() ^ expected


def replay(baseline, official, kmb):
    circuit = km.Circuit.from_file(str(kmb))
    spec = official.ProblemSpecDQI.benchmark_instance()
    tables = official.FieldTables(km.GF2Field(spec.degree))
    prob = official.optimal_dqi_weights(spec.m, spec.max_errors, spec.degree, spec.r) ** 2
    assert list(tables.antilog[:spec.m]) == POINTS
    estimates = {
        "exact_given_weight": {w: float(Fraction(CLASSES * comb(FIBER, w), comb(4095, w)))
                               for w in (19, 25, 30, 35)},
        "weighted_probability": float(prob[0] + sum(
            prob[w] * float(Fraction(CLASSES * comb(FIBER, w), comb(4095, w)))
            for w in range(1, 36))),
    }
    rows = []
    with sqlite3.connect(baseline / "batches.sqlite") as connection:
        for tag in ("fixed-0414-default", "fixed-0414-notebook"):
            for idx, blob in connection.execute("SELECT idx,data FROM batches WHERE tag=? ORDER BY idx", (tag,)):
                saved = json.loads(zlib.decompress(blob))
                task = saved["task"]
                common, weights = lane_classes(task, spec, prob)
                assert np.array_equal(weights, saved["weights"])
                rng = np.random.default_rng(task[1])
                official_inputs = official.sample_shots(spec, tables, rng, 256, prob)
                digest = hashlib.sha256()
                syndromes, masks, phase = official_inputs
                canonical = official.to_bits(syndromes, spec.degree), official.to_bits(masks, spec.degree), phase
                for array in canonical:
                    digest.update(memoryview(np.ascontiguousarray(array)).cast("B"))
                assert digest.hexdigest() == saved["input_phase_sha256"]
                actual = native_mask(circuit, official, spec, *official_inputs, task[2])
                parent = np.isin(np.arange(256), saved["errors"]["raw_phase"])
                short = np.array(saved["paid"]) == 5176
                rows.append(dict(tag=tag, start=idx, shots=256, input_sha256=digest.hexdigest(),
                                 task=task, same_norm=int(common.sum()), short=int(short.sum()),
                                 short_same_norm=int((short & common).sum()),
                                 short_parent_errors=int((short & parent).sum()),
                                 short_candidate_errors=int((short & actual).sum()),
                                 short_fixed=int((short & parent & ~actual).sum()),
                                 short_regressions=int((short & ~parent & actual).sum()),
                                 candidate_phase_errors=int(actual.sum())))
    return dict(parent_sha256=PARENT, population=estimates, replay=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline61", type=Path)
    parser.add_argument("verifier", type=Path)
    parser.add_argument("kmb", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    identity = json.loads((args.baseline61 / "identity.json").read_text())
    assert identity["sha256"] == PARENT and identity["official_sha256"] == VERIFIER
    result = replay(args.baseline61, pinned_verifier(args.verifier), args.kmb)
    with args.kmb.open("rb") as stream:
        result["candidate_sha256"] = hashlib.file_digest(stream, "sha256").hexdigest()
    result["counterfactual_budget"] = audit_budget(args.baseline61)
    args.output.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result["population"]))
    print(json.dumps(result["counterfactual_budget"]))
