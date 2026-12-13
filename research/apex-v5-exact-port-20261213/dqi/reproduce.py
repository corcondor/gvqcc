#!/usr/bin/env python3
"""Reproduce the accepted DQI parent's width and measurement-motion screen."""

import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import kickmix as km
import numpy as np

from dqi import verify_submission_dqi as official

PARENT_SHA256 = "1a854030307cec0b0df744ad4be285ca61dac6a7fb8ad0bdea4a8466d4f760c5"
LANES = 64
HMR_SEED = 1
SPANS = [(112624183, 112625394), (112985767, 113745734), (157880731, 158640878)]


def make_fixture(path):
    root = official._initial_seed(PARENT_SHA256, "")
    seeds = np.random.SeedSequence(root, pool_size=8).generate_state(3200, dtype=np.uint64)
    first_sample_seed = int.from_bytes(seeds[:4], "little")
    spec = official.ProblemSpecDQI.benchmark_instance()
    table = official.FieldTables(km.GF2Field(spec.degree))
    syndromes, masks, _ = official.sample_shots(spec, table, np.random.default_rng(first_sample_seed), 256)
    initial = np.zeros(900 + 693816, dtype="<u8")
    initial[:840] = np.packbits(
        official.to_bits(syndromes[:LANES], 12), axis=1, bitorder="little"
    ).ravel().view("<u8")
    initial[900:900 + 49140] = np.packbits(
        official.to_bits(masks[:LANES], 12), axis=1, bitorder="little"
    ).ravel().view("<u8")
    initial.tofile(path)


def run_walker(binary, parent, prefix, inputs=None):
    args = [str(binary), str(parent), str(HMR_SEED), str(prefix)]
    if inputs is not None:
        args.append(str(inputs))
    lines = subprocess.check_output(args, text=True).splitlines()
    geometry = tuple(map(int, lines[0].split()))
    probes = [tuple(map(int, row.split())) for row in lines[1:]]
    return geometry, probes


def summarize_hmr(path):
    with path.open() as source:
        moves = [{key: int(value) for key, value in row.items()} for row in csv.DictReader(source)]
    pressure_spans = []
    for start, end in SPANS:
        overlap = [move for move in moves if move["start"] < end and move["end"] > start]
        earliest = min(overlap, key=lambda row: row["start"], default=None)
        pressure_spans.append({
            "start": start,
            "end_exclusive": end,
            "overlapping_moves": len(overlap),
            "moves_reaching_start": sum(move["start"] <= start for move in overlap),
            "earliest_start": earliest["start"] if earliest else None,
        })
    return len(moves), pressure_spans


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("parent", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    with args.parent.open("rb") as source:
        if hashlib.file_digest(source, "sha256").hexdigest() != PARENT_SHA256:
            raise ValueError("The accepted parent KMB does not match the pinned SHA-256.")

    with TemporaryDirectory(prefix="dqi-width-") as temp:
        work = Path(temp)
        binary = work / "width_walk"
        source = Path(__file__).with_name("width_walk.cpp")
        subprocess.run(["c++", "-O3", "-std=c++20", str(source), "-o", str(binary)], check=True)
        fixture = work / "official_inputs.bin"
        make_fixture(fixture)
        (q, ops, unconstrained, unconstrained_in_scope), probes = run_walker(binary, args.parent, work / "arbitrary")
        (q2, ops2, official_support, official_in_scope), probes2 = run_walker(binary, args.parent, work / "official", fixture)
        if (q, ops, probes) != (q2, ops2, probes2):
            raise RuntimeError("Parent geometry changed between passes.")
        total_moves, span_moves = summarize_hmr(work / "official.hmr")
    payload = {
        "parent_sha256": PARENT_SHA256,
        "qubits": q,
        "operations": ops,
        "parallel_basis_inputs": LANES,
        "hmr_outcome_seed": HMR_SEED,
        "official_input_source": "default salt, batch 0, leading 64 of 256 sampled inputs",
        "whole_width_support_positions": {
            "arbitrary_inputs": unconstrained,
            "arbitrary_inputs_inside_active_scope": unconstrained_in_scope,
            "official_distribution_inputs": official_support,
            "official_distribution_inputs_inside_active_scope": official_in_scope,
        },
        "hmr_moves_across_more_than_eight_operations_within_one_lexical_segment": total_moves,
        "selected_pressure_spans": span_moves,
        "zero_test_window_spectator_screen": [
            {"operation": op, "next_non_diagonal_use_is_hmr_or_reset": next_reset,
             "no_later_non_diagonal_reference": unseen}
            for op, next_reset, unseen in probes
        ],
    }
    result = json.dumps(payload, indent=2) + "\n"
    if args.output:
        args.output.write_text(result)
    else:
        print(result, end="")


if __name__ == "__main__":
    main()
