"""Export the 32-omission truth table for the two-layer product test."""
import argparse
import json
import struct
from itertools import combinations
from pathlib import Path

from cache_to_exit import OUT, analyze, load, trace_skeleton
from quotient_solver import LinearBasis, reduce_against
from resynthesize import atom_pool

HERE = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--family", choices=("basis", "atoms", "pairs"), default="basis")
    parser.add_argument("--quadratic-relaxation", action="store_true")
    opts = parser.parse_args()
    bundle = load()
    frame = bundle["frame"]
    omitted = json.loads((OUT / "cohort-receipt.json").read_text())[0]["removed"]
    _, baseline_exit, _ = trace_skeleton(bundle, ())
    products = [term["f"] & term["g"] for term in frame["terminals"]]
    chart = analyze(bundle, baseline_exit, products, omitted, True)
    live = chart["free_values"]
    retained = [a & b for a, b in chart["factors"]]
    goals = chart["goals"]
    table = LinearBasis()
    for value in live + retained:
        table.add(value)
    if opts.quadratic_relaxation:
        for a, b in combinations(live, 2):
            table.add(a & b)
    base_rank = table.rank()
    for index, goal in enumerate(goals):
        assert table.add(goal, 1 << index) is None
    assert len(goals) == 24
    atoms = atom_pool(frame, chart) if opts.family == "atoms" else list(zip(live, chart["free_masks"]))
    atom_rank = LinearBasis()
    for value, _ in atoms:
        atom_rank.add(value)
    assert atom_rank.rank() >= len(live) - 1
    handles = {}
    # Old omitted cache functions are included as a comparison, even when
    # their one-gate realisability has not been established.
    stale_phases = [phase for phase in chart["phase"].values() if phase]
    if opts.family == "pairs":
        for (i, left), (j, right) in combinations(enumerate(stale_phases), 2):
            handles[left ^ right] = [i, j]
    else:
        for (a, mask_a), (b, mask_b) in combinations(atoms, 2):
            value = a & b
            if value and value not in handles:
                handles[value] = [mask_a, mask_b]
    old_ids = []
    frequencies = {value: number for number, value in enumerate(handles)}
    for value in stale_phases:
        if value not in frequencies:
            frequencies[value] = len(handles)
            handles[value] = []
        old_ids.append(frequencies[value])

    words = (2 * frame["n"] + 63) // 64
    bits_bytes = 8 * words
    rows = table.echelon()
    name = f"{opts.family}-quadratic" if opts.quadratic_relaxation else opts.family
    with (HERE / f"chart-{name}.bin").open("wb") as stream:
        stream.write(struct.pack("<IIII", words, len(rows), len(live), len(handles)))
        for pivot, value, label in rows:
            stream.write(struct.pack("<II", pivot.bit_length() - 1, label))
            stream.write(value.to_bytes(bits_bytes, "little"))
        for value in live:
            stream.write(value.to_bytes(bits_bytes, "little"))
        for value in handles:
            stream.write(value.to_bytes(bits_bytes, "little"))
    receipt = dict(omitted=omitted, live_rank=len(live), available_rank=base_rank,
                   goal_rank=len(goals), atom_count=len(atoms), candidate_handles=len(handles),
                   handle_masks=list(handles.values()), comparison_old_handle_ids=old_ids,
                   quadratic_relaxation=opts.quadratic_relaxation)
    (HERE / f"chart-{name}.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print({key: value for key, value in receipt.items() if key != "handle_masks"}, flush=True)


if __name__ == "__main__":
    main()
