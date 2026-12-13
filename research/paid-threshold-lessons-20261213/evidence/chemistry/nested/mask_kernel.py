"""Project the full target into the kernel imposed by a proposed AND control."""
from collections import Counter
from itertools import combinations
import json
from pathlib import Path
import struct

from cache_to_exit import OUT, analyze, load, trace_skeleton
from quotient_solver import LinearBasis
from resynthesize import atom_pool

HERE = Path(__file__).resolve().parent


def kernel_rank(base, goals, outside):
    restrictions = LinearBasis()
    for value in base:
        restrictions.add(value & outside)
    qualifying = LinearBasis()
    for i, value in enumerate(goals):
        kernel = restrictions.add(value & outside, 1 << i)
        if kernel is not None:
            qualifying.add(kernel)
    return qualifying.rank()


def main():
    bundle = load()
    frame = bundle["frame"]
    omitted = json.loads((OUT / "cohort-receipt.json").read_text())[0]["removed"]
    _, baseline_exit, _ = trace_skeleton(bundle, ())
    products = [term["f"] & term["g"] for term in frame["terminals"]]
    chart = analyze(bundle, baseline_exit, products, omitted, True)
    live = chart["free_values"]
    retained = [a & b for a, b in chart["factors"]]
    goals = chart["goals"]
    one = frame["all_rows"]
    atoms = atom_pool(frame, chart)
    accepted = []
    rank_history = Counter()
    for value, mask in atoms:
        for truth, form in ((value,mask),(value^one,mask^(1<<frame["width"]))):
            possible = kernel_rank(live+retained,goals,one^truth)
            rank_history[possible] += 1
            if possible:
                accepted.append((truth, form, possible))
    print(dict(atom_polarities=2*len(atoms), qualifying=len(accepted), ranks=dict(rank_history)),
          flush=True)
    # For each surviving first control, allow the other handle factor to use
    # an XOR of two chart basis functions. The readout multiplier is any
    # affine form, solved later by cover.py.
    handles = {}
    for first,mask_a,_ in accepted:
        for (b, mask_b), (c, mask_c) in combinations(zip(live, chart["free_masks"]),2):
            h = first & (b ^ c)
            if h and h not in handles:
                handles[h] = [mask_a,mask_b^mask_c]
    table = LinearBasis()
    for value in live + retained:
        table.add(value)
    base_rank = table.rank()
    for index, value in enumerate(goals):
        assert table.add(value, 1 << index) is None
    word_count = (2*frame["n"]+63)//64
    bytes_per = 8*word_count
    with (HERE/"chart-masked.bin").open("wb") as stream:
        stream.write(struct.pack("<IIII",word_count,table.rank(),len(live),len(handles)))
        for pivot,value,label in table.echelon():
            stream.write(struct.pack("<II",pivot.bit_length()-1,label))
            stream.write(value.to_bytes(bytes_per,"little"))
        for value in live + list(handles):
            stream.write(value.to_bytes(bytes_per,"little"))
    report = dict(live_rank=len(live),available_rank=base_rank,goal_rank=len(goals),
                  atom_polarity_count=2*len(atoms), qualifying_controls=len(accepted),
                  support_kernel_ranks=dict(rank_history), candidate_handles=len(handles),
                  accepted_control_masks=[(mask,d) for _,mask,d in accepted],
                  handle_masks=list(handles.values()), comparison_old_handle_ids=[])
    (HERE/"chart-masked.json").write_text(json.dumps(report,indent=2)+"\n")
    print(dict(candidate_handles=len(handles)),flush=True)


if __name__=="__main__":
    main()
