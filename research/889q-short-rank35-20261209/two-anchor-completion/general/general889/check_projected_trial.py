"""Check the complete trial's decoded fractions and phase marker on live data."""
import argparse
import json
from pathlib import Path

import kickmix as km
import numpy as np

from replay_projected_cf import BASE_SHA, mul, heads, official, ordinary, seed_pairs
from transport_mask import EXP, TRACE, field


def layout():
    n, d = [72], [70]
    for j in range(33, -1, -1):
        n, d = d + [2 + 2*j], n + [3 + 2*j]
    return n, d


def words(bits):
    return (bits[:876].reshape(73, 12, 256).transpose(2, 0, 1) << np.arange(12, dtype="<u2")).sum(
        axis=2, dtype="<u2",
    )


def check_decode(directory, blocks):
    fw, bw = (km.Circuit.from_file(directory/name, format="kmb") for name in ("decode.kmb","undo-decode.kmb"))
    wires = km.array([km.q(i) for i in range(889)])
    ns, ds = layout()
    results = []
    for pos, sample, seed in seed_pairs(BASE_SHA, "", blocks):
        raw, _, _ = ordinary(sample)
        sim = km.Simulator(batch_size=256, seed=seed, counting_operations=True)
        sim.use_same_registers_as(fw)
        sim.write_across_shots(wires[:840], official.to_bits(raw, 12))
        sim.do(fw)
        state = sim.read_across_shots(wires)
        values = words(state)
        n = values[:, ns][:, ::-1]
        d = np.column_stack((np.where(values[:, 71], values[:, 71], 1), values[:, ds][:, ::-1]))
        projected, _ = heads(raw, 0)
        series = projected[:, 2:]
        checked = np.zeros_like(series)
        for j in range(d.shape[1]):
            checked[:, j:] ^= mul(d[:, j, None], series[:, :series.shape[1]-j])
        checked[:, :35] ^= n
        wrong = checked.any(axis=1)
        _, singular = heads(raw, 34)
        sim.do(bw)
        restored = sim.read_across_shots(wires)
        results.append(dict(start=pos, seed=str(seed), n=256,
                            wrong_rational_expansion=int(wrong.sum()),
                            singular_nonzero_tail=int(singular.sum()),
                            wrong_without_singular_pivot=int((wrong & ~singular).sum()),
                            restored=int(np.any(restored[:840]!=official.to_bits(raw,12),axis=0).sum()),
                            ancilla=int(np.any(restored[840:],axis=0).sum()),
                            roundtrip_paid=int(sim.operation_statistics().num_toffoli_like)))
    return results


def poly_product(a, b):
    result = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            result[i+j] ^= field(x,y)
    return result


def fraction_for_roots(positions, amplitudes, ghost=None):
    factors = [[EXP[point],1] for point in positions]
    den, num = [1], [0]*len(positions)
    for i, term in enumerate(factors):
        den = poly_product(den, term)
        component = [1]
        for j, other in enumerate(factors):
            if i != j:
                component = poly_product(component, other)
        for j, coefficient in enumerate(component):
            num[j] ^= field(field(amplitudes[i],EXP[positions[i]]),coefficient)
    if ghost is not None:
        den = poly_product(den,[EXP[ghost],1])
        num = poly_product(num,[EXP[ghost],1])
    pad = 36-len(den)
    return [0]*pad+num, [0]*pad+den


def check_marker(directory, blocks=1):
    p = directory/"mark-0000.kmb"
    marker = km.Circuit.from_file(p,format="kmb")
    order = sorted(range(4095),key=lambda index: TRACE[field(EXP[371],EXP[index])])
    selected = set(order[:128])
    rng = np.random.default_rng(2026122008)
    ns, ds = layout()
    mask = rng.integers(0,4096,size=(256,4095),dtype="<u2")
    wires = km.array([km.q(i) for i in range(889)])
    public = km.array([km.b(i) for i in range(49140)])
    counts = []
    for batch in range(blocks):
        inputs = np.zeros((256,73), dtype="<u2")
        inputs[:,:2] = rng.integers(0,4096,size=(256,2),dtype="<u2")
        truth = np.zeros(256,dtype=bool)
        for lane in range(256):
            weight = lane % 36
            pts = list(map(int,rng.choice(order[128:],weight,replace=False)))
            if pts:
                pts[0] = order[(13*lane+batch)%128]
            amplitudes = list(map(int,rng.integers(1,4096,size=weight)))
            ghost = pts[0] if 0<weight<35 and lane%2 else None
            n,d = fraction_for_roots(pts,amplitudes,ghost)
            inputs[lane, ns] = n
            inputs[lane, ds] = d[:-1]
            inputs[lane, 71] = d[-1]
            truth[lane] = sum((int(mask[lane,index])&amplitude).bit_count()
                              for index,amplitude in zip(pts,amplitudes,strict=True)
                              if index in selected)%2
        sim = km.Simulator(batch_size=256,seed=2026122009+batch,counting_operations=True)
        sim.use_same_registers_as(marker)
        sim.write_across_shots(wires[:876],official.to_bits(inputs,12))
        sim.write_across_shots(public,official.to_bits(mask,12))
        sim.do(marker)
        state = sim.read_across_shots(wires)
        counts.append(dict(batch=batch,shots=256,
                           wrong_phase=int(np.count_nonzero(sim.read_phase_flipped_across_shots()!=truth)),
                           restoration=int(np.any(state[:876]!=official.to_bits(inputs,12),axis=0).sum()),
                           ancilla=int(np.any(state[876:],axis=0).sum())))
    return counts


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory",type=Path)
    parser.add_argument("--marker-only",action="store_true")
    parser.add_argument("--batches",type=int,default=1)
    args=parser.parse_args()
    result={"marker":check_marker(args.directory,args.batches)}
    if not args.marker_only:
        result["decode"]=check_decode(args.directory,args.batches)
    print(json.dumps(result,indent=2))
