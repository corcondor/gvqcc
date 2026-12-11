"""Identify the input polynomials carried by the live 450f1500 normalizer."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json

import numpy as np

from integrate_polynomial_karatsuba import (ARCHIVE, BASE, BODY_START, ENGINE, PROJECT, ROOT,
                                           SEAMS, STEM, WIRING, map_boundaries, measure_module)
from locator_sweep_weights import probe
from phase_projection import read_shared_parent
from polynomial_karatsuba import bits
from residues import derivative, divide, eval_at, gf, inverse_mod, product, scaled
from locator_scale_geometry import polynomial_gcd


WORK = ROOT / "work/wronskian_phase/locator-weight-full"
CUTS = (16900000, 17090650, 17131000, 17136791, 17240000, 17460000, 17690000,
        17722500, 17749000, 17754780, 19107119)
MASK = (1 << 900) - 1


def field_frame(value, root):
    return eval_at([(value >> i) & 1 for i in range(12)], root)


def fixed_gauges(chart):
    c = 2089
    candidate = [33, 34, 35, 36, 37, 38, 39, 40]
    factors = {tuple(f) for f in chart["factors"]}
    selected = [1]
    for point in candidate:
        q = [gf.m(gf.m(c, c), field_frame(point, 437)), c, 1]
        if tuple(q) in factors:
            selected = product(selected, q)
    return {"gauge": chart["scale"], "terminal_crt": product(selected, selected)}


def extract(rows, state):
    return [sum((((int(row, 16) & state).bit_count() & 1) << i)
                for i, row in enumerate(word)) for word in rows]


def as_int(word):
    return sum(int(v) << (12*i) for i,v in enumerate(word))


def preimage(denominator, amplitude):
    degree = len(denominator)-1
    inputs = (amplitude + [0]*degree)[:degree][::-1]
    reverse = denominator[::-1]
    result = []
    for i,v in enumerate(inputs):
        for j,x in enumerate(result):
            v ^= gf.m(x,reverse[i-j])
        result.append(v)
    return result


def snapshot(runtime, circuit, measure, rows, seed):
    import kickmix as km

    sw,mw,_ = rows
    sy, mask, _ = measure.ordinary(seed)
    sim = runtime.Simulator(batch_size=256, debug_print=False, counting_operations=True, seed=1230401)
    sim.use_same_registers_as(circuit)
    sim.write_across_shots(km.array(sw),measure.bits_low_memory(sy,12))
    sim.write_across_shots(km.array(mw),measure.bits_low_memory(mask,12))
    sim.do(circuit)
    captured = np.unpackbits(sim.q[900:].reshape(len(CUTS),900,32),axis=2,bitorder="little")
    return np.packbits(captured.transpose(0,2,1),axis=2,bitorder="little")


def collect(out,workers,batches):
    measure = measure_module(PROJECT)
    from replay659 import FoldedRuntime

    tape,alias,base = read_shared_parent(ROOT/"outputs"/(STEM+".kmb.zst"),WIRING,
                                        expected_sha=BASE,expected_bytes=None)
    base_coordinates = [SEAMS+BODY_START+cut for cut in CUTS]
    mapping = map_boundaries(ARCHIVE/(STEM+"_delta.zip"),base_coordinates)
    spans = [(mapping[p]-SEAMS,tuple(range(900))) for p in base_coordinates]
    circuit = probe(tape,alias,base,spans)
    runtime = FoldedRuntime(ENGINE,circuit,scored_only=True,fuse_gray=True,extra_seams=True)
    registers = measure.official.validate_registers(base,measure.SPEC)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        run = lambda seed: snapshot(runtime,circuit,measure,registers,seed)
        frames = list(pool.map(run,range(202612112200,202612112200+batches)))
    np.save(out,np.concatenate(frames,axis=1))


def linear_test(src, targets, split):
    basis = {}
    rank = 0
    errors = {k:[0,0] for k in targets}
    maximum = {k:0 for k in targets}
    row_combinations = {}
    names = tuple(targets)
    for i,s in enumerate(src):
        row = s | (1 << 900)
        result = [targets[k][i] for k in names]
        combination = 1 << i
        while row:
            p = row.bit_length()-1
            entry = basis.get(p)
            if entry is None:
                if i < split:
                    basis[p]=(row,result,combination)
                    rank += 1
                break
            prior,v,c = entry
            row ^= prior
            result = [a^b for a,b in zip(result,v,strict=True)]
            combination ^= c
        if row:
            continue
        for k,v in zip(names,result,strict=True):
            if v:
                errors[k][int(i>=split)] += 1
                maximum[k] = max(maximum[k],v.bit_count())
                row_combinations.setdefault(k,list(bits(combination)))
    return dict(rank=rank,mismatches=errors,largest_bit_difference=maximum,
                first_witness={k:v for k,v in row_combinations.items()})


def analyze(samples, out):
    chart = json.loads((WORK/"paired-physical-chart.json").read_text(encoding="utf-8"))
    geom = json.loads((WORK/"scale.json").read_text(encoding="utf-8"))
    banks = [[int.from_bytes(word.tobytes(),"little") & MASK for word in cut]
             for cut in np.load(samples)]
    d_scale = gf.pw(chart["locator"]["normalized_fixed_coefficient"],-1)
    gauges = fixed_gauges(geom)
    samples = {k:[] for k in ("D","K","derivative_K","K_preimage",
                              *(k+s for k in gauges for s in ("_removed","_preimage","_numerator")))}
    kept = []
    for i,raw in enumerate(banks[-1]):
        # The Chien entry is conditional, so a disabled lane has no copy.
        if not raw:
            continue
        state = raw | (1<<900)
        d = scaled(extract(chart["locator"]["coefficients"],state),d_scale)
        k = extract(chart["coefficients"],state)
        if len(d)!=36 or d[-1]!=1:
            raise ValueError("Unexpected locator degree")
        values = {"D":d,"K":k,"derivative_K":divide(product(derivative(d),k),d)[1],
                  "K_preimage":preimage(d,k)}
        for name,g in gauges.items():
            # The X factor of the calibrated scale can meet a padded root.
            # Use the cofactor residue wherever the division is unique there.
            common = polynomial_gcd(g,d)
            reduced = divide(d,common)[0]
            adjusted, remainder = divide(k,common)
            if remainder or len(reduced) < 2:
                break
            inverse,_ = inverse_mod(divide(g,common)[0],reduced)
            removed = divide(product(adjusted,inverse),reduced)[1]
            values[name+"_removed"] = removed
            values[name+"_preimage"] = preimage(d,removed)
            values[name+"_numerator"] = divide(product(derivative(d),removed),d)[1]
        else:
            kept.append(i)
            for name in samples:
                samples[name].append(as_int(values[name]))
    split = min(1050, (len(kept)*7)//8)
    receipt = {cut:linear_test([b[i] for i in kept],samples,split)
               for cut,b in zip(CUTS,banks,strict=True)}
    result = dict(sha256=BASE,shots=len(banks[0]),retained=len(kept),training=split,
                  gauges={k:len(v)-1 for k,v in gauges.items()},cuts=receipt)
    out.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    for cut,v in receipt.items():
        print(cut,v["rank"],v["mismatches"],flush=True)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=3)
    parser.add_argument("--batches",type=int,default=7)
    parser.add_argument("--reuse",action="store_true")
    args = parser.parse_args()
    data = WORK/"normalization-probe-states.npy"
    if not args.reuse:
        collect(data,args.workers,args.batches)
    analyze(data,WORK/"normalization-probe.json")
