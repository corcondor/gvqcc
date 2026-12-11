"""Audit the raw-mask formula and Native projection on archived ordinary D,N states."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
from zipfile import ZipFile

import kickmix as km
import numpy as np

from native_phase import (CLASSICAL_BITS,D_WORDS,LAMBDA_BITS,LEFT,N_WORDS,WIDTH,
                           bits,sha,simulate)
from residues import (TRACE,dual_weights,eval_at,gf,square_root_mask,
                      square_root_numerator,trim)
from upstream.seam_audit import gauge


CAPTURE = "f0d0d8b01f64ffca63648d1e32e90b6df3aecd996ab30305c138cd9579e506c9"
ENTRY = "research/gf/zero-seam-state.json"


def sampled_mask_phase(coefficients, gauge_poly, sample):
    """Direct evaluation on the actual error vector, used only as the oracle."""
    phase = 0
    for position,amplitude in zip(sample["positions"],sample["amplitudes"],strict=True):
        x = gf.E[(position+sample["shift"])%4095]
        factor = gf.m(x,gf.m(eval_at(coefficients,x),eval_at(gauge_poly,x)))
        phase ^= TRACE[gf.m(amplitude,factor)]
    return phase


def run(archive, folder):
    with ZipFile(archive) as source:
        capture = source.read(ENTRY)
    if hashlib.sha256(capture).hexdigest()!=CAPTURE:
        raise ValueError("the D,N capture differs from the pinned archive")
    rows = [row for row in json.loads(capture) if row["category"]=="ordinary"]
    if not rows or any(not trim(row["D"]) for row in rows):
        raise ValueError("the ordinary batch is missing or lost its locator")
    batch = 1 << (len(rows)-1).bit_length()
    u = list(map(int,gauge()))
    decoded = [(trim(row["D"]),trim(row["N"])) for row in rows]
    if any(len(d)>D_WORDS or len(n)>=len(d) or len(n)>N_WORDS for d,n in decoded):
        raise ValueError("archived states are not proper rational fractions")
    data = [[*d,*([0]*(D_WORDS-len(d))),*n,*([0]*(N_WORDS-len(n)))] for d,n in decoded]
    q = np.zeros((WIDTH,batch),dtype=bool)
    q[:LEFT,:len(rows)] = bits(data)
    native = json.loads((folder/"native.json").read_text(encoding="utf-8"))
    tapes = {}
    for name,build in native["circuits"].items():
        path = folder/f"{name}.kmb"
        if sha(path)!=build["sha256"]:
            raise ValueError("a native phase KMB differs from its prior measured digest")
        tapes[name] = km.Circuit.from_file(str(path),format="kmb")
    probe = km.Circuit.from_file(str(folder/"measurement_probe.kmb"),format="kmb")
    rng = np.random.default_rng(202612111010)
    masks_hash = hashlib.sha256()
    totals = {name:Counter() for name in tapes}
    for seed in (31,127):
        duals = []
        truth = np.zeros(batch,dtype=bool)
        for i,((d,n),sample) in enumerate(zip(decoded,rows,strict=True)):
            coefficients = rng.integers(0,4096,size=4095,dtype=np.uint16)
            masks_hash.update(coefficients.tobytes())
            mask = coefficients.tolist()
            expected = sampled_mask_phase(mask,u,sample)
            lambda_words = dual_weights(d,square_root_mask(mask))
            w = square_root_numerator(d,n)
            if expected!=sum(TRACE[gf.m(a,b)] for a,b in zip(lambda_words,w))%2:
                raise ValueError("raw-mask projection differs from the physical seam's weighted phase")
            truth[i] = bool(expected)
            duals.append(lambda_words+[0]*(N_WORDS-len(lambda_words)))
        c = np.zeros((CLASSICAL_BITS,batch),dtype=bool)
        c[:LAMBDA_BITS,:len(rows)] = bits(duals)
        matched = []
        for name,tape in tapes.items():
            errors,counts,phase,coin = simulate(tape,probe,seed,q,c,truth)
            if any(errors.values()) or counts.num_toffoli_like!=batch*native["circuits"][name]["static_paid"]:
                raise ValueError(f"the Native seam projection disagrees: {name} {errors}")
            totals[name].update(errors)
            matched.append((phase[:len(rows)],coin[:len(rows)]))
        if not all(np.array_equal(a,b) for a,b in zip(*matched,strict=True)):
            raise ValueError("projection or post-cut measurement differs on the archived seam")
    result = dict(archive_sha256=CAPTURE,archived_states=len(rows),
                  independent_raw_masks_per_state=2,native_phase_checks=2*len(rows),
                  degree_of_mask=4094,raw_mask_coefficients_sha256=masks_hash.hexdigest(),
                  dual_computed_on="CPU with archived locator, independent of error positions",
                  engine="Native KickMix",errors=totals)
    (folder/"archived-ordinary.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(result),flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("capture",type=Path)
    parser.add_argument("folder",type=Path)
    args = parser.parse_args()
    run(args.capture,args.folder)
