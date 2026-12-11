"""Contract the same square-root phase from the locator and 35 even moments."""
import argparse
import hashlib
import json
from pathlib import Path
import random

import kickmix as km
import numpy as np

from native_phase import (BITS,CLASSICAL_BITS,COINS,LAMBDA_BITS,LEFT,N_START,PAD,
                           POINT_WEIGHT,RIGHT,WIDTH,CircuitBuilder,bits,eval_rows,
                           multiplication_rows,sha,simulate)
from residues import DEGREE_LIMIT,TRACE,case,gf,square_root_numerator


class EvenMoments(CircuitBuilder):
    def evaluation(self,point,reverse=False):
        order = reversed(range(DEGREE_LIMIT)) if reverse else range(DEGREE_LIMIT)
        for degree in order:
            weight = gf.pw(point,degree)
            reciprocal = (DEGREE_LIMIT-degree)*BITS
            moment = N_START+degree*BITS
            for bit,values in enumerate(multiplication_rows(weight)):
                for target in gf.bits(values):
                    self.g(33,reciprocal+bit,LEFT+target)
            for bit,values in enumerate(eval_rows(weight)):
                for target in gf.bits(values):
                    self.g(33,moment+bit,RIGHT+target)

    def build(self):
        points,interpolation = gf.nodes(2*DEGREE_LIMIT-1)
        for i,point in enumerate(points):
            self.weights_at(i,interpolation,reverse=True)
            self.evaluation(point)
            self.contracted()
            self.evaluation(point,reverse=True)
            for address in range(POINT_WEIGHT,COINS):
                self.g(64,me=address)
        # The 70-product version consumes the same initial measurement stream.
        for _ in range(BITS):
            self.g(18,PAD)


def as_words(operations, second):
    data = np.zeros((WIDTH,len(operations)),dtype=bool)
    data[:LEFT] = bits([d+other for (d,_,_),other in zip(operations,second,strict=True)])
    return data


def run(folder):
    tape = folder/"even_moments_direct_phase.kmb"
    builder = EvenMoments()
    builder.build()
    report = builder.write_kmb(tape,second="EvenMoments")
    report["public_projection_points"] = 2*DEGREE_LIMIT-1
    candidate = km.Circuit.from_file(str(tape),format="kmb")
    old_path = folder/"interpolated_direct_phase.kmb"
    old_receipt = json.loads((folder/"native.json").read_text(encoding="utf-8"))
    if sha(old_path)!=old_receipt["circuits"]["interpolated_direct_phase"]["sha256"]:
        raise ValueError("the reference projection KMB differs from its verified digest")
    baseline = km.Circuit.from_file(str(old_path),format="kmb")
    probe = km.Circuit.from_file(str(folder/"measurement_probe.kmb"),format="kmb")
    rng = random.Random(202612111025)
    rows = []
    for i in range(256):
        d,n,_,moments = case(rng,i%(DEGREE_LIMIT+1))
        padding = DEGREE_LIMIT+1-len(d)
        initial_d = [0]*padding+d
        initial_n = [0]*padding+n+[0]*(DEGREE_LIMIT-padding-len(n))
        rows.append((initial_d,initial_n,moments[::2]))
    q_d_n = as_words(rows,[n for _,n,_ in rows])
    q_d_s = as_words(rows,[s for _,_,s in rows])
    w = [square_root_numerator(d,n) for d,n,_ in rows]
    mask_rng = np.random.default_rng(202612111025)
    checks = []
    for seed in (31,127):
        masks = mask_rng.integers(0,4096,(len(rows),DEGREE_LIMIT),dtype=np.uint16)
        c = np.zeros((CLASSICAL_BITS,len(rows)),dtype=bool)
        c[:LAMBDA_BITS] = bits(masks)
        phase_truth = np.asarray([sum(TRACE[gf.m(x,int(y))] for x,y in zip(n,mask))%2
                                  for n,mask in zip(w,masks,strict=True)],dtype=bool)
        expected = simulate(baseline,probe,seed,q_d_n,c,phase_truth)
        observed = simulate(candidate,probe,seed,q_d_s,c,phase_truth)
        if any(expected[0].values()) or any(observed[0].values()) or observed[1].num_toffoli_like:
            raise ValueError("the even moment projection differs from the phase oracle")
        if any(not np.array_equal(a,b) for a,b in zip(expected[2:],observed[2:],strict=True)):
            raise ValueError("the even moment projection affects the measurements at the next gate")
        digests = {name:hashlib.sha256(np.packbits(q).tobytes()+np.packbits(c).tobytes()).hexdigest()
                   for name,q in (("d_n",q_d_n),("d_s_even",q_d_s))}
        checks.append(dict(seed=seed,inputs_sha256=digests,errors=observed[0],paid_per_shot=0))
    report.update(shots=2*len(rows),native="KickMix",cases=checks,raw_phase_mismatches=0,
                  post_cut_measurement_mismatches=0)
    (folder/"even-moments.json").write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(report),flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path)
    run(parser.parse_args().folder)
