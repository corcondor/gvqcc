"""Deterministic model checks and confidence-aware scoring diagnostics."""
import json, math
from pathlib import Path
import numpy as np
from full_check import v

def gmul(a,b):
    z=0
    for k in range(12):
        if (b>>k)&1:z^=a<<k
    for k in range(z.bit_length()-1,11,-1):
        if (z>>k)&1:z^=0x1053<<(k-12)
    return z

def model():
    spec=v.ProblemSpecDQI.benchmark_instance()
    p=v.optimal_dqi_weights(spec.m,spec.max_errors,spec.degree,spec.r)**2
    assert len(p)==36 and abs(sum(p)-1)<1e-12
    roots=[x for x in range(4096) if (gmul(x,x)^gmul(1301,x)^2602)==0]
    assert not roots
    hcount=0
    for y in range(1,64):
        hist=[0]*16
        for r in range(512):
            h=0
            for i in range(4):
                c=(y&sum(((r>>(i+5-j))&1)<<j for j in range(6))).bit_count()&1
                h|=c<<i
            hist[h]+=1
        assert hist==[32]*16
        hcount+=len(hist)
    N=spec.num_shots;base=316088.3212890625
    eps=[v.clopper_pearson_upper_bound(k,N) for k in (0,1)]
    rep=[v.repetition_overhead(x) for x in eps]
    error_gate_cost=base*(rep[1]/rep[0]-1)
    def panel_score_effect(a):
        mass=float(sum(p[a:18]))
        x=math.exp(N*math.log1p(-mass))
        ratio=0.
        for k in range(12):
            ratio+=x*(v.repetition_overhead(v.clopper_pearson_upper_bound(k,N))/rep[0]-1)
            x*=((N-k)/(k+1))*(mass/(1-mass))
        return dict(prob_at_least_one=-math.expm1(N*math.log1p(-mass)),
                    paid_equiv_in_model=base*ratio)
    # Normalize the measured weight-17 annihilator against PR #227.
    a,b=418,836
    assert gmul(a,a)==120 and gmul(b,b)==480 and gmul(3431,120)==836
    bases=[x for x in range(4096) if (gmul(x,x)^gmul(a,x)^b)==0]
    assert not bases
    return dict(w17_frozen_polynomial=dict(square_root_linear=a,square_root_constant=b,
                                             normalized_kappa=3431,base_quadratic_roots=len(bases)),
                low_weight_model={str(j):panel_score_effect(j) for j in (1,16,17)},
                fraction_weights_1_to_17_at_weight_17=float(p[17]/sum(p[1:18])),
                p0=float(p[0]),p26_35=float(sum(p[26:])),p29_35=float(sum(p[29:])),
                p_zero_panel=-math.expm1(N*math.log1p(-p[0])),p_le17=float(sum(p[:18])),
                eps_bound=eps,repetition=rep,paid_equiv_one_error=error_gate_cost,
                break_even_panel_fraction=9.3671875/error_gate_cost,
                gf4096_chart_root_count=len(roots),toeplitz_histogram_output_bins_checked=hcount)

def combine(a,b):
    pa={r["w"]:r for r in a["rows"]};pb={r["w"]:r for r in b["rows"]}
    assert pa.keys()==pb.keys() and a["seed"]==b["seed"]
    n=lambda x:x["n"]
    contrib=lambda predicate:sum(r["p"]*predicate(w,r)/n(r) for w,r in pb.items())
    mass=sum(r["p"] for r in pb.values())
    # Contributions, not renormalized over omitted weights. Unknown weights
    # are not silently assigned zero error or compared at equal frequencies.
    C=contrib(lambda w,r:r["correct_active"] if w else 0)
    W=contrib(lambda w,r:r["phase_wrong_active"] if w else 0)
    p_new=C*2**-24;p_fix=W*2**-24
    d=contrib(lambda w,r:r["paid"]-pa[w]["paid"])
    gp=contrib(lambda w,r:r["paid_guard"])
    return dict(covered_weight_mass=mass,omitted_weight_mass=1-mass,
                paid_difference_mean_over_tested_weights=d/mass,
                guard_paid_mean_over_tested_weights=gp/mass,
                pre_guard_paid_difference_mean_over_tested_weights=(d-gp)/mass,
                stratified_weighted_paid_difference_contribution=contrib(lambda w,r:r["paid"]-pa[w]["paid"]),
                stratified_weighted_guard_paid_contribution=contrib(lambda w,r:r["paid_guard"]),
                stratified_weighted_error_delta_contribution=contrib(lambda w,r:r["union"]-pa[w]["union"]),
                observed_new_guard_phase_flips_nonzero=sum(r["toggled"] for w,r in pb.items() if w),
                estimated_new_error_p_per_shot_in_tested_weights=p_new,
                estimated_repairs_p_per_shot_nonzero_in_tested_weights=p_fix,
                approx_p_any_new_error_panel_in_tested_weights=-math.expm1(v.DEFAULT_NUM_SHOTS*math.log1p(-p_new)),
                upper_bound_omitted_weights_guard_collision_mass=(1-mass)*2**-24,
                assumptions="Fresh independent downstream HMR taps; conditional risk on correct legal nonzero output; point estimates from finite strata, not an official result.")
if __name__=="__main__":
    import sys
    m=model()
    if len(sys.argv)>1:
        a,b=[json.loads(Path(p).read_text()) for p in sys.argv[1:]]
        m["conditional_replay"]=combine(a,b)
    print(json.dumps(m,indent=2))
