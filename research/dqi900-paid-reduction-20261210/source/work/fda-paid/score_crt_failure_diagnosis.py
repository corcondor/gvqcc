"""Check which CRT closing conditions the recorded restoration failures reach."""
import argparse
import json
from pathlib import Path
import sys

from score_exact_predicates import ROOT, measure_module


def summarize(model,syndrome):
    math = model.M
    s = [0,*map(int,syndrome)]
    try:
        _,yd,g,f = model.data8(s)
        heads,_,carry = model.extractor_old(yd)
        lo,hi,_ = model.gauge_or(carry)
        start_a = model.pass_e(heads,math.mul(lo,g[0]),lo,model.e_init(lo,*g,True),True)
        start_b = model.pass_e(heads,math.mul(hi,f[0]),hi,model.e_init(hi,*f,False),False)
        n,d,flags,_,_ = model.end_block(start_a,start_b)
        unsafe = model.closing_safe(heads,n,d)
        model._true_P33[0] = model.end_block(start_a,start_b)[3]
        restored = model.native_return(heads,n,d,flags)
        return dict(end_flags=flags,unsafe_closing_slots=unsafe,model_native_return=restored)
    except (AssertionError,ArithmeticError,ValueError,math.DomainFailure) as error:
        return dict(model_failure=type(error).__name__,reason=str(error))


def run(project,observed):
    measure = measure_module(project)
    sys.path.insert(0,str(ROOT/"work/target10db/rebuild-parent61/d34guard/word_model/dqi_v8"))
    import v8_model
    math = v8_model.M
    record = json.loads(observed.read_text(encoding="utf-8"))["implementations"]["full_test"]["rows"]
    result = []
    for row in record:
        if not row["value"] or row.get("original")!="a2e4bb40":
            continue
        syndrome,_,_ = measure.ordinary(int(row["sample_seed"]))
        for lane,changed in enumerate(measure.unpack_hex(row["value_bits"])):
            if not changed:
                continue
            raw = syndrome[lane]
            native = {}
            for name,power in (("identity",1),("frobenius",64),("square_root",2048)):
                s = [math.EXP[(math.LOG[int(value)]*power)%4095] if value else 0 for value in raw]
                native[name] = summarize(v8_model,s)
            native["reciprocal"] = summarize(v8_model,raw[::-1])
            result.append(dict(salt=row["salt_label"],batch=row["start"],lane=lane,models=native))
    print(json.dumps(result,indent=2),flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project",type=Path)
    parser.add_argument("observed",type=Path)
    args = parser.parse_args()
    run(args.project,args.observed)
