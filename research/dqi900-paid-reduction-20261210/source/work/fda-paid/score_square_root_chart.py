"""Test exact signed predicates in Frobenius (including square-root) chart coordinates."""
import argparse
import json
from pathlib import Path
import sys
from types import SimpleNamespace
from zipfile import ZipFile

import numpy as np

import compact659
import long_range_products as prior
from audit_basis import Tape
from score_error_controls import genuine_failures, index
from score_exact_predicates import B484_RUN, GUARDED, HERE, ROOT, measure_module


def power_chart(tape, exponent):
    from emit_selector import mul
    from emit_three_exact import row_ops

    powers = [1]
    for _ in range(4094):
        powers.append(mul(powers[-1],2))
    logs = {value:index for index,value in enumerate(powers)}
    inverse = pow(exponent,-1,4095)
    forward = tuple(powers[logs[1<<i]*exponent%4095] for i in range(12))
    backward = tuple(powers[logs[1<<i]*inverse%4095] for i in range(12))
    # Columns of the inverse are rows of the inverse transpose on phase masks.
    dual_columns = [sum(((backward[j]>>i)&1)<<j for j in range(12)) for i in range(12)]
    for i,f in enumerate(forward):
        for j,g in enumerate(dual_columns):
            if ((f&g).bit_count()&1) != (i==j):
                raise ValueError("The Frobenius phase pairing is not invariant")
    rows = [sum(((value>>i)&1)<<j for j,value in enumerate(forward)) for i in range(12)]
    gates = []
    for word in range(70):
        s = [w&0x7fffffff for w in tape.reg[f"S{word}"]]
        gates.extend((34 if swap else 33,s[a],s[b]) for swap,a,b in row_ops(rows))
    return SimpleNamespace(permutation=[i*exponent%4095 for i in range(4095)],
                           coefficients=[backward]*4095,quantum=gates)


def root_and_decoder(builder, exact_folder, restore_flag=False):
    from compact_charts import PARENT, seam_marks
    from replay659 import Circuit, Piece, tape_digest
    source = builder.tape
    b,e,b2,e2 = seam_marks()
    parts = [builder.span("initial",0,b),builder.span("seam",b,e),builder.span("between",e,b2),
             builder.span("seam",b,e),builder.span("tail",e2,len(source.ops),False)]
    root = Circuit(source,parts,{},source.num_bits)
    if tape_digest(root,source)!=PARENT:
        raise ValueError("Original two-chart tape did not reproduce byte for byte")
    tail = Tape.__new__(Tape)
    tail.h,tail.header = source.h,source.header
    tail.planes = dict(enumerate(parts[-1].planes,1))
    tail.ops = np.frombuffer(tail.planes[1],dtype=np.uint8)
    tail.operands = {j:np.frombuffer(tail.planes[j],dtype="<u4") for j in range(2,10)}

    exact = json.loads((exact_folder/"build.json").read_text(encoding="utf-8"))["sha256"]
    with ZipFile(exact_folder/f"GVQCC_900Q_{exact[:8]}_exact_delta.zip") as z:
        exact_circuit,exact_patches = prior.merge(root,source,tail,z,exact)
    with ZipFile(ROOT/"outputs/GVQCC_900Q_guarded_projection_17_delta.zip") as z:
        _,all_short = prior.merge(root,source,tail,z,GUARDED)
    exact_keys = index(exact_patches)
    retained_flag = [edit for edit in all_short if edit[:2] not in exact_keys]
    if len(retained_flag)!=25:
        raise ValueError("The lower-cost flag did not retain all its seed operations")
    begin = 410342
    end = begin+builder.body.sizes[0]
    replacements = sorted(exact_patches if restore_flag else [*exact_patches,*retained_flag])
    cuts = tail.geometry([begin,end,*(x for a,b,_ in replacements for x in (a,b))])
    cursor = begin
    optimized = []
    def keep(a,b):
        return Piece("decoder",tuple(tail.planes[j+1][cuts[a][j]:cuts[b][j]]
                                     for j in range(9)),False)
    for a,b,patch in replacements:
        if a<cursor or b>end:
            raise ValueError("An edit crosses the coordinate-dependent wrapper")
        optimized.extend((keep(cursor,a),patch))
        cursor = b
    optimized.append(keep(cursor,end))
    return optimized,exact_circuit.num_bits


def run(args):
    measure = measure_module(args.project)
    sys.path.insert(0,str(args.project/"work/fixed315"))
    import compact_charts
    from compact_charts import Builder, PARENT, projection_rows, read_parent
    from replay659 import Circuit, FoldedRuntime, official_both, tape_digest

    compact_charts.LAYOUT = HERE / "compact659-selected/two.log"
    if args.sort_source is not None:
        compact_charts.SORT_SOURCE = args.sort_source
    if not args.emit:
        args.out.mkdir(parents=True,exist_ok=False)
    tape = read_parent(args.parent)
    builder = Builder(tape)
    optimized,width = root_and_decoder(builder,args.exact_folder,args.full_flag)
    sqrt = power_chart(tape,2048)
    builder.charts[-3] = (sqrt.quantum,projection_rows(sqrt))
    tests = [
        ("identity-reciprocal",(0,-1)),
        ("identity-square-root",(0,-3)),
        ("square-root-reciprocal",(-3,-1)),
        ("frobenius-square-root",(-2,-3)),
        ("square-root",(-3,)),
        ("frobenius",(-2,)),
    ]
    if args.rotations:
        tests = [
            ("frobenius-square-root",(-2,-3)),
            ("rotation-1-square-root",(1,-3)),
            ("rotation-7-frobenius",(7,-2)),
            ("rotation-137-square-root",(137,-3)),
            ("rotation-777-frobenius",(777,-2)),
            ("rotation-7-rotation-137",(7,137)),
        ]
    if args.wider:
        tests = [
            ("frobenius-square-root",(-2,-3)),
            ("rotation-137-rotation-777",(137,777)),
            ("square-root-rotation-7",(-3,7)),
            ("five-even",(-2,-3,1,7,137)),
            ("five-lift",(-2,-3,1,7,777)),
            ("five-shift",(-3,1,-1,137,777)),
        ]
    if args.common_b484:
        if args.full_flag or args.wider or args.rotations:
            raise ValueError("The common-input benchmark pins the original coordinate selector and flag")
        tests = [("identity-reciprocal",(0,-1))]

    def candidate(keys):
        if len(keys)>2:
            # Additional chart flags must not alias private decoder coins.
            header = tape.header
            tape.header = (*header[:3],width,*header[4:])
            try:
                wrapped = builder.circuit(keys,(2,2,0,0,0)[:len(keys)],exact_winner=True)
            finally:
                tape.header = header
        else:
            wrapped = builder.circuit(keys,(4096,)*len(keys))
        pieces = [sub for p in wrapped.pieces for sub in (optimized if p is builder.body else (p,))]
        result = Circuit(tape,pieces,{},max(width,wrapped.num_bits))
        if result.num_qubits!=900 or len(result)>compact659.OP_LIMIT or result.num_bits>compact659.BIT_LIMIT:
            raise ValueError("A Frobenius chart exceeds the whole-circuit constraints")
        return result

    if args.emit or args.checked_official:
        name = args.emit or args.checked_official
        if args.expected_sha is None:
            raise ValueError("Reconstruction requires --expected-sha")
        output = candidate(dict(tests)[name])
        sha = tape_digest(output, tape, args.kmb)
        if sha != args.expected_sha:
            raise ValueError("The reconstructed full KMB differs from the measured digest")
        if args.checked_official:
            build = dict(sha256=sha, name=name, keys=dict(tests)[name], instructions=len(output),
                         width=output.num_qubits, classical_bits=output.num_bits,
                         static_paid=output.counts.num_toffoli_like, comparison_sha256=PARENT,
                         exact_flag=args.full_flag, selection="previous ordinary and genuine-error replay")
            measure.json_write(args.out / "build.json", build)
            runtime = FoldedRuntime(HERE / "native_multichart_gray.dll", output, scored_only=True,
                                    fuse_gray=True, extra_seams=True)
            official_both(runtime, output, sha, args.out, args.workers,
                          ("", "notebook-verification"), paid_limit=None)
        elif args.kmb is not None:
            print("Saved measured full 900Q KMB", sha, args.kmb, flush=True)
        return

    panels = json.loads((B484_RUN/"paired-ordinary.json").read_text(encoding="utf-8"))["after"]
    ordinary = [dict(panel="ordinary",sample_seed=x["sample_seed"],measurement_seed=x["measurement_seed"])
                for x in panels]
    previous = []
    for label,path in (("b4841daf",B484_RUN),("a2e4bb40",args.exact_folder),
                      ("7c92559a",HERE/"compact659-selected"),
                      ("ecc4edfd",args.project/"outputs/GVQCC_900Q_restored_measurement_official")):
        previous.extend(dict(row,original=label) for row in genuine_failures(path))
    earlier_charts = args.exact_folder/"square-root-charts"
    if args.wider and (earlier_charts/"official.json").is_file():
        previous.extend(dict(row,original="d0336a79") for row in genuine_failures(earlier_charts))
    fixtures = [(row,measure.ordinary(int(row["sample_seed"])),int(row["measurement_seed"]))
                for row in [*ordinary,*previous]]
    scores = {}
    choices = []
    for label,keys in tests:
        try:
            circuit = candidate(keys)
        except ValueError as error:
            if "whole-circuit constraints" not in str(error):
                raise
            print(label,str(error),flush=True)
            continue
        runtime = FoldedRuntime(HERE/"native_multichart_gray.dll",circuit,scored_only=True,
                                fuse_gray=True,extra_seams=True)
        rows = compact659.evaluate(circuit,runtime,fixtures,measure,args.workers)
        ordinary_errors = sum(r["value"]+r["phase"] for r in rows[:4])
        prior_errors = sum(r["value"]+r["phase"] for r in rows[4:])
        mean = sum(r["paid"] for r in rows[:4])/1024
        scores[label] = dict(keys=keys,ordinary_errors=ordinary_errors,prior_errors=prior_errors,
                             ordinary_mean_paid=mean,instructions=len(circuit),rows=rows)
        if not ordinary_errors:
            choices.append((prior_errors,mean,label,keys))
        print(label,"ordinary paid",mean,"ordinary errors",ordinary_errors,
              "historical errors",[(r["original"],r["value"],r["phase"]) for r in rows[4:]],flush=True)
    if not choices:
        raise ValueError("No alternate coordinate passed the ordinary inputs")
    _,_,name,keys = min(choices)
    output = candidate(keys)
    sha = tape_digest(output,tape)
    build = dict(sha256=sha,name=name,keys=keys,instructions=len(output),width=900,
                 classical_bits=output.num_bits,static_paid=output.counts.num_toffoli_like,
                 comparison_sha256=PARENT,
                 exact_flag=args.full_flag,
                 selection="ordinary regression then historical errors, then paired paid")
    measure.json_write(args.out/"chart-screen.json",scores)
    measure.json_write(args.out/"build.json",build)
    print("SELECTED_FULL_KMB",json.dumps(build),flush=True)
    if args.kmb:
        if tape_digest(output,tape,args.kmb)!=sha:
            raise ValueError("The emitted full KMB does not match the measured one")
        print("Saved full KMB",args.kmb,flush=True)
    if not args.screen:
        rt = FoldedRuntime(HERE/"native_multichart_gray.dll",output,scored_only=True,
                           fuse_gray=True,extra_seams=True)
        if args.common_b484:
            from score_exact_predicates import B484
            official_both(rt,output,sha,args.out,args.workers,("","notebook-verification"),paid_limit=None,
                          comparison_sampling_sha=B484)
        else:
            official_both(rt,output,sha,args.out,args.workers,("","notebook-verification"),paid_limit=None)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project",type=Path)
    parser.add_argument("exact_folder",type=Path)
    parser.add_argument("out",type=Path)
    parser.add_argument("--parent",type=Path,default=ROOT/"outputs/GVQCC_900Q_7c92559a.kmb.zst")
    parser.add_argument("--sort-source",type=Path,help="ZIP with the original sorts.tsv layout")
    parser.add_argument("--workers",type=int,default=4)
    parser.add_argument("--screen",action="store_true")
    parser.add_argument("--rotations",action="store_true")
    parser.add_argument("--wider",action="store_true")
    parser.add_argument("--full-flag",action="store_true")
    parser.add_argument("--common-b484",action="store_true")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--emit")
    mode.add_argument("--checked-official")
    parser.add_argument("--expected-sha")
    parser.add_argument("--kmb",type=Path)
    arguments = parser.parse_args()
    if arguments.emit and not arguments.kmb:
        parser.error("--emit requires --kmb")
    if arguments.checked_official and arguments.common_b484:
        parser.error("--checked-official uses the candidate's own sampling SHA")
    run(arguments)
