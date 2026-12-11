"""Replay ordinary official failures against the independent phase and flag edits."""
import argparse
from io import BytesIO
import json
from pathlib import Path
from zipfile import ZipFile

import compact659
import long_range_products as prior
import phase_projection as phases
from score_exact_predicates import (B484_RUN,FULL,GUARDED,HERE,ROOT,emit_candidate,
                                    measure_module)


def genuine_failures(path):
    rows = []
    for label in ("default","notebook"):
        for line in (path/f"{label}.jsonl").read_text(encoding="utf-8").splitlines():
            row = json.loads(line)
            if row["value"] or row["phase"]:
                rows.append({k:row[k] for k in ("start","sample_seed","measurement_seed")} |
                            dict(panel="ordinary official error batch",salt_label=label))
    return rows


def index(patches):
    return {(a,b):(a,b,piece) for a,b,piece in patches}


def run(args):
    measure = measure_module(args.project)
    from replay659 import FoldedRuntime,tape_digest
    tape,alias,base = phases.read_shared_parent(args.parent,HERE/"compact659-selected/two.log")
    build = json.loads((args.exact_run/"build.json").read_text(encoding="utf-8"))
    sha = build["sha256"]
    with ZipFile(args.exact_run/f"GVQCC_900Q_{sha[:8]}_exact_delta.zip") as z:
        exact,exact_patches = prior.merge(base,alias,tape,z,sha)
    with ZipFile(args.project/"work/fixed315/full-degree/full_delta.zip") as z:
        _,full = prior.merge(base,alias,tape,z,FULL)
    with ZipFile(ROOT/"outputs/GVQCC_900Q_guarded_projection_17_delta.zip") as z:
        guarded,guarded_patches = prior.merge(base,alias,tape,z,GUARDED)
    with ZipFile(BytesIO(prior.github_file(prior.BASE_ARCHIVE))) as z:
        recent,recent_patches = prior.merge(base,alias,tape,z,prior.REFERENCE)

    exact_by_key = index(exact_patches)
    projected_flag = [(a,b,p) for a,b,p in guarded_patches if (a,b) not in exact_by_key]
    if len(projected_flag)!=25:
        raise ValueError("The 25-control flag edit and its 24 coin captures are not separated")
    phase_windows = [(a,b) for a,b,_ in full]
    short_phase = [(a,b,p) for a,b,p in recent_patches if any(lo==a and hi<=b for lo,hi in phase_windows)]
    if len(short_phase)!=6:
        raise ValueError("The shortened signed-conjunction edits cannot be extracted separately")
    shared = [e for e in exact_patches if (e[0],e[1]) not in phase_windows]
    mixed_signed_patches = sorted([*exact_patches,*projected_flag])
    mixed_flag_patches = sorted([*shared,*short_phase])
    mixed_signed,_ = emit_candidate(tape,alias,base,mixed_signed_patches,exact.num_bits)
    mixed_flag,_ = emit_candidate(tape,alias,base,mixed_flag_patches,recent.num_bits)

    ordinary = [dict(panel="ordinary",sample_seed=r["sample_seed"],measurement_seed=r["measurement_seed"])
                for r in json.loads((B484_RUN/"paired-ordinary.json").read_text(encoding="utf-8"))["after"]]
    known = []
    for name,path in (("b4841daf",B484_RUN),("a2e4bb40",args.exact_run),
                      ("7c92559a",HERE/"compact659-selected"),
                      ("ecc4edfd",args.project/"outputs/GVQCC_900Q_restored_measurement_official")):
        known.extend(dict(row,original=name) for row in genuine_failures(path))
    if len(known)!=8:
        print("Genuine replay batches:",len(known),flush=True)
    requested = ordinary+known
    fixtures = [(row,measure.ordinary(int(row["sample_seed"])),int(row["measurement_seed"]))
                for row in requested]
    implementations = (("base_exact",base),("recent",recent),("guarded",guarded),
                       ("full_test",exact),("exact_signed_only",mixed_signed),("exact_flag_only",mixed_flag))
    observed = {}
    for name,circuit in implementations:
        runtime = FoldedRuntime(HERE/"native_multichart_gray.dll",circuit,scored_only=True,
                                fuse_gray=True,extra_seams=True)
        rows = compact659.evaluate(circuit,runtime,fixtures,measure,args.workers)
        digest = tape_digest(circuit,alias)
        if name == "full_test" and digest!=sha:
            raise ValueError("The exact implementation mismatch")
        summary = [(row["original"],row["value"],row["phase"]) for row in rows[4:]]
        print(name,digest[:8],"mean",sum(r["paid"] for r in rows[:4])/1024,summary,flush=True)
        observed[name] = dict(sha256=digest,rows=rows)
    measure.json_write(args.out,dict(implementations=observed))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project",type=Path)
    parser.add_argument("exact_run",type=Path)
    parser.add_argument("out",type=Path)
    parser.add_argument("--parent",type=Path,default=ROOT/"outputs/GVQCC_900Q_7c92559a.kmb.zst")
    parser.add_argument("--workers",type=int,default=4)
    run(parser.parse_args())
