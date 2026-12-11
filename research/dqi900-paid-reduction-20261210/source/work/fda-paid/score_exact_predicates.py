"""Restore every zero-test control while retaining exact paid edits in the 900Q decoder."""
import argparse
from importlib.util import module_from_spec,spec_from_file_location
from io import BytesIO
import json
import mmap
from pathlib import Path
import sys
from zipfile import ZipFile

import compact659
import long_range_products as prior
import phase_projection as phase
from audit_basis import Tape

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
GUARDED = "1b924188b2df2eb8de5707c3bb4c6a88d752a1a352d828597fcc2d04487eac3b"
FULL = "beaf4a5df68ecd5b29c15d96016487dec9ae8a56e8632fd4906391d86924f553"
ANCESTOR_BLOB = Path("C:/Users/81808/Documents/Codex/2026-12-07/referenced-chatgpt-conversation-this-is-an/work/315792-rebuild/stream/chart_seam/reuse_build/parent_ledger_alias.kmb")
B484 = "b4841daf722e9b03a5f57279c03fda9bd95852bbae644f111b5422004459c40c"
B484_RUN = HERE/"long-range-products-20261211-092739"


def measure_module(project):
    verifier = project/"work/guarded-uncompute/prior"
    sys.path[:0] = [str(compact659.REPLAY),str(compact659.WORK/"dqi-315072"),str(verifier),
                   str(project/"work/900q-score/base792")]
    spec = spec_from_file_location("measure",verifier/"measure.py")
    measure = module_from_spec(spec)
    sys.modules["measure"] = measure
    spec.loader.exec_module(measure)
    from importlib.metadata import version
    if version("kickmix")!="1.0.0" or measure.sha(Path(measure.official.__file__))!=measure.VERIFIER_SHA:
        raise ValueError("The pinned Native KickMix or official verifier changed")
    return measure


def exact_splices(tape,guarded,guarded_patches,exact,exact_patches,body):
    from port_792 import Decoder, flag_site, unused_reset_coins

    with body.open("rb") as raw,mmap.mmap(raw.fileno(),0,access=mmap.ACCESS_READ) as data:
        decoder = Tape(data,len(data))
        sites,_ = phase.bind(tape,decoder)
        begin = sites[0][0]-phase.BOUNDARIES[0][0]
        end = begin+len(decoder.ops)
        shape = tape.geometry([begin,end])
        planes = tuple(tape.planes[j+1][shape[begin][j]:shape[end][j]] for j in range(9))
        original = Decoder(None,columns=planes)
        flag,flag_rows,wires,_ = flag_site(original)
        coins = unused_reset_coins(original,[flag])
        if len(wires)!=25 or len(coins)!=24:
            raise ValueError("The original rank and projection-coin inventory changed")
        del decoder

    phase_ranges = {(lo,hi) for lo,hi,_,_ in sites}
    if {(a,b) for a,b,_ in exact_patches}!=phase_ranges:
        raise ValueError("The exact signed predicates do not match the six physical boundaries")
    flag_range = (begin+flag,begin+flag+len(flag_rows))
    coin_ranges = {(begin+pc,begin+pc+1) for pc in coins}
    replaced = phase_ranges | coin_ranges | {flag_range}
    found = {(a,b) for a,b,_ in guarded_patches if (a,b) in replaced}
    if found!=replaced:
        raise ValueError("The projection delta does not have the expected independent edits")
    for a,b,piece in guarded_patches:
        if (a,b) in coin_ranges and bytes(piece.planes[0])!=bytes((80,)):
            raise ValueError("The removed seed capture is not the expected reset replacement")
    kept = [(a,b,p) for a,b,p in guarded_patches if (a,b) not in replaced]
    patches = sorted([*kept,*exact_patches])
    if any(b>c for (_,b,_),(c,_,_) in zip(patches,patches[1:])):
        raise ValueError("The exact paid edits overlap the restored predicates")
    # The retained exact rules have their original classical destinations.
    # Move the phase routine's private measurement slots beyond those destinations.
    base = tape.num_bits
    width = max(guarded.num_bits,exact.num_bits)
    relocation = width-base
    fixed = []
    from replay659 import Piece
    for a,b,patch in patches:
        if (a,b) in phase_ranges:
            data = list(patch.planes)
            for j in (7,8):
                new = bytearray(data[j])
                import numpy as np
                values = np.frombuffer(new,dtype="<u4")
                selected = (values&0x7fffffff)>=base
                if np.any((values[selected]&0x7fffffff)>=exact.num_bits):
                    raise ValueError("The exact phase output references an unknown register")
                values[selected] += relocation
                data[j] = new
            patch = Piece("full-width signed predicate",tuple(data),False)
        fixed.append((a,b,patch))
    return fixed,width+exact.num_bits-base,dict(signed_controls=[d for _,_,d,_ in sites],
                               classical_flag_controls=25,discarded_coin_captures=len(coin_ranges),
                               kept_exact_splices=len(kept))


def emit_candidate(tape,alias,root,patches,width):
    from replay659 import Circuit,Piece
    cuts = tape.geometry([0,len(tape.ops),*[x for a,b,_ in patches for x in (a,b)]])
    pieces = list(root.pieces[:-1])
    cursor = 0
    def unchanged(a,b):
        return Piece("decoder",tuple(tape.planes[j+1][cuts[a][j]:cuts[b][j]] for j in range(9)),False)
    for a,b,replacement in patches:
        pieces.extend((unchanged(cursor,a),replacement))
        cursor = b
    pieces.append(unchanged(cursor,len(tape.ops)))
    return Circuit(alias,pieces,{},width=width),cuts


def collect(known,outcome):
    result = []
    for label in ("default","notebook"):
        rows = (known/f"{label}.jsonl").read_text(encoding="utf-8").splitlines()
        for row in map(json.loads,rows):
            if row[outcome]:
                result.append(row | {"salt_label":label})
    return result


def run(args):
    measure = measure_module(args.project)
    from replay659 import BODY_SHA, FoldedRuntime, official_both, tape_digest

    args.out.mkdir(parents=True,exist_ok=False)
    if measure.sha(args.body)!=BODY_SHA:
        raise ValueError("The operand comparison requires the pinned decoder")
    tape,alias,root = phase.read_shared_parent(args.parent,HERE/"compact659-selected/two.log")
    with ZipFile(BytesIO(prior.github_file(prior.BASE_ARCHIVE))) as archive:
        recent,_ = prior.merge(root,alias,tape,archive,prior.REFERENCE)
    with ZipFile(ROOT/"outputs/GVQCC_900Q_guarded_projection_17_delta.zip") as archive:
        guarded,guarded_patches = prior.merge(root,alias,tape,archive,GUARDED)
    with ZipFile(args.project/"work/fixed315/full-degree/full_delta.zip") as archive:
        exact,exact_patches = prior.merge(root,alias,tape,archive,FULL)

    patches,width,proof = exact_splices(tape,guarded,guarded_patches,exact,exact_patches,args.body)
    candidate,cuts = emit_candidate(tape,alias,root,patches,width)
    digest = tape_digest(candidate,alias)
    if candidate.num_qubits!=900 or len(candidate)>compact659.OP_LIMIT or candidate.num_bits>compact659.BIT_LIMIT:
        raise ValueError("The exact candidate exceeds the circuit limits")
    build = dict(parent_sha256=phase.PARENT,sha256=digest,width=900,
                 instructions=len(candidate),classical_bits=width,static_paid=candidate.counts.num_toffoli_like,
                 **proof)
    measure.json_write(args.out/"build.json",build)
    print("FULL_EXACT",json.dumps(build),flush=True)

    def runtime(circuit):
        return FoldedRuntime(HERE/"native_multichart_gray.dll",circuit,scored_only=True,
                             fuse_gray=True,extra_seams=True)

    normal = json.loads((B484_RUN/"paired-ordinary.json").read_text(encoding="utf-8"))["after"]
    failures = collect(B484_RUN,"phase")
    candidates = [dict(panel="ordinary",sample_seed=r["sample_seed"],measurement_seed=r["measurement_seed"])
                  for r in normal]+[dict(r,panel="previous independent official batch") for r in failures]
    fixtures = [(r,measure.ordinary(int(r["sample_seed"])),int(r["measurement_seed"])) for r in candidates]
    engines = [(name,circuit,runtime(circuit)) for name,circuit in
               (("recent",recent),("exact_parent",root),("exact_candidate",candidate))]
    observations = {}
    for name,circuit,engine in engines:
        rows = compact659.evaluate(circuit,engine,fixtures,measure,min(args.workers,4))
        observations[name] = rows
        print(name,"ordinary mean",sum(r["paid"] for r in rows[:4])/1024,
              "ordinary error",sum(r["value"]+r["phase"] for r in rows[:4]),
              "previous batch errors",[(r["value"],r["phase"]) for r in rows[4:]],flush=True)
    measure.json_write(args.out/"paired.json",dict(sha256=digest,comparisons=observations))
    for r,s in zip(observations["exact_parent"],observations["exact_candidate"],strict=True):
        if any(r[k]!=s[k] for k in ("input_sha256","measurement_seed","mask")):
            raise ValueError("The paired input or restored public mask changed")

    if any(r["value"] or r["phase"] for r in observations["exact_candidate"][:4]):
        raise ValueError("The exact-width edit does not pass the ordinary full-circuit panel")
    if not args.screen:
        outzip = args.out/f"GVQCC_900Q_{digest[:8]}_exact_delta.zip"
        phase.save_delta(outzip,args.parent,root,candidate,build,patches,cuts)
        print("Verified full KMB in delta",outzip,flush=True)
        official_both(engines[-1][2],candidate,digest,args.out,args.workers,
                      ("","notebook-verification"),paid_limit=None)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project",type=Path)
    parser.add_argument("out",type=Path)
    parser.add_argument("--parent",type=Path,default=ROOT/"outputs/GVQCC_900Q_7c92559a.kmb.zst")
    parser.add_argument("--body",type=Path,default=ANCESTOR_BLOB)
    parser.add_argument("--workers",type=int,default=4)
    parser.add_argument("--screen",action="store_true")
    run(parser.parse_args())
