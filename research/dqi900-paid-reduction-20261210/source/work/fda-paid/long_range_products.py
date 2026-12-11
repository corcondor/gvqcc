"""Factor shared Boolean products across commuting gates on the pinned 900Q circuit."""
import argparse
import base64
from bisect import bisect_left, bisect_right, insort
from collections import Counter
import ctypes as ct
from dataclasses import dataclass
from importlib.util import module_from_spec,spec_from_file_location
from io import BytesIO
import json
from pathlib import Path
import struct
import sys
from types import SimpleNamespace
from zipfile import ZipFile

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0,str(HERE))
import phase_projection as phases
import compact659
from publish_projection import BRANCH,gh

REFERENCE = "45a1eb5f0ab4a0a06a324fe0af56eca14c920fe7993445ddd9c16db6fdea2d78"
BASE_ARCHIVE = "deltas/GVQCC_900Q_phase_loan_17_delta.zip"
RECEIPTS = HERE / "ordinary-recheck-45a1eb5f-20261211-083744"
HEADER=struct.Struct("<QQQ")

def github_file(name):
    item=gh(f"contents/{BRANCH}/{name}?ref=7a57203b06b5acf6a4b6b9a0982fa6db45f42615")
    return base64.b64decode(item["content"])

def sections(plane):
    pos=0
    while pos<len(plane):
        a,b,n=HEADER.unpack_from(plane,pos)
        pos+=HEADER.size
        if b<a or pos+n>len(plane):
            raise ValueError("the delta contains an invalid section")
        yield a,b,plane[pos:pos+n]
        pos+=n

def merge(parent,alias,tape,archive,wanted,*,parent_sha=None):
    from replay659 import Circuit,Piece,tape_digest
    manifest=json.load(archive.open("manifest.json"))
    if manifest["sha256"]!=wanted or manifest["parent_sha256"]!=(parent_sha or phases.PARENT):
        raise ValueError("the archive pin differs from the planned circuit")
    prefix=[sum(piece.sizes[j] for piece in parent.pieces[:-1]) for j in range(9)]
    planes=[iter(sections(archive.read(f"plane-{j}.bin"))) for j in range(1,10)]
    operator_sections=[(a-prefix[0],b-prefix[0],raw) for a,b,raw in planes[0]]
    offsets=tape.geometry([0,len(tape.ops),*[x for a,b,_ in operator_sections for x in (a,b)]])
    def unchanged(a,b):
        return Piece("decoder",tuple(tape.planes[j+1][offsets[a][j]:offsets[b][j]] for j in range(9)),False)
    pieces = list(parent.pieces[:-1])
    replacements = []
    cursor = 0
    for a,b,raw in operator_sections:
        if a<cursor or b>len(tape.ops):
            raise ValueError("the archive is not a disjoint set of decoder splices")
        pieces.append(unchanged(cursor,a))
        op=np.frombuffer(raw,dtype=np.uint8)
        arity=(op>>4)&3
        counts=[int(np.count_nonzero(arity==q))*4 for q in (3,2,1)]
        sizes=[counts[0]]*3+[counts[1]]*2+[counts[2]]
        sizes.extend(4*int(np.count_nonzero(op&flag)) for flag in (64,128))
        data=[raw]
        for j,n in enumerate(sizes,1):
            lo,hi=offsets[a][j]+prefix[j],offsets[b][j]+prefix[j]
            if lo==hi and not n:
                data.append(b"")
                continue
            begin,end,blob=next(planes[j])
            if (begin,end,len(blob))!=(lo,hi,n):
                raise ValueError("the delta columns do not encode the same row replacement")
            data.append(blob)
        patch = Piece("exact delta splice", tuple(data), False)
        pieces.append(patch)
        replacements.append((a, b, patch))
        cursor=b
    pieces.append(unchanged(cursor,len(tape.ops)))
    if any(next(column,None) is not None for column in planes):
        raise ValueError("the archive has unmatched operands")
    circuit=Circuit(alias,pieces,{},width=manifest["classical_bits"])
    if tape_digest(circuit,alias)!=wanted:
        raise ValueError("reconstructed full tape has a different SHA")
    return circuit, replacements


@dataclass(frozen=True)
class Site:
    mode: str
    start: int
    end: int
    a: int
    b: int
    t: int
    extra: int
    paid: int

    @property
    def span(self):
        return self.end - self.start

    @property
    def saved_ops(self):
        if self.mode.startswith("drop"):
            return 2
        if self.mode in {"fanout", "combineCCX", "combineCCZ"}:
            return -1
        return 1


def scan(tape, path):
    library = ct.CDLL(str(HERE / "long_range_products.dll"))
    compiler = library.scan_products
    compiler.argtypes = [ct.POINTER(ct.c_void_p), ct.POINTER(ct.c_uint64),
                         ct.c_uint32, ct.c_uint32, ct.c_wchar_p]
    compiler.restype = ct.c_int
    data = (ct.c_void_p * 9)(*(np.frombuffer(tape.planes[tag], np.uint8).ctypes.data for tag in range(1, 10)))
    sizes = (ct.c_uint64 * 9)(*(len(tape.planes[tag]) for tag in range(1, 10)))
    if compiler(data, sizes, tape.header[2], tape.num_bits, str(path.resolve())):
        raise ValueError("the compact-column scan failed")


def choose_sites(path, original, min_span):
    splices = [a for a, _, _ in original]
    candidates = set()
    with path.open(encoding="ascii") as stream:
        for row in stream:
            mode, *data = row.split()
            site = Site(mode, *map(int, data))
            if site.start >= site.end:
                raise ValueError("invalid interval")
            prior = bisect_right(splices, site.end) - 1
            if prior >= 0 and original[prior][1] > site.start:
                continue
            if not site.paid and site.span < min_span:
                continue
            candidates.add(site)
    order = lambda s: (s.end, s.start, s.mode, s.a, s.b, s.t, s.extra)
    ordered = sorted((s for s in candidates if s.paid), key=order)
    ends = [s.end for s in ordered]
    best = [(0, 0, 0)]
    chosen = []
    for i, site in enumerate(ordered):
        prior = bisect_right(ends, site.start - 1, 0, i)
        base = best[prior]
        score = (base[0] + site.paid, base[1] + site.saved_ops, base[2] + site.span)
        if score > best[-1]:
            best.append(score)
            chosen.append(prior)
        else:
            best.append(best[-1])
            chosen.append(None)
    accepted = []
    pos = len(ordered)
    while pos:
        i = pos - 1
        if chosen[i] is not None:
            accepted.append(ordered[i])
            pos = chosen[i]
        else:
            pos -= 1
    paid = list(reversed(accepted))
    paid_starts = [site.start for site in paid]
    endpoints = set()
    writes = [[] for _ in range(900)]
    reads = [[] for _ in range(900)]
    # Each pending Clifford rewrite changes only its target. Its original
    # interval already excludes all reads of that target. Check the new reads
    # too, so overlapping rewrites remain exact for every measurement result.
    priorities = sorted((s for s in candidates if not s.paid),
                        key=lambda s: (-int(s.span >= 65536), -s.saved_ops, -s.span, order(s)))
    for site in priorities:
        if site.start in endpoints or site.end in endpoints:
            continue
        paid_index = bisect_right(paid_starts, site.end) - 1
        if paid_index >= 0 and paid[paid_index].end >= site.start:
            continue
        introduced = reads[site.b]
        next_read = bisect_right(introduced, site.start)
        if next_read < len(introduced) and introduced[next_read] < site.end:
            continue
        if site.mode == "cxDelta":
            changes = writes[site.extra]
            at = bisect_left(changes, (site.end+1,)) - 1
            if at >= 0 and site.end < changes[at][1]:
                continue
            insort(reads[site.extra], site.end)
        intervals = writes[site.b]
        lo, hi = site.start + 1, site.end
        i = bisect_left(intervals, (lo,))
        if i > 0 and intervals[i-1][1] >= lo:
            i -= 1
        j = i
        while j < len(intervals) and intervals[j][0] <= hi:
            lo = min(lo, intervals[j][0])
            hi = max(hi, intervals[j][1])
            j += 1
        intervals[i:j] = [(lo, hi)]
        endpoints.update((site.start, site.end))
        accepted.append(site)
    return sorted(accepted, key=order), len(candidates)


def emit(site, before, after):
    from replay659 import Ops, small
    raw, a, b, t, _, c = after
    code = raw & 127
    guard = raw & 128
    if (before[0], before[-1]) != (raw, c):
        raise ValueError("the available classical guards differ")
    kind = site.mode
    if kind.startswith(("dropCX", "cx")):
        if code != 33 or (a, b) != (site.a, site.b) or before[1:3] != (a, b):
            raise ValueError("CNOT endpoints are malformed")
    elif kind == "fanout":
        if (code != 49 or {a, b} != set(before[1:3]) or t != site.t
                or before[3] != site.extra or len({a, b, t, site.extra}) != 4):
            raise ValueError("fanout endpoints are malformed")
    elif kind == "combineCCX":
        if (code != 49 or {a, b} != {site.a, site.b} or set(before[1:3]) != {site.a, site.extra}
                or t != site.t or before[3] != t or len({site.a, site.b, site.extra, t}) != 4):
            raise ValueError("shared CCX endpoints are malformed")
    elif code == 49:
        if ({a, b} != {site.a, site.b} or set(before[1:3]) != {a, b}
                or t != site.t or before[3] != t):
            raise ValueError("modified CCX endpoints are malformed")
    elif code == 48:
        if (set(after[1:4]) != {site.a, site.b, site.t} or
                set(before[1:4]) != {site.a, site.b, site.extra if kind == "combineCCZ" else site.t}):
            raise ValueError("CCZ endpoints are malformed")
    else:
        raise ValueError("unknown pair of endpoint operations")
    if kind.startswith("drop"):
        return None
    ops = Ops()
    if kind == "fanout":
        ops.op(33, t, site.extra)
        ops.op(raw, a, b, t, c=c)
        ops.op(33, t, site.extra)
    elif kind in {"combineCCX", "combineCCZ"}:
        pivot = site.b if code == 49 else site.t
        ops.op(33, site.extra, pivot)
        ops.op(raw, a, b, t, c=c)
        ops.op(33, site.extra, pivot)
    elif kind == "cxToX":
        ops.op(17 | guard, b, c=c)
    elif kind == "cxDelta":
        ops.op(33 | guard, site.extra, b, c=c)
    elif kind == "ccxToCX" or (kind == "ccxDelta" and site.a == site.extra):
        ops.op(33 | guard, site.a, t, c=c)
    elif kind == "ccxDelta":
        ops.op(49 | guard, site.a, site.extra, t, c=c)
    elif kind == "cczToCZ" or (kind == "cczDelta" and site.extra in (site.a, site.b)):
        ops.op(32 | guard, site.a, site.b, c=c)
    elif kind == "cczDelta":
        ops.op(48 | guard, site.a, site.b, site.extra, c=c)
    else:
        raise ValueError(f"unknown factorization {kind}")
    return small("factorized product", ops, False)


def bulk_geometry(tape, points):
    points = np.asarray(sorted(set(points)),dtype=np.int64)
    counts = np.zeros((len(points),5),dtype=np.uint32)
    carried = np.zeros(5,dtype=np.uint32)
    for begin in range(0,len(tape.ops),1<<20):
        chunk = tape.ops[begin:begin+(1<<20)]
        stop = begin + len(chunk)
        i = np.searchsorted(points,begin,side="right")
        j = np.searchsorted(points,stop,side="right")
        offsets = points[i:j] - (begin + 1)
        degree = chunk >> 4 & 3
        for k,predicate in enumerate((degree==3,degree==2,degree==1,chunk&64!=0,chunk&128!=0)):
            prefix = np.cumsum(predicate,dtype=np.uint32)
            counts[i:j,k] = carried[k] + prefix[offsets]
            carried[k] += prefix[-1]
    result = {}
    for pc,(a,b,c,m,g) in zip(points.tolist(),(4*counts).tolist(),strict=True):
        result[pc] = (pc,a,a,a,b,b,c,m,g)
    return result


def combine(tape, alias, root, reference, original, sites):
    from replay659 import Circuit, Piece
    points = [0, len(tape.ops)]
    points += [x for a, b, _ in original for x in (a, b)]
    points += [x for site in sites for x in (site.start, site.start+1, site.end, site.end+1)]
    geometry = bulk_geometry(tape,points)
    probe = (0,len(tape.ops),*(p for site in sites[:4] for p in (site.start,site.end+1)))
    if any(geometry[pc] != expected for pc,expected in tape.geometry(probe).items()):
        raise ValueError("the independent operand cut checks disagree")
    patches = list(original)
    empty = Piece("deleted operation",(b"",)*9,False)
    for site in sites:
        before = next(phases.read_rows(tape, site.start, site.start+1, geometry))
        after = next(phases.read_rows(tape, site.end, site.end+1, geometry))
        patches.append((site.start, site.start+1, empty))
        patches.append((site.end, site.end+1, emit(site, before, after) or empty))
    patches.sort(key=lambda r: r[:2])

    cursor = 0
    for a, b, replacement in patches:
        if a < cursor:
            raise ValueError("the physical instruction edits overlap")
        cursor = b
    columns = []
    for j in range(9):
        lane = tape.planes[j+1]
        parts = []
        cursor = 0
        for a,b,replacement in patches:
            begin,end = geometry[a][j],geometry[b][j]
            if cursor < begin:
                parts.append(lane[cursor:begin])
            content = replacement.planes[j]
            if len(content):
                parts.append(content)
            cursor = end
        parts.append(lane[cursor:])
        columns.append(b"".join(parts))
    decoder = Piece("optimized decoder", tuple(columns), False)
    return (Circuit(alias, [*root.pieces[:-1], decoder], {}, width=reference.num_bits),
            patches, geometry)


def run(args):
    prior = args.project / "work/guarded-uncompute/prior"
    sys.path[:0] = [str(compact659.REPLAY),str(compact659.WORK/"dqi-315072"),str(prior),
                   str(args.project/"work/900q-score/base792")]
    spec = spec_from_file_location("measure",prior/"measure.py")
    measure = module_from_spec(spec)
    sys.modules["measure"] = measure
    spec.loader.exec_module(measure)
    from importlib.metadata import version
    from replay659 import FoldedRuntime, tape_digest, official_both
    if version("kickmix") != "1.0.0" or measure.sha(Path(measure.official.__file__)) != measure.VERIFIER_SHA:
        raise ValueError("KickMix or the official verifier differs from the pinned version")
    args.out.mkdir(parents=True,exist_ok=args.resume)
    print("RUN_DIRECTORY",args.out.resolve(),flush=True)
    normal = json.loads((args.receipts/"paired-ordinary.json").read_text(encoding="utf-8"))["after"]
    if len(normal) != 4 or any(r["panel"] != "ordinary" for r in normal):
        raise ValueError("expected four regular 256-shot batches")
    fixtures = [(dict(panel="ordinary",sample_seed=r["sample_seed"]),
                 measure.ordinary(int(r["sample_seed"])),int(r["measurement_seed"])) for r in normal]
    parent_archive = args.parent
    with ZipFile(BytesIO(github_file(BASE_ARCHIVE))) as archive:
        tape, alias, root = phases.read_shared_parent(parent_archive,HERE/"compact659-selected/two.log")
        reference, patches = merge(root,alias,tape,archive,REFERENCE)
    print("REFERENCE",REFERENCE,flush=True)

    proposed = args.out/"commutation-candidates.txt"
    scan(tape,proposed)
    sites, options = choose_sites(proposed,patches,args.min_span)
    print("SELECTED",len(sites),"from",options,"paid",sum(s.paid for s in sites),flush=True)
    if not sites:
        raise ValueError("the scan returned no nonoverlapping beneficial edits")
    candidate, edits, geometry = combine(tape,alias,root,reference,patches,sites)
    digest = tape_digest(candidate,alias)
    savings = sum(s.paid for s in sites)
    reduction = sum(s.saved_ops for s in sites)
    if candidate.num_qubits != 900 or len(candidate) > compact659.OP_LIMIT or candidate.num_bits > compact659.BIT_LIMIT:
        raise ValueError("the complete KMB exceeds a circuit limit")
    if (reference.counts.num_toffoli_like-candidate.counts.num_toffoli_like != savings or
            len(reference)-len(candidate) != reduction):
        raise ValueError("the physical counts differ from the certified reductions")
    build = dict(parent_sha256=phases.PARENT,comparison_sha256=REFERENCE,sha256=digest,
                 width=900,instructions=len(candidate),previous_instructions=len(reference),
                 static_paid=candidate.counts.num_toffoli_like,
                 previous_static_paid=reference.counts.num_toffoli_like,paid_saved=savings,
                 instructions_saved=reduction,variants=dict(Counter(s.mode for s in sites)),
                 sites=len(sites),paid_sites=sum(bool(s.paid) for s in sites),
                 max_span=max(s.span for s in sites),
                 max_paid_span=max((s.span for s in sites if s.paid), default=0),
                 minimum_clifford_span=args.min_span)
    build_path = args.out/"build.json"
    if args.resume and build_path.is_file():
        if json.loads(build_path.read_text(encoding="utf-8")) != build:
            raise ValueError("the resumed build differs from the measured SHA or counts")
    else:
        measure.json_write(build_path,build)
        measure.json_write(args.out/"selected.json",[vars(s) for s in sites])
    print("FULL_CANDIDATE",json.dumps(build),flush=True)

    engine = HERE/"native_multichart_gray.dll"
    def runtime(circuit):
        return FoldedRuntime(engine,circuit,scored_only=True,fuse_gray=True,extra_seams=True)
    if args.postcheck:
        metrics = ("input_sha256","measurement_seed","quantum_sha256","raw_phase_bits",
                   "value_bits","error_bits","mask","paid")
        stock = compact659.WORK/"dqi-315072/native_gray.dll"
        stock_family = lambda circuit: FoldedRuntime(stock,circuit,scored_only=False,fuse_gray=False)
        former = compact659.evaluate(reference,stock_family(reference),fixtures[:1],measure,1)[0]
        latter = json.loads((args.out/"unfused-ordinary.json").read_text(encoding="utf-8"))
        if any(former[k] != latter[k] for k in metrics):
            raise ValueError("the unfused parent and candidate disagree")
        ordinary = dict(shots=256,before=former,after=latter)
        measure.json_write(args.out/"unfused-paired.json",ordinary)
        context = SimpleNamespace(out=args.out,engine=engine,workers=args.workers)
        phases.audit_errors(context,reference,candidate,digest,measure,FoldedRuntime)
        errors = json.loads((args.out/"official-error-pairs.json").read_text(encoding="utf-8"))
        if any(row["introduced"] or row["corrected"] for row in errors):
            raise ValueError("the official errors changed under paired input and measurement seeds")
        print("POSTCHECK_NATIVE",json.dumps(dict(
            matched_error_batches=len(errors),
            per_shot_counts={op:[former["counts"][op]/256,latter["counts"][op]/256]
                             for op in ("CX","CCX","CCZ","HMR")})),flush=True)
        return
    target = runtime(candidate)
    ledger_file = args.out/"paired-ordinary.json"
    if args.resume and ledger_file.is_file():
        record = json.loads(ledger_file.read_text(encoding="utf-8"))
        if record["summary"]["sha256"] != digest or record["summary"]["parent_sha256"] != REFERENCE:
            raise ValueError("the resumed ordinary ledger has different tape hashes")
        before,after = record["before"],record["after"]
    else:
        before = compact659.evaluate(reference,runtime(reference),fixtures,measure,min(args.workers,4))
        after = compact659.evaluate(candidate,target,fixtures,measure,min(args.workers,4))
    keys = ("input_sha256","measurement_seed","quantum_sha256","raw_phase_bits",
            "value_bits","error_bits","mask")
    old_paid, new_paid = 0, 0
    for prev,new,known in zip(before,after,normal,strict=True):
        if any(prev[k] != new[k] or known[k] != prev[k] for k in keys) or prev["paid"] != known["paid"]:
            raise ValueError("the ordinary paired full-circuit state or phase differs")
        old_paid += prev["paid"]
        new_paid += new["paid"]
    shots = 256*len(after)
    summary = dict(shots=shots,parent_sha256=REFERENCE,sha256=digest,width=900,
                   parent_mean=old_paid/shots,mean_paid=new_paid/shots,
                   restoration_errors=sum(r["value"] for r in after),
                   phase_errors=sum(r["phase"] for r in after),
                   state_mismatches=0,raw_phase_mismatches=0)
    measure.json_write(ledger_file,dict(summary=summary,before=before,after=after))
    print("PAIRED_NATIVE",json.dumps(summary),flush=True)
    if not args.no_delta:
        path = args.out/f"GVQCC_900Q_{digest[:8]}_long_range_delta.zip"
        if args.resume and path.is_file():
            from apply_delta import apply_delta
            import zstandard as zstd
            with ZipFile(path) as archive,parent_archive.open("rb") as packed:
                with zstd.ZstdDecompressor(max_window_size=1<<30).stream_reader(packed) as stream:
                    if apply_delta(stream,lambda _:None,archive) != digest:
                        raise ValueError("the resumed delta does not rebuild the measured circuit")
        else:
            phases.save_delta(path,parent_archive,root,candidate,build,edits,geometry)
        print("SHA_VERIFIED_DELTA",path.resolve(),flush=True)

    if args.stock:
        stock = compact659.WORK/"dqi-315072/native_gray.dll"
        row = compact659.evaluate(candidate,FoldedRuntime(stock,candidate,scored_only=False,
                                                           fuse_gray=False),fixtures[:1],measure,1)[0]
        if any(row[k] != after[0][k] for k in keys) or row["paid"] != after[0]["paid"]:
            raise ValueError("the ordinary unfused Native check disagrees")
        measure.json_write(args.out/"unfused-ordinary.json",row)
        print("PAIRED_UNFUSED",row["paid"],flush=True)

    official_both(target,candidate,digest,args.out,args.workers,("","notebook-verification"),paid_limit=None)
    results = json.loads((args.out/"official.json").read_text(encoding="utf-8"))
    for result in results:
        if result["sha256"] != digest or result["shots"] != 102400:
            raise ValueError("the official ledger does not match the new KMB")
    print("OFFICIAL_COMPLETE",json.dumps(results),flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project",type=Path,help="Workspace with the pinned native verifier")
    parser.add_argument("out",type=Path)
    parser.add_argument("--parent",type=Path,default=ROOT/"outputs/GVQCC_900Q_7c92559a.kmb.zst")
    parser.add_argument("--receipts",type=Path,default=RECEIPTS)
    parser.add_argument("--workers",type=int,default=4)
    parser.add_argument("--min-span",type=int,default=8)
    parser.add_argument("--stock",action="store_true")
    parser.add_argument("--no-delta",action="store_true")
    parser.add_argument("--resume",action="store_true")
    parser.add_argument("--postcheck",action="store_true")
    run(parser.parse_args())
