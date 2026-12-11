"""Bind the native Chien sweep of 450f1500 to coherent phase weights."""

import argparse
from collections import Counter
from dataclasses import dataclass
import json
from pathlib import Path
import sys
from types import SimpleNamespace

import numpy as np

from integrate_polynomial_karatsuba import (ARCHIVE, BASE, BODY_START, ENGINE, PROJECT, ROOT,
                                            SEAMS, STEM, WIRING, map_boundaries, measure_module)
from phase_projection import read_rows, read_shared_parent


CELLS = ROOT / "work/norm900/baseline-phase-cells.tsv"


@dataclass(frozen=True)
class PhaseCell:
    start: int
    end: int
    phase: int
    rows: tuple
    amplitude: tuple
    mask: tuple
    locator: tuple
    work: tuple
    guard: int | None


def phase_cells(tape):
    old = np.loadtxt(CELLS, dtype=int)
    delta = ARCHIVE / (STEM + "_delta.zip")
    offset = SEAMS + BODY_START
    starts = (offset + int(old[0][0]) - 1000, offset + int(old[-1][1]) + 1000)
    cuts = map_boundaries(delta, starts)
    lo, hi = (cuts[coord] - SEAMS for coord in starts)
    op = tape.ops
    spots = np.flatnonzero(op[lo:hi] == 48) + lo
    matches = []
    for pc in spots.tolist():
        # Terminal CCZ of a 12-bit zero test, followed by ten X-basis
        # erasures using the same short-lived classical coin slot.
        tail = op[pc+1:pc+54]
        if (tuple(tail[:6]) == (17, 80, 17, 160, 17, 80) and
                np.count_nonzero(op[pc-35:pc] == 49) >= 10):
            matches.append(pc)
    if len(matches) != len(old)-1 or len(spots) != len(old):
        raise ValueError(f"Expected {len(old)-1} standard native zero tests, found {len(matches)}")
    matches.insert(0,int(spots[0]))
    ranges = [(pc-175, pc+125) for pc in matches]
    geometry = tape.geometry([x for pair in ranges for x in pair])
    for index,((start, stop), pc) in enumerate(zip(ranges, matches, strict=True)):
        row = tuple(read_rows(tape, start, stop, geometry))
        pivot = pc-start
        if index == 0:
            enter = pivot-22
            leave = pivot+32
            guard = None
        else:
            enter = next(j for j in range(pivot-1, -1, -1) if row[j][0] == 129)
            leave = next(j for j in range(pivot+1, len(row)) if row[j][0] == 1)
            guard = row[enter][5]
        root = tuple(dict.fromkeys(g[1] for g in row[enter:pivot] if g[0] == 17))
        work = tuple(g[3] for g in row[enter:pivot] if g[0] == 49)
        amplitude_port = row[pivot][3]
        left = enter
        while left and row[left-1][0] == 161 and row[left-1][2] == amplitude_port:
            left -= 1
        right = leave + 1
        while right < len(row) and row[right][0] == 161 and row[right][2] == amplitude_port:
            right += 1
        routing = row[left:enter]
        amplitude = (amplitude_port, *(g[1] for g in routing))
        mask = tuple(g[5] for g in routing)
        if (len(root) != 12 or len(work) != 10 or len(amplitude) != 12 or
                len(set((*amplitude, *root, *work))) != 34 or
                routing != tuple(reversed(row[leave+1:right]))):
            raise ValueError(f"Bad native phase word at {pc}")
        yield PhaseCell(start+left, start+right, pc, row[left:right], amplitude, mask, root, work, guard)


def read(tape, lo, hi, geometry):
    return tuple(tape.planes[j+1][geometry[lo][j]:geometry[hi][j]] for j in range(9))


def probe(tape, alias, base, offsets):
    from replay659 import Circuit, Ops, Piece, small

    boundaries = [0, *(p for p, _ in offsets)]
    geometry = tape.geometry(boundaries)
    depth = 0
    result = list(base.pieces[:-1])
    cursor, wire = 0, 900
    for pc, wires in offsets:
        part = read(tape, cursor, pc, geometry)
        depth += part[0].tobytes().count(129) - part[0].tobytes().count(1)
        result.append(Piece("decoder probe prefix", part, False))
        emit = Ops()
        for q in wires:
            emit.op(33, q, wire)
            wire += 1
        result.append(small("probe quantum values", emit, False))
        cursor = pc
    end = Ops()
    for _ in range(depth):
        end.pop()
    result.append(small("probe close", end, False))
    clone = SimpleNamespace(**vars(alias))
    clone.h = (alias.h[0], wire, *alias.h[2:])
    return Circuit(clone, result, {}, base.num_bits)


def inspect(tape, alias, base, cells, out):
    import kickmix as km
    from replay659 import FoldedRuntime

    measure = sys.modules["measure"]
    selected = [cells[i] for i in (0,1,2,5,22,130,1023,2010,3001,4024,4025)]
    samples = [(cell.phase,tuple(range(900))) for cell in selected]
    circuit = probe(tape, alias, base, samples)
    runtime = FoldedRuntime(ENGINE,circuit,scored_only=True,fuse_gray=True,extra_seams=True)
    sw,mw,_ = measure.official.validate_registers(base,measure.SPEC)
    observations = []
    for seed in (202612070832,202612070933,202612071425,202612111512):
        sy, m, _ = measure.ordinary(seed)
        sim = runtime.Simulator(batch_size=256,debug_print=False,counting_operations=True,seed=1230401)
        sim.use_same_registers_as(circuit)
        sim.write_across_shots(km.array(sw),measure.bits_low_memory(sy,12))
        sim.write_across_shots(km.array(mw),measure.bits_low_memory(m,12))
        sim.do(circuit)
        observations.append(sim.q[900:].reshape(len(samples),900,32).copy())
    union = np.bitwise_or.reduce(np.asarray(observations),axis=(0,3))
    report = []
    for x,cell in zip(union,selected,strict=True):
        zeros = np.flatnonzero(x==0).tolist()
        report.append(dict(phase=cell.phase, locator=cell.locator, amplitude=cell.amplitude,
                           clean_candidates=zeros, work=cell.work))
    out.mkdir(parents=True,exist_ok=True)
    measure.json_write(out/"phase-weight-wires.json",dict(sha256=BASE,sites=len(cells),samples=1024,
                       common_clean=sorted(set.intersection(*(set(r["clean_candidates"]) for r in report))),
                       selected=report))
    print(json.dumps(dict(root_tests=len(cells),points=len(report),
                          root_guard_histogram=dict(Counter(len(set(c.locator)) for c in cells)),
                          common_clean=sorted(set.intersection(*(set(r["clean_candidates"]) for r in report))))),
          flush=True)


def emit_weight_phase(cell, private):
    """Use the zero test itself as a quantum control of each public mask bit."""
    from replay659 import Ops, small

    if cell.guard is None:
        return emit_first_weight(cell)
    enter = next(i for i,row in enumerate(cell.rows) if row[0]==129)
    leave = next(i for i,row in enumerate(cell.rows) if row[0]==1)
    old = cell.rows[enter+1:leave]
    coins = [row[4] for row in old if row[0]==80]
    resets = [row[1] for row in old if row[0]==18]
    if len(coins)!=10 or len(set(coins))!=1 or len(resets)<2:
        raise ValueError("The original X-measurement schedule is not supported")
    allowed = {17,18,48,49,80,160}
    if {row[0] for row in old}-allowed:
        raise ValueError("The new phase would remove an unrelated operation")

    emit = Ops()
    emit.push(cell.guard)
    d,w = cell.locator,cell.work
    for q in d:
        emit.op(17,q)

    draws = 0
    def erasure(src, left, right, third=None):
        nonlocal draws
        draws += 1
        # Keep the original visible measurement bit equal to the tenth draw.
        # Replace an existing reset of a clean work wire with the extra draw.
        bit = coins[0] if draws==len(coins) else private
        emit.op(80,src,m=bit)
        if third is None:
            emit.op(160,left,right,c=bit)
        else:
            emit.op(176,left,right,third,c=bit)

    emit.op(49,d[0],d[1],w[0])
    emit.op(49,w[0],d[2],w[1])
    erasure(w[0],d[0],d[1])
    for i in range(2,10):
        emit.op(49,w[i-1],d[i+1],w[i])
    emit.op(49,w[9],d[11],w[0])

    # For this evaluation point the effective weight is
    # (1 + nonzero(D(a))) times every bit of the routed public dual word.
    # Apply that word to the live polynomial evaluation without storing it.
    emit.op(32,w[0],cell.amplitude[0])
    for q,mask in zip(cell.amplitude[1:],cell.mask,strict=True):
        emit.op(160,w[0],q,c=mask)

    erasure(w[0],w[9],d[11])
    for i in range(9,1,-1):
        erasure(w[i],w[i-1],d[i+1])
    erasure(w[1],d[0],d[1],d[2])
    for q in reversed(d):
        emit.op(17,q)
    for q in resets[:len(coins)+len(resets)-draws]:
        emit.op(18,q)
    emit.set(private)
    emit.pop()
    return small("coherent root-weighted polynomial phase",emit,False)


def emit_first_weight(cell):
    from replay659 import Ops, small

    n = len(cell.mask)
    phase = cell.phase-cell.start
    prefix = cell.rows[n:phase]
    suffix = cell.rows[phase+1:-n]
    if len(prefix)!=22 or len(suffix)!=32:
        raise ValueError("Unexpected unguarded root test")
    emit = Ops()
    for row in (*prefix,*cell.rows[:n],cell.rows[phase],*cell.rows[-n:],*suffix):
        emit.op(*row)
    return small("factored root weight with the original measurement count",emit,False)


def sections(tape, alias, base, replacements, width):
    from replay659 import Circuit, Piece

    bounds = [0,len(tape.ops),*(p for a,b,_ in replacements for p in (a,b))]
    geometry = tape.geometry(bounds)
    pieces = list(base.pieces[:-1])
    cursor = 0
    for a,b,new in replacements:
        if a<cursor:
            raise ValueError("Overlapping phase weight rewrites")
        pieces.append(Piece("decoder",read(tape,cursor,a,geometry),False))
        pieces.append(new)
        cursor = b
    pieces.append(Piece("decoder",read(tape,cursor,len(tape.ops),geometry),False))
    return Circuit(alias,pieces,{},width=width),geometry


def replay_failures(base, candidate, sha, out, workers):
    import compact659
    from integrate_long_range import STATE_KEYS
    from phase_projection import audit_errors
    from replay659 import FoldedRuntime

    measure = sys.modules["measure"]
    settings = SimpleNamespace(out=out, engine=ENGINE, workers=workers)
    audit_errors(settings,base,candidate,sha,measure,FoldedRuntime)
    own = json.loads((out/"official-error-pairs.json").read_text(encoding="utf-8"))
    before = json.loads((ARCHIVE/"official-failures-paired.json").read_text(encoding="utf-8"))["after"]
    fixtures = [(dict(salt=row["salt"],start=row["start"],sample_seed=row["sample_seed"]),
                 measure.ordinary(int(row["sample_seed"])),int(row["measurement_seed"])) for row in before]
    runtime = FoldedRuntime(ENGINE,candidate,scored_only=True,fuse_gray=True,extra_seams=True)
    after = compact659.evaluate(candidate,runtime,fixtures,measure,workers)
    for a,b in [*((item["before"],item["after"]) for item in own),*zip(before,after,strict=True)]:
        if any(a[k]!=b[k] for k in (*STATE_KEYS,"phase","value")):
            raise ValueError("A full-circuit diagnostic changes a parent outcome")
    measure.json_write(out/"parent-official-error-pairs.json",dict(parent=before,candidate=after))
    print("Official error batches retained in both circuits",len(own),len(after),flush=True)


def change(tape, alias, base, sites, out, workers, official, trial, audit):
    import compact659
    from integrate_long_range import STATE_KEYS
    from replay659 import FoldedRuntime, official_both, tape_digest
    from phase_projection import save_delta

    measure = sys.modules["measure"]
    out.mkdir(parents=True,exist_ok=True)
    spans = sites[:trial] if trial else sites
    edits = [(cell.start,cell.end,emit_weight_phase(cell,base.num_bits)) for cell in spans]
    candidate, geometry = sections(tape,alias,base,edits,base.num_bits+1)
    sha = tape_digest(candidate,alias)
    build = dict(sha256=sha,parent_sha256=BASE,width=candidate.num_qubits,
                 instructions=len(candidate),classical_bits=candidate.num_bits,
                 static_paid=candidate.counts.num_toffoli_like,
                 parent_static_paid=base.counts.num_toffoli_like,rewritten_cells=len(spans))
    if build["width"]!=900 or len(candidate)>compact659.OP_LIMIT:
        raise ValueError("The full circuit exceeds a competition limit")
    measure.json_write(out/"build.json",build)
    print("BUILD",json.dumps(build),flush=True)
    prior = json.loads((ARCHIVE/"paired.json").read_text(encoding="utf-8"))["candidate"]
    fixtures = [(dict(panel="ordinary",sample_seed=row["sample_seed"]),
                 measure.ordinary(int(row["sample_seed"])),int(row["measurement_seed"])) for row in prior]
    runtime = FoldedRuntime(ENGINE,candidate,scored_only=True,fuse_gray=True,extra_seams=True)
    result = compact659.evaluate(candidate,runtime,fixtures,measure,min(workers,4))
    disagreements = [[key for key in STATE_KEYS if a[key]!=b[key]]
                     for a,b in zip(prior,result,strict=True)]
    means = [sum(r["paid"] for r in rows)/1024 for rows in (prior,result)]
    measure.json_write(out/"paired.json",
                       dict(sha256=sha,parent_sha256=BASE,shots=1024,paid=means,
                            disagreements=disagreements,parent=prior,candidate=result))
    print("PAIR",means,disagreements,flush=True)
    if any(disagreements):
        raise ValueError("The root-weighted polynomial differs on matched outputs")
    if trial:
        return
    zst = out/f"GVQCC_900Q_{sha[:8]}_coherent_locator_weight.kmb.zst"
    if not zst.exists() and tape_digest(candidate,alias,zst)!=sha:
        raise ValueError("KMB serialization changed")
    delta = out/f"GVQCC_900Q_{sha[:8]}_coherent_locator_weight_delta.zip"
    if not delta.exists():
        save_delta(delta,ROOT/"outputs"/(STEM+".kmb.zst"),base,candidate,build,edits,geometry)
    if official:
        official_both(runtime,candidate,sha,out,workers,("","notebook-verification"),paid_limit=None)
    if audit:
        replay_failures(base,candidate,sha,out,min(workers,4))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out",type=Path)
    parser.add_argument("--project",type=Path,default=PROJECT)
    parser.add_argument("--emit",action="store_true")
    parser.add_argument("--trial",type=int)
    parser.add_argument("--official",action="store_true")
    parser.add_argument("--audit",action="store_true")
    parser.add_argument("--workers",type=int,default=8)
    args = parser.parse_args()
    measure_module(args.project)
    tape,alias,base = read_shared_parent(ROOT/"outputs"/(STEM+".kmb.zst"),WIRING,
                                        expected_sha=BASE,expected_bytes=None)
    sites = list(phase_cells(tape))
    if args.emit:
        change(tape,alias,base,sites,args.out,args.workers,args.official,args.trial,args.audit)
    else:
        inspect(tape,alias,base,sites,args.out)
