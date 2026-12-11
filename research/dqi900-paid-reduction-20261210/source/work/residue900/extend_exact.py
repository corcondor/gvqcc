"""Keep the verified decoder and offer another cheap projective chart."""

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import sys

import numpy as np

from reuse_full import STATE, archive


def combine(builder, exact, keys, blocks):
    from compact_charts import Circuit, Piece

    alternate = builder.circuit(keys,blocks)
    body = next(i for i,p in enumerate(alternate.pieces) if p is builder.body)
    original = next(p for p in exact.pieces if p.name == 'corrected decoder')
    base, new = builder.tape.num_bits, exact.num_bits
    adapted = []
    for index, piece in enumerate(alternate.pieces):
        if index == body:
            adapted.append(original)
            continue
        if piece is builder.exact:
            adapted.append(piece)
            continue
        planes = list(piece.planes)
        for column in (7,8):
            old = np.frombuffer(planes[column],dtype='<u4')
            high = (old & 0x7fffffff)>=base
            if np.any(high):
                copied = old.copy()
                copied[high] += new-base
                planes[column] = memoryview(copied).cast('B')
        adapted.append(Piece(piece.name,tuple(planes),piece.classical))
    return Circuit(builder.tape,adapted,{},new+max(0,len(keys)-2))


def run(args):
    sys.path.insert(0,str(args.source.resolve()))
    from compact_charts import Builder, FoldedRuntime, PARENT, PARENT_FILE, measure, official_both, read_parent, tape_digest
    from phase_connector_audit import DELTA_SHA, ENGINE, SHA, SOURCE
    from transfer_command_reduction import read_delta, verified_delta

    args.out.mkdir(parents=True,exist_ok=True)
    builder = Builder(read_parent(PARENT_FILE))
    original = builder.circuit((0,-1),(4096,4096))
    if tape_digest(original,builder.tape)!=PARENT:
        raise ValueError('parent reconstructed incorrectly')
    info, deltas = read_delta((SOURCE/'reconstruction.zip').read_bytes(),DELTA_SHA,SHA)
    exact = verified_delta(builder,original,info,deltas)
    if tape_digest(exact,builder.tape)!=SHA:
        raise ValueError('exact reference reconstructed incorrectly')
    del original
    make = lambda c: FoldedRuntime(ENGINE,c,scored_only=True,fuse_gray=True,extra_seams=True)
    q,m,a=measure.official.validate_registers(exact,measure.SPEC)
    interface=measure.km.array(q),measure.km.array(m),a
    source=sum([measure.read_lines(SOURCE/f'{salt}.jsonl')[:args.batches] for salt in ('default','notebook')],[])

    def evaluate(circuit):
        runtime = make(circuit)
        def single(old):
            content=measure.ordinary(int(old['sample_seed']))
            params=dict(sample_seed=old['sample_seed'],measurement_seed=old['measurement_seed'],start=old['start'])
            result=measure.raw_batch(runtime,circuit,interface,*content,int(old['measurement_seed']),capture_state=True)
            return params | result
        with ThreadPoolExecutor(max_workers=2) as pool:
            return list(pool.map(single,source))

    reference = evaluate(exact)
    if any(a[k]!=b[k] for a,b in zip(reference,source,strict=True) for k in ('paid','phase','value')):
        raise ValueError('reference differs from the existing official batches')
    cases=[]
    winner=None
    if args.profiles:
        profiles=[(tuple(p[0]),tuple(p[1])) for p in json.loads(args.profiles.read_text(encoding='utf-8'))]
    else:
        profiles = [((0,key),(4096,4096)) for key in args.coordinates] if args.two else [
            ((0,-1,key),(4096,min(256,block),block)) for key in args.coordinates for block in args.blocks]
    for keys,blocks in profiles:
            candidate=combine(builder,exact,keys,blocks)
            if len(candidate)>268435456 or candidate.num_bits>699050 or candidate.num_qubits!=900:
                cases.append(dict(coordinates=keys,blocks=blocks,ops=len(candidate),bits=candidate.num_bits,oversize=True))
                print('LIMIT',keys,blocks,len(candidate),flush=True)
                continue
            matched=evaluate(candidate)
            differences=Counter(k for b,c in zip(reference,matched,strict=True) for k in STATE if b[k]!=c[k])
            record=dict(coordinates=keys,blocks=blocks,ops=len(candidate),bits=candidate.num_bits,
                        shots=len(source)*256,paid_before=sum(y['paid'] for y in reference)/256/len(reference),
                        paid_after=sum(y['paid'] for y in matched)/256/len(matched),
                        value_errors=sum(y['value'] for y in matched),phase_errors=sum(y['phase'] for y in matched),
                        differences=dict(differences),reference=reference,candidate=matched)
            cases.append(record)
            print('PAIRED',keys,blocks,record['paid_before'],record['paid_after'],dict(differences),flush=True)
            if differences or record['paid_after']>=record['paid_before']:
                continue
            if winner is None or record['paid_after']<winner[0]['paid_after']:
                winner=(record,candidate)
    measure.json_write(args.out/'probe.json',{'reference':SHA,'cases':cases})
    if winner is None:
        raise ValueError('no candidate with lower matched paid and identical results under the competition limits')
    record,candidate=winner
    digest=tape_digest(candidate,builder.tape)
    result=dict(sha256=digest,reference_sha256=SHA,qubits=900,instructions=len(candidate),
                static_paid=candidate.counts.num_toffoli_like,experiment=record)
    if args.kmb:
        result['archive']=archive(candidate,builder.tape,args.out,digest)
    measure.json_write(args.out/'build.json',result)
    print('FULL',digest,len(candidate),flush=True)
    if args.official:
        official_both(make(candidate),candidate,digest,args.out,args.workers,('', 'notebook-verification'),paid_limit=None)


if __name__ == '__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('source',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('--coordinates',type=int,nargs='+',default=[137,7])
    p.add_argument('--blocks',type=int,nargs='+',default=[128,256])
    p.add_argument('--two',action='store_true')
    p.add_argument('--profiles', type=Path)
    p.add_argument('--batches',type=int,default=2)
    p.add_argument('--workers',type=int,default=3)
    p.add_argument('--kmb',action='store_true')
    p.add_argument('--official',action='store_true')
    run(p.parse_args())
