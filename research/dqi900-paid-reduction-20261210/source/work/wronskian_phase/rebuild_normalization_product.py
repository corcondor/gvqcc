"""Regenerate the full nine-window normalization of the live 900Q decoder."""

import argparse
from dataclasses import dataclass
from hashlib import sha256
import json
from pathlib import Path
from zipfile import ZipFile

import zstandard

from half_bezout_karatsuba import zip_operations
from integrate_long_range import STATE_KEYS
from integrate_polynomial_karatsuba import (ARCHIVE, BASE, BODY_START, ENGINE, PROJECT, ROOT,
                                           SEAMS, STEM, WIRING, active_cut, map_boundaries,
                                           measure_module)
from locator_sweep_weights import sections
from normalization_block_inputs import ENDS, START, WORK
from phase_projection import read_rows, read_shared_parent, save_delta
from polynomial_karatsuba import Basis, bits, dual_vectors, parity_sum


WIDTH = 900
ONE = 1 << WIDTH
WINDOWS = (*ENDS, (17732621,17742569), (17749365,17754779))


@dataclass
class AffineProduct:
    affine_rows: list
    products: tuple
    offsets: int


def view(rows):
    frame=[1<<q for q in range(WIDTH)]
    values=[0]*WIDTH
    effects=[]
    for op,a,b,t,*_ in rows:
        if op==33:
            frame[b]^=frame[a]
            values[b]^=values[a]
        elif op==34:
            frame[a],frame[b]=frame[b],frame[a]
            values[a],values[b]=values[b],values[a]
        elif op==17:
            frame[a]^=ONE
        elif op==49:
            if values[a] or values[b]:
                raise ValueError('A normalization product reads an earlier result')
            effects.append((frame[a],frame[b]))
            values[t]^=1<<(len(effects)-1)
        else:
            raise ValueError(f'Unexpected gate in a value-only window {op}')
    outputs=[0]*len(effects)
    for q,v in enumerate(values):
        for i in bits(v):
            outputs[i]^=1<<q
    terms=tuple((a,b,c) for (a,b),c in zip(effects,outputs,strict=True) if c)
    return AffineProduct(frame,terms,sum((r>>WIDTH)<<j for j,r in enumerate(frame)))


def polynomial_coefficients(tensor):
    linear=tensor.affine_rows.copy()
    square={}
    for a,b,w in tensor.products:
        for i in bits(a):
            for j in bits(b):
                if i==j or max(i,j)==WIDTH:
                    for q in bits(w):
                        linear[q]^=1<<min(i,j)
                else:
                    key=(min(i,j),max(i,j))
                    square[key]=square.get(key,0)^w
    return linear,{k:v for k,v in square.items() if v}


def local_basis(block):
    spans=(Basis(),Basis(),Basis())
    for a,b,c in block:
        for value,span in zip((a,b,c),spans,strict=True):
            span.add(value)
    return spans


def tiny_tensor(block, basis):
    return tuple(tuple(span.coordinates(w) for span,w in zip(basis,row,strict=True)) for row in block)


def jet_kernel(terms, alternative):
    normalized=[]
    for a,b,c in terms:
        if (a&(ONE-1))>>48:
            a,b=b,a
        normalized.append((a,b,c))
    out=[]
    upgraded=0
    for j in range(0,252,18):
        old=normalized[j:j+18]
        basis=local_basis(old)
        intrinsic=tiny_tensor(old,basis)
        dimension=tuple(len(b.vectors) for b in basis)
        if dimension!=(6,6,9):
            raise ValueError(f'Unexpected two-coefficient product dimension {dimension}')
        if alternative:
            expected,candidate=alternative
            if tuple(sorted(intrinsic))!=expected:
                raise ValueError('The smaller product does not match the exact active basis')
            out.extend(tuple(parity_sum(span.vectors,w) for span,w in zip(basis,row,strict=True))
                       for row in candidate)
            upgraded+=1
        else:
            # The three coefficient products are independent additions. Route
            # their leaf groups together in the final output frame.
            out.extend([*old[:6],*old[12:18],*old[6:12]])
    return tuple([*out,*normalized[252:]]),upgraded


def lift_terms(terms, view):
    one=ONE-1
    dual=dual_vectors([r&one for r in view.affine_rows])
    inverse=tuple(sum((col>>i&1)<<j for j,col in enumerate(dual)) for i in range(WIDTH))
    def control(word):
        value=parity_sum(inverse,word&one)
        return value | ((((value&view.offsets).bit_count()&1) ^ (word>>WIDTH))<<WIDTH)
    converted=tuple((control(a),control(b),w) for a,b,w in terms)
    for j,(a,b,_) in enumerate(converted):
        if any(((a&w).bit_count()|(b&w).bit_count())&1 for _,_,w in converted[:j+1]):
            raise ValueError('The product target overlaps a later input parity')
    return converted


def xor_into(emit,word,support):
    w=word&(ONE-1)
    if not w:
        if word&ONE:
            for q in bits(support):
                emit.op(17,q)
        return
    for b in bits(support):
        for q in bits(w):
            emit.op(33,q,b)
        if word&ONE:
            emit.op(17,b)


def add_term(emit,a,b,w):
    variable=ONE-1
    x,y=a&variable,b&variable
    if not x or not y or x==y:
        if x==y:
            if a==b:
                xor_into(emit,a,w)
        elif (b if x else a)&ONE:
            xor_into(emit,a if x else b,w)
        return
    p=next(bits(x))
    saved=bool(y>>p&1)
    rhs=y^x if saved else y
    q=next(bits(rhs))
    rows=[(i,p) for i in bits(x^(1<<p))]+[(i,q) for i in bits(rhs^(1<<q))]
    if saved:
        rows.append((p,q))
    result=w
    for i,j in rows:
        emit.op(33,i,j)
        if result>>i&1:
            result^=1<<j
    if result>>p&1 or result>>q&1:
        raise ValueError('The new product writes into an active control')
    if a&ONE:emit.op(17,p)
    if b&ONE:emit.op(17,q)
    t=next(bits(result))
    fans=[(t,i) for i in bits(result^(1<<t))]
    for i,j in fans:
        emit.op(33,i,j)
    emit.op(49,p,q,t)
    for i,j in reversed(fans):
        emit.op(33,i,j)
    if b&ONE:emit.op(17,q)
    if a&ONE:emit.op(17,p)
    for i,j in reversed(rows):
        emit.op(33,i,j)


def replace_window(rows,index,alternative):
    from replay659 import Ops, small

    old=view(rows)
    terms,better=jet_kernel(old.products,alternative) if index<7 else (old.products,0)
    converted=lift_terms(terms,old)
    emit=Ops()
    for row in rows:
        if row[0]!=49:
            emit.op(*row)
    for a,b,w in converted:
        add_term(emit,a,b,w)
    piece=small('coefficient product and terminal projection',emit,False)
    new=view(zip_operations(piece))
    original_map,replacement_map=map(polynomial_coefficients,(old,new))
    if original_map!=replacement_map:
        raise ValueError(f'The acquired normalization output changes at product {index}')
    return piece,dict(old_paid=len(old.products),new_paid=len(new.products),
                      verified_quadratic_pairs=len(original_map[1]),linear_wires=len(original_map[0]),
                      subproducts_with_lower_rank=better)


def ratio(tape, alternative):
    coords={j:SEAMS+BODY_START+j for a,b in WINDOWS for j in (a-90,a,b,b+110)}
    coords[START]=SEAMS+BODY_START+START
    edited=map_boundaries(ARCHIVE/(STEM+'_delta.zip'),coords.values())
    locations={a:edited[b]-SEAMS for a,b in coords.items()}
    shapes=tape.geometry(locations.values())
    report=[]
    patches=[]
    for i,(first,last) in enumerate(WINDOWS):
        lo,hi=locations[first-90],locations[last+110]
        a,b,rows=active_cut(list(read_rows(tape,lo,hi,shapes)),lo,locations[first],locations[last])
        piece,result=replace_window(rows,i,alternative)
        patches.append((a,b,piece))
        report.append(dict(start=a,end=b,**result))
        print('Normalization product',i+1,result,flush=True)
    return patches,report


def add_right_preparation(tape,patches):
    from emit_normalization_right import prefix_piece

    trace=json.loads((WORK/'normalization-block-inputs.json').read_text(encoding='utf-8'))
    if trace['sha256']!=BASE:
        raise ValueError('The right polynomials are not bound to the exact parent')
    before,after=trace['start'],patches[0][0]
    cuts=tape.geometry([before,after])
    preparation,geometry=prefix_piece(list(read_rows(tape,before,after,cuts)))
    patches.insert(0,(before,after,preparation))
    print('Right polynomials',geometry['left_words'],geometry['right_words'],
          'physical work',geometry['workspace'],'paid',geometry['new_paid'],flush=True)
    return geometry


def store_exact(candidate, alias, expected, destination):
    temporary=destination.with_suffix('.zst.partial')
    digest=sha256()
    with temporary.open('wb') as sink:
        with zstandard.ZstdCompressor(level=3).stream_writer(sink,closefd=False) as compressed:
            def emit(data):
                digest.update(data)
                compressed.write(data)
            candidate.serialize(alias,emit)
    if digest.hexdigest()!=expected:
        raise ValueError('The written KMB does not match the verified candidate')
    temporary.replace(destination)


def generate(args):
    measure=measure_module(PROJECT)
    import compact659
    from replay659 import FoldedRuntime, official_both, tape_digest

    def tensor_txt(path):
        return tuple(tuple(map(int,line.split())) for line in path.read_text(encoding='utf-8').splitlines() if line)
    alternative=None
    if args.short_tensor:
        alternative=(tensor_txt(WORK/'gf8-jet-exact.txt'),tensor_txt(args.short_tensor))
    parent_path=ROOT/'outputs'/(STEM+'.kmb.zst')
    tape,alias,base=read_shared_parent(parent_path,WIRING,expected_sha=BASE,expected_bytes=None)
    if args.resume:
        from long_range_products import merge

        build=json.loads((args.out/'build.json').read_text(encoding='utf-8'))
        sha=build['sha256']
        delta=args.out/f'GVQCC_900Q_{sha[:8]}_normalization_product_delta.zip'
        with ZipFile(delta) as archive:
            candidate,_=merge(base,alias,tape,archive,sha,parent_sha=BASE)
        result=args.out/f'GVQCC_900Q_{sha[:8]}_normalization_product.kmb.zst'
        if not args.skip_binary and not result.is_file():
            store_exact(candidate,alias,sha,result)
        if args.official:
            runtime=FoldedRuntime(ENGINE,candidate,scored_only=True,fuse_gray=True,extra_seams=True)
            official_both(runtime,candidate,sha,args.out,args.workers,('','notebook-verification'),paid_limit=None)
        if args.audit:
            from locator_sweep_weights import replay_failures

            replay_failures(base,candidate,sha,args.out,min(2,args.workers))
        return
    if args.reuse_products:
        from long_range_products import merge

        with ZipFile(args.reuse_products) as archive:
            documents=json.loads(archive.read('manifest.json'))
            _,edits=merge(base,alias,tape,archive,documents['sha256'],parent_sha=BASE)
        report=documents['windows']
        if len(edits)!=len(WINDOWS) or len(report)!=len(WINDOWS):
            raise ValueError('The archived replacement does not cover all nine products')
    else:
        edits,report=ratio(tape,alternative)
    right=add_right_preparation(tape,edits) if args.right_polynomials else None
    candidate,geometry=sections(tape,alias,base,edits,base.num_bits)
    sha=tape_digest(candidate,alias)
    if candidate.num_qubits!=900 or len(candidate)>compact659.OP_LIMIT:
        raise ValueError('The full KMB is outside the width or instruction limit')
    before=json.loads((ARCHIVE/'paired.json').read_text(encoding='utf-8'))['candidate']
    settings=[(dict(panel='ordinary',sample_seed=r['sample_seed']),
               measure.ordinary(int(r['sample_seed'])),int(r['measurement_seed'])) for r in before]
    runtime=FoldedRuntime(ENGINE,candidate,scored_only=True,fuse_gray=True,extra_seams=True)
    after=compact659.evaluate(candidate,runtime,settings,measure,min(args.workers,4))
    mismatch=[[k for k in STATE_KEYS if a[k]!=b[k]] for a,b in zip(before,after,strict=True)]
    if any(mismatch):
        raise ValueError(f'The full-circuit results changed in {mismatch}')
    average=[sum(r['paid'] for r in rows)/1024 for rows in (before,after)]
    args.out.mkdir(parents=True,exist_ok=True)
    build=dict(sha256=sha,parent_sha256=BASE,width=candidate.num_qubits,
               instructions=len(candidate),static_paid=candidate.counts.num_toffoli_like,
               classical_bits=candidate.num_bits,windows=report)
    if right is not None:
        build['right_polynomials']=right
    measure.json_write(args.out/'build.json',build)
    measure.json_write(args.out/'paired.json',dict(sha256=sha,parent_sha256=BASE,shots=1024,
                   paid=average,mismatches=mismatch,parent=before,candidate=after))
    print('Full KMB',sha,len(candidate),'paired paid',average,flush=True)
    delta=args.out/f'GVQCC_900Q_{sha[:8]}_normalization_product_delta.zip'
    if not delta.exists():
        save_delta(delta,parent_path,base,candidate,build,edits,geometry)
    result=args.out/f'GVQCC_900Q_{sha[:8]}_normalization_product.kmb.zst'
    if not args.skip_binary:
        store_exact(candidate,alias,sha,result)
    if args.official:
        official_both(runtime,candidate,sha,args.out,args.workers,('','notebook-verification'),paid_limit=None)
    if args.audit:
        from locator_sweep_weights import replay_failures

        replay_failures(base,candidate,sha,args.out,min(2,args.workers))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('out',type=Path)
    parser.add_argument('--short-tensor',type=Path)
    parser.add_argument('--official',action='store_true')
    parser.add_argument('--audit',action='store_true')
    parser.add_argument('--resume',action='store_true')
    parser.add_argument('--skip-binary',action='store_true')
    parser.add_argument('--right-polynomials',action='store_true')
    parser.add_argument('--reuse-products',type=Path)
    parser.add_argument('--workers',type=int,default=6)
    generate(parser.parse_args())
