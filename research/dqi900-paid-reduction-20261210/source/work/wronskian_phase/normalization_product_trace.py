"""Trace paid products and measurement-dependent terms through the complete normalizer."""

import argparse
from collections import Counter
from pathlib import Path
import json

from integrate_polynomial_karatsuba import (ARCHIVE, BASE, BODY_START, PROJECT, ROOT, SEAMS,
                                           STEM, WIRING, map_boundaries, measure_module)
from normalization_block_inputs import START, WORK, rank
from normalization_seam import locus
from phase_projection import read_rows, read_shared_parent
from polynomial_karatsuba import bits, parity_sum


WIDTH = 900
CONSTANT = 1<<WIDTH
LAST = 17754780
COUNTS = (282,282,282,282,282,282,282,237,126)


def positions(tape,delta):
    jumps=(START,LAST,19107119)
    absolute={a:SEAMS+BODY_START+a for a in jumps}
    changes=map_boundaries(delta,absolute.values())
    return {a:changes[b]-SEAMS for a,b in absolute.items()}


def read_column_forms(pullback):
    columns=[int(row,16) for row in pullback]
    rows=[0]*max(row.bit_length() for row in columns)
    for j,column in enumerate(columns):
        for bit in bits(column):
            rows[bit] ^= 1<<j
    return rows


def trace(tape,lo,hi,scratch):
    geometry=tape.geometry([lo,hi])
    state=[1<<q if q not in scratch else 0 for q in range(WIDTH)]
    state.append(CONSTANT)
    terms=[]
    seen={}
    measured={}
    classical=0
    op_counts=Counter()
    erasures=[]
    paid_controls=[]
    affine=CONSTANT-1

    def formal(key,pc,gate):
        if key not in seen:
            seen[key]=len(terms)
            terms.append(dict(pc=pc,op=gate,left=key[0],right=key[1]))
        return 1 << (WIDTH+1+seen[key])

    for pc,(op,a,b,t,m,c) in enumerate(read_rows(tape,lo,hi,geometry),lo):
        op_counts[op]+=1
        if op==33:
            state[b] ^= state[a]
        elif op==34:
            state[a],state[b]=state[b],state[a]
        elif op==17:
            state[a] ^= CONSTANT
        elif op in (18,80):
            if op==80:
                measured[m]=pc
                erasures.append((pc,a,m,state[a]))
            state[a]=0
        elif op==49:
            x,y=state[a],state[b]
            paid_controls.append((pc,x,y))
            if x==y:
                state[t] ^= x
            elif (x^y)==CONSTANT:
                continue
            elif x and y:
                p,q=sorted((x&affine,y&affine)) if (x|y)<=2*CONSTANT-1 else sorted((x&~CONSTANT,y&~CONSTANT))
                if p and q:
                    state[t] ^= formal((p,q),pc,op)
                if x&CONSTANT:
                    state[t] ^= y&~CONSTANT
                if y&CONSTANT:
                    state[t] ^= x&~CONSTANT
                if x&y&CONSTANT:
                    state[t] ^= CONSTANT
        elif op==161 and state[a]:
            classical_var=(c,measured.get(c),classical)
            state[b] ^= formal((state[a],classical_var),pc,op)
        elif op in (64,194):
            classical+=1
        elif op in (32,65,66,144,160,176):
            continue
        elif op!=161:
            raise ValueError(f"Unsupported opcode {op} at {pc}")
    return state,terms,paid_controls,erasures,op_counts


def output_map(rows,state):
    expressions=[parity_sum(state,w) for w in rows]
    columns={}
    for i,x in enumerate(expressions):
        for q in bits(x):
            columns[q]=columns.get(q,0) ^ (1<<i)
    return expressions,columns


def narrow_dependency(terms,columns):
    bad=[]
    nested=[]
    for q in columns:
        if q<=WIDTH:
            continue
        term=terms[q-WIDTH-1]
        if term['op']!=49:
            bad.append(term['pc'])
        elif (term['left']|term['right'])>2*CONSTANT-1:
            nested.append(term['pc'])
    return bad,nested


def report(tape,coords,chart,certificate):
    marks={coords[START],coords[LAST]}
    projection=locus(chart,tape,coords[19107119],coords[START],marks)
    edge=projection['edges'][coords[LAST]]
    d_rows=read_column_forms(edge['locator']['columns'])
    k_rows=read_column_forms(edge['amplitude']['columns'])
    state,terms,paid,erasures,gates=trace(tape,coords[START],coords[LAST],certificate['clean_at_start'])
    de,dc=output_map(d_rows,state)
    ke,kc=output_map(k_rows,state)
    extra=tuple(set(x for e in (dc,kc) for x in e if x>WIDTH))
    ranges=[]
    start=0
    for cost in COUNTS:
        points=[r[0] for r in paid[start:start+cost]]
        selected=[(i,term) for i,term in enumerate(terms,WIDTH+1)
                  if term['op']==49 and points[0]<=term['pc']<=points[-1]]
        used=[kc[i] for i,_ in selected if i in kc]
        ranges.append(dict(phase_paid=cost, start=points[0], end=points[-1],
                           final_amplitude_terms=len(used),final_amplitude_rank=rank(used),
                           affine_control_count=sum(x|y<2*CONSTANT for _,x,y in paid[start:start+cost]),
                           independent_control_ranks=[rank((r[i]&~CONSTANT for r in paid[start:start+cost])) for i in (1,2)]))
        start+=cost
    if start!=len(paid):
        raise ValueError(f"Expected {start} paid terms but found {len(paid)}")
    dep_d=narrow_dependency(terms,dc)
    dep_k=narrow_dependency(terms,kc)
    r=dict(sha256=BASE,width=WIDTH,entry=coords[START],exit=coords[LAST],
           clean_work=len(certificate['clean_at_start']),paid=len(paid),gates=gates,
           D_classical=dep_d[0],D_nested=dep_d[1],K_classical=dep_k[0],K_nested=dep_k[1],
           bilinear_effects=ranges,K_affine_rank=rank(v for q,v in kc.items() if q<WIDTH),
           HMR_count=len(erasures))
    for q in ('D','K'):
        r[q+'_expression_rank']=len(dc if q=='D' else kc)
    info=dict(output={'D':de,'K':ke,'Q':state[:WIDTH]},terms=terms,erased=erasures,extra=extra,
              output_physical_forms={'D':d_rows,'K':k_rows})
    return r,info


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('out',type=Path)
    parser.add_argument('--symbols',type=Path)
    args=parser.parse_args()
    measure_module(PROJECT)
    tape,_,_=read_shared_parent(ROOT/'outputs'/(STEM+'.kmb.zst'),WIRING,
                                expected_sha=BASE,expected_bytes=None)
    coords=positions(tape,ARCHIVE/(STEM+'_delta.zip'))
    read=lambda name:json.loads((WORK/name).read_text(encoding='utf-8'))
    result,info=report(tape,coords,read('paired-physical-chart.json'),read('normalization-block-inputs.json'))
    args.out.write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    if args.symbols:
        args.symbols.write_text(json.dumps(info)+'\n',encoding='utf-8')
    print(json.dumps(result),flush=True)


if __name__=='__main__':
    main()
