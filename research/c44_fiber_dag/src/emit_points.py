"""Compile selected coordinate replacements into shared high/low cache and output gates."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import numpy as np

def main():
    cli=argparse.ArgumentParser()
    for flag in ('parent','candidate','plane'):
        cli.add_argument('--'+flag,type=Path,required=True)
    cli.add_argument('--dyads',type=Path,help='Apply same-group two-row transpositions from this manifest')
    args=cli.parse_args()
    sys.path.insert(0,str(args.plane))
    from native_kmb import NativeKMB
    from builder import Builder,C
    from verify_native_extended import verify_family
    original=np.load(args.parent/'submission.npz')['angle_words']
    new=np.load(args.candidate/'submission.npz')['angle_words']
    if args.dyads:
        swaps=json.loads(args.dyads.read_text())['selected']
        check=original.copy()
        groups=[(r['a'],r['b']) for r in swaps]
        for r in swaps:
            a,b,k=r['a'],r['b'],r['bank']
            assert a>>4==b>>4 and (a-76)//127==(b-76)//127==r['group']
            check[[a,b],5*k:5*k+5]=check[[b,a],5*k:5*k+5]
        assert np.array_equal(check,new)
    else:
        edits=json.loads((args.candidate/'row_edits.json').read_text())['selected']
        groups=[(e['address'],) for e in edits]
        assert all((e['address']-76)//127==e['group'] for e in edits)
    addresses=sorted(x for group in groups for x in group)
    assert np.array_equal(np.flatnonzero(np.any(new!=original,axis=1)),addresses)
    assert len(addresses)==len(set(addresses))
    hi_count=(len(new)+15)//16
    def form(variables, point):
        # Möbius transform of a point indicator on the downward closed input range.
        masks=[variables[m] for m in variables if (m&point)==point]
        result=0
        for x in masks:result^=x
        return result
    records=[]
    for k in range(15):
        name=f'angle_k_{k}.kmb'
        nc=NativeKMB.read(args.parent/name)
        mono={i:1<<i for i in range(11)}
        for idx,op in enumerate(nc.ops):
            if op.raw!=49 or op.wires[-1] in mono or op.wires[-1]<46:break
            a,b,t=op.wires
            if a not in mono or b not in mono:break
            mono[t]=mono[a]|mono[b]
        else:raise ValueError('missing cache boundary')
        index={monomial:q for q,monomial in mono.items()}
        hi={0:C,**{m:1<<index[m<<4] for m in range(1,hi_count)}}
        lo={0:C,**{m:1<<index[m] for m in range(1,16)}}
        inserted=Builder(k); paid_before=nc.stats()['toffoli']
        for cluster in groups:
            a=cluster[0]
            word_delta=new[a]^original[a]
            assert all(np.array_equal(word_delta,new[b]^original[b]) for b in cluster)
            inc=word_delta[5*k:5*k+5].copy()
            if k:inc^=word_delta[5*k-5:5*k]
            outs=tuple(11+7*j+b for j in range(5) for b in range(7) if int(inc[j])>>b&1)
            if outs:
                low_form=0
                for b in cluster:low_form^=form(lo,b&15)
                inserted.product(form(hi,a>>4),low_form,outs)
        nc.ops[idx:idx]=inserted.ops; (args.candidate/name).write_bytes(nc.to_bytes())
        stats=nc.stats();records.append(dict(bank=k,cache_cut=idx,inserted_instructions=len(inserted.ops),
                                             original_paid=paid_before,new_paid=stats['toffoli'],sha256=stats['sha256']))
    test=verify_family(args.candidate)
    (args.candidate/'exact.json').write_text(json.dumps(test,indent=2)+'\n')
    (args.candidate/'circuit_manifest.json').write_text(json.dumps(records,indent=2)+'\n')
    print({k:v for k,v in test.items() if k!='records'},flush=True)
    if not test['pass_all'] or test['paid_toffoli_per_pass']>3225:raise SystemExit(1)
if __name__=='__main__':main()
