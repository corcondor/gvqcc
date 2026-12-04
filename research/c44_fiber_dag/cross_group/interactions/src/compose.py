"""Enumerate reversible singleton gate compositions and simulate reachable endpoints.

Every component is inactive away from its one selected address on both original
endpoints. Induction guarantees this outside support for the complete sequence.
On the selected address we propagate the combined modifications, including every
nonlinear interaction and the reverse transition, with bit-parallel tapes.
"""
import argparse
import collections
import itertools
import json
import sys
from pathlib import Path
import numpy as np

def compose(parent, source, records, out, order, bank_min):
    sys.path.insert(0,str(source))
    from verify_native_extended import parse,packed
    words=np.load(parent/'submission.npz')['angle_words']
    byrow=collections.defaultdict(list); patches=[]; seen=set()
    for f in records:
        for r in json.loads(f.read_text()):
            if len(r['rows'])!=1 or r['bank']<bank_min:continue
            sig=tuple(r[k] for k in ('bank','index','da','db','aff'))+tuple(r['rows'])
            if sig in seen:continue
            seen.add(sig)
            p={k:r[k] for k in ('bank','index','wires','group','da','db','aff','rows')}
            byrow[r['rows'][0]].append(len(patches));patches.append(p)
    out.mkdir(parents=True,exist_ok=True);(out/'patches.json').write_text(json.dumps(patches,separators=(',',':')))
    cases=[];rowids=[]
    for row,choices in sorted(byrow.items()):
        for pick in itertools.combinations(choices,order):
            if len({(patches[i]['bank'],patches[i]['index']) for i in pick})!=order:continue
            cases.append(pick);rowids.append(row)
    cs=[parse(parent/f'angle_k_{k}.kmb') for k in range(15)]
    summaries=collections.Counter();maps={};case_words=[];valid_cases=[]
    for of in range(0,len(cases),12000):
        sel=cases[of:of+12000];ids=np.array(rowids[of:of+12000]);N=len(ids);full=(1<<N)-1; masks=collections.defaultdict(int)
        for j,pick in enumerate(sel):
            for i in pick:masks[i]|=1<<j
        streams=collections.defaultdict(list)
        for i,buf in masks.items():
            p=patches[i];streams[p['bank'],p['index']].append((buf,p))
        st=[0]*128
        for b in range(11):st[b]=packed(ids>>b&1)
        for b in range(35):
            if bank_min:st[11+b]=packed(words[ids,5*(bank_min-1)+b//7]>>(b%7)&1)
        orig=st.copy();invalid=0;history=[]
        def lin(mask):
            x=0
            while mask:
                v=mask&-mask;mask^=v;j=v.bit_length()-1
                x^=full if j==128 else st[j]
            return x
        for reverse in (False,True):
            for k in (range(14,bank_min-1,-1) if reverse else range(bank_min,15)):
                for j,(op,q,_,_) in enumerate(cs[k]['ops']):
                    if op==17:st[q[0]]^=full
                    elif op==33:st[q[1]]^=st[q[0]]
                    elif op==34:st[q[0]],st[q[1]]=st[q[1]],st[q[0]]
                    elif op==49:
                        a,b,t=q;v=st[a]&st[b]
                        for active,r in streams.get((k,j),()):
                            new=((st[a]^lin(r['da']))&(st[b]^lin(r['db'])))^lin(r['aff'])
                            v^=active&(v^new)
                        st[t]^=v
                    elif op==80:st[q[0]]=0
                for j in range(46,128):invalid|=st[j]
                for j in range(11):invalid|=st[j]^orig[j]
                if reverse:
                    expected=orig[11:46] if k==bank_min else history[k-bank_min-1]
                    for v,w in zip(st[11:46],expected):invalid|=v^w
                else:history.append(st[11:46])
        new=words[ids].copy()
        for k,h in enumerate(history,bank_min):
            for lane in range(5):
                v=np.zeros(N,np.uint8)
                for b in range(7):
                    data=np.frombuffer(h[7*lane+b].to_bytes((N+7)//8,'little'),np.uint8)
                    v|=np.unpackbits(data,bitorder='little')[:N]<<b
                new[:,5*k+lane]=v
        for j,(row,pick) in enumerate(zip(ids,sel)):
            if invalid>>j&1:continue
            valid_cases.append(pick);case_words.append(new[j].astype('uint8').copy())
            if not np.any(new[j]!=words[row]):
                summaries['identity']+=1;continue
            maps.setdefault((int(row),new[j].astype('uint8').tobytes()),pick)
        summaries['bad']+=invalid.bit_count()
        print(of+len(sel),'/',len(cases),'unique',len(maps),flush=True)
    np.savez_compressed(out/'cases.npz',choices=np.array(valid_cases,dtype=np.int16),words=np.array(case_words,np.uint8))
    rec=[(row,pick,list(w))for (row,w),pick in maps.items()]
    np.savez_compressed(out/'maps.npz',rows=np.array([t[0]for t in rec]),choices=np.array([t[1]for t in rec]),words=np.array([t[2]for t in rec],np.uint8))
    (out/'summary.json').write_text(json.dumps(dict(order=order,bank_min=bank_min,combinations=len(cases),unique=len(rec),**summaries),indent=2))
if __name__=='__main__':
 p=argparse.ArgumentParser()
 for n in ('parent','src','out'):p.add_argument(n,type=Path)
 p.add_argument('order',type=int);p.add_argument('bank_min',type=int);p.add_argument('records',type=Path,nargs='+')
 x=p.parse_args();compose(x.parent,x.src,x.records,x.out,x.order,x.bank_min)
