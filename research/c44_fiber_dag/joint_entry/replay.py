"""Replay each group-cancellation proposal on every row, on forward and reverse sweeps."""
import argparse,json,sys,itertools
from collections import defaultdict
from pathlib import Path
import numpy as np


def replay(records,words,cs,T,initial,pack):
    n=len(words);batch=len(records);nm=(1<<n)-1;full=(1<<(n*batch))-1
    repeat=full//nm;k=min(r['bank'] for r in records)
    assert all(r['bank']==k for r in records)
    s=[v*repeat for v in initial(cs[k],T[k],n)]
    streams=defaultdict(list)
    for j,r in enumerate(records):
        for spec in r['sites']:streams[r['bank'],spec['index']].append((nm<<(n*j),spec))
    nonzero=0; history=[s[11:46].copy()]; changed=[0]*batch
    def linear(tag):
        v=0
        while tag:
            bit=tag&-tag;tag^=bit;idx=bit.bit_length()-1
            v ^= full if idx==128 else s[idx]
        return v
    for rev in [False,True]:
        for bank in (range(14,k-1,-1) if rev else range(k,15)):
            slots={};debt=[];phase=0
            for i,(raw,q,m,cc) in enumerate(cs[bank]['ops']):
                if raw==17:s[q[0]]^=full
                elif raw==33:s[q[1]]^=s[q[0]]
                elif raw==34:s[q[0]],s[q[1]]=s[q[1]],s[q[0]]
                elif raw==49:
                    p,b,t=q;v=s[p]&s[b]
                    for subset,spec in streams.get((bank,i),[]):
                        u=(s[p]^linear(spec['da']))&(s[b]^linear(spec['db']))
                        u ^= linear(spec.get('aff',0))
                        v=(v&~subset)|(u&subset)
                    s[t]^=v
                elif raw==80:slots[m]=len(debt);debt.append(s[q[0]]);s[q[0]]=0
                else:
                    term=full
                    for j in q:term&=s[j]
                    if cc is not None:debt[slots[cc]]^=term
                    else:phase^=term
            nonzero|=phase
            for v in debt:nonzero|=v
            for v in s[46:]:nonzero|=v
            if rev:
                for a,b in zip(s[11:46],history[bank-k]):nonzero|=a^b
            else:
                history.append(s[11:46].copy());delta=0
                for d,v in zip(T[bank+1],s[11:46]):delta|=d*repeat^v
                for j in range(batch):changed[j]|=(delta>>(n*j))&nm
    for i,e in enumerate(initial(cs[k],T[k],n)):nonzero|=s[i]^(e*repeat)
    accepted=[]
    for j,rec in enumerate(records):
        if (nonzero>>(n*j))&nm or not changed[j]:continue
        if changed[j] != sum(1<<v for v in rec['rows']):continue
        new=[]
        for a in rec['rows']:
            row=list(map(int,words[a]));pos=n*j+a
            for offset in range(1,len(history)):
                for lane in range(5):row[5*(k+offset-1)+lane]=sum(((v>>pos)&1)<<bit for bit,v in enumerate(history[offset][7*lane:7*lane+7]))
            new.append(row)
        accepted.append(rec|dict(words=new,changed_words=int(np.count_nonzero(np.asarray(new)!=words[rec['rows']]))))
    return accepted

def main(a):
    sys.path.insert(0,str(a.verifier))
    from verify_native_extended import parse,targets,initial,packed
    words=np.load(a.family/'submission.npz')['angle_words'];T=targets(words)
    cs=[parse(a.family/f'angle_k_{i}.kmb')for i in range(15)]
    candidates=json.loads(a.screen.read_text())['records'];sub=[]
    for idx,r in enumerate(candidates):
        if sum(bool(s['da'] or s['db']) for s in r['sites'])>=a.min_shear:sub.append(r|dict(id=idx))
    sub.sort(key=lambda r:-r['bank']);out=[];seen=set()
    for k,group in itertools.groupby(sub,key=lambda r:r['bank']):
        todo=list(group)
        for i in range(0,len(todo),8):
            rr=replay(todo[i:i+8],words,cs,T,initial,packed)
            for r in rr:
                key=(tuple(r['rows']),np.asarray(r['words']).tobytes())
                if key not in seen:out.append(r);seen.add(key)
            print(k,i,len(todo),len(rr),len(out),flush=True)
            a.output.write_text(json.dumps(out,separators=(',',':')))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for arg in ('family','verifier','screen','output'):p.add_argument('--'+arg,type=Path,required=True)
    p.add_argument('--min-shear',type=int,default=2);main(p.parse_args())
