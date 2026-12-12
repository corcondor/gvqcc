"""Independently simulate sparse per-site control and target rewrites across their row lanes."""
import argparse,json,sys
from pathlib import Path
import numpy as np
from collections import defaultdict

def main():
    p=argparse.ArgumentParser()
    for v in ('family','base','screen','output'):p.add_argument('--'+v,type=Path,required=True)
    args=p.parse_args();sys.path[:0]=[str(args.base),str(args.base/'baseline')];from verify_native_extended import parse,packed
    data=json.loads(args.screen.read_text())['records']
    z=np.load(args.family/'submission.npz');words=z['angle_words'];cs=[parse(args.family/f'angle_k_{k}.kmb') for k in range(15)]
    ids=[];streams=defaultdict(list);offsets=[]
    for ix,rec in enumerate(data):
        ofs=len(ids);n=len(rec['rows']);bits=((1<<n)-1)<<ofs;ids+=rec['rows'];offsets.append((ofs,n));
        for patch in rec.get('patches',[rec]):streams[patch['bank'],patch['index']].append((bits,patch))
    ids=np.array(ids);N=len(ids);full=(1<<N)-1;st=[0]*128
    for j in range(11):st[j]=packed((ids>>j)&1)
    orig=st.copy();bad=0;phase=0;history=[np.zeros((N,5),np.int64)]
    def linear(tag):
        res=0
        while tag:
            b=tag&-tag;tag^=b;j=b.bit_length()-1
            res^=full if j==128 else st[j]
        return res
    for rev in [False,True]:
        for k in (reversed(range(15)) if rev else range(15)):
            debts=[];coin={};ph=0
            for i,(op,q,m,cc) in enumerate(cs[k]['ops']):
                if op==17:st[q[0]]^=full
                elif op==33:st[q[1]]^=st[q[0]]
                elif op==34:st[q[0]],st[q[1]]=st[q[1]],st[q[0]]
                elif op==49:
                    a,b,t=q;product=st[a]&st[b]
                    for lanes,rec in streams.get((k,i),[]):
                        v=((st[a]^linear(rec['da']))&(st[b]^linear(rec['db'])))^linear(rec.get('aff',0))
                        product=(product&~lanes)|(v&lanes)
                    st[t]^=product
                elif op==80:coin[m]=len(debts);debts.append(st[q[0]]);st[q[0]]=0
                else:
                    val=full
                    for j in q:val&=st[j]
                    if cc is None:ph^=val
                    else:debts[coin[cc]]^=val
            phase|=ph
            for d in debts:phase|=d
            for w in range(46,128):bad|=st[w]
            for j in range(11):bad|=st[j]^orig[j]
            wt=np.zeros((N,5),np.int64)
            for j in range(35):
                x=np.frombuffer(st[11+j].to_bytes((N+7)//8,'little'),np.uint8)
                wt[:,j//7]|=np.unpackbits(x,bitorder='little')[:N].astype(np.int64)<<(j%7)
            if rev:bad|=packed(np.any(wt!=history[k],axis=1))
            else:history.append(wt)
    new=np.concatenate(history[1:],axis=1);out=[];seen=set()
    for ix,(rec,(ofs,n)) in enumerate(zip(data,offsets)):
        if bad>>ofs&((1<<n)-1):continue
        updated=new[ofs:ofs+n];rows=rec['rows'];key=(tuple(rows),updated.tobytes())
        if key in seen or not np.any(words[rows]!=updated):continue
        seen.add(key);out.append(rec|dict(id=ix,phase_clean=not bool((phase>>ofs)&((1<<n)-1)),words=updated.tolist(),changed_words=int(np.count_nonzero(words[rows]!=updated))))
    args.output.mkdir(exist_ok=True);(args.output/'feasible.json').write_text(json.dumps(out,separators=(',',':')))
    print('phase clean',sum(r['phase_clean'] for r in out),'raw',len(data),'row lanes',N,'bad lanes',bad.bit_count(),'distinct validated maps',len(out),flush=True)
if __name__=='__main__':main()
