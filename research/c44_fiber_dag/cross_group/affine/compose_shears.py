"""Compose the 85 fixed representative address maps, optionally inserting one within-group map."""
import argparse,json
from pathlib import Path
import numpy as np

def run(restricted,singles,out):
    rows=json.loads(restricted.read_text())['results'];id=np.arange(2048)
    parity=np.array([i.bit_count()%2 for i in range(2048)])
    labels=np.where(id<76,-1,np.where(id<1219,(id-76)//127,9))
    def perm(d,m,b):return id^(d*(parity[id&m]^b))
    gates=[perm(t['d'],t['control'],t['bias']) for t in rows]
    # Choose the most active zero-paid internal low-bit map, ties by mask/bias.
    pool=[]
    for m in range(0,2048,2):
        for b in (0,1):
            p=perm(1,m,b)
            if np.array_equal(labels,labels[p]) and np.any(p!=id):
                pool.append((int(np.count_nonzero(p[76:1219]!=id[76:1219])),m,b,p))
    _,m,b,t=max(pool,key=lambda z:(z[0],-z[1],-z[2]))
    orig=(id[76:1219]-76)//127
    single_keys=set()
    for ent in json.loads(singles.read_text())['results']:
        a=np.array(ent['left'])-76;c=((a+76)^ent['d'])-76
        g=orig.copy();g[a]=orig[c];g[c]=orig[a]
        single_keys.add(g.astype('int8').tobytes())
    single_keys.add(orig.astype('int8').tobytes())
    cases={};modecounts=[]
    for h,intr in enumerate((id,t)):
        keys=set()
        for i,p in enumerate(gates):
            for j,q in enumerate(gates):
                # New source label of a physical old-address atom is given by the inverse.
                # Each factor is involutory, but their composition need not be.
                forward=q[intr[p]]
                inverse=np.argsort(forward)
                g=labels[inverse[76:1219]].astype('int8');k=g.tobytes()
                if k in single_keys:continue
                keys.add(k)
                if k not in cases:
                    ix=np.flatnonzero(g!=orig)
                    cases[k]=dict(first=i,last=j,interposed=h,atoms=ix.tolist(),groups=g[ix].tolist())
        modecounts.append(len(keys))
    output=dict(representatives=85,ordered_tests=85**2*2,interposed_map=dict(d=1,mask=m,bias=b),
                distinct_new_by_mode=modecounts,distinct_new_union=len(cases),results=list(cases.values()))
    out.write_text(json.dumps(output,separators=(',',':'))+'\n')
    print({k:v for k,v in output.items() if k!='results'},flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for n in ['restricted','singles','out']:p.add_argument(n,type=Path)
    a=p.parse_args();run(a.restricted,a.singles,a.out)
