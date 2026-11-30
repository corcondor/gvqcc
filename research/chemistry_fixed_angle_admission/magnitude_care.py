"""Exact integer magnitude-care screening for fixed invariant-product dictionaries.
A retained split has cos^2(theta')=cos^2(theta) iff theta'=+/-theta mod pi.
Allows later sign compensation without claiming that it is free.
Place in the extracted candidates/ directory.
"""
from core_extract import *
from exact_physical_bypass import z,W,pack,unpack,project,U
from collections import Counter
from multiprocessing import Pool

active=np.zeros((N,76),bool);active[:,0]=True; A=[]
for j,(a,b) in enumerate(z['tree_edges']):
    parent=active[:,a].copy(); A.append(parent); w=W[:,j]%64
    active[:,a]=parent & (w!=32); active[:,b]=parent & (w!=0)

def care(k,d):
    bad=np.zeros(N,bool)
    for i in range(5):
        m=(d>>(7*i))&127
        if not m:continue
        j=5*k+i;w=W[:,j]%64;v=(W[:,j]^m)%64
        bad |= A[j] & (v!=w) & ((v+w)%64!=0)
    return pack(bad)

def scan(k):
    c,cut,end,entry,exit,B,K,terms,out,forms=extract(k)
    if any(K.red(a) or K.red(b) for _,_,a,b in terms):return {'bank':k,'supported':False}
    P=[(a&b)&H for _,_,a,b in terms];n=len(K.v);K0=[a&H for a in K.v]
    D={r[3]:r for r in json.load(open('direction_scan.json')) if r[2]==k and r[5]}
    sites=[i for i in range(cut,end) if c['ops'][i][0]==49];assert len(sites)==len(P)
    hit=[];tested=0; mincare=N;minrank=n+len(P);hist=Counter()
    for j,site in enumerate(sites):
        if site not in D:continue
        d=D[site][4];mask=care(k,d);mincare=min(mincare,mask.bit_count());tested+=1
        vals=K0+P[:j]+P[j+1:]; basis=Basis([x&mask for x in vals])
        minrank=min(minrank,len(basis));hist[len(basis)]+=1
        r,e=basis.proj(P[j]&mask)
        if r==0:
            b=Basis();ix=[]
            for i,v in enumerate(vals):
                if b.add(v&mask):ix.append(i)
            rr,ee=b.proj(P[j]&mask);assert rr==0
            coeff=sum(1<<ix[i] for i in range(len(ix)) if ee>>i&1);res=P[j]^dot(vals,coeff);assert res&mask==0
            hit.append([0.,site,coeff,d,res.bit_count(),j,res])
    return {'bank':k,'supported':True,'tested':tested,'min_magnitude_care_rows':mincare,'min_other_dictionary_rank':minrank,'other_dictionary_size':n+len(P)-1,'rank_hist':dict(hist),'candidates':hit}

if __name__=='__main__':
    with Pool(5) as p:r=p.map(scan,range(15))
    for x in r:print({k:v for k,v in x.items() if k!='candidates'},'hits',len(x.get('candidates',[])),flush=True)
    Path('../magnitude_care_receipt.json').write_text(json.dumps(r,indent=2)+'\n')
