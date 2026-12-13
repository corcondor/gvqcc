"""Exact shifted two-row carry and terminal invariants; research only.
Original circuit builder: Syed Asad Ali (Apache-2.0); retain upstream NOTICE.
Requires repro.py and owner-provided pinned KMB beside it or in --directory.
"""
import argparse, hashlib, json, collections, sys
from pathlib import Path
import numpy as np
p=argparse.ArgumentParser();p.add_argument('--directory',type=Path,default=Path(__file__).parent);a=p.parse_args();sys.path.insert(0,str(a.directory))
from repro import K,raw,trace,meta,N
assert hashlib.sha256(raw).hexdigest()=='aac3cb2d1db273279a6e3478812b65b3333e8028f604414745c81d5581c7715f'
lo,hi=17031,17402;ops=K[-1];bb,gg,coins,paid=meta(ops)
U=[17061,17076,17086,17102,17112,17128,17138]
V=[17235,17250,17260,17276,17286,17302,17312,17328]
AA=[35,16,34,21,18,1,27]
phase_sources={}
invcoin={v:k for k,v in coins.items()}
for t in U+V:
 z=next(i for i in range(t,t+15) if ops[i][0]&127==16);m=ops[z][3];an=bb.anf(gg[z]);assert len(an)==1 and next(iter(an)).bit_count()==1;phase_sources[m]=invcoin[next(iter(an)).bit_length()-1]
assert len(phase_sources)==len(set(phase_sources.values()))==15
counts=collections.Counter();care=[set() for _ in U];terminal_words=set();defects=[0]*7
for low in range(1,N+1,262144):
 xx=np.arange(low,min(low+262144,N+1),dtype=np.uint32);n=len(xx);st,*_=trace(ops,xx,lo,hi)
 def q(t,j):
  z=st[t][j];assert set(z)<={0};return np.unpackbits(np.frombuffer(z.get(0,0).to_bytes((n+7)//8,'little'),np.uint8),bitorder='little')[:n].astype(np.int32)
 def prod(t):
  u,v,_=ops[t][1];return q(t,u)&q(t,v)
 def stage(ts,ab):
  x=[];c=[];y=[]
  for i,(t,a) in enumerate(zip(ts,ab)):
   u,v,_=ops[t][1];ci=q(t,u)^a;xi=q(t,v)^a;co=prod(t)^a
   if i:assert np.array_equal(ci,c[-1])
   else:c.append(ci)
   assert np.array_equal(co,(xi&a)^(xi&ci)^(a&ci));c.append(co);x.append(xi);y.append(xi^a^ci)
  return x,c,y
 f=q(lo,4)^q(lo,19);b0=q(lo,26)^q(lo,35);aa=[q(lo,j) for j in AA];ab=[b0]+aa
 x,c,y=stage(U,aa);w,d,z=stage(V,ab);C,D=c[0],d[0]
 counts['f0']+=int(np.count_nonzero(f==0));counts['f1']+=int(np.count_nonzero(f==1))
 sign=1-2*f;X=A=B=Y=Z=0;gprev=C-D-b0
 for i in range(7):
  assert np.array_equal(w[i],y[i]^f);M=1<<(i+1)
  X+=x[i]<<i;A+=aa[i]<<i;B+=ab[i]<<i;Y+=y[i]<<i;Z+=z[i]<<i
  assert np.array_equal(B,(2*A+b0)%M)
  assert np.array_equal(Y+M*c[i+1],X+A+C)
  assert np.array_equal(Z+M*d[i+1],(Y^(f*(M-1)))+B+D)
  gamma=np.floor_divide(X+(1+2*sign)*A+sign*(b0+D)+C,M)
  assert np.array_equal(gamma,c[i+1]+sign*d[i+1]+sign*aa[i])
  k=f==1;assert np.all((gprev[k]==-1)|(gprev[k]==0));t=x[i]^aa[i];v=gprev+1;vn=gamma+1
  assert np.all((x[i]^(t&(c[i]^x[i])))[k]==c[i+1][k]);assert np.all((v^(t&(v^x[i])))[k]==vn[k]);assert np.all((x[i]^v^(t&(c[i]^v)))[k]==(c[i+1]^vn)[k]);gprev=gamma
  r=c[i]^d[i];k0=c[i]^(r&ab[i]);rp=c[i+1]^d[i+1];kp=c[i+1]^(rp&aa[i]);assert not np.any(f&r&k0);assert not np.any(f&rp&kp)
  assert np.array_equal(z[i],x[i]^aa[i]^ab[i]^f^r)
  care[i].update(map(int,np.unique(x[i]|(aa[i]<<1)|(ab[i]<<2)|(f<<3)|(r<<4)|(k0<<5))));defects[i]+=int(np.count_nonzero(rp&kp))
  counts['exclusive_updates']+=int(np.count_nonzero(k))
 L=q(lo,0)^q(lo,4);b=q(lo,27);G=q(lo,3)^q(lo,5)^q(lo,19);cc=c[7];dd=d[7]
 R=cc^dd^f;H=cc&(dd^f);cs=H^R;ds=H^f
 maj=lambda a,b,c:(a&b)^(a&c)^(b&c)
 t=maj(1^L^f^cc,b,dd);ts=maj(1^L^f^cs,b,ds)
 assert np.array_equal(t,prod(17328)^b)
 Y=G^cc^((1^cc)&L)^t;Ys=G^cs^((1^cs)&L)^ts
 W=t^((1^t)&Y);Ws=ts^((1^ts)&Ys)
 E=R&(1^L)&(1^cc)
 assert not np.any((1^cc)&(1^L)&(G^f))
 assert np.array_equal(Y,Ys) and np.array_equal(W,Ws) and np.array_equal(t^ts,E)
 assert np.array_equal(Y,G^L^f^H^R^((1^L^R)&(b^f^R)))
 assert np.array_equal(Y,q(hi,3)) and np.array_equal(q(lo,4)^W,q(hi,4)) and np.array_equal(q(hi,0),1^q(lo,0)^q(lo,19)^b^cc^dd)
 terminal_words.update(map(int,np.unique(L|(b<<1)|(f<<2)|(G<<3)|(cc<<4)|(dd<<5))))
 counts['terminal_orientation_ambiguous']+=int(np.count_nonzero(R));counts['terminal_phase_defect']+=int(np.count_nonzero(E));counts['terminal_c_L_both_zero']+=int(np.count_nonzero((1^cc)&(1^L)));counts['inputs']+=n
 print('checked',counts['inputs'],flush=True)
assert counts['inputs']==N and all(w==care[0] for w in care)
rec=dict(parent_sha256=hashlib.sha256(raw).hexdigest(),range=[lo,hi],counts=dict(counts),aligned_care_words=sorted(care[0]),terminal_care_words=sorted(terminal_words),orientation_defects=defects,phase_sources=phase_sources,physical_candidate=False,official_verification=False)
Path(__file__).with_suffix('.json').write_text(json.dumps(rec,indent=2));print(json.dumps(rec,indent=2))
