"""Full-domain interval/MIP search on actual InvSqrt36. Original builder:
Syed Asad Ali. See inherited LICENSE and NOTICE. Research, not submission."""
import os,sys,struct,base64,zlib,json,hashlib,math,itertools,time
from pathlib import Path
import numpy as np
from scipy.optimize import linprog,milp,Bounds,LinearConstraint
from scipy.sparse import lil_matrix,csr_matrix,eye
from functools import lru_cache
D=Path(__file__).resolve().parent
N=3133452; ALL=(1<<N)-1; ONE={0:ALL}
H=struct.Struct('<4I9Q'); S=struct.Struct('<QQ'); COL={0:(),1:(7,),2:(5,6),3:(2,3,4)}
def sha(b):return hashlib.sha256(b).hexdigest()
def parse(raw):
 h=H.unpack_from(raw,16); p=16+H.size; sec=[]
 while p<len(raw):
  k,n=S.unpack_from(raw,p);p+=S.size;sec.append((k,raw[p:p+n]));p+=n
 c=dict(sec);it={k:iter(memoryview(c[k]).cast('I')) for k in range(2,10)}
 ops=[(v,tuple(next(it[k]) for k in COL[(v>>4)&3]),next(it[8]) if v&64 else None,next(it[9]) if v&128 else None) for v in c[1]]
 assert len(ops)==h[4] and all(next(x,None) is None for x in it.values())
 return raw[:16],h,sec,ops
def serialize(prefix,h,sec,ops):
 c={k:bytearray() for k in range(1,10)}
 for v,w,m,b in ops:
  c[1].append(v)
  for k,j in zip(COL[(v>>4)&3],w):c[k]+=struct.pack('<I',j)
  if v&64:c[8]+=struct.pack('<I',m)
  if v&128:c[9]+=struct.pack('<I',b)
 h=list(h);h[4:10]=[len(ops)]+[len(c[k])//4 for k in (2,5,7,8,9)]
 return prefix+H.pack(*h)+b''.join(S.pack(k,len(c.get(k,v)))+bytes(c.get(k,v)) for k,v in sec)
def restore():
 p=json.loads(zlib.decompress(base64.b64decode((D/'parent_patch.json.zlib.b64').read_text())))
 raw=(D/'early36.kmb').read_bytes();assert sha(raw)==p['oldsha']
 prefix,h,sec,ops=parse(raw);assert serialize(prefix,h,sec,ops)==raw
 for a,b,v in reversed(p['changes']):ops[a:b]=[(r,tuple(w),m,c) for r,w,m,c in v]
 upd={k:base64.b64decode(v) for k,v in p['sections']}
 raw=serialize(prefix,p['header'],[(k,upd.get(k,v)) for k,v in sec],ops)
 assert sha(raw)==p['sha'],sha(raw)
 (D/'parent.kmb').write_bytes(raw);return parse(raw),sha(raw)
def add(a,b):
 c=a.copy()
 for m,v in b.items():
  z=c.get(m,0)^v
  if z:c[m]=z
  else:c.pop(m,None)
 return c
def mul(a,b):
 if not a or not b:return {}
 if a==ONE:return b
 if b==ONE:return a
 c={}
 for m,v in a.items():
  for n,w in b.items():
   k=m|n;z=c.get(k,0)^(v&w)
   if z:c[k]=z
   else:c.pop(k,None)
 return c
def unpack(v):return np.unpackbits(np.frombuffer(v.to_bytes((N+7)//8,'little'),np.uint8),bitorder='little')[:N]
def replay(K,cuts):
 prefix,h,sec,ops=K;xs=np.arange(1,N+1,dtype=np.uint32)
 ini=[{0:int.from_bytes(np.packbits((xs>>j)&1,bitorder='little'),'little')} for j in range(22)]+[{} for _ in range(14)]
 q=ini[:];bits=[{} for _ in range(h[2])];stack=[ONE];coin=0;sign=0
 angles=dict(sec)[10];j=0;phase=np.zeros(N,np.uint64);low=np.zeros(N,np.uint64);rot=[];masks=[];states={};unconditional={}
 for i,(v,w,m,b) in enumerate(ops):
  if i in cuts:states[i]=q[:];unconditional[i]=(stack[-1]==ONE)
  c=v&127;g=stack[-1]
  if b is not None:
   u=bits[b&0x7fffffff];g=mul(g,add(u,ONE) if b>>31 else u)
  if c==1:
   if b is None:stack.pop()
   else:stack.append(g)
  elif c==80:
   if g:
    u={1<<coin:ALL};coin+=1
    q[w[0]]=mul(q[w[0]],add(ONE,g))
    bits[m]=add(bits[m],mul(g,add(bits[m],u)))
  elif c==66:bits[m]=add(bits[m],g)
  elif c in (64,65):bits[m]=add(bits[m],mul(g,add(bits[m],ONE if c==65 else {})))
  elif c==17:q[w[0]]=add(q[w[0]],g)
  elif c==33:q[w[1]]=add(q[w[1]],mul(q[w[0]],g))
  elif c==49:q[w[2]]=add(q[w[2]],mul(mul(q[w[0]],q[w[1]]),g))
  elif c in (34,50):
   a,b=w[-2:];z=mul(add(q[a],q[b]),g)
   if c==50:z=mul(z,q[w[0]])
   q[a]=add(q[a],z);q[b]=add(q[b],z)
  elif c==19:
   val=int.from_bytes(angles[16*j:16*j+16],'little',signed=True);j+=1
   z=mul(g,q[w[0]]);m0=unpack(z.get(0,0)).astype(bool);u=val%(1<<128)
   prev=low[m0].copy();low[m0]+=np.uint64(u&((1<<64)-1));phase[m0]+=np.uint64(u>>64)+(low[m0]<prev).astype(np.uint64)
   if val%(1<<125):
    assert set(z)<={0},('rotation depends on HMR',i)
    rot.append((i,j-1,val));masks.append(m0)
  elif c in (0,16,32,48):
   z=g
   for a in w:z=mul(z,q[a])
   sign^=z.get(0,0)
  else:raise ValueError((i,c))
 assert q==ini and len(stack)==1 and j==len(angles)//16
 phase^=unpack(sign).astype(np.uint64)<<np.uint64(63)
 phase+=(low>=np.uint64(1<<63)).astype(np.uint64)
 r=[math.isqrt((1<<130)//int(x)) for x in xs];target=np.array([((v+1)>>1)&((1<<64)-1) for v in r],np.uint64);tol=np.array([v>>25 for v in r],np.uint64)
 E=(phase-target).view(np.int64).astype(float)*1e12/2**64;T=tol.astype(float)*1e12/2**64
 print('replay',len(ops),'inputs',N,'coins',coin,'rotations',len(rot),'max_ratio',np.max(abs(E)/T),flush=True)
 return np.stack(masks,axis=1),rot,E,T,states,unconditional
def fit_free(A,angs,E,T,i,j):
 keep=[k for k in range(33) if k not in (i,j)]
 offset=E-A[:,i]*angs[i]-A[:,j]*angs[j];cap=2*float(T.min())
 rng=np.random.default_rng(1213);ix=np.unique(np.r_[np.arange(1024),rng.choice(N,4096,False),np.argpartition(T-abs(E),2048)[:2048]])
 for it in range(12):
  P=A[ix][:,keep].astype(float);o=np.ones(len(ix));z=np.zeros(len(ix))
  res=linprog(np.r_[np.zeros(32),-1.],A_ub=np.vstack([np.c_[P,o,o],np.c_[-P,z,o]]),b_ub=np.r_[T[ix]-offset[ix],T[ix]+offset[ix]],bounds=[(-1e5,1e5)]*31+[(-cap,0),(0,None)],method='highs')
  if not res.success:return None
  d=res.x[:31];th=res.x[31];r=offset.copy()
  for k in range(0,N,200000):r[k:k+200000]+=A[k:k+200000,keep].astype(float)@d
  margin=np.minimum(T+r,T-r-th)
  if margin.min()>1e-4:return r,th,keep,offset,float(margin.min())
  ix=np.unique(np.r_[ix,np.argpartition(margin,1024)[:1024]])
 return None
def gate(c,*w):return (c,w,None,None)
def compile_h(q,ds,us,coef):
 t=next(k for k in range(36) if not q[k]);l=len(ds)
 def af(term):return [gate(17,t) if k==-1 else gate(33,k,t) for k in term]
 ops=af([ds[k] for k in range(l) if coef[k]])
 for i,u in enumerate(us):
  v=[ds[k] for k in range(l) if coef[(i+1)*l+k]]
  if not v:continue
  U=set(k for k in u if k>=0);V=set(k for k in v if k>=0);cu=-1 in u;cv=-1 in v
  if not U:
   if cu:ops+=af(v)
   continue
  if not V:
   if cv:ops+=af(u)
   continue
  if U==V:
   if cu==cv:ops+=af(u)
   continue
  p=min(U);pre=[gate(33,k,p) for k in U-{p}]+([gate(17,p)] if cu else [])
  if p in V:V^=U-{p};cv^=cu
  b=min(V-{p});pre += [gate(33,k,b) for k in V-{b}]+([gate(17,b)] if cv else [])
  ops+=pre+[gate(49,p,b,t)]+pre[::-1]
 return t,ops
def candidate(K,rot,i,j,site,q,ds,us,coef,keep,delta,theta,expected_h):
 prefix,head,sec,ops=K;t,pre=compile_h(q,ds,us,coef)
 # Prove the actual arithmetic boundary transform on all x and arbitrary coins.
 qq=q[:]
 for c,w,m,b in pre:
  if c==17:qq[w[0]]=add(qq[w[0]],ONE)
  elif c==33:qq[w[1]]=add(qq[w[1]],qq[w[0]])
  elif c==49:qq[w[2]]=add(qq[w[2]],mul(qq[w[0]],qq[w[1]]))
 assert all(qq[k]==q[k] for k in range(36) if k!=t)
 assert set(qq[t])<={0} and np.array_equal(unpack(qq[t].get(0,0)),expected_h)
 raw=dict(sec)[10];old=[int.from_bytes(raw[z:z+16],'little') for z in range(0,len(raw),16)]
 at={v[0]:k for k,v in enumerate(rot)};delta=dict(zip(keep,delta));new=[];aa=[];z=0
 for p,o in enumerate(ops):
  if p==site:new+=pre+[gate(19,t)]+pre[::-1];aa.append(round(theta/1e12*2**128)%(1<<128))
  if o[0]&127==19:
   v=old[z];z+=1;k=at.get(p)
   if k in (i,j):continue
   if k in delta:v=(v+round(delta[k]/1e12*2**128))%(1<<128)
   aa.append(v)
  new.append(o)
 h=list(head);h[10]=len(aa);raw=serialize(prefix,h,[(k,b''.join(x.to_bytes(16,'little') for x in aa) if k==10 else v) for k,v in sec],new)
 # Independent complete serialized replay, no trial accepted merely by LP.
 C=parse(raw);assert serialize(*C)==raw
 _,r2,e2,t2,_,_=replay(C,[])
 paid=2*sum(o[0]==49 for o in pre)
 info=dict(candidate_sha256=sha(raw),new_paid=paid,rotations=len(r2),qubits=36,full_errors=int((abs(e2)>t2).sum()),min_margin_pico=float(np.min(t2-abs(e2))))
 # Guarded phase changes are only the independent rotations; the inserted
 # compute/rotate/inverse leaves all data and HMR operations unchanged.
 if info['full_errors']==0 and len(r2)==32:
  (D/'candidate.kmb').write_bytes(raw)
 return info
def search():
 K,digest=restore();i,j=map(int,os.getenv('PAIR','16,10').split(','));site=int(os.getenv('CUT','7712'));budget=int(os.getenv('FACTOR_BUDGET','3'))
 A,rot,E,T,states,guard=replay(K,[site]);assert len(rot)==33 and guard[site] and np.all(abs(E)<=T)
 angs=np.array([v[2]/2**128*1e12 for v in rot]);fit=fit_free(A,angs,E,T,i,j)
 report=dict(parent_sha256=digest,full_inputs=N,pair=[i,j],cut=site,budget=budget,iterations=[])
 def save():(D/'result.json').write_text(json.dumps(report,indent=2))
 if fit is None:report['status']='free-bit LP no certificate';save();return
 r,theta,keep,offset,margin=fit;cap=2*float(T.min());report['free_margin_pico']=margin;save()
 q=states[site];ds=[-1]+[k for k,v in enumerate(q) if v and set(v)<={0}];assert any(not v for v in q)
 Q=np.stack([np.ones(N,np.uint8) if k==-1 else unpack(q[k][0]) for k in ds],axis=1)
 sels=[k for k in (13,14,17,28) if k in ds]
 us=[[s for l,s in enumerate(sels) if m>>l&1] for m in range(1,1<<len(sels))]
 us += [[s] for s in (25,31,0,2,3,7,8,11,26,33) if s in ds and s not in sels]
 V=np.stack([np.bitwise_xor.reduce(Q[:,[ds.index(s) for s in u]],axis=1) for u in us],axis=1);l=len(ds);G=len(us);nc=l*(G+1)
 old=A[:,j];bad=np.flatnonzero(((abs(r)>T)&~old)|((abs(r+theta)>T)&old))
 rng=np.random.default_rng(20261213);ix=np.unique(np.r_[rng.choice(N,256,False),np.argpartition(T-abs(E),64)[:64],bad[np.linspace(0,len(bad)-1,min(128,len(bad)),dtype=int)]])
 for it in range(int(os.getenv('CEGIS_ROUNDS','4'))):
  n=len(ix);Qx=Q[ix].astype(float);F=np.concatenate([Qx]+[Qx*V[ix,u:u+1] for u in range(G)],axis=1)
  co=33;go=co+nc;ho=go+G;ko=ho+n;zo=ko+n;nv=zo+n
  lo=np.r_[np.full(31,-1e5),-cap,0,np.zeros(nc+G+2*n),np.full(n,-cap)];hi=np.r_[np.full(31,1e5),0,10,np.ones(nc+G+n),np.full(n,nc//2),np.zeros(n)]
  integ=np.zeros(nv);integ[co:zo]=1;obj=np.zeros(nv);obj[32]=-1;obj[go:ho]=.01
  nr=n*7+G*l+1;M=lil_matrix((nr,nv));LB=np.full(nr,-np.inf);UB=np.full(nr,np.inf);k=0;I=eye(n)
  M[k:k+n,co:go]=csr_matrix(F);M[k:k+n,ho:ko]=-I;M[k:k+n,ko:zo]=-2*I;LB[k:k+n]=UB[k:k+n]=0;k+=n
  P=A[ix][:,keep].astype(float)
  M[k:k+n,:31]=csr_matrix(P);M[k:k+n,zo:]=I;M[k:k+n,32]=1;UB[k:k+n]=T[ix]-offset[ix];k+=n
  M[k:k+n,:31]=csr_matrix(-P);M[k:k+n,zo:]=-I;M[k:k+n,32]=1;UB[k:k+n]=T[ix]+offset[ix];k+=n
  M[k:k+n,zo:]=I;M[k:k+n,ho:ko]=cap*I;LB[k:k+n]=0;k+=n
  M[k:k+n,zo:]=I;UB[k:k+n]=0;k+=n
  M[k:k+n,zo:]=I;M[k:k+n,31]=-1;LB[k:k+n]=0;k+=n
  M[k:k+n,zo:]=I;M[k:k+n,31]=-1;M[k:k+n,ho:ko]=cap*I;UB[k:k+n]=cap;k+=n
  for u in range(G):
   for a in range(l):M[k,co+l*(u+1)+a]=1;M[k,go+u]=-1;UB[k]=0;k+=1
  M[k,go:ho]=1;UB[k]=budget;k+=1;assert k==nr
  print('solving',i,j,site,n,nv,nr,flush=True)
  start=time.monotonic();res=milp(obj,integrality=integ,bounds=Bounds(lo,hi),constraints=LinearConstraint(M.tocsr(),LB,UB),options={'time_limit':float(os.getenv('MIP_SECONDS','90')),'mip_rel_gap':.05})
  rec=dict(status=int(res.status),message=res.message,seconds=time.monotonic()-start,sample=n,variables=nv,constraints=nr,incumbent=res.x is not None);report['iterations'].append(rec);print(rec,flush=True);save()
  if res.x is None:break
  coef=np.rint(res.x[co:go]).astype(np.uint8);d=res.x[:31];th=float(res.x[31]);h=(Q@coef[:l])&1
  for u in range(G):h^=((Q@coef[l*(u+1):l*(u+2)])&1)*V[:,u]
  phase=offset+th*h
  for k in range(0,N,200000):phase[k:k+200000]+=A[k:k+200000,keep].astype(float)@d
  margins=T-abs(phase);rec.update(full_errors=int((margins<0).sum()),full_margin_pico=float(margins.min()));print(rec,flush=True);save()
  if margins.min()>1e-4:
   report['candidate']=candidate(K,rot,i,j,site,q,ds,us,coef,keep,d,th,h);save();break
  new=np.unique(np.r_[ix,np.argpartition(margins,256)[:256]])
  if len(new)==len(ix):break
  ix=new
 report['status']='complete';save()
if __name__=='__main__':search()
