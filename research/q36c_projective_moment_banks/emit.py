# SPDX-License-Identifier: Apache-2.0
# Original DQI: Syed Asad Ali et al., Konrad selector; retain upstream NOTICE.
"""Regenerate the 900Q research candidate from the exact public q36c tape.
Only three residual phase windows, two rank-99 tensors, and dead HMR copies change.
Randomized zero test, NOT deterministic full-decoder equivalence."""
import hashlib,mmap,struct,sys
from fractions import Fraction
from collections import Counter
import numpy as np
SEED=691866
SCRATCH=SEED+24
MASK=SCRATCH+8
SITES=[82264996,82265067,82265110,82265167,82265238,82265276,82265306,82265326,82265362,82265398,82265433,82265519,82265594,82265680,82265768,82265852,82266375,82266518,82266598,82266696,82266790,82266878,82266982,82267149]
PARENT='3fb3bafb43fe78f55c2d3f8b8ca996dd20738f177992cef3fca227b481ffcc0f'
CHILD='4331a86c1352941cdead46269ac7a7cf8a10797f691daaa66aa2cd4cbb31952d'
def sha(p):
 with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def inds(x):
 while x:
  b=x&-x;yield b.bit_length()-1;x^=b
def xor(xs):
 a=0
 for x in xs:a^=x
 return a
def basis(xs):
 d={}
 for i,x in enumerate(xs):
  c=1<<i
  while x:
   p=x.bit_length()-1
   if p in d:x^=d[p][0];c^=d[p][1]
   else:d[p]=(x,c);break
 return d
def express(x,b):
 c=0
 while x:
  p=x.bit_length()-1
  if p not in b:return None
  x^=b[p][0];c^=b[p][1]
 return c
def independent(xs):
 r=[];d={}
 for x in xs:
  if express(x,d) is None:r.append(x);d=basis(r)
 return r
def mv(A,x):return xor(A[i] for i in inds(x))
def inv(A):
 b=basis(A);assert len(A)==len(b)
 return [express(1<<i,b) for i in range(len(A))]
def trans(A,n):return [sum(((a>>i)&1)<<j for j,a in enumerate(A)) for i in range(n)]
def cx(a,b,c=None):
 assert a!=b
 return (33 if c is None else 161,a,b,0,0,c or 0)
def bi(a,b):return (194,0,0,0,a,b)
def push(c):return (129,0,0,0,0,c)
POP=(1,0,0,0,0,0)
def linear(cols,w,c=None):
 n=len(w);r=trans(cols,n);ops=[]
 for j in range(n):
  i=next(i for i in range(j,n) if r[i]>>j&1)
  if i!=j:
   for a,b in [(i,j),(j,i),(i,j)]:ops.append((a,b));r[b]^=r[a]
  for i in range(n):
   if i!=j and r[i]>>j&1:ops.append((j,i));r[i]^=r[j]
 assert r==[1<<j for j in range(n)]
 return [cx(w[a],w[b],c) for a,b in ops[::-1]]
def par(terms,w):
 a=[w[i] for i in inds(terms)];return a[0],[cx(x,a[0]) for x in a[1:]]
class Tape:
 def __init__(self,p):
  self.f=open(p,'rb');self.mm=mmap.mmap(self.f.fileno(),0,access=mmap.ACCESS_READ)
  version,Q,B,self.nreg=struct.unpack_from('<4I',self.mm,16);assert (version,Q,B)==(2,900,691866)
  self.counts=list(struct.unpack_from('<9Q',self.mm,32));self.pack=[];p=104
  while p<len(self.mm):
   t,n=struct.unpack_from('<QQ',self.mm,p);p+=16;self.pack.append((t,p,n));p+=n
  self.loc={t:(p,n) for t,p,n in self.pack if t}
  self.ops=np.frombuffer(self.mm,dtype=np.uint8,count=self.counts[0],offset=self.loc[1][0])
  self.memo={0:[0]*10}
 def ix(self,k):
  if k in self.memo:return self.memo[k].copy()
  j=max(x for x in self.memo if x<k);s=self.ops[j:k];typ=(s&48)>>4
  d=[0,k-j,*[int(np.count_nonzero(typ==3))]*3,*[int(np.count_nonzero(typ==2))]*2,int(np.count_nonzero(typ==1)),int(np.count_nonzero(((s&64)!=0)&((s&127)!=6)&((s&127)!=7))),int(np.count_nonzero(s&128))]
  self.memo[k]=[a+b for a,b in zip(self.memo[j],d)];return self.memo[k].copy()
 def read(self,lo,hi):
  ix=self.ix(lo);rr=[]
  def get(j):
   a=struct.unpack_from('<I',self.mm,self.loc[j][0]+4*ix[j])[0];ix[j]+=1;return a
  for o in self.ops[lo:hi]:
   o=int(o);n=(o&48)>>4;a=b=t=bit=c=0
   if n==3:a,b,t=get(2),get(3),get(4)
   elif n==2:a,b=get(5),get(6)
   elif n==1:a=get(7)
   if o&64 and (o&127) not in (6,7):bit=get(8)
   if o&128:c=get(9)
   rr.append((o,a,b,t,bit,c))
  return rr
 def write(self,dst,patches):
  mm=self.mm;encoded=[]
  for a,b,rr in sorted(patches):
   ins=[bytearray() for _ in range(10)]
   def put(j,x):ins[j]+=struct.pack('<I',x)
   for o,u,v,w,bit,c in rr:
    ins[1].append(o);n=(o&48)>>4
    if n==3:put(2,u);put(3,v);put(4,w)
    elif n==2:put(5,u);put(6,v)
    elif n==1:put(7,u)
    if o&64 and (o&127) not in (6,7):put(8,bit)
    if o&128:put(9,c)
   encoded.append((self.ix(a),self.ix(b),ins))
  lens={j:self.loc[j][1]+sum(len(s[j])-(b[j]-a[j])*(1 if j==1 else 4) for a,b,s in encoded) for j in range(1,10)}
  counts=self.counts.copy();counts[:6]=[lens[1],lens[2]//4,lens[5]//4,lens[7]//4,lens[8]//4,lens[9]//4]
  with open(dst,'wb') as out:
   out.write(mm[:16]);out.write(struct.pack('<4I',2,900,691922,self.nreg));out.write(struct.pack('<9Q',*counts))
   def wr(p,n):
    for j in range(p,p+n,4*1024*1024):out.write(mm[j:min(p+n,j+4*1024*1024)])
   for t,p,n in self.pack:
    out.write(struct.pack('<QQ',t,lens[t] if 1<=t<=9 else n))
    if 1<=t<=9:
     s=1 if t==1 else 4;cur=0
     for a,b,ins in encoded:
      assert a[t]*s>=cur
      wr(p+cur,a[t]*s-cur);out.write(ins[t]);cur=b[t]*s
     wr(p+cur,n-cur)
    else:wr(p,n)

# Same exact KMB format, with a separate classical namespace.
from pathlib import Path
import json,random,itertools,heapq
from collections import defaultdict
QSCR=[15,30,48,81,83,85,97,162,168,261]
CB=1000;QB=691866
MAXBITS=(1<<30)//1536
def gate(k,a=0,b=0,t=0,bit=0,g=0):return(k,a,b,t,bit,g)
def bs(x,b):return gate(65 if x else 64,bit=b)
def flip(b,g):return gate(194,bit=b,g=g)
def guard_block(c,ops):return [push(c)]+ops+[POP]
def conds(cs,ops):
    for c in reversed(cs):ops=guard_block(c,ops)
    return ops
def cg(k,a,b,g):return gate(k|128,a,b,g=g)
def measure(q,b):return gate(80,q,bit=b)
class Bits:
    def __init__(self):self.n=QB
    def alloc(self):
        r=self.n;self.n+=1;assert self.n<MAXBITS;return r
def read_cells(path):
    cells=[]
    with open(path) as f:
        while h:=f.readline():
            h=h.split();assert h[0]=='CELL'
            idx,lo,hi,g,coin,pos=map(int,h[1:])
            w=[];forms=[]
            for _ in range(12):
                a,n,*v=map(int,f.readline().split());assert n==len(v);w.append(a);forms.append(v)
            assert idx==len(cells)
            cells.append(dict(idx=idx,lo=lo,hi=hi,g=g,coin=coin,pos=pos,w=w,forms=forms))
    return cells
def read_loans(path):
    with open(path) as f:
        h=f.readline().split();assert h[0]=='BOUNDARY';lo,hi=map(int,h[1:])
        def expr():
            n,*v=map(int,f.readline().split());assert n==len(v);return v
        def formula():
            cost,n=map(int,f.readline().split())
            x=expr();ps=[(expr(),expr()) for _ in range(n)];return cost,x,ps
        hosts=[]
        while h:=f.readline():
            h=h.split();assert h[0]=='HOST'
            hosts.append(dict(q=int(h[1]),enter=formula(),leave=formula()))
    return lo,hi,hosts
def qterms(e):return [x-1 for x in e if 0<x<CB]
def cterms(e):return [x-CB for x in e if x>=CB]
def linear_xor(e,t):
    out=[]
    for x in e:
        if x==0:out.append(gate(17,t))
        elif x<CB:out.append(cx(x-1,t))
        else:out.append(gate(145,t,g=x-CB))
    return out
def cparity(e,s):
    r=[bs(0 in e,s)]
    for x in cterms(e):r.append(flip(s,x))
    return r
def loan_ops(f,t,scratch):
    cost,e,products=f
    r=linear_xor(e,t)
    s0,s1,s2=scratch
    for a,b in products:
        x,y=qterms(a),qterms(b)
        if not x or not y:
            if x:a,b=b,a;x,y=y,x
            r+=cparity(a,s0)+guard_block(s0,linear_xor(b,t))
        elif x==y:
            r+=cparity(a,s0)+cparity(b,s1)
            r+=[bs(1,s2),flip(s2,s0),flip(s2,s1)]
            r+=guard_block(s2,[cx(w,t) for w in x])
            r+=conds([s0,s1],[gate(17,t)])
        else:
            z=set(x)-set(y)
            if not z:a,b=b,a;x,y=y,x;z=set(x)-set(y)
            p=min(z);q=min(y);assert p!=q and t not in x+y
            ax=linear_xor([i for i in a if i!=p+1],p)
            by=linear_xor([i for i in b if i!=q+1],q)
            r+=ax+by+[gate(49,p,q,t)]+by[::-1]+ax[::-1]
    assert sum((o[0]&127)==49 for o in r)==cost
    return r
def stable_masks(t,lo,hi):
    # A guard read at the common entry must not be overwritten before its
    # physical use. This conservative test also excludes all local HMRs.
    s=t.ops[lo:hi];ix=t.ix(lo);p=t.loc[8][0]+4*ix[8]
    count=int(np.count_nonzero(((s&64)!=0)&((s&127)!=6)&((s&127)!=7)))
    ids=np.frombuffer(t.mm,dtype='<u4',count=count,offset=p)
    return set(map(int,ids))
def schedule(cells,rels,hosts,written):
    rels=[tuple(r) for r in rels if all((cells[i]['g']&0x7fffffff) not in written for i in r)]
    print('STABLE_RELATIONS',len(rels),flush=True)
    if not rels:return []
    # Fixed interval endpoints but up to eight exact child-subcode
    # alternatives. XOR preserves the independently certified code.
    rels=sorted(set(rels),key=lambda r:(r[-1],-r[0],len(r)))
    ends=[-1]*len(hosts);plans=[];special=set()
    for r in rels:
        if r[0] in special or r[-1] in special:continue
        hs=[i for i,v in enumerate(ends) if v<r[0]]
        if not hs:continue
        h=max(hs,key=lambda i:ends[i]);ends[h]=r[-1]
        special.update((r[0],r[-1]))
        alt={r};rs=set(r)
        child=[q for q in rels if r[0]<q[0] and q[-1]<r[-1]]
        child=sorted(child,key=lambda q:len(rs.symmetric_difference(q)))[:12]
        for q in child:
            alt.add(tuple(sorted(rs.symmetric_difference(q))))
        for q,s in itertools.combinations(child[:8],2):
            alt.add(tuple(sorted(rs.symmetric_difference(q).symmetric_difference(s))))
        # Preserve endpoints; lower support is more likely to be enabled.
        alt=sorted(alt,key=lambda r:(len(r),r))[:8]
        assert all(q[0]==r[0] and q[-1]==r[-1] for q in alt)
        plans.append(dict(h=h,lo=r[0],hi=r[-1],alts=alt))
    # If a bank cannot possibly repay the loan, never allocate it.
    counts=Counter(p['h'] for p in plans)
    plans=[p for p in plans if counts[p['h']]>hosts[p['h']]['enter'][0]+hosts[p['h']]['leave'][0]]
    print('TEMPORAL_INTERVALS',len(plans),'banks',len({p['h'] for p in plans}),'alternatives',sum(len(p['alts']) for p in plans),flush=True)
    return plans
def controls(cells,hosts,plans,alloc,tmp):
    r=[]
    byhost=defaultdict(list)
    for p in plans:
        p['enable']=alloc.alloc();r.append(bs(0,p['enable']))
        p['choice']=[]
        # Exclusive first valid alternative. All required physical guards
        # must be active, so no paid gates are executed on inactive sources.
        for q in p['alts']:
            a=alloc.alloc();p['choice'].append(a)
            r.append(bs(1,a))
            for i in q:
                g=cells[i]['g'];raw=g&0x7fffffff
                r.extend([bs(not bool(g>>31),tmp),flip(tmp,raw),gate(192,bit=a,g=tmp)])
            r.append(gate(192,bit=a,g=p['enable']))
            r.append(gate(193,bit=p['enable'],g=a))
        byhost[p['h']].append(p)
    for h,ps in byhost.items():
        host=hosts[h];need=host['enter'][0]+host['leave'][0]+1
        u=[alloc.alloc() for _ in range(need)]
        r.extend(bs(0,x) for x in u)
        for p in ps:
            e=p['enable']
            for j in range(len(u)-1,0,-1):
                r+=conds([e,u[j-1]],[bs(1,u[j])])
            r.append(gate(193,bit=u[0],g=e))
        host['adopt']=u[-1]
        # Mask every alternative and relation enable by the exact bank
        # amortization threshold. This gives per-history paid nonincrease.
        r.extend([bs(1,tmp),flip(tmp,u[-1])])
        for p in ps:
            r.append(gate(192,bit=p['enable'],g=tmp))
            for a in p['choice']:r.append(gate(192,bit=a,g=tmp))
    return r
def verify_schedule(cells,charts,plans):
    atoms=sorted({0}|{a for c in cells for v in c['forms'] for a in v})
    ids={a:i for i,a in enumerate(atoms)};assert ids[0]==0
    N=len(ids);need={i for p in plans for r in p['alts'] for i in r}
    mask=(1<<N)-1
    def product(a,b):
        # Canonical square-free ANF packed in the upper triangle.
        # The distinguished constant coordinate 0 is treated separately.
        z=(a&b&1)
        if a&1:
            for j in inds(b&~1):z^=1<<(j*N+j)
        if b&1:
            for j in inds(a&~1):z^=1<<(j*N+j)
        a&=~1;b&=~1
        for i in inds(a):z^=(b&~((1<<i)-1))<<(i*N)
        for i in inds(b):z^=(a&~((1<<(i+1))-1))<<(i*N)
        return z
    anf={}
    for i in need:
        raw=[sum(1<<ids[a] for a in v) for v in cells[i]['forms']]
        f=[xor(raw[j] for j in inds(row))^1 for row in charts[i][:10]]
        anf[i]=xor(product(f[2*j],f[2*j+1]) for j in range(5))
    checks=0
    for p in plans:
        for r in p['alts']:
            assert xor(anf[i] for i in r)==0
            checks+=1
    print('PHYSICAL_ANF_ALTERNATIVES',checks,'atoms',N,'cells',len(need),flush=True)

def phase_identity():
    for a in range(1<<13):
        l=[(a>>j)&1 for j in range(13)]
        p=[l[2*j]&l[2*j+1] for j in range(5)]
        bank=xor(p)
        assert (int(all(p+l[10:]))==int(all([bank]+p[1:]+l[10:])) )
def phase_body(cell,chart,hosts,plans,uses,special,mode):
    w=cell['w'];coin=cell['coin']
    cols=trans(tuple(chart),12);assert inv(cols) is not None
    tr=linear(cols,w)
    r=tr+[gate(17,i) for i in w]
    free=list(QSCR);nodes=[];roots=[]
    own=hosts[special['h']]['q'] if mode else None
    for j in range(5):
        a,b=w[2*j:2*j+2]
        if j==0 and mode=='pivot':t=own
        elif j==0 and mode=='start':
            t=own;r.append(gate(49,a,b,t))
        else:
            t=free.pop(0);r.append(gate(49,a,b,t));nodes.append((t,a,b))
        roots.append(t)
    leaves=roots+w[10:]+[cell['pos']]
    # Huffman-style balanced reduction, preserving the exact conjunction.
    heap=[(0,i,q) for i,q in enumerate(leaves)];heapq.heapify(heap);j=20
    while len(heap)>3:
        da,_,a=heapq.heappop(heap);db,_,b=heapq.heappop(heap)
        t=free.pop(0);r.append(gate(49,a,b,t));nodes.append((t,a,b))
        heapq.heappush(heap,(max(da,db)+1,j,t));j+=1
    r.append(gate(48,*[x[2] for x in heap]))
    # Transfer the complete parity to every live parent accumulator.
    # In a pivot mode the original bank itself is the entire parity.
    for p in uses:
        if p is special and mode=='pivot':continue
        dst=hosts[p['h']]['q']
        if p is special and mode=='start':
            r.extend(cx(q,dst) for q in roots[1:]);continue
        if p['hi']==cell['idx']:continue
        flags=[a for q,a in zip(p['alts'],p['choice']) if cell['idx'] in q]
        source=[own] if mode=='pivot' else roots
        for a in flags:
            r.extend(cx(q,dst,a) for q in source)
    for t,a,b in reversed(nodes):
        r.extend([measure(t,coin),cg(32,a,b,coin)])
    if mode=='pivot':
        r.append(measure(own,coin))
        r.extend(cg(32,w[2*j],w[2*j+1],coin) for j in range(5))
    r.extend(gate(17,i) for i in reversed(w));r+=tr[::-1]
    nh=sum((o[0]&127)==80 for o in r);npay=sum((o[0]&127) in (48,49,50) for o in r)
    assert nh==(9 if mode=='start' else 10)
    assert npay==(10 if mode=='pivot' else 11)
    return r
def main():
    src,dst,cellpath,chartpath,loanpath,mappath=sys.argv[1:]
    assert sha(src)==PARENT;t=Tape(src);cells=read_cells(cellpath)
    lo,hi,hosts=read_loans(loanpath)
    def unchanged(why):
        print('NO_JOINT_REWRITE',why,flush=True)
        import shutil
        shutil.copyfile(src,dst);np.flatnonzero((t.ops&127)==80).astype('<u8').tofile(mappath)
    if not Path(chartpath).exists() or not hosts:
        unchanged('chart_or_bank_not_certified');return
    plan=json.loads(Path(chartpath).read_text());charts={i:r for i,point,r in plan['charts']}
    hosts=hosts[:14]
    for h in hosts:assert h['q'] not in QSCR
    written=stable_masks(t,lo,hi)
    plans=schedule(cells,plan['all_relations'],hosts,written)
    if not plans:unchanged('no_profitable_stable_guard_intervals');return
    phase_identity()
    verify_schedule(cells,charts,plans)
    alloc=Bits();tmp=alloc.alloc();scratch=[alloc.alloc() for _ in range(3)]
    pre=controls(cells,hosts,plans,alloc,tmp);post=[]
    for h in hosts:
        if 'adopt' in h:
            pre+=guard_block(h['adopt'],loan_ops(h['enter'],h['q'],scratch))
            post+=guard_block(h['adopt'],loan_ops(h['leave'],h['q'],scratch))
    bycell=defaultdict(list);special={}
    for p in plans:
        for i in sorted(set().union(*[set(r) for r in p['alts']])):bycell[i].append(p)
        for i,mode in [(p['lo'],'start'),(p['hi'],'pivot')]:
            assert i not in special;special[i]=(p,mode)
    patches=[(lo,lo,pre),(hi,hi,post)]
    oldhm=np.flatnonzero((t.ops&127)==80).astype('<u8')
    keys_by_patch={};fresh=1<<60
    for i,ps in sorted(bycell.items()):
        c=cells[i];assert i in charts
        a,b=np.searchsorted(oldhm,[c['lo'],c['hi']]);assert b-a==10
        oldkey=int(oldhm[b-1])
        if i in special:
            p,mode=special[i]
            fast=phase_body(c,charts[i],hosts,plans,ps,p,mode)
            slow=phase_body(c,charts[i],hosts,plans,ps,None,None)
            # Build a positive complement before the guarded alternative.
            # tmp is otherwise dead throughout the central scan.
            rr=[bs(1,tmp),flip(tmp,p['enable'])]+guard_block(p['enable'],fast)+guard_block(tmp,slow)
            chunks=[fast,slow]
        else:
            rr=phase_body(c,charts[i],hosts,plans,ps,None,None);chunks=[rr]
        kk=[]
        for z in chunks:
            n=sum((x[0]&127)==80 for x in z)
            kk.extend(range(fresh,fresh+n-1));fresh+=n-1;kk.append(oldkey)
        assert len(kk)==sum((x[0]&127)==80 for x in rr)
        patches.append((c['lo'],c['hi'],rr));keys_by_patch[c['lo']]=kk
    assert all(p[2] for p in patches)
    t.write(dst,patches)
    with open(dst,'r+b') as f:f.seek(24);f.write(struct.pack('<I',alloc.n))
    cur=0;keys=[]
    for a,b,r in sorted(patches):
        x,y=np.searchsorted(oldhm,[a,b])
        keys.extend(oldhm[cur:x].tolist());keys.extend(keys_by_patch.get(a,[]));cur=y
    keys.extend(oldhm[cur:].tolist());np.asarray(keys,dtype='<u8').tofile(mappath)
    print('JOINT_CANDIDATE',sha(dst),'bits',alloc.n,'physical_cells',len(bycell),'plans',len(plans),'static_hmr',len(oldhm),'->',len(keys),flush=True)
if __name__=='__main__':main()
