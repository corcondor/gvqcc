"""Independent Gemini invariant audit (research only).
Original circuit builder Syed Asad Ali (Apache-2.0); retain NOTICE/LICENSE.
Requires owner-provided 1421.4375 and 1420.5000 KMBs and repro.py.
No KickMix, no official-verifier claim.
"""
from repro import parse,ser,meta,add,mul,N
from pathlib import Path
import argparse,hashlib,collections,functools,json
import numpy as np
D=Path(__file__).resolve().parent
P0='aac3cb2d1db273279a6e3478812b65b3333e8028f604414745c81d5581c7715f'
P1='be74d28cb413fa6fd5592fe9a413b1e9dd8a0ba54d965904b0b3c23709d42e8d'
def read(path,sha):
 raw=path.read_bytes();assert hashlib.sha256(raw).hexdigest()==sha
 k=parse(raw);assert ser(k,k[-1])==raw;return k
def replay(ops,md,xs,cuts):
 B,gs,coins,paid=md;A=(1<<len(xs))-1;one={0:A}
 init=[{0:int.from_bytes(np.packbits((xs>>j)&1,bitorder='little'),'little')} for j in range(22)]+[{} for _ in range(14)]
 init=[{m:v for m,v in f.items() if v} for f in init];q=init[:];st={};sg={};rot=[]
 @functools.lru_cache(None)
 def guard(i):return {m:A for m in B.anf(i)}
 for i,(v,w,m,b) in enumerate(ops):
  if i in cuts:st[i]=q[:]
  v&=127;g=guard(gs[i])
  if v in (0,16,32,48):
   z=g
   for j in w:z=mul(z,q[j])
   sg=add(sg,z)
  elif v==19:rot.append(mul(g,q[w[0]]))
  elif v==80:
   if i in coins:sg=add(sg,mul(mul(g,q[w[0]]),{1<<coins[i]:A}))
   q[w[0]]=mul(q[w[0]],add(one,g))
  elif v==17:q[w[0]]=add(q[w[0]],g)
  elif v==33:q[w[1]]=add(q[w[1]],mul(q[w[0]],g))
  elif v==49:q[w[2]]=add(q[w[2]],mul(mul(q[w[0]],q[w[1]]),g))
  elif v in (34,50):
   u,t=w[-2:];z=mul(add(q[u],q[t]),g)
   if v==50:z=mul(z,q[w[0]])
   q[u]=add(q[u],z);q[t]=add(q[t],z)
  elif v not in (1,64,65,66):raise ValueError(v)
 assert q==init
 return st,sg,rot
def align(o,n,co,cn):
 pairs=[]
 for i,j in list(zip(range(13527),range(13527)))+list(zip(range(13932,14000),range(13782,13850)))+[(14001,13850)]+list(zip(range(14003,len(o)),range(13851,len(n)))):
  if i in co or j in cn:
   assert i in co and j in cn;pairs.append((i,j))
 def group(ops,coins,lo,hi):
  d=collections.defaultdict(list)
  for i in range(lo,hi):
   if i in coins:d[ops[i][2]].append(i)
  return d
 l=group(o,co,13527,13932);r=group(n,cn,13527,13782)
 for m in sorted(l.keys()&r.keys()):
  if len(l[m])==len(r[m]):pairs.extend(zip(l[m],r[m]))
 maps=[{co[i]:v for v,(i,j) in enumerate(pairs)},{cn[j]:v for v,(i,j) in enumerate(pairs)}];v=len(pairs)
 for m,c in zip(maps,(co,cn)):
  for i in c.values():
   if i not in m:m[i]=v;v+=1
 return maps,len(pairs)
def remap(f,m):
 out={}
 for key,val in f.items():
  t=0
  while key:
   u=key&-key;t|=1<<m[u.bit_length()-1];key^=u
  assert t not in out;out[t]=val
 return out
def unpack(z,nn):return np.unpackbits(np.frombuffer(z.to_bytes((nn+7)//8,'little'),np.uint8),bitorder='little')[:nn]
def bits(xs):return int.from_bytes(np.packbits(xs,bitorder='little'),'little')
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--old',type=Path,default=D/'invsqrt36_1421_4375.kmb');ap.add_argument('--new',type=Path,default=D/'invsqrt36_1420_5000.kmb');ap.add_argument('--limit',type=int,default=N);ap.add_argument('--out',type=Path,default=D/'gemini_invariants_receipt.json');args=ap.parse_args()
 assert 1<=args.limit<=N
 old,new=read(args.old,P0),read(args.new,P1);assert old[1][1:4]==new[1][1:4] and dict(old[2])[10]==dict(new[2])[10]
 o,n=old[-1],new[-1];assert o[:13527]==n[:13527] and o[13932:14000]==n[13782:13850] and o[14001]==n[13850] and o[14003:]==n[13851:]
 MO,MN=meta(o),meta(n);assert MO[-1]==1421.4375 and MN[-1]==1420.5
 co,cn=MO[2],MN[2];maps,pair_count=align(o,n,co,cn)
 B,gs,coins,_=MN
 ac,bc,cc=[B.node(coins[i],0,1) for i in (13617,13623,13679)]
 def OR(a,b):return B.XOR(B.XOR(a,b),B.AND(a,b))
 gab=OR(ac,bc);g3=B.AND(B.NOT(gab),cc);gall=OR(gab,cc)
 assert gs[13630]==gab and gs[13685]==g3 and gs[13761]==gall
 assert B.AND(gab,g3)==0 and B.prob(gab)==.75 and B.prob(g3)==.125 and B.prob(gall)==.875
 stats=collections.Counter();scale_stats=[collections.Counter() for _ in range(11)];care8={};care9={};cofactor_rows=set();g6rows=set();examples=[];match_miter=True;first_failure=None
 active=[0,3,4,8,12,20,23,33]
 for low in range(1,args.limit+1,262144):
  xs=np.arange(low,min(low+262144,args.limit+1),dtype=np.uint32);nn=len(xs);A=(1<<nn)-1
  so,po,ro=replay(o,MO,xs,{8286,20305})
  sn,pn,rn=replay(n,MN,xs,{13527,13530,13547,13566,13575,13588,13679,13685,13698,13710,13724,13764})
  if match_miter and (remap(po,maps[0])!=remap(pn,maps[1]) or [remap(z,maps[0]) for z in ro]!=[remap(z,maps[1]) for z in rn]):match_miter=False;first_failure=low
  def fixed(f):assert set(f)<={0};return f.get(0,0)
  def qo(t,j):return fixed(so[t][j])
  def q(t,j):return fixed(sn[t][j])
  E1=qo(8286,18)^((qo(8286,13)^qo(8286,28)^qo(8286,14))&qo(8286,1))^qo(8286,13)^(qo(8286,13)&qo(8286,17))
  scales=(22-(np.floor(np.log2(xs)).astype(np.int32)+1))//2
  assert E1==bits(scales==5)==(qo(20305,9)&qo(20305,25));stats['scale_residual']+=E1.bit_count()
  z={j:q(13527,j) for j in (2,8,9,14,19,20,23,24,30)}
  h=z[23]&z[8];L=z[8]^z[20]^z[24];P10=L&(A^h);p1=P10&z[8]
  assert z[9]==h and z[30]==P10 and p1==q(13530,7)==(L&(z[8]^h))
  assert q(13547,30)==(z[14]^z[8]^z[2]^p1)&z[19]
  assert not (z[24]&h)
  assert P10==L^((z[8]^z[20])&h)
  stats['P5_support']+=h.bit_count();stats['q24_times_P5']+=(z[24]&h).bit_count()
  p2=(z[14]^z[8]^z[20])&(z[14]^z[2]);p3=q(13547,30);p4=(z[19]^z[8]^p3)&(z[8]^z[2]^p2)
  assert q(13566,7)==p2 and q(13575,9)==p4
  G6=z[8]^p4;assert q(13588,7)==q(13527,11)&G6
  packed=np.zeros(nn,np.uint8)
  for j,v in enumerate((z[14],z[30],z[19],z[8]^z[20],z[8],z[2],G6)):packed|=unpack(v,nn).astype(np.uint8)<<j
  g6rows.update(map(int,np.unique(packed)))
  gan=B.anf(gs[13685]);gp={m:A for m in gan}
  def restricted(f):
   z=mul(f,gp)
   if not z:return 0
   assert set(z)==set(gan) and len(set(z.values()))==1
   return next(iter(z.values()))
  y=[restricted(f) for f in sn[13685]];target=restricted(sn[13679][15]);assert y[7]==y[14]==y[15]==y[30]==0
  h=y[23]&y[8];z=y[23];a=y[3]^A^y[33]^y[12]^y[8]^z;b=y[0]^z
  l=y[4]^y[8]^y[12]^y[20]^z;d=A^y[8]^y[12];m=((y[3]^d)&(y[33]^d))^d
  p=a&b;rr=A^a^b
  def phase(u):
   pp=(a^u)&(b^u)
   return z^u^pp^((l^pp)&(m^z^u^pp))
  assert phase(h)==target
  assert restricted(sn[13698][3])==a^h and restricted(sn[13698][0])==b^h
  assert restricted(sn[13710][3])==y[3]^d and restricted(sn[13710][33])==y[33]^d
  ph=(a^h)&(b^h)
  assert restricted(sn[13724][4])==l^ph and restricted(sn[13724][30])==m^z^h^ph
  e=phase(h)^phase(0);e0=h&((a^b)&(A^l));e1=h&((A^a^b)&(m^z^a))
  assert not(e0&e1) and e==e0^e1
  assert e==h&(A^m^b^((a^b)&(b^l^m)))
  assert e==h&(((A^rr)&(A^l^p))^(rr&(m^z^p)))
  stats.update(late_defect=e.bit_count(),unequal=e0.bit_count(),equal=e1.bit_count(),target_ones=target.bit_count(),late_h=h.bit_count(),defect_and_q9=(e&y[9]).bit_count(),defect_and_not_q9=(e&(A^y[9])).bit_count())
  ee=unpack(e,nn).astype(bool);ee0=unpack(e0,nn).astype(bool);ee1=unpack(e1,nn).astype(bool);hh=unpack(h,nn).astype(bool)
  for i in range(11):
   sm=scales==i;scale_stats[i].update(inputs=int(sm.sum()),defect=int((ee&sm).sum()),unequal=int((ee0&sm).sum()),equal=int((ee1&sm).sum()),P5=int((hh&sm).sum()))
  w=np.zeros(nn,np.uint16)
  for i,j in enumerate(active+[9]):w|=unpack(y[j],nn).astype(np.uint16)<<i
  tt=unpack(target,nn).astype(np.uint16);wd=w|(tt<<9)
  for u in np.unique(wd):
   u=int(u);care8.setdefault(u&255,set()).add((u>>9)&1);care9.setdefault(u&511,set()).add((u>>9)&1)
  ww=np.zeros(nn,np.uint8)
  for j,f in enumerate((a,b,l,m,z,y[9],e)):ww|=unpack(f,nn).astype(np.uint8)<<j
  cofactor_rows.update(map(int,np.unique(ww[hh])))
  if len(examples)<20:examples.extend(map(int,xs[ee][:20-len(examples)]))
  stats['inputs']+=nn;print('checked',stats['inputs'],'E',stats['late_defect'],'miter',match_miter,flush=True)
 g6care={}
 for w in sorted(g6rows):
  assert w&63 not in g6care or g6care[w&63]==w>>6;g6care[w&63]=w>>6
 g6cols=[sum(((w>>i)&1)<<j for j,w in enumerate(sorted(g6care))) for i in range(6)]
 g6target=sum(g6care[w]<<j for j,w in enumerate(sorted(g6care)))
 spec=[3049311666787660,3546570773915030,4255214752728600,4468550613338080,4503462255523840,4503599560261632];spec_t=3096109049540608
 spec_care={sum(((v>>i)&1)<<j for j,v in enumerate(spec)):(spec_t>>i)&1 for i in range(52)}
 chart_match={w^4:v for w,v in g6care.items()}==spec_care
 if args.limit==N:assert chart_match and match_miter
 result=dict(g6_care=len(g6care),g6_columns=g6cols,g6_target=g6target,g6_spec_after_q19_complement=chart_match,old_sha=P0,new_sha=P1,expected_paid=[MO[-1],MN[-1]],paired_measurement_coins=pair_count,independent_local_coins=[len(co)-pair_count,len(cn)-pair_count],full_miter=match_miter and args.limit==N,miter_first_failure=first_failure,stats=dict(stats),scale_breakdown=[dict(x) for x in scale_stats],care8=len(care8),care8_conflicts=sum(len(v)>1 for v in care8.values()),care9=len(care9),care9_conflicts=sum(len(v)>1 for v in care9.values()),cofactor_rows=sorted(cofactor_rows),defect_first_examples=examples,guards={'first':.75,'late':.125,'cleanup':.875},official_rerun=False)
 args.out.write_text(json.dumps(result,indent=2));print(json.dumps(result,indent=2))
if __name__=='__main__':main()
