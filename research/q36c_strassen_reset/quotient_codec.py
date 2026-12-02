"""Adaptive determinant/syzygy codec, reference arithmetic only.
Metadata is data-dependent; no coherent physical encoder claimed."""
from reset_fiber import W,mul,inv,add,pmul,scale,transfer,params,trim
from pathlib import Path
import random,json,statistics
def deg(a):return len(a)-1 if any(a) else -1
def poly(a):return trim(list(a)) if a else [0]
def divmodp(a,b,stats=None):
 a=poly(a);b=poly(b);assert deg(b)>=0
 q=[0]*max(1,deg(a)-deg(b)+1);ib=inv(b[-1])
 if stats is not None:stats['inv']+=int(b[-1]!=1)
 for i in reversed(range(max(0,deg(a)-deg(b)+1))):
  v=a[i+len(b)-1];c=mul(v,ib);q[i]=c
  if stats is not None:stats['mul']+=int(v!=0 and ib!=1)
  if c:
   for j,x in enumerate(b):
    a[i+j]^=mul(c,x)
    if stats is not None:stats['mul']+=int(x!=0 and x!=1 and c!=1)
 return poly(q),poly(a)
def exact(a,b,stats=None):
 q,r=divmodp(a,b,stats);assert r==[0];return q
def product(xs):
 r=[1]
 for x in xs:r=pmul(r,x)
 return r
def pm(a,b,s):
 if s is not None:s['mul']+=sum(x not in (0,1) and y not in (0,1) for x in a for y in b)
 return pmul(a,b)
def invmod(a,m,s):
 if deg(m)==0:return [0]
 r0,r1=m,divmodp(a,m,s)[1];t0,t1=[0],[1]
 while r1!=[0]:
  q,r=divmodp(r0,r1,s);r0,r1=r1,r;t0,t1=t1,add(t0,pm(q,t1,s))
 assert deg(r0)==0 and r0[0]
 iv=inv(r0[0]);s['inv']+=int(r0[0]!=1);s['mul']+=sum(x not in (0,1) and iv!=1 for x in t0)
 return divmodp(scale(t0,iv),m,s)[1]
def factors(weights):
 out=[]
 for w in weights[1:]:
  h=scale(w,inv(w[-1]))
  for i,(f,e) in enumerate(out):
   if f==h:out[i]=(f,e+1);break
  else:out.append((h,1))
 return out
def normalize(A,weights):
 a,c=transfer(A,weights,[1],[0]);b,d=transfer(A,weights,[0],[1]);return a,exact(b,weights[0]),c,exact(d,weights[0])
def witness_len(k,ra,rc):
 if ra<0:return k-1
 if rc<0:return k
 return max(0,min(k-ra,k-1-rc))
def mode(k,ra,rc):
 if ra<0:return 'a0'
 if rc<0:return 'c0'
 return 'b' if k-ra<=k-1-rc else 'd'
def make_record(weights,M):
 k=len(weights);a,b,c,d=M;fac=factors(weights);g=[1];exps=[];aa,cc=a,c
 for f,maxe in fac:
  e=0
  for _ in range(maxe):
   a1,r1=divmodp(aa,f);c1,r2=divmodp(cc,f)
   if r1!=[0] or r2!=[0]:break
   aa,cc=a1,c1;e+=1;g=pmul(g,f)
  exps.append(e)
 ra,rc=deg(aa),deg(cc);t=witness_len(k,ra,rc);md=mode(k,ra,rc)
 if md=='a0':h=d
 elif md=='c0':h=b
 elif md=='b':h=divmodp(b,aa)[0]
 else:h=divmodp(d,cc)[0]
 assert deg(h)<t or h==[0]
 aw=aa if ra>=0 else [];cw=cc if rc>=0 else [];hw=(h+[0]*t)[:t]
 words=aw+cw+hw;assert len(words)<=2*k+1
 tag=0;pos=0
 for e,(_,mx) in zip(exps,fac):
  n=mx.bit_length();tag|=e<<pos;pos+=n
 db=(k+1).bit_length();tag|=(ra+1)<<pos;pos+=db;tag|=(rc+1)<<pos;pos+=db
 for i,v in enumerate(words):tag|=v<<(pos+12*i)
 capacity=pos+12*(2*k+1);assert tag.bit_length()<=capacity
 return tag,capacity,dict(ra=ra,rc=rc,degree_g=deg(g),words=len(words),h_words=t,tag_bits=pos,mode=md)
def decode(weights,record):
 k=len(weights);fac=factors(weights);pos=0;g=[1]
 for f,mx in fac:
  n=mx.bit_length();e=(record>>pos)&((1<<n)-1);pos+=n;assert e<=mx
  for _ in range(e):g=pmul(g,f)
 db=(k+1).bit_length();ra=((record>>pos)&((1<<db)-1))-1;pos+=db;rc=((record>>pos)&((1<<db)-1))-1;pos+=db;t=witness_len(k,ra,rc)
 def get(n):
  nonlocal pos
  z=[(record>>(pos+12*i))&4095 for i in range(n)];pos+=12*n;return poly(z)
 a,c,h=get(ra+1),get(rc+1),get(t)
 delta=exact(product(weights[1:]),g);s={'mul':0,'inv':0};md=mode(k,ra,rc)
 if md=='a0':b=exact(delta,c,s);d=h
 elif md=='c0':d=exact(delta,a,s);b=h
 elif md=='b':
  b0=divmodp(pm(delta,invmod(c,a,s),s),a,s)[1]
  d0=exact(add(delta,pm(c,b0,s)),a,s)
  b=add(b0,pm(a,h,s));d=add(d0,pm(c,h,s))
 else:
  d0=divmodp(pm(delta,invmod(a,c,s),s),c,s)[1]
  b0=exact(add(delta,pm(a,d0,s)),c,s)
  b=add(b0,pm(a,h,s));d=add(d0,pm(c,h,s))
 assert deg(b)<=k-1 and deg(d)<=k-2
 return pmul(g,a),b,pmul(g,c),d,s
def main():
 rng=random.Random(20261203);summ=[];allchecks=0
 for start in range(2,28,2):
  for k in range(2,29-start,2):
   ws=W[start-1:start-1+k];counts={};rec=[]
   cases=[[[rng.randrange(4096),rng.randrange(4096)] for _ in range(k)] for _ in range(32)]
   for _ in range(8):cases.append(params(ws,[[rng.randrange(4096),rng.randrange(4096)] for j in range((k//2+1)//2)])[0])
   cases.extend([[[0,0] for _ in range(k)],[[1,0] for _ in range(k)],[[0,1] for _ in range(k)]])
   for A in cases:
    M=normalize(A,ws);a,b,c,d=M
    assert add(pmul(a,d),pmul(c,b))==product(ws[1:])
    x,cap,m=make_record(ws,M);aa,bb,cc,dd,s=decode(ws,x);assert (aa,bb,cc,dd)==M,(start,k,m)
    rec.append({**m,**s});counts[m['mode']]=counts.get(m['mode'],0)+1;allchecks+=1
   rr={'start':start,'length':k,'checks':len(cases),'record_capacity_bits':cap,'input_A_bits':24*k,'free_needed_at_exit_bits':cap-24*k,'max_words_used':max(z['words'] for z in rec),'modes':counts,'generic_median_variable_mul_count':statistics.median(z['mul'] for z in rec[:32]),'generic_median_nontrivial_inverse_count':statistics.median(z['inv'] for z in rec[:32])};summ.append(rr)
   if start+k==28:print(rr,flush=True)
 print('all exact roundtrips',allchecks,'aligned even windows',len(summ))
 Path('codec_receipt.json').write_text(json.dumps(summ,indent=2)+'\n')
if __name__=='__main__':main()
