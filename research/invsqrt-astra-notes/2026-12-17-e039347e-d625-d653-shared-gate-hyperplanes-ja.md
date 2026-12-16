# 逆平方根 36Q D625–653：Gを1積で直書きできる保持式2本を、旧q25の16入力証人で退ける

2026-12-17 JST。比較親 [D553](https://github.com/corcondor/gvqcc/blob/b217c5a57d24f1f1bc5c47665d91b591e479ce0d/research/invsqrt-astra-notes/2026-12-17-e039347e-d529-d553-two-time-mixed-phase-ja.md) e039347e769dfa4c62363bdcce1056e31cf54bc0c599e8f4a7d79dedf48c81cb、36Q・33一般角・期待6 T、期待実行paid 1,391.34375、費用58,632.643456。**全体差0。未採用。** この置換は局所の必要条件で棄却したため、新KMB・公式再走・提出なし。限定モデルの反証であり、全回路の限界を示すものではない。

前の [D624](https://github.com/corcondor/gvqcc/blob/84ffc67ae9b00e22744dcf8a477ea0c6a75d205a/research/invsqrt-astra-notes/2026-12-17-e039347e-d593-d624-last-carry-sign-rank-ja.md) は最後の加算までq31を保持してGの消去に使った。今度はその前の加算の入口の書込み先を変える。HMRの相対符号は [KickMix §II.1 (1), §III.1.3](https://arxiv.org/html/2610.23832v2#S2.SS1)、[Kornerup–Sadun–Soloveichik §2.3](https://arxiv.org/html/2110.08973v3#S2.SS3)。線形形式の積を数える範囲は [Soeken §II (3)–(4)](https://arxiv.org/pdf/2005.01778)。[ATG §17.2 Fig.5](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/paper.pdf) から借りる着想は「必要な成分をどの線でどこまで運び、どこで返すか」。幾何価格はpaidに換算していない。

## 1．一つ目の上位加算を横断する4方向

以下、＋はXOR、積は AND、Q₂(X),Q₃(X)は定数込みの高々2次・3次単項式の評価列空間。時刻はKMX宣言23行込み1始まり、命令直前。b1985=1、他の生HMRは0にした固定履歴だけで不成立を示す。全3,133,452入力からL33358の13線をキーに512語へ圧縮し、各語の中で対象関数が一致することを確認する。a,b,c,d,e,t,r,z はこの時点の q5,10,12,20,33,26,6,35。

- L33755 HMR q25 b1985 の符号はL34505 CCX q7 q11 q24 の出力KとL34527 CCZ q5 q6 q10で払う。K=(P+t+e)(q11+t)。L34602 HMR q24 b1993 で返す。
- L34612 のq9,8,31,7,14 を E,T,J,P,Ar とする。J₀=J+t+z、CA=Ar+J+z、CH=q25@33358+q23@33402+z。このCHはq23@34612と既存線のXORで行き来できる。
- L34848 CCX q14 q31 q30 を通り、L34899 の後の R=Ar+(z+Ar)(r+J) が上位加算の最初の桁上げ。親はb1985=1でL34968 HMR q30 b1616を先に行い、L35296 CCZ q14 q31 q22 if（外側ガードb1985かつb2001）を必要とする。Rを残して除ければ、このガードだけで枝内0.5、全体期待0.25 paidの粗利。**粗利は成果ではない**。
- 後段L35906あるいはL37014に対応するG=d+(b+c)(b+d)(b+e)は、EとJ₀を失うとL36789以降のEのHMR補正に影響する。J₀とCHを1方向J₀+CHだけにしてTを残す案は、Rを無償で戻しGも1積で作れるが、その後でEの無料符号を戻せなかった。そこでJ₀とEとCAを残し、4番目を新しいFとする。

## 2．二つの超平面を使って F を逆算する

W=(1,a,b,c,d,e,t,r,J₀,E,T,P,CA,CH)、V=(1,a,b,c,d,e,t,r,J₀,E,G)、B=(1,a,b,c,d,e,t,r,J₀,E,CA)。zはこのサブモデルの生成辞書に入れず、q25の反証側では渡した。必要な条件を次に固定する。

1. F=CH+uv+A（u,v,AはWの線形形式）。L34505の1積をFに転用する場合。z、q11、別の時間の未指定積を新しい生成因子に許すモデルはここに含めない。
2. 1積だけで G=A′+ℓ(B)(F+B′) と直接作る。ℓ=0側はGがB上の線形形式、ℓ=1側でFはGとBの線形形式の和。後者はFからVのG以外の既存線を引いて正規化し、F=GまたはG+CAにできる。定数以外のℓを両側込みで走査した。量子データℓでは分岐しない。
3. CA=Q₂(V)+L(V)F として無償返却し、F自身は1 CCZ+Z/CZまで。必要条件 F∈Q₃(V) および L=0上でCA∈Q₂(V) を課す。これは単独の時刻・辞書に限る。L=1定数も含む。

2と3の組で残るℓは30候補（いずれもℓ=1側がG+CA）。両式の同時消去で10種類・14組。Fの値の自由方向は各11～18本。F=CH+Q₂(W)との交差後、WにCHを含めた場合は13組、含めない場合は1組。1積と線形補正に落とすと、CHを第2因子に使う次の2式が残る。

    ℓ=b+e
    F1=CH+ℓ(b+c+T+CA+CH)+1+a+b
    F2=CH+ℓ(d+t+r+J₀+T+CA+CH)+1+a+c+d+t+r+J₀
    G=d+ℓ(Fi+CA+d)

両者ともCAは無償で清算できる。F2は旧CHの消去までQ₂(WのCH以外とF2)で支払える。だが F1,F2 はQ₂(V)を法とすると同一、Q₃(V)には入るが単一CCZとは等価でない。具体的には、F+Q₂(V)が単一三つ組の積なら、各因子を含む3次元部分空間の全非零方向uについて F∈Q₂(V)+uQ₂(V)。この必要条件で方向を絞り、2方向u,vごとに F∈Q₂(V)+uvV を解いた。該当解なし。

## 3．もっと手前で破れる16入力の証人

さらに K の代わりに Fi を生成すると、旧 q25 の HMR 符号をL34527で払えない。W、z、旧q11、Fi を全て同時に使えるように緩和した Q₃ に q25 を付けると、F1は293→294、F2は290→291。各行の整数入力で、全ての3次以下の評価列の XOR は0、旧q25だけ1。定数を含むので大域位相でも救えない。既払いのKも別に残せばそれぞれ320→320、318→318で、この証人は使えなくなる。その場合は新しい積の生成費が生じる。旧符号を別時刻へ移す構成までの不可能性ではない。

    F1: 153 231 243 369 386 503 623 637 661 687 715 725 737 766 826 1354
    F2: 18 38 59 90 159 286 303 314 339 389 419 469 551 779 807 865

## 4．再現

strict_d653.py、SHA-256 825386ae6974496a4f41778182a71bd44c284f57318a144b8f39463497eb23f7（下のコード本文・改行末尾2個）。Python 3.12.16、NumPy 2.3.5、KickMix 1.0.0。乱数なし。親を strict_d553.kmb として同じ場所に置き、OPENBLAS_NUM_THREADS=1 nice -n17 python -Bu strict_d653.py。終了0、計算部CPU 3.58秒、実時間3.49秒。全体公式検証時間ではない。再開は同一コマンド。前段Kを転用したまま持ち場所だけを増やす枝には戻らない。別の区間で、測定値の書込みをまとめて既存積へ移せるかを調べる。

```python
import numpy as np, kickmix as km, hashlib
from itertools import combinations
from operator import xor
from functools import reduce
from pathlib import Path
N=3133452
f='strict_d553.kmb'
assert hashlib.sha256(Path(f).read_bytes()).hexdigest()=='e039347e769dfa4c62363bdcce1056e31cf54bc0c599e8f4a7d79dedf48c81cb'
d=['']+str(km.Circuit.from_file(f)).splitlines()
def replay(raw=0,end=None,xx=None,lines=d):
 M=(1<<N)-1
 xx=np.arange(1,N+1,dtype="u4")
 q=[int.from_bytes(np.packbits(((xx>>i)&1).astype('u1'),bitorder='little').tobytes(),'little')for i in range(22)]+[0]*14
 b=[0]*6112;h=1;st=[]
 for j,l in enumerate(lines[1:(end+1 if end is not None else None)],1):
  w=l.split();g=w[0]
  if g in ('APPEND_TO_REGISTER','REGISTER'): continue
  f=h
  if 'if'in w:f &= b[int(w[-1][1:])];w=w[:-2]
  if g=='PUSH_CONDITION':st.append(h);h=f;continue
  if g=='POP_CONDITION':h=st.pop();continue
  p=[int(i[1:])for i in w[1:] if i[0] in ('q','b')]
  yield j,g,p,f,q,b
  if not f:continue
  if g=='BIT_INVERT':b[p[0]]^=1
  elif g=='HMR':q[p[0]]=0;b[p[1]]=raw>>p[1]&1
  elif g=='X':q[p[0]]^=M
  elif g=='CX':q[p[1]]^=q[p[0]]
  elif g=='CCX':q[p[2]]^=q[p[0]]&q[p[1]]
  elif g=='SWAP':a,c=p;q[a],q[c]=q[c],q[a]
  elif g=='CSWAP':a,c,d=p;v=q[a]&(q[c]^q[d]);q[c]^=v;q[d]^=v
  elif g not in ('Z','NEG','CZ','CCZ','Z_POW'):raise ValueError(l)


def word(q,indices):
 a=np.zeros(N,dtype="u4")
 for i,k in enumerate(indices):
  v=np.unpackbits(np.frombuffer(q[k].to_bytes((N+7)//8,'little'),'u1'),bitorder='little')[:N].astype('u4')
  a|=v<<i
 return a
def expr(i,V):return reduce(xor,(v for j,v in enumerate(V)if i>>j&1),0)
mask=(1<<N)-1
import time
start=time.monotonic()
def le(a):
 R={};K=[]
 for i,t in enumerate(a):
  m=1<<i
  while t:
   j=t.bit_length()
   if j in R:r,s=R[j];t^=r;m^=s
   else:R[j]=(t,m);break
  if not t:K.append(m)
 return R,K
def solve(R,t):
 m=0
 while t:
  j=t.bit_length()
  if j not in R:return
  a,b=R[j];t^=a;m^=b
 return m
def loc(z):
 while z:b=z&-z; yield b.bit_length()-1;z^=b
from operator import and_

import os,sys,importlib.metadata
from collections import Counter
start_cpu=time.process_time()
print("START",os.getpid(),sys.version,np.__version__,importlib.metadata.version("kickmix"),time.asctime(time.gmtime()),hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
rankker=le
def unpack(v):return np.unpackbits(np.frombuffer(v.to_bytes((N+7)//8,'little'),'u1'),bitorder='little')[:N]
def pack(a):return int.from_bytes(np.packbits(a,bitorder='little').tobytes(),'little')
L=[5,6,8,9,10,11,12,20,24,25,26,33,35]
Gs=[33358,33366,33386,33395,33402,33418,33468,33528,33565,33602,33613,33724,33734,33755,34448,34612,34646,34848,34903,35340,35461]
Q={j:q[:] for j,g,p,f,q,b in replay(1<<1985,35461,lines=d) if j in Gs}
q=Q[33358];x=word(q,L);u,ix,inv=np.unique(x,return_index=True,return_inverse=True)
def cp(z):
 a=unpack(z)[ix]
 assert np.array_equal(a[inv],unpack(z))
 return pack(a)
V=[cp(mask)]+[cp(q[t])for t in L]
A=cp(Q[33386][14]);B=cp(Q[33402][23]);W=cp(Q[33402][15]);Z=cp(q[25])^B
q5,q6,q8,q9,q10,q11,q12,q20,q24,q25,q26,q33,q35=V[1:]
f=V[0]
assert A==((q5^q11^q12^q20)&(q6^q8^q9^q10^q11^q33))^f^q5^q6^q10^q12^q26^q33^q8^q9
assert B==((q11^q24^q26)&A)^q26
assert W==((B^q35)&(B^q11^q25))^B
D=q11^q25^q35
assert W^((q11^q25)&q35)==(B&D)
def poly(V,k):
 J=[w for i in range(k+1)for w in combinations(range(1,len(V)),i)]
 vals=[reduce(and_,(V[t]for t in w),V[0])for w in J]
 return J,vals
def qr(V):return poly(V,2)[1]
def chk(U,t):return solve(rankker(U)[0],t)
def info(U,t):return len(rankker(U)[0]),len(rankker(U+[t])[0])

E,T,J,P,Ar=[cp(Q[34612][i]) for i in [9,8,31,7,14]]
hb=(q10^q20)&(q10^q33)
G=((q10^q12)&hb)^q20
def res(D,t):
 x=0
 while t:
  b=t.bit_length()
  if b in D:t^=D[b][0]
  else:r=1<<(b-1);x^=r;t^=r
 return x
def pairs(U):
 for x in U:
  for y in U:
   if x<y<(x^y):yield x,y

def basis(V):return [p for p,q in rankker(V)[0].values()]

Co=[f,q5,q6,q10,q12,q20,q26,q33,q35]
QQ=(f^q5^q10^q12^q20)&(q5^q10^q12^q33)
assert P==(q5^q10)&(q5^q12) and T==((f^q10^q20)&(q5^q10^QQ)^q5)
assert J==(P^QQ^T^q20^q26^q33^q35) and E==((q26^T)&(q5^q35^J^T)^T)
def linprod(U,t):
 if chk(U,t)!=None:return 0,0,chk(U,t)
 if not chk(qr(U),t):return None
 R0=rankker(U)[0]
 for i in range(2,1<<len(U),2):
  a=expr(i,U)
  r=chk(U+[a&t for t in U[1:]],t)
  if r!=None:return i,(r>>len(U))<<1,r&((1<<len(U))-1)
 return None

V6=[f,q5,q10,q12,q20,q33,q26]
U7=V6+[q6,q35]
J0=J^q26^q35
CH=Z^q35;CA=Ar^J^q35
R=Ar^((q35^Ar)&(q6^J))
R0=R^q35
assert R0==CA^(CA&q6)^((J0^q26^q35)&(CA^q6))
def norm(V,t):
 y,W=poly(V,2);z=chk(W,t)
 return None if z==None else [y[k]for k in loc(z)]
def trq(W,t):
 X=rankker(qr(W))[0];D=res(X,t)
 return (lambda r:D==0 or chk([res(X,x&r)for x in W],D)!=None)

def Q2in(V,y):return chk(qr(V),y)!=None

def ccz(W,t):
 X=rankker(qr(W))[0];r=res(X,t)
 if not r:return(0,0,0)
 if chk(poly(W,3)[1],t)==None:return '-'
 U={i:expr(i,W)for i in range(2,1<<len(W),2)}
 K={i for i,v in U.items()if chk([res(X,w&v)for w in qr(W)],r)!=None}
 for i,j in combinations(sorted(K),2):
  if j>=i^j or i^j not in K:continue
  a=U[i]&U[j];m=chk([res(X,w&a) for w in W],r)
  if m!=None:return(i,j,m)
 return None

def ranks(W,V):
 X=rankker(qr(W))[0];return len(rankker([res(X,t) for t in V])[0])
V=[CA,CH,J0,T,P]

def rank3(n):
 for a in range(1,1<<n):
  for b in range(a+1,1<<n):
   if b>(a^b):continue
   for c in range((a^b)+1,1<<n):
    if c<min(a^c,b^c,a^b^c):yield a,b,c

K0=cp(Q[34612][11])

K=(P^q26^q33)&(K0^q26)
print('K0',chk(U7+[CA,CH,J0,T,P,E],K0),'K',chk(U7+[CA,CH,J0,T,P,E],K))

Vx=U7[:-1]+[J0,E,G]
B=U7[:-1]+[J0,E,CA]

M1=qr(Vx);M3=poly(Vx,3)[1]
X=rankker(M1)[0];Y=rankker(M3)[0]
Qn=rankker(qr(B))[0]
print('ranks',len(X),len(Y),len(Qn))
s=[]
for v in range(2,1<<len(B)):
 ell=expr(v,B)
 if chk([b&(f^ell) for b in B],G&(f^ell))==None:continue
 for y in [0,1]:
  target=(G^(CA if y else 0))&ell
  if chk([w&ell for w in M3],target)==None:continue
  if y==0 and chk([w&ell for w in M1],CA&ell)==None:continue
  H=[(w&ell) for w in Vx+[CA,G]]
  assert y==1;s.append((v,y))
print('conditional count',len(s))

normals=[(i,expr(i,Vx))for i in range(1,1<<len(Vx)) if chk([w & (f^expr(i,Vx))for w in M1],CA&(f^expr(i,Vx)))!=None]
M3=basis(M3)
# reduce CH without assuming cost-free HMR; F may be computed nonlinearly with existing paid.
from collections import defaultdict
classsol=defaultdict(list)
for i0,k in s:
 ell=expr(i0,B)
 # F=(G+CA) on ell=1 after mod linear vars Vx[:-1]
 D,Kern=rankker([w&ell for w in M3])
 z=solve(D,(G^CA)&ell)
 if z is None:continue
 F0=expr(z,M3);Vker=[expr(y,M3)for y in Kern]
 for i,L in normals:
  Y0=[res(X,b&L) for b in Vker]
  Y1,Jx=rankker(Y0)
  k0=solve(Y1,res(X,CA^(F0&L)))
  if k0 is None:continue
  classsol[i0].append((i,len(Jx),F0^expr(k0,Vker),[expr(y,Vker)for y in Jx]))
print('CCZ-compatible necessary',len(classsol),sum(map(len,classsol.values())),Counter(k for y in classsol.values()for i,k,*a in y))
print([(i0,[(i,k)for i,k,*a in v][:3])for i0,v in classsol.items()][:4])


def all_solutions(W,offset,basisv):
 H0,K=rankker(W+basisv)
 target=res(H0,offset)
 def offsets(n):
  for i in range(1<<len(K)):yield n^expr(i,K)
 if target==0:
  for v in offsets(solve(H0,offset)):yield 0,0,v
 # matrices for (u,v) -> u*v modulo survivor equations
 M=[[res(H0,a&z)for z in W[1:]]for a in W[1:]]
 r=[0]*(len(W)-1)
 seen=set()
 for idx in range(1,1<<(len(W)-1)):
  i=idx^(idx>>1)
  r=[v^w for v,w in zip(r,M[(idx&-idx).bit_length()-1])]
  C,K=rankker(r);j=solve(C,target)
  if j is None:continue
  for bits in range(1<<len(K)):
   b=j^expr(bits,K)
   if not(i<b<(i^b)):continue
   t=expr(i<<1,W)&expr(b<<1,W)
   for v in offsets(solve(H0,t^offset)):
    if v>>len(W) in seen:continue
    seen.add(v>>len(W))
    yield i<<1,b<<1,v
out=[];counts=Counter()
for WR in [U7[:-1]+[J0,E,T,P,CA],U7[:-1]+[J0,E,T,P,CA,CH]]:
 B2=rankker(qr(WR))[0]
 for i0,sols in classsol.items():
  for i,k,base0,xx in sols:
   P0,P1=rankker([res(B2,w)for w in xx])
   p=solve(P0,res(B2,base0^CH))
   if p is None:continue
   a0=base0^expr(p,xx)
   y0=[expr(w,xx)for w in P1]
   counts[len(WR),'q2']+=1
   for u0,v0,vv in all_solutions(WR,a0^CH,y0):
    F0=a0^expr(vv>>len(WR),y0)
    assert F0==CH^(expr(u0,WR)&expr(v0,WR))^expr(vv,WR)
    assert Q2in(Vx+[F0],CA) and linprod(B+[F0],G)
    counts[len(WR),'1']+=1
    out.append([i0,i,u0,v0,vv%2**len(WR),F0])
print('survivors',counts,[v[:5]for v in out[:8]],'cpu',time.process_time(),'wall',time.monotonic()-start)

def dual(cols,t):
 W,R=rankker(cols)
 z=t;locs=[]
 while z:
  k=z.bit_length()
  if k not in W:break
  z^=W[k][0]
 if not z:return []
 p=1<<(z.bit_length()-1)
 for k in sorted(W):
  if (p&W[k][0]).bit_count()%2:p^=1<<(k-1)
 assert all(not ((p&w).bit_count()%2) for w in cols) and ((p&t).bit_count()%2)
 return sorted(int(ix[i])+1 for i in loc(p))
reg={}
for ellid,lid,i,j,k,F0 in out:
 T0=WX=U7[:-1]+[J0,E,T,P,CA,CH]
 YT=WX+[q35,K0,F0]
 F1=res(X,F0)
 if F1 not in reg:reg[F1]=ccz(Vx,F0)
 X0=poly(YT,3)[1]
 print('rec',ellid,lid,i,j,k,'q25:',info(X0,q25),'Fccz',reg[F1],'Ca',Q2in(Vx+[F0],CA),'G',linprod(B+[F0],G),'CH',Q2in(WX[:-1]+[F0],CH),'proof',dual(X0,q25))
print('distinct',len(reg),'time',time.process_time(),time.monotonic()-start)

```
