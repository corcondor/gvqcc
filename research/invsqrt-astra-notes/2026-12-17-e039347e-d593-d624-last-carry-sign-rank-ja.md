# 36Q 逆平方根 D593–624：最後の桁へ渡す q31 と「移送で増えた6方向」の証人

2026-12-17 JST。比較親 [D553](https://github.com/corcondor/gvqcc/blob/b217c5a57d24f1f1bc5c47665d91b591e479ce0d/research/invsqrt-astra-notes/2026-12-17-e039347e-d529-d553-two-time-mixed-phase-ja.md)、SHA-256 e039347e769dfa4c62363bdcce1056e31cf54bc0c599e8f4a7d79dedf48c81cb、36Q・33一般角・期待6 T、実行paid 1,391.34375、費用58,632.643456。**採用なし。全体差0。** KMB、公式両saltの再検査・提出なし。過去 [D592](https://github.com/corcondor/gvqcc/blob/dee1c8bbd8eceff045410402ff25cd1e6339ab3f/research/invsqrt-astra-notes/2026-12-17-e039347e-d584-d592-asymmetric-carry-ja.md) は二つの加算の初期桁上げを入れ替えて上端q5で破れた。今回は順序だけでなく、2段目の後で測定する符号を別の線にどこまで持ち越すかを変えた。下界の対象は、この候補の無償清算モデルに限る。PCは宣言23行込みKMX 1始まり、値は当該命令の直前。

## 1. 消したいCCZと移送の契約

[KickMix §II.1 (1), §III.1.3](https://arxiv.org/html/2610.23832v2#S2.SS1)、[Kornerup–Sadun–Soloveichik §2.3](https://arxiv.org/html/2110.08973v3#S2.SS3) に従いHMRの相対符号を古典ビットごとに追う。[ATG §17.2 Fig.5](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/paper.pdf) を、どの地点で座標を返すかの着想として使う。幾何価格=paidとはしていない。

ここで＋はXOR。L33358のa,b,c,d,e,tをq5,10,12,20,33,26とする。生測定ビットが全0の経路（m=b2008=0）で、
- L37014 CCX q25 q20 q30 を含む列で G=d+(b+c)(b+d)(b+e) を作る。
- L37068 HMR q31 b2031：ここで通常は H=H₀+aL、H₀=1+c+e+Σ_{i<j} xᵢxⱼ、x=(b,c,d,e)、L=1+b+c+d+e を消去する。L37069–81が無償Z/CZ。
- L37087 CX q30 q22、L37088 CX q30 q26、L37089 CCX q26 q22 q25 からGを消費する。L37549 CZ q5 q31 if b514 は固定履歴で不発。別履歴への実装には、元の零を読むこのCZをm=0で除く必要がある。L37557のq31へのCCXはm=1かつb2020=1であり、ここでは不発。
- L37592 CCX q7 q6 q5、L37610 X q7、L37611 CX q7 q5 で a′=a+Y、Y=1+u+uv。u=q7, v=q6はL37592。L37861 HMR q30 b2030 の後に、m=0ならb2030で L37914 CCZ q12 q10 q25 が発火。

**L37068でHを消さずL37861の直後までq31に置く**と、(1+L)L=0 から厳密に

    G=(b+c+d+e)H+d(b+c+e)

となる。これはaを含まない物理Z/CZで、L37861直後の q10=b, q12=1+c, q20=d, q33=1+e に代入する。実際、Hの式とGは全3,133,452入力の固定履歴で照合。これだけなら m=0 の枝内で期待0.5 paid、全体期待0.25 paidを外す候補。ただしその後のHMR q31 b2031までが契約。H₀+a′L を代用すると残る差は YL。Y非零2,472,966入力、YL非零1,236,698入力、最初は x=6。b2031=1 のときこれが単なる全体位相でない。古いaに新しいa′を代入するだけでは同値にならない。

## 2. すべての後段時刻へ分散しても消えない6方向

同じデータスケジュールのまま、L37861直後でq31も消す。b2031だけを1とする経路を考える。元の消去補正以外でこのビットがその後のデータ遷移を変えないため、旧親のデータは全0履歴で採れる。残り全PCで共存する1、Z、CZの評価列をFに加える。X/CX/SWAPとHMR直後は以前の二次空間の部分空間、CCX/CSWAP直後では変更線を含む列だけ追加すれば十分。利用可能な全局所2次位相を、古典ガードを取り去る方向に緩和した。固定履歴でZ/CZが加えられるどの時刻の列も含む。

全入力から x=1…1024 および x=1+floor(i·3,133,452/8192), i=0…8191 の和集合を採る。反例を得るための部分集合で、合格証明には使わない。1も含むので定数差は許す。

|区間|重複を外した非零列|rank F|追加7列の商階数|
|---|---:|---:|---:|
|q30・q31消去直後の初期断面|378|347|7|
|L45078までの時間和|3,973|2,957|7|

7列は a, ab, ac, ad, ae, at, G。よって旧aを含む六方向のどんな非自明な線形結合も、Gを足したとしても、後段Z/CZの時間和だけでは無償にならない。a′, a′b, … は当初のFに含まれるから、差分Y,Yb,…を用いても同じ。これは任意の算術変更・非線形再計算・別のHMR順や位相基底を排除する証明ではない。

## 3. 先に変えた仮定と次の枝

D608–609：[D592の272反例](https://github.com/corcondor/gvqcc/commit/dee1c8bbd8eceff045410402ff25cd1e6339ab3f) から、Jを必要な面だけ固定し、E,Gとも出口のデータで差が出る面だけ固定した。固定6入力に追加の1軸を与える6ケース、q6と別の1軸を同時に与える3ケースとも今回の4積列挙に通過なし。D621–622：上記の位相負債を避けるため、aを含まない二次関数F(b,c,d,e,t)をHの代わりに置く。Gの1積生成と後段のEの1CCZ清算、J′・測定位相の線形条件を順に課す。8種のFに対する延べ500組から、q23符号の1CCZ条件に411組通過。その先の F または F+G, J′, E を4積で同時生成する今回の列挙では成功なし。[Soeken §II (3)–(4)](https://arxiv.org/pdf/2005.01778) のXOR+2入力積を用いた有限モデルの探索報告で、網羅下界とはしない。次は固定スロットの延長ではなく、後段が旧aを捨てる前にどの組合せを測定できるかを変更する。

## 4. D624の実行と原票

Python 3.12.16、NumPy 2.3.5、kickmix 1.0.0、固定親ファイル名 strict_d553.kmb。下のコードを strict_d624.py としてLF・UTF-8で保存し、同じディレクトリで OPENBLAS_NUM_THREADS=1 nice -n17 python -Bu strict_d624.py。出力のSTART時刻等は実行ごとに異なる。実行したファイルSHA-256 e9b9feaf4c3ad254c88d2fc698a40450c9081e3a2bfd61c66e85982457af6d01、初回生ログSHA-256 07dade21d889b801fe5eba174d2ac11b7b53b905e7e1610343bce9f765581c82、wall 4.188 s / CPU 4.156 s。このログは棄却判定用で、Leanや公式両saltの合格とは別。

    LIABILITY 2472966 1236698 6
    AUDIT 37865 378 347 kernel [] H False
    AUDIT 45078 3973 2957 kernel [] H False

L37865は条件スタック命令を飛ばした直後の最初のスナップショットで、L37861以降のデータ書込みはまだない。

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

def ex(z):
 return pack(np.unpackbits(np.frombuffer(z.to_bytes(64,'little'),dtype='u1'),bitorder='little')[inv])
F={j:q[:] for j,o,p,g,q,b in replay(0,37865,lines=d)if j in (37068,37085,37592,37610,37616,37812,37861)}
H=F[37068][31]
a,b,c,w,e,t=q5,q10,q12,q20,q33,q26
V6=[f,b,c,w,e,t]
Lw=f^b^c^w^e
H0=f^c^e^reduce(xor,(p&q for p,q in combinations([b,c,w,e],2)))
assert H==ex(H0^(a&Lw))
D1=F[37812][5]^ex(a)
assert D1==((F[37592][7]&F[37592][6])^F[37592][7]^mask)
assert F[37861][30]==ex(G)
assert chk(qr([f,a,b,c,w,e,t,cp(H)]),G)!=None
print("LIABILITY",D1.bit_count(),(D1&ex(Lw)).bit_count(),(D1&ex(Lw)&-(D1&ex(Lw))).bit_length())
# Rank the six possible a*L monomials over the entire suffix.
xx=np.unique(np.r_[np.arange(1024,dtype=np.int64),np.arange(8192,dtype=np.int64)*N//8192])
def rd(v):return pack(unpack(v)[xx])
R={}; wkeys=[];wseen=set()
def add(v,key):
 if v and not v in wseen:
  wseen.add(v);m=1<<len(wkeys);wkeys.append(key)
  while v:
   h=v.bit_length()
   if h not in R:R[h]=v,m;return
   t,c0=R[h];v^=t;m^=c0
cols=[rd(ex(a&z))for z in V6]
new0=[rd(D1&ex(z))for z in V6]
g0=rd(ex(G))
def audit(j):
 kk=rankker([res(R,y)for y in [*cols,g0]])[1]
 print('AUDIT',j,len(wkeys),len(R),'kernel',kk,'H',solve(R,rd(H))!=None)
first=True
add((1<<len(xx))-1,(37862,-1,-1))
for j,o,p,g,q,bits in replay(0,len(d)-1,lines=d):
 if j<=37861:continue
 if first:
  first=False
  W=[rd(z)for z in q]
  for i,v in enumerate(W):
   for k in range(i+1):add(v&W[k],(j,i,k))
  for v,w0 in zip(cols,new0):assert solve(R,v^w0)!=None
  audit(j)
 if not g:continue
 if o in ('CCX','CSWAP'):
  W=[rd(z)for z in q]
  z=W[p[0]]&(W[p[1]]^(W[p[2]] if o=='CSWAP'else 0))
  T=p[-(2 if o=='CSWAP'else 1):]
  for i in T:W[i]^=z
  for i in T:
   for k,w0 in enumerate(W):add(W[i]&w0,(j+1,i,k))
audit(len(d)-1)
print("END",time.monotonic()-start,time.process_time()-start_cpu)

```
