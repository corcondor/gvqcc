# D984–990　キャリーを作り直す1積を、2本の測定補正の共通費にできるか

2026-12-17 JST。対象は [D851](https://github.com/corcondor/gvqcc/commit/41ccc2a67b485db28e8cc09b3f3bf72f448433c3) の b5992=1、C₃のHMRが1だった枝。親の全回路は36Q・33角・期待1,390.84375 paid、58,614.643456。**この案は採用なし。以下は固定モデルの反例証明であり、他の時刻での返済・別のデータ生成・反応履歴の変更を否定しない。** PCは比較のため D851 の [生成元 D553](https://github.com/corcondor/gvqcc/commit/b217c5a57d24f1f1bc5c47665d91b591e479ce0d) 上、宣言込みKMX、1始まりの命令直前を使用。

[Soeken §II (3)–(4)](https://arxiv.org/pdf/2005.01778)の積＋アフィン形式、[KickMix §II.1 (1)](https://arxiv.org/html/2610.23832v2#S2.SS1)の測定符号、[Kornerupほか §2.3](https://arxiv.org/html/2110.08973v3#S2.SS3)の一時変数の後始末を基にした。時刻と保持座標を分ける着眼は[ATG §17.2 Fig.5](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L6108-L6145)。以下の具体的なブール商空間の判定は本実験で導出したもので、これらの原著からの引用定理ではない。

## 結論を変えた前提

以前は、入口のC₀まで戻ってからC₁を測るか、C₀を先に測った場合だけ三次の有料符号を返していた。[D841](https://github.com/corcondor/gvqcc/commit/5c3b1676c0c7d59ae9da2b603ab7b0268f9908ab) の先行消去後は、C₃の測定結果が1のときC₂を再生成し、C₁の測定結果も1ならCCZが要る。この枝の期待支出は1+1/2。新しい問いは**C₂そのものではなく、別の1積Rを作ればこれが両方に効くか**。

D553 L22850の u,v,d₁,B,d₂,d₃ = q35,q33,q12,q34+q30,q20,q8 とする。以下 + はXOR。a=q16,c=q21。Xは、定数1、上の6座標、L22959時点の生存値を下のコードの並びで再構成したもの、T=(q18+q1)(q21+q18+q27)、W=q15@23016を含む**緩和辞書**。物理的には同時にすべて使えなくても、ここでは無料として許可する。

~~~
C₀=q10+uv,  C₁=a d₁+(1+d₁)C₀
C₂=B d₂+(1+d₂)C₁,  C₃=c d₃+(1+d₃)C₂.
~~~

まずR∈Q₂(X)を1積の緩和として許し、C₁∈Q₂(X,R) かつ C₃∈Q₂(X,R,C₁) を求める。Q₂は次数2以下の評価値のGF(2)線形包。Rは最後に測り、C₁を先に測る固定モデル。前段と別の測定結果で生成式を変える、別PCの非線形値を持ち込む、可変長の符号合成などは含めない。

## 反例の証明

実際の合法入力から64個を選び、u,v,d₁,B,d₂,d₃の全組を得る。付随する列のうち指定した12本は定数、または q10=1+u のアフィン。残る16本は必ずしも固定されないため、勝手に消すことはできない。そこで合法入力14,481個の評価を取り、追加16本を0と置いた**仮想64行**を併合する。次数3以下をすべて並べた行列の階数はXで6,341、C₁を別変数として加えると6,890。64行を併合しても両方の増分は0（出力 K 0 / K 1）。したがって本物の14,481行で成立するこれらの次数以下の恒等式は仮想64行でも成立する。仮想行自体を合法入力とは呼んでいない。

Rを代入してもC₁に関する式はXの3次以下。C₃に関する式は上の漸化式を用いてXと記号C₁の3次以下である。ゆえに以下の64行上でも成立しなければならない。

1. C₁は三次主部uvd₁を持つ。C₁=Q₂(X)+L R と書くと、仮想64行上でLの線形部ℓとRの二次主部R₂の外積はℓ∧R₂=u∧v∧d₁。したがってℓは非零で span(u,v,d₁) に属する。
2. B,d₂,d₃だけの2次項がR₂にあれば、ℓとの外積にB,d₂,d₃を2本使った項が残り、右辺と矛盾。従ってu=v=d₁=0断面ではRもアフィン、C₁は定数になる。
3. 同じ断面でC₃の3次項B d₂ d₃は係数1。よってC₃∈Q₂(X,R,C₁)に反する。実際のANFでもマスク56が残る。

この否定は「今回の共通1積で双方を無料にし、Rを無料清算する」構造に対するもの。実費の一般下界でも、別の測定順の棄却でもない。そこで次は既払いTをさらに後ろまで運び、Wを測った後に残る符号の**生成式そのものを変更**する。

## 再現

D553 SHA-256 `e039347e769dfa4c62363bdcce1056e31cf54bc0c599e8f4a7d79dedf48c81cb` を strict_d553.kmb として用意。Python 3.12.16、numpy 2.3.5、kickmix 1.0.0。全3,133,452入力をビット並列再生し、raw b338=1、他raw=0の合法履歴に限定して否定。L22804・22850・22874・22959・23016の36線は同じ実KMBで raw b1278 を1にしても完全一致を確認した。従って b1278=1 での当該データ集合も同じ。厳密な1履歴の反例で、任意の履歴の正例を証明するものではない。ランダムな候補・外部のデータなし。

~~~
OPENBLAS_NUM_THREADS=1 nice -n17 python -Bu strict_d987.py
~~~

実行CPU 1.5261秒。原本SHA-256 `a1e308179701af1a309ec48bf7720b996b5bb372514c6eba479f6ce38a8c8fdd`、ログSHA-256 `0ac0991f292a8ffd134f2d6c8dfab67b74d82c952cd8a2fd563dbb0d5d4cc5a6`（時刻・PIDを含む）。再実行時は `basis 35 35`, `coeff 0xd0d0d0d0d0d0d0d 0xff000d0d`, `su 14481 36 36`, `K 0 6341 0 0`, `K 1 6890 0 0` を照合。Lean型検査はしていない。公式の再実行・提出なし。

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
print("START",os.getpid(),sys.version,np.__version__,importlib.metadata.version("kickmix"),time.asctime(time.gmtime()),"partial")
rankker=le
def unpack(v):return np.unpackbits(np.frombuffer(v.to_bytes((N+7)//8,'little'),'u1'),bitorder='little')[:N]
def pack(a):return int.from_bytes(np.packbits(a,bitorder='little').tobytes(),'little')

def reducebasis(cols):
 B,K=rankker(cols);return [a for a,b in B.values()]
def Q2(V):return [V[i]&V[j]for i in range(len(V))for j in range(i+1)]
def pop0(v):return (v&-v).bit_length()
def rr(V,t):
 B,K=rankker(V)
 return len(B),len(rankker(V+[t])[0])


def show(a,b,p=lambda j,l:True):
 for j in range(a,b+1):
  if p(j,d[j]):print(j,d[j])

PCC=[22804,22822,22824,22830,22833,22839,22841,22847,22850,22865,22872,22874,22883,22893,22959,22978,23016,23029]
ss={j:q.copy()for j,op,p,g,q,bb in replay(raw=1<<338,end=23029)if j in PCC}
v=ss[22804];T=(v[18]^v[1])&(v[21]^v[18]^v[27]);W=ss[23016][15]
assert W==mask^v[1]^v[18]^((v[18]^v[9])&(v[27]^T))
p=ss[22850];C=[p[7],p[30],p[15],p[14],ss[22874][15]]
z=ss[22959]; X=[mask]+[u for u in z if u]+[T];pre=[mask]+[u for u in v if u]+[T]
def mapsel(cols,idx):
 n=(len(idx[-1])+7)//8 if isinstance(idx,tuple)else 0
 return [pack(unpack(v)[idx])for v in cols]

Z0=[mask,p[35],p[33],p[12],p[34]^p[30],p[20],p[8]]
u,vv,d1,B,d2,d3=Z0[1:];a=p[16];c=p[21];t0=p[10];C0,C1,C2,C3,C4=C
assert C0==t0^(u&vv)
assert C1==(d1&a)^(C0&(mask^d1))
assert C2==(d2&B)^(C1&(mask^d2))
assert C3==(d3&c)^(C2&(mask^d3))
assert C4==(z[26]&z[18])^(C3&(mask^z[26]))
Ybig=Z0+[z[j]for j in [1,5,9,10,16,18,21,23,26,27]]+[T,W]
def letters(V):return word(V,range(len(V)))

yv=letters(Ybig[1:]);zv,ypx=np.unique(yv,return_index=True)
def reduceSet(rr):
 return [set(map(int,rr[rr%64==i]>>6))for i in range(64)]
srt=reduceSet(zv)

base=Ybig+[z[j]for j in range(36)if z[j] and j not in (1,5,8,9,10,12,16,18,20,21,23,26,27,33,34,35)]
print('basis',len(base),len(le(base)[0]))
co=2316
A=np.arange(64,dtype=np.uint32)
lift=A+((co^((A&1)<<3))<<6)
assert not set(lift)-set(zv)
ix=ypx[np.searchsorted(zv,lift)]
print('witness',list(map(int,ix+1)))
print('coeff',hex(pack(unpack(C1)[ix])),hex(pack(unpack(C3)[ix])))
def anfc(v):
 for k in [1,2,4,8,16,32]:
  m=0xffffffffffffffff//((1<<k)+1)
  v^=(v&m)<<k
 return v
Fone=anfc(pack(unpack(C1)[ix]));Fthree=anfc(pack(unpack(C3)[ix]))
print('anf',list(loc(Fone)),list(loc(Fthree)))
idx=np.unique(np.concatenate([ix,np.arange(0,2048,dtype='i4'),np.arange(99,N,253,dtype='i4')]))
D=mapsel(base+[C1],idx)
V=[pack(unpack(v0)[ix])for v0 in Ybig]+[0]*(len(base)-len(Ybig))+[pack(unpack(C1)[ix])]
print('su',len(idx),len(D),len(V))
A,Ker={},[]
ranks=[]
def addtest(y,im):
 while y:
  j=y.bit_length()
  if j not in A:A[j]=(y,im);return
  x,c=A[j];y^=x;im^=c
 if im:Ker.append(im)
for dmode in range(2):
 if dmode==1:
  for i,j in combinations(range(len(base)),2):
   addtest(D[i]&D[j]&D[-1],V[i]&V[j]&V[-1])
  addtest(D[-1],V[-1])
 else:
  for i,j,k in combinations(range(len(base)),3):
   addtest(D[i]&D[j]&D[k],V[i]&V[j]&V[k])
  for i in range(len(base)):
   addtest(D[i],V[i])
 print('K',dmode,len(A),len(Ker),len(le(Ker)[0]),list(map(lambda x:list(loc(anfc(x))),reducebasis(Ker)))[:12],time.process_time()-start_cpu)

```
