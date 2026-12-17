# D954–981　桁の一部にだけ現れる2変数を、符号付きの同一ファイバーで消去する

2026-12-17 JST。比較親 [D851](https://github.com/corcondor/gvqcc/commit/41ccc2a67b485db28e8cc09b3f3bf72f448433c3) SHA-256 `22b8439f7f9051f9098863e544591e3437f1f27f87ef5dac3960a84f4af0ee68`、36Q、33一般角、平均6T、期待1,390.84375 paid、費用58,614.643456。**この候補は棄却、全回路改善0。** 新しいKMB・公式再実行・提出はない。PCは親を生成した [D553](https://github.com/corcondor/gvqcc/commit/b217c5a57d24f1f1bc5c47665d91b591e479ce0d) の宣言込みKMXで1始まり、命令直前。D851で既に軽くした後続加算の差は数え直さない。

[Soeken §II (3)–(4)](https://arxiv.org/pdf/2005.01778)の積＋アフィン形式、[KickMix §II.1 (1)](https://arxiv.org/html/2610.23832v2#S2.SS1)の測定符号、[Kornerupほか §2.3](https://arxiv.org/html/2110.08973v3#S2.SS3)の一時変数の後始末を基にした。時刻と保持座標を分ける着眼は[ATG §17.2 Fig.5](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L6108-L6145)。以下の具体的なブール商空間の判定は本実験で導出したもので、これらの原著からの引用定理ではない。

[前報 D938–953](https://github.com/corcondor/gvqcc/commit/13e98350c5500312759653bdb0333dbf85cb11fc)では最初の消去順を変えた。今回は L21773 直前までの3積の書込先を変え、最後の1積 t を L21945 の g=q9 の測定後まで保持して、旧 L21964 の積 U そのものを作らない。[Ueda §IV-B/C (5)–(10)](https://arxiv.org/html/2612.00850v1#S4.SS2) の境界の保持量とは別に、どの関数を残してどの符号に使うかを指定。**今回の不成立は固定した3積表現、保持候補、後段の符号辞書に限る。**

## 1. 保持できる積の候補

L22331 の (a,b,c,e,h,r,O)=(q16,q34,q21,q18,q1,q27,q14) を X とする。上流で計算した A=(e+r)(h+c+b) と L21829 の q15=B+A、q30=C+A を使い、(a,b,c,e,h,r,g,A,B,C) の10変数上で O の二次表現を求める。+ はXOR。値は x=1,…,3,133,452、b1180=1、他の生コイン0の経路に引き戻す。将来のOや生コインを早く読めるとは仮定しない。

定数を含む56列の階数47、持ち上げ512通り。極化行列の階数は6が4件、8が268件、10が240件。3積で届く6のものから、選んだ積を引くと残りが階数4になる平面を抽出した。1,344件→ C を消した後に作れる320件→ g を消した後に Q₂(1,X,A) で払える t が16件。L21964 の U=(b+c)(h+e+r+b) はこの16件にない。旧 U の生成と同額の新規積を加えるだけでは削減にならない。

## 2. D971–974：半端な到達集合にも効く判定

L21988 の u=q5+q35, v=q23。旧 L21975 で Z=(1+u+O+U)(1+v+U) を生成し、L21987 の積と L22018 の CCZ に渡す。新しい仮定は、Z を1箇所でしか u,v に触れない P=(u+R)(v+S) に変えること。R,S は Y=(1,X,A,t) の線形結合。残りの費用・幅・合成を緩めて

    g = H + Φ(X) + Ψ(X)P

を検査。H はコード内の ct（f=b534+2b2713=0 の2候補の後段位相列の和と追加列）および Q₂(Y,u,v)。Φ,Ψ は任意関数。到達9,435ラベルを (X,u,v) に射影すると233点。Xが共通な79群は、1点10群、2点6群、3点41群、4点22群。gは同じ射影で一致するので、Hも同じ射影で一致する組合せだけを核から取り出す。各群の定数を除くと自由度27。

各群でP=1は高々1点。そこを除いた点の g+H は全て等しくなければならない。同時に、等しければΦとΨは群ごとに選べる。したがって1点しかない群は除外し、残り69群で差分の連立一次方程式を解く。C++コードは R,S の代わりに除外する角のビット R+1,S+1 を列挙する。16×1024²=16,777,216個すべて不成立。最大26群を通した時点の次までで矛盾。**1.851 CPU秒は C++ の選別部限定**。L21945以前の別の算術や、2箇所で別々に u,v を使う場合の棄却ではない。

## 3. D975–981：二つの積に分ける

(ξ,η) は (u,v) の可逆線形変換6種。Y 上の非定数アフィン S,T、アフィン R,W,B,C,U,V,L、ビット β,δ,d,e′ を使い、

    P=S(ξ+R), Q=T(η+W)
    g=H+Φ(X)+(P+B+βη)(Q+C+δξ)L+PU+QV+dPη+e′Qξ

を試す。ここだけの B,C,U,W はこの式の未定係数で、旧積等とは別記号。4点が揃う22群で4隅のXORを取ると、H の混合差分は全群共通の0または1。したがって (ST+βδ)L+dS+e′T が g の混合差分かその補数に一致しなければならない。先に S,T（交換対称性で順序固定）,d,e′ を選べば L は一次方程式。16種の t のうち候補が残るのは 0 始まりの 2,8,9,13,15。S,T が定数の種類はここでは対象外。

p=Sξ,q=Tη,α=p+βη,γ=q+δξ とすると、Xだけの関数を除き、さらに必要なのは

    g+αγL+dpη+e′qξ ∈ H + span(Y)·span{p,q,αL,γL,S(γL+dη),T(αL+e′ξ)}.

この包含は候補を増やす向きの判定。β=δ=0 のときは同値な列に整理した。βδ の4ケースで 147,096+490,320=637,416ラベル、233点に拡張できたのは0。次はgの同じ3積形の繰り返しでなく、D851で支払いを増やした加算器の保持座標に移る。

## 4. 再現

Python 3.12.16、NumPy 2.3.5、kickmix 1.0.0、g++ C++17。元のKMBとSHAの対応は冒頭。生ログの経過時間とPIDは再実行時に変わる。D972で比較関数のconstを修正しD974を採用。スクリプトファイル末尾の改行も含めて保存する。

```sh
export OPENBLAS_NUM_THREADS=1
python -Bu strict_d971.py > strict_d971.log
g++ -std=c++17 -O3 -march=native strict_d974.cpp -o d974
./d974 < strict_d971.log
python -Bu strict_d979.py
python -Bu strict_d981.py
```

D979とD981は共通コードを二重掲載しないため、D971の「def packinst」行より前の全行と各末尾を連結する。事前フィルタを含めて全16種の確認を行うには末尾の (2,8,9,13,15) を range(len(ALL)) とする。

- strict_d971.py 8814ae0b5a8de9276b8abbe45a79d03eaa9170c3ecbaffa0e86f138be10aaf38
- strict_d974.cpp eefaa978683e641117214b4a1168c9880df2edaed564134679fa0733e29e0e78
- strict_d979.py fb4c419253bdd997ff224455be2de95716f99cd57184c2d76c3c7141a9956640
- strict_d981.py 46b54ca8fe78463bd2b4c1d455d149b44eef85eb7438cdd4bc1254e690bc2a32

### strict_d971.py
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

def Q(V,k):return [V[0]]+[reduce(and_,x)for i in range(1,k+1)for x in combinations(V[1:],i)]
def sets(X):
 y=[0]
 for v in X:y+=[p^v for p in y]
 return y
def red(B,t):
 v=0
 while t:
  j=t.bit_length()
  if j in B:t^=B[j][0]
  else:q=1<<(j-1);v^=q;t^=q
 return v
I0=[1,18,21,27,34,14,16,5,10,17,28,33,35,23,26]
D={k:z[:]for k,op,p,g,z,bb in replay(1<<1180,23006)if k in [21829,21945,21946,21988,22018,22044,22331,22623,23006]}
ext=[D[pc][i]for pc,i in [(21946,7),(21945,9),(21988,9),(21988,15),(21988,23),(21829,30)]]
labs,ids,iv=np.unique(word([D[22331][i]for i in I0]+ext,range(21)),return_index=True,return_inverse=True)
m=len(ids)
assert m==9435
M=(1<<m)-1
def cp(x):
 t=unpack(x);assert np.array_equal(t,t[ids][iv]);return pack(t[ids])
Qx=[M]+[cp(D[22331][i])for i in I0]
a,b,c,e,h,r,O=[cp(D[22331][i]) for i in (16,34,21,18,1,27,14)]
j=cp(D[22623][9]);W=cp(D[23006][15]);oldX=[M,b,c,e,h,r,O]
lateHL=[W&v for v in [W,a,b,c,e,h,r,j]]
assert W==M^h^e^((e^j)&(r^((h^e)&(c^e^r))))
qL=[1,16,18,21,27,34,14,30,5,35,23]
V=[M]+[cp(D[21988][i])for i in qL]
assert len(le(V)[0])==12
gates={k:cp(D[21988][7]&D[21988][k])for k in [14,16]}
F0=cp(reduce(and_,[D[22018][i] for i in [21,1,27]]))
for line in d[22044:22074]:
 F0^=cp(reduce(and_,[D[22044][int(t[1:])] for t in line.split()[1:]]))
AUX=[reduce(and_,[w if y>>k&1 else M^w for k,w in enumerate(oldX[1:])])for y in range(64)]
assert sum(bool(x)for x in AUX)==47
HL=Q2(Qx+[x for x in AUX if x]+[W])
assert len(le(HL)[0])==469
word=np.zeros(m,dtype='u2')
for k,w0 in enumerate(V[1:]):word|=(np.unpackbits(np.frombuffer(w0.to_bytes((m+7)//8,'little'),'u1'),bitorder='little')[:m].astype('u2')<<k)
labels,i1,i2=np.unique(word,return_index=True,return_inverse=True)
assert len(labels)==465
u=V[:9]+[V[9]^V[10],V[11]]
Vfull=u+[V[9]]
arrs={(0,0):[24, 44, 28, 102, 184, 280, 92, 924, 801],(0,1):[24, 44, 38, 130, 80, 406, 92, 648, 565],(2,0):[24, 44, 64, 160, 164, 358, 92, 804, 921],(2,1):[24, 44, 72, 188, 164, 294, 92, 824, 901],(3,0):[24, 44, 72, 188, 164, 294, 92, 824, 901],(3,1):[24, 44, 4, 64, 164, 358, 92, 804, 921],(1,0):[24, 44, 72, 188, 164, 378, 92, 824, 901],(1,1):[24, 44, 64, 160, 164, 314, 92, 804, 921]}
def Eroom(arr):
 v=oldX[:]
 for i in [0,2,4]:v.append(expr(arr[i],v)&expr(arr[i+1],v))
 assert j==((expr(arr[6],v)&expr(arr[7],v))^expr(arr[8],v))
 return dict(enumerate(Qx[1:]+v[-3:]+[j]))

T0=[cp(D[21945][9]),cp(D[21946][7]),cp(D[21829][15]),cp(D[21829][30])]
Tx=sets(T0)
G6=cp(D[21988][35])
ZZ=[M,a,b,c,e,h,r,O,Qx[8],Qx[13],Qx[14]]
JZ=[Qx[0]]+list(Eroom(arrs[0,1]).values())
VV=[M]+[v for k,v in zip(qL,V[1:])if k!=30]

A=(e^r)&(h^c^b)
K=(e^c^r)&(h^a^c^b)
assert A^K==T0[1]
L6=[A,T0[2]^A,T0[3]^A]
g=T0[0]
D0=(h^g^L6[1]^r^L6[2])&(g^a^e^c^r)
E0=(T0[2]^e^c)&(h^A^r^b)
assert O==D0^E0^b^e^L6[1]^T0[1]
L6+=[D0,E0,K]
AB=sets([g]+L6)

TT=[T0[0],T0[2],T0[3]]
Xt=sets(TT)

sub=[Q2([Qx[0]]+list(Eroom(arrs[f,1]).values()))+lateHL for f in range(4)]
Vx=VV[:8]+[VV[8]^VV[9],VV[10]]
def qclass(V,HL,dg):return le(HL+Q(V,dg))[0]

def make(x0,yy,key,h0):
 H0=le(Q(x0,3)+h0)[0]
 Y=[red(H0,w)for w in yy]
 M4=[red(H0,reduce(and_,w))for w in combinations(x0[1:],4)]
 r=le(M4)[0]
 shift=[v.bit_length()-1 for w,v in r.values()]
 def cr(v):
  w=solve(r,v)
  if w==None:return -1
  return sum((w>>z&1)<<j for j,z in enumerate(shift))
 print('TYPE',key,len(x0)-1,len(H0),len(r),len(Y),*[cr(v)for v in Y],flush=True)
 print(*[cr(v)for v in M4],flush=True)
ct=sub[0]+Q2([M]+list(Eroom(arrs[0,0]).values()))+[a&h&W];L1,L2=T0[2:]



PS=[M,a,b,c,e,h,r,g]+L6[:3]
def prod2(V):return [x&y for x,y in combinations(V,2)]
PT=PS+prod2(PS[1:])
BB,Dk=le(PT)
print('dims',len(PS),len(PT),len(BB),len(Dk),solve(BB,O),[hex(x)for x in Dk[:5]])
print('sub',len(le(Q2([M,a,b,c,e,h,r,O,A]))[0]))
QY=Q2([M,a,b,c,e,h,r,O,A]);R=le(QY)[0]

import collections
def rankrows(l0):
 W=[0]*10
 for k,(i,j) in enumerate(combinations(range(10),2)):
  if l0>>(11+k)&1:
   W[i]^=1<<j;W[j]^=1<<i
 return W
def pk(x,y):
 return sum((((x>>i&1)&(y>>j&1))^((x>>j&1)&(y>>i&1)))<<(11+k)for k,(i,j)in enumerate(combinations(range(10),2)))|((x&y)<<1)
def rankz(z):return len(le(z)[0])
def planes(V):
 for i,u in enumerate(V):
  for v in V[i+1:]:
   if v>u and v<(u^v):yield u,v
TT=sorted(k^solve(BB,O)for k in sets(Dk))
print('ranks',Counter(rankz(rankrows(i))for i in TT))
R=le(QY)[0]
LV=le([M,a,b,c,e,h,r,O,A])[0]
Tsave={};RB={}
U=(b^c)&(h^e^r^b)
count=Counter()
for ix,t in enumerate(TT):
 Zrow=rankrows(t);b0=reducebasis(Zrow)
 if len(b0)!=6:continue
 for i,j0 in planes(sorted(sets(b0))):
  d0=[x^(i if j0>>k&1 else 0)^(j0 if i>>k&1 else 0) for k,x in enumerate(Zrow)]
  if rankz(d0)!=4:continue
  count['choice']+=1
  if i|j0>=512:continue
  count['postC']+=1
  z=expr(i,PS[1:])&expr(j0,PS[1:])
  if solve(R,z)==None:continue
  count['paidfree']+=1
  w0=red(LV,z)
  if w0:
   Tsave.setdefault(w0,[]).append((ix,i,j0))
   RB[w0]=solve(R,z)
print("count",count,len(Tsave))
print('U',Tsave.get(red(LV,U),[])[:3],len(Tsave.get(red(LV,U),[])))
ALL=sorted(Tsave,key=lambda z:Tsave[z][0]);Z0=VV+[A]
print('cpu',time.process_time()-start_cpu)

def layers(X):
 t=np.zeros(m,dtype='u4')
 for j,v in enumerate(X):t|=np.unpackbits(np.frombuffer(v.to_bytes((m+7)//8,'little'),'u1'),bitorder='little')[:m].astype('u4')<<j
 return t
def qext(X):
 U=np.unique(layers(X)); print(len(U),Counter(Counter(U>>2).values()))
 T=Counter()
 for i0 in range(1<<(len(X)-2)):
  vals=U[U>>2==i0]
  if len(vals):T[sum(1<<int(o&3)for o in vals)]+=1
 print(T)
u,v=Vx[-2:]
qext([u,v,a,b,c,e,h,r,O])
qext([u,v,a,b,c,e,h,r,O,g])

X=[M,a,b,c,e,h,r,O]
U=(b^c)&(h^e^r^b);F=A^K
def func(Z):
 J=(e^b^c)&(a^b^c^Z)
 return ((c^h^r^O^J)&(e^h^r^O^F^U)&(b^e^h^r^Z))^b^c^(a&e)^(a&O)^(a&U)^(a&Z)^(c&b)^(e&b)^(F&b)^(b&U)^(b&Z)^(J&b)^(O&c)^(F&c)^(c&Z)^(J&c)^(e&r)^(O&e)^(e&U)^(h&O)^(h&F)^(h&U)^(O&r)^(r&Z)^(J&r)^(O&F)^(O&U)^(J&F)^(U&Z)^(J&U)
w=(M^u^O^U)&(M^v^U)
assert w==cp(D[22044][9])
assert func(w)==F0
ff0=func(0);ff=ff0^func(M)

cpid=layers([u,v]+X[1:])
lab,ix,iv=np.unique(cpid,return_index=True,return_inverse=True)
print('Uidx',len(ix))
def unpack2(t):return np.unpackbits(np.frombuffer(t.to_bytes((m+7)//8,'little'),'u1'),bitorder='little')[:m]
def exact0(t):
 y=unpack2(t)
 return pack(y[ix]),pack(y[ix][iv])^t
pgrp,h_idx,hinv=np.unique(lab>>2,return_index=True,return_inverse=True)
G0,Grest=exact0(g);assert Grest==0
def hproj(t):
 T=unpack2(t)[:len(lab)]
 return pack(T^T[h_idx][hinv])
def maskY(y):return pack(unpack2(y)[ix][h_idx])
def imgfit(UV):
 Ys=[exact0(y)for y in UV]
 _,Ly=le([b0 for a0,b0 in Ys])
 Eff=[expr(k,[a0 for a0,b0 in Ys])for k in Ly]
 return reducebasis([hproj(t)for t in Eff])

def packinst(tag,S,Y):
 print('ROW',tag,len(S),len(Y),len(pgrp))
 for i0,qv in enumerate(pgrp):
  w0=sum(((maskY(v0)>>i0)&1)<<j for j,v0 in enumerate(Y))
  Arow=[-1]*4
  for row in np.flatnonzero(hinv==i0):
   Arow[int(lab[row]&3)]=sum(((v0>>int(row))&1)<<j for j,v0 in enumerate(S+[hproj(G0)]))
  print(w0,*Arow)
for k,t in enumerate(ALL):
 idx,x,y=Tsave[t][0];t=expr(x,PS[1:])&expr(y,PS[1:])
 Y=X+[A,t]; P0=Q2(Y+[u,v])
 S=imgfit(ct+P0)
 packinst(k,S,Y)
print('T',time.process_time()-start_cpu)

```

### strict_d974.cpp
```cpp
#include<bits/stdc++.h>
using namespace std;
using L=uint32_t;
struct Table {
 int m,n,width; L q[4],c[4][2],wm;
};
struct Basis{
 L piv[31];L occ=0U;
 bool push(L x,L rhs){
  while(x){
   int j=__builtin_ctz(x);
   if(x==rhs) return false;
   if(((occ>>j)&1)==0){piv[j]=x;occ|=1U<<j;return true;}
   x^=piv[j];
  }
  return true;
 }
};
int main(){
 string s;int tag,n,w,m;
 while(cin>>s){
  if(s!="ROW"){getline(cin,s);continue;}
  cin>>tag>>n>>w>>m;
  assert(n<31&&w<=11);
  vector<Table> v;
  for(int i=0;i<m;i++){
   Table r{};cin>>r.wm;
   for(int j=0;j<4;j++){long long x; cin>>x;r.q[j]=x;r.m+=(x>=0);}
   if(r.m<2)continue;
   for(int e=0;e<4;e++){
    int a=-1,k=0;
    for(int j=0;j<4;j++)if(r.q[j]!=~0U&&e!=j){
     if(a<0)a=j;
     else r.c[e][k++]=r.q[j]^r.q[a];
    }
   }
   v.push_back(r);
  }
  stable_sort(v.begin(),v.end(),[](const Table&a,const Table&b){return a.m>b.m;});
  long long tot=0,pass=0;int peaks=0;L rhs=1U<<n;
  int M=1<<w;
  vector<vector<int>>val(M,vector<int>(v.size()));
  for(int i=0;i<M;i++)for(size_t t=0;t<v.size();t++)
    val[i][t]=__builtin_parity(i&v[t].wm);
  for(int i=0;i<M;i++)for(int j=0;j<M;j++){
   Basis r;tot++;int pv=0;
   for(size_t t=0;t<v.size();t++){
    const auto &u=v[t]; int z=val[i][t]+2*val[j][t];
    if(!r.push(u.c[z][0],rhs)||!r.push(u.c[z][1],rhs))break;
    pv++;
   }
   if(pv>peaks)peaks=pv;
   if(pv==int(v.size())){
    if(pass<32)cout<<"HIT "<<tag<<" "<<i<<" "<<j<<" "<<__builtin_popcount(r.occ)<<"\n";
    pass++;
   }
  }
  cout<<"DONE "<<tag<<" "<<tot<<" "<<pass<<" "<<peaks<<"/"<<v.size()<<" cpu "<<clock()/1e6<<endl;
 }
}
```

### strict_d979.py 末尾
```python
gpn=[list(map(int,np.flatnonzero(hinv==k)))for k in range(len(pgrp))]
full=[rows for rows in gpn if len(rows)==4]
print('T',len(full))
def proj4(t):return sum((sum(int(t>>j&1)for j in row)%2)<<k for k,row in enumerate(full))
def pX(t):return sum((int(t>>int(hinv[row[0]])&1))<<k for k,row in enumerate(full))

all4=(1<<len(full))-1; T4=proj4(G0)
def rawseq(k):
 idx,x,y=Tsave[ALL[k]][0]
 t=expr(x,PS[1:])&expr(y,PS[1:])
 Y=X+[A,t];P0=Q2(Y+[u,v]);S=imgfit(ct+P0);Wj=[maskY(v0)for v0 in Y]
 return S,Wj

def pairlist(Sy,c):
 U=sets(Sy); pairs=[]
 for i,s0 in enumerate(U[2:],2):
  for j,w0 in enumerate(U[i:],i):
   m0=s0&w0
   for d0,e0 in [(0,0),(1,0),(0,1),(1,1)]:
    x=c^(d0*s0)^(e0*w0)
    if x&~m0:continue
    L,K0=le([v1&m0 for v1 in Sy]);a0=solve(L,x)
    if a0!=None:pairs.append((i,j,d0,e0,a0,K0))
 return pairs

def extrow(t):return pack(unpack2(t)[hinv])
def rankhit(k):
 S,Wj=rawseq(k)
 Sy=[pX(w0)for w0 in Wj]
 Wy=[extrow(y0)for y0 in Wj];Wf=sets(Wy)
 Uv=sets([pack((lab>>j0)&1)for j0 in (0,1)])
 L0=le(S)[0]
 Xmp={0:0}
 def mkmap(key):
  if key not in Xmp:
   Xmp[key]=red(L0,hproj(key))
  return Xmp[key]
 y0=mkmap(G0)
 def tri(s):
  return [mkmap(s&z0)for z0 in Wy] 
 cache={}
 def ctri(x):
  if x not in cache:cache[x]=tri(x)
  return cache[x]
 tries=hits=0
 for c0 in (T4,T4^all4):
  tmp=pairlist(Sy,c0)
  for i,j1,d0,e0,a0,K0 in tmp:
   si,wj=Wf[i],Wf[j1]
   for ext in sets(K0):
    l0=a0^ext
    ll=Wf[l0]; dd=(si&wj&ll)^(d0*si)^(e0*wj)
    for i0 in (1,2,3):
     for j0 in (1,2,3):
      if i0==j0:continue
      u0,vv0=Uv[i0],Uv[j0]
      Gg=mkmap(u0&vv0&dd)^y0
      cols=ctri(si&u0)+ctri(wj&vv0)+ctri(ll&si&u0)+ctri(ll&wj&vv0)+ctri(u0&dd)+ctri(vv0&dd)
      B,K2=le(cols)
      tries+=1
      sol=solve(B,Gg)
      if sol!=None:
       if hits<30:print('HIT',k,i,j1,d0,e0,l0,i0,j0,sol,len(K2),flush=True)
       hits+=1
 print('TEST',k,tries,hits,'cache',len(cache),'cpu',time.process_time()-start_cpu)
for k in (2,8,9,13,15):rankhit(k)

```

### strict_d981.py 末尾
```python
gpn=[list(map(int,np.flatnonzero(hinv==k)))for k in range(len(pgrp))]
full=[rows for rows in gpn if len(rows)==4]
print('T',len(full))
def proj4(t):return sum((sum(int(t>>j&1)for j in row)%2)<<k for k,row in enumerate(full))
def pX(t):return sum((int(t>>int(hinv[row[0]])&1))<<k for k,row in enumerate(full))

all4=(1<<len(full))-1; T4=proj4(G0)
def rawseq(k):
 idx,x,y=Tsave[ALL[k]][0]
 t=expr(x,PS[1:])&expr(y,PS[1:])
 Y=X+[A,t];P0=Q2(Y+[u,v]);S=imgfit(ct+P0);Wj=[maskY(v0)for v0 in Y]
 return S,Wj

def pairlist(Sy,c,inv):
 U=sets(Sy); pairs=[]
 for i,s0 in enumerate(U[2:],2):
  for j,w0 in enumerate(U[i:],i):
   m0=(s0&w0)^inv
   for d0,e0 in [(0,0),(1,0),(0,1),(1,1)]:
    x=c^(d0*s0)^(e0*w0)
    if x&~m0:continue
    L,K0=le([v1&m0 for v1 in Sy]);a0=solve(L,x)
    if a0!=None:pairs.append((i,j,d0,e0,a0,K0))
 return pairs

def extrow(t):return pack(unpack2(t)[hinv])
def rankhit(k):
 S,Wj=rawseq(k)
 Sy=[pX(w0)for w0 in Wj]
 Wy=[extrow(y0)for y0 in Wj];Wf=sets(Wy)
 Uv=sets([pack((lab>>j0)&1)for j0 in (0,1)])
 L0=le(S)[0]
 Xmp={0:0}
 def mkmap(key):
  if key not in Xmp:
   Xmp[key]=red(L0,hproj(key))
  return Xmp[key]
 y0=mkmap(G0)
 def tri(s):
  return [mkmap(s&z0)for z0 in Wy] 
 cache={}
 def ctri(x):
  if x not in cache:cache[x]=tri(x)
  return cache[x]
 tries=hits=0

 for bx,dx in [(1,0),(0,1),(1,1)]:
  old=tries
  for c0 in (T4,T4^all4):
   tmp=pairlist(Sy,c0,(all4 if bx*dx else 0))
   for i,j1,d0,e0,a0,K0 in tmp:
    si,wj=Wf[i],Wf[j1]
    for ext in sets(K0):
     l0=a0^ext
     ll=Wf[l0]
     for i0 in (1,2,3):
      for j0 in (1,2,3):
       if i0==j0:continue
       u0,vv0=Uv[i0],Uv[j0]
       ua=si&u0; vb=wj&vv0
       aa=ua^(bx*vv0);bb=vb^(dx*u0)
       Gg=mkmap((aa&bb&ll)^(d0*(ua&vv0))^(e0*(vb&u0)))^y0
       cols=ctri(ua)+ctri(vb)+ctri(ll&aa)+ctri(ll&bb)+ctri(si&((ll&bb)^(d0*vv0)))+ctri(wj&((ll&aa)^(e0*u0)))
       B,K2=le(cols);tries+=1
       sol=solve(B,Gg)
       if sol!=None:
        if hits<30:print('HIT',k,bx,dx,i,j1,d0,e0,l0,i0,j0,sol,len(K2),flush=True)
        hits+=1
  print('TEST',k,bx,dx,tries-old,hits,'cache',len(cache),'cpu',time.process_time()-start_cpu,flush=True)
for k in (2,8,9,13,15):rankhit(k)

```
