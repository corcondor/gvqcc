# 逆平方根36Q D666–708：HMR補正の節約を、次の2行の符号化で食い切る例

2026-12-17 JST。親 [D553の実装・両salt原票](https://github.com/corcondor/gvqcc/blob/b217c5a57d24f1f1bc5c47665d91b591e479ce0d/research/invsqrt-astra-notes/2026-12-17-e039347e-d529-d553-two-time-mixed-phase-ja.md) SHA-256 `e039347e769dfa4c62363bdcce1056e31cf54bc0c599e8f4a7d79dedf48c81cb`。36Q、33一般角、期待6T、**1,391.34375 paid / 58,632.643456。今回の採用差0。** 後段を11変数で書き直す2候補は、位相・幅を緩和してもデータ復元に少なくとも7積必要。親はその部分が6積。新しい公式検証・提出なし、Lean証明ではない。

## 1. 何を変えたか

[旧D307系](https://github.com/corcondor/gvqcc/blob/84ffc67ae9b00e22744dcf8a477ea0c6a75d205a/research/invsqrt-astra-notes/2026-12-17-f645cb0c-d307-d315-suffix-plane-ja.md) の旧積を使う制御差分、[D665](https://github.com/corcondor/gvqcc/commit/afea829ec81789a9f401acc166ccb8310615fb9a) の上位桁を移送する模型とは別。今回は既払いの積 A を複数の入力線に書き込み、2行先の**6積を全て任意のXOR–AND回路で再設計可能**とする。後段での観測場所は固定、データの成立に必要な条件だけを検査した。

* [OpenAI ATG §17.2 Fig.5](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/paper.pdf) の配置変更は座標の着想のみ。幾何価格のpaid換算ではない。
* [Soeken §II (3)–(4)](https://arxiv.org/pdf/2005.01778) のXAG、[三ビット低位積 §2 Lemmas 3–4, §6 Lemmas 10–12](https://arxiv.org/pdf/2611.15992v2) のゲート後の関数空間・差分で最後の積を見る考え方を参照。低位積の個別下界をこの回路に流用しない。以下は本実験で使った必要条件を自足的に示す。文献上初の定理という主張はしない。
* [KickMix §II.1 式(1)・§III.1.3](https://arxiv.org/html/2610.23832v2#S2.SS1)、[PR #652 の履歴双対変換](https://github.com/corcondor/gvqcc/blob/fe718208437bf78b64b3d25756a9064e21b6c610/research/invsqrt_joint_measurement_syndrome/JointSyndrome.lean) は、HMRの係数をデータと別に保持する理由。以下では履歴基底を変更せず、全HMR結果0の1履歴が既に反例を与える。別履歴での期待コスト下界とは違う。

## 2. 先に1線を空ける式

L番号はKMX宣言23行込み、1始まり、@は実行直前、+ は XOR。L25598 CCX q19 q2 q9、L25609 CCX q24 q9 q23、L25638 CCX q11 q29 q24、L25643 CCX q6 q25 q7 の4積を対象とする。次の等式は全3,133,452入力、測定raw=0で照合した。

- x,y = (q19,q2)@25598、A=xy、s=q24@25609、d=q9@25609+A。D=q23@25648、k=D+s(A+d)。
- u=q11@25638+D、B=q29@25638、v=q6@25648、z=q25@25648。E=q24@25648、L=q7@25648。
- D=s(A+d)+k、E=uB+(1+B)D、L=vz+(1+z)E。

親はL25659 HMR q24 b1496後のq24をL25662で再利用し、L25821 HMR q7 b1507の補正にL25823 CCX q11 q29 q24を条件付きで再計算する。Eを残せたらこの1個は不要（発火1/2で**粗利0.5**）。DとAはL25893 HMR q23 b1797、L25908 HMR q9 b1798まで順に残る。

そこでL25923直前の29本の非零線をXとし、X′=X+δA。x,y,s,k,B,v,zを変えず、d′=d+A, u′=u+Aにして、P=D+Aと置くと

    D=s d′+k,  E=u′B+D+BP = D+B(u′+P).

これはP,E,Lだけを新規の3処理方向とするための代数条件であり、それ自体でデータの返済や物理日程は証明しない。L25662/25667/25672/25677/25686の上位5積で前段キャリーを除いた生入力も維持。線形条件を全29線で解くと、下記11方向とq31への射影は2種類だけ。代表は δ={q2,q10,q11,q12,q20,q29,q33} とこれにq8を足すもの。他の線が同時に変わる解は、**他線の関数を補助入力にしない**この模型では区別しない。

## 3. 後段6積と2種類の実出力

(P₀,Q₀,H,K,x,y,t,a,b,Y,Y₁) を下位ビットから並べる。P₀,Q₀ は(q6,q5)@25928、H,Kは(q19,q2)@26246。w=q9@25943=P₀Q₀+t、r=q9@26261=HK+H+K+t、a=q2@25945+w、b=q19@26263+r。Y,Y₁,Y₂は(q29,q25,q31)@25923。この11変数は全2,048通り、Y₂込みは全4,096通り到達。L25928/25945/25950 と L26246/26263/26268 が組替え対象の6積。maj(i,j,k)=ij+(i+j)k として

    c=maj(a,w,Y),     e=maj(b,r,Y+a+w),
    α=x+y+t,          β=K+t+a+b,
    f=maj(α,c,Y₁),    g=maj(β,e,Y₁+α+c),
    S=Y+a+w+b+r,      J=Y₁+α+β+c+e,
    T=f+g+(P₀+H+K+y+a)+(K+x+y+b).

実命令で c,e は L25947/26265のq23、f,g はL25952/26270のq24、**L26630 で (q29,q25,q31)=(S,J,T+Y₂)** と一致。Y₂は独立かつ変化しないため定数に固定してもよい。先のδの2射影は m=516（H,Y）または772（H,b,Y）。x,yを変えないため逆も同一。返すべき関数は Jₘ(v)=J(v+mxy), Tₘ(v)=T(v+mxy)。Sの復元すら使わず、Jₘ,Tₘの2出力で必要積数を示す。

別の軽い選別：x+s+d+P₀+Q₀+H+K+t+a=0 なので d の変化はこれら後段6因子のうち奇数本に伝播する。x,yを動かさない10方向の128射影について (c+e)ₘ+τxy の τ=0,1 計256式を検査。定差分方向は10変数では0と960の2本だけ（11変数表では無関係なY₁のビットも任意）。従って4積で返す案は2×4<9で不可。ただし6積共同設計にはこの次元だけでは足りない。

## 4. 2つの出力を一緒にふるう方法

使えるのは任意のアフィン和とk個の2入力積。初期の非線形な側情報は上記座標以外なし。DᵢF(v)=F(v)+F(v+i)、K(F)={i:DᵢFが定数}、e(F)=n−dim K(F)。

1. k積の2k個の制御の純入力部分が張る空間をHとする（以前の積は別の記号とする）。Hの零化方向では全積の値が不変なので e(F)≤dim H≤2k。**等号に関する補足**：dim H=2kなら制御への元入力写像は全射。過去の積への依存は三角変換なので、実制御2kビットは一様独立。元入力の線形式は実制御のアフィン和と積の和に戻せる。従って出力に任意の線形式を足した符号和は、余分な独立ビットで消えるか、各独立2ビットの符号和（0,±2,±4）の積に2冪を掛けた値。**非零Walsh絶対値に2冪以外があれば dim H<2k**。
2. deg F≤k+1。潜在積 zᵢ=lᵢrᵢ を独立ビットとし、アフィン出力Oにグラフ指示式 ∏(1+zᵢ+lᵢrᵢ) を掛け全zでXOR和を取ると、全zを含む単項だけが残るため。等号時の最高次部分はOと2k制御の線形部分の外積をz全方向で縮約したもの。単純外積の1方向縮約は0または単純（評価が1になる先頭因子を選び残りからその方向を引く）。よって最高次d=k+1の1方向縮約を並べた行列の階数はd以下。実装では最高次ANFモノミアルから1変数を落としたビット列で検査する。
3. いま F=Tₘ の次数がk+1、低出力 G=Jₘ の次数がそれ未満なら、最後の積はFに必須、Gに入らない。Gは k−1 積で作る。1の次元とWalshを使い、前段制御の空間が K(G) の零化空間に**ちょうど等しい**と分かる場合だけ、以下を使う。F=lr+W（l,r,W は前段積と元入力のアフィン和）。i,j∈K(G)で i,j,i+j が K(F) に入らなければ、Fの最後の積で (Dᵢl,Dᵢr),(Dⱼl,Dⱼr) は独立、従って DᵢDⱼF=1。また F+(DᵢF)(DⱼF) ではlrが打ち消され、前段積と入力のアフィン和になるため次数≤k。いずれかを破れば棄却。

親そのままでは e(J)=7、Walshは0が1,960、絶対値128が60、256が24、640が4。もし5積でG,Fを作れば、前段4積の制御は7方向に確定。ところが3の残差次数は6>5。従ってこの2出力だけでも親の6積は最小。

## 5. 超平面で最初の積を逆算

m=516,772 では (deg Jₘ,e(Jₘ))=(5,9)、(deg Tₘ,e(Tₘ))=(7,10)。次数だけでは6積を排除できない。最初の積の線形部分をi,jとすれば、それらは独立（従属なら積がアフィン）。i,j,i+j のどれかを0または1に固定すると最初の積がアフィンに落ちる。**3法線すべて両側で残り5積の必要条件に通ること**が必要。量子データを無料測定する主張ではない。

|射影|2,047本から残る法線|可能な最初の平面|P₀=1で次の1,023本から残る法線|
|---|---|---|---|
|516|1,2,3,8,48,384|{1,2,3}|48,384|
|772|1,2,3,8,48|{1,2,3}|48,962|

最初の平面は P₀,Q₀ のみ。P₀=1に固定した後は4積での必要条件に通る法線が各2本しかなく、次の積の平面が作れない。元の2,047本では両型とも次数で1,920本、最高次外積でさらに115本除外。残り12本を混合差分等で6本/5本へ。固定後も次数・外積・混合差分等で候補が尽きた。

**結論の範囲**：両型とも当該11座標だけで6積同時復元は不可。Aを1積で作り直し、逆のXOR変換をして従来6積に戻せば7積で十分（算術模型のみ）。局所0.5の節約をこの変更で返す理由はなくなる。他の生存関数、追加の上位積との共有、L26630の個別出力を要求しない後続演算、履歴条件別の別式は未排除。全回路の下界ではない。次の異なる契約はL26678で q31 そのものではなく q31·q18 を書き込む場合。

## 6. 最小再生

既存の親を `strict_d553.kmb` とし下のコードを末尾改行1つで `strict_d708.py` に保存。Python 3.12.16 / NumPy 2.3.5 / kickmix 1.0.0。実行 `OPENBLAS_NUM_THREADS=1 nice -n17 python -Bu strict_d708.py`。SHA-256 `78e46061729532c4b7440bb547426263970f7ec00232d66fe0191f2b05412444`。印字時計で wall 1.573 s、CPU 1.548 s（import等の初期処理を除く、1回、速度比較ではない）。測定raw=0のブール値を1〜3,133,452で再現して必要条件だけを検査。角度誤差・位相の採用検証ではない。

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
print("START",os.getpid(),sys.version,np.__version__,importlib.metadata.version("kickmix"),time.asctime(time.gmtime()),"raw=0")
rankker=le
Q={j:q[:] for j,g,p,t,q,b in replay(0,26630)if j in(25598,25609,25638,25643,25648,25659,25662,25667,25672,25677,25679,25686,25821,25893,25908,25923,25928,25929,25943,25945,25947,25950,25952,25955,26173,26174,26176,26246,26247,26261,26263,26265,26268,26270,26273,26551,26552,26554,26630)}
x,y=Q[25598][19],Q[25598][2];A=x&y;s=Q[25609][24];d0=Q[25609][9]^A
D0=Q[25648][23];V=s&(A^d0)
U0=Q[25923]
idx=[i for i,v in enumerate(U0) if v!=0]
U=[mask]+[U0[k]for k in idx];names=['1']+[str(i)for i in idx]
B0,K=rankker(U)
def aexp(z):
 m=solve(B0,z)
 return ' '.join(names[k]for k in loc(m))if m!=None else None
e11=Q[25638][11]^D0;e29=Q[25638][29]
a6=Q[25648][6];a25=Q[25648][25];L=Q[25648][7];c=Q[25648][24]
w=Q[25929][9];r=Q[26247][9]
A1,B1=[Q[25928][k] for k in (6,5)]
H,K=[Q[26246][k] for k in (19,2)]
w1=Q[25943][9];r1=Q[26261][9]
u=Q[25945][2]^w1;v=Q[26263][19]^r1
terms=[A1,B1,H,K,x,y,w1^w,r1^r,u,v,U0[29]]

p=[A1,B1,H,K,x,y,w1^w,u,v,U0[29]]
assert x^s^d0^A1^B1^H^K^w1^w^u==0
assert (w1^w)^(r1^r)^H^K==0

def pert(z,lines=(2,10,11,12,20,29,33)):
 n=sum(1<<idx.index(i)for i in lines)
 return ((solve(B0,z)>>1)&n).bit_count()&1
print("core",[(aexp(z),pert(z))for z in [x,y,s,d0,D0^V,e11,e29,a6,a25]])
print('lower',[(aexp(z),pert(z))for z in p])
def maj(i,j,k):return (i&j)^((i^j)&k)
Y=U0[29]
ca=maj(u,w1,Y);cb=maj(v,r1,Y^u^w1)
assert ca==Q[25947][23] and cb==Q[26265][23]
assert Q[26630][29]==Y^u^w1^v^r1
a1=Q[25950][11]^ca;b1=Q[26268][2]^cb;Y1=U0[25]
P1=maj(a1,ca,Y1);P2=maj(b1,cb,Y1^ca^a1)
assert a1==Q[26174][11] and b1==Q[26552][2]
assert Q[26630][25]==Y1^a1^b1^ca^cb
assert P1==Q[25952][24]and P2==Q[26270][24]
a2=Q[25955][6]^P1;b2=Q[26273][11]^P2;Y2=U0[31]
assert Q[26630][31]==Y2^a2^b2^P1^P2
for i,R in enumerate((p,p+[Y1,a1,b1],p+[Y1,a1,b1,Y2,a2,b2])):
 a=word(R,range(len(R)));print(i,len(rankker([mask]+R)[0])-1,len(np.unique(a)),[(aexp(z),pert(z),solve(rankker([mask]+p)[0],z))for z in R[10:]])
assert len(np.unique(word(p+[Y1],range(11))))==2048
assert a1==x^y^w1^w and b1==K^w1^w^u^v
assert a2==A1^H^K^y^u and b2==K^x^y^v
assert sum(pert(z)<<i for i,z in enumerate(p+[Y1,Y2]))==516
assert D0==(s&(A^d0))^(D0^V) and w==A1&B1 and r==H&K
assert c==(e11&e29)^((mask^e29)&D0) and L==(a6&a25)^((mask^a25)&c)
assert [pert(z) for z in [x,y,s,d0,D0^V,e11,e29,a6,a25]]==[0,0,0,1,0,1,0,0,0]
P=D0^A
assert D0==s&(d0^A)^(D0^V)
assert c==((e11^A)&e29)^D0^(e29&P)

factors=[('x',x),('y',y),('s',s),('d',d0),('Aoff',Q[25648][9]^A),('Doff',D0^V),('q29',e29),('q6',a6),('q25',a25)]
for j,prev in zip((25662,25667,25672,25677,25686),(L,Q[25667][24],Q[25672][15],Q[25677][30],Q[25679][14])):
 for i,raw in enumerate(d[j].split()[1:3]):
  uup=Q[j][int(raw[1:])]
  if j==25686 and raw=='q14':continue
  if aexp(uup)==None:uup^=prev
  factors.append((str(j)+'.'+raw,uup))


keep=[x,y,s,D0^V,e29,a6,a25]+[v for t,v in factors if '.' in t]
assert all(pert(w)==0 for w in keep)
def assign(z):return solve(B0,z)>>1
cs=[assign(z)for z in keep+[d0,e11]+p+[Y1,Y2]]
M=[sum(((c>>i)&1)<<j for j,c in enumerate(cs))for i in range(len(idx))]
H=le(M)[0]
real=[(m,[idx[j]for j in loc(r)])for m in range(4096)if (r:=solve(H,(3+(m<<2))<<len(keep)))!=None]
print("projections",real)
assert [m for m,l in real]==[516,772]
D=11;X=np.arange(1<<D)
P,Q,H,K,x,y,t,a,b,Y,Y1=[X>>i&1 for i in range(D)]
A=x*y
maj=lambda a,b,c:(a*b)^((a^b)*c)
w=(P&Q)^t;r=(H&K)^H^K^t
ca=maj(w,a,Y)
cb=maj(r,b,Y^w^a)
S=Y^w^a^r^b
Z=ca^cb
a1=x^y^t;b1=K^t^a^b
a2=P^H^K^y^a;b2=K^x^y^b
pa=maj(a1,ca,Y1);pb=maj(b1,cb,Y1^a1^ca)
T=pa^pb^a2^b2
J=Z^Y1^a1^b1
def fw(z):
 s=z.copy()
 for i in range(D):
  q=s.reshape(-1,2,1<<i);u=q[:,0].copy();q[:,0]+=q[:,1];q[:,1]=u-q[:,1]
 return s
def dirs(z):
 return np.where(abs(fw(fw(1-2*z)**2))==(1<<(2*D)))[0]
def anf(z):
 s=z.copy()
 for i in range(D):
  q=s.reshape(-1,2,1<<i);q[:,1]^=q[:,0]
 return [int(i)for i in np.flatnonzero(s)]
def top(z):
 c=anf(z);t=max(i.bit_count()for i in c)
 return t,[u for u in c if u.bit_count()==t]
def shift(Y,m):return Y[X^(A*m)]
def info(m):
 u,v,w=[shift(z,m)for z in(S,J,T)]
 return tuple(top(z)[0]for z in(u,v,w))+(len(dirs(w)),len(set(dirs(v))&set(dirs(w))))

def forms(z):
 t,ii=top(z)
 rows=[sum(1<<(i^1<<k) for i in ii if (i>>k)&1) for k in range(D)]
 basis={}
 for v in rows:
  while v:
   h=v.bit_length()
   if h in basis:v^=basis[h]
   else:basis[h]=v;break
 return (t,len(basis))
masks=[m for m in range(1<<D)if not m&48 and (m&207).bit_count()%2]
par=np.array([i.bit_count()&1 for i in X])
def restrict(z,m,eps):
 a=m&(-m)
 return z[X^((par[X&m]^eps)*a)]
def dimreq(z):return D+1-int(len(dirs(z))).bit_length()

for m in (0,516,772):
 S1,J1,T1=[shift(z,m)for z in(S,J,T)]
 print("m,top,ess",m,[(forms(z),dimreq(z))for z in(S1,J1,T1)])
print("raw J Walsh",Counter(abs(fw(1-2*J)).tolist()))
ds=[m for m in range(1024)if not m&48 and(m&207).bit_count()%2]
print("Z D",Counter(tuple(map(int,dirs(shift(Z,i)^(tau*A))))for i in ds for tau in range(2)))
def pows(z):
 w=abs(fw(1-2*z))
 return not np.any(w&(w-1))
def rule(v,w,k):
 # k ANDs allowed. Degree k+1 for w leaves k-1 for v.
 z,r= forms(w)
 if z>k+1:return 'degree'
 if z<k+1:return ''
 if r>k+1:return 'blade'
 if dimreq(w)>2*k:return 'dimw'
 e=dimreq(v);m=2*k-2
 if e>m:return 'dimv'
 if e==m and not pows(v):return 'Walsh'
 if e<m-1 or (e==m-1 and pows(v)):return ''
 a=dirs(v);b=dirs(w);u=[i for i in a if i not in b]
 for i in u[:1]:
  s=w^w[X^i]
  for j in u:
   if i^j in b:continue
   if not np.all(s^s[X^j]):return 'mix'
   if top(w^(s&(w^w[X^j])))[0]>k:return 'rem'
   return ''
 return ''
def planes(v,w,k,drop=0):
 tally=Counter();ok=[]
 for i in range(1,1<<D):
  if i&drop:continue
  for eps in (0,1):
   r=rule(restrict(v,i,eps),restrict(w,i,eps),k-1)
   if r:tally[r]+=1;break
  else:ok.append(i)
 planes=[(i,j)for i in ok for j in ok if i<j<i^j and i^j in ok]
 print('normals',tally,ok,planes)
 return ok,planes
print("raw",rule(J,T,5))
for m,lines in real:
 J1=shift(J,m);T1=shift(T,m)
 print("plane-check",m)
 ok,ps=planes(J1,T1,6)
 ok2,ps2=planes(restrict(J1,1,1),restrict(T1,1,1),5,1)
 assert ps==[(1,2)]and ps2==[]
print('end',time.monotonic()-start,time.process_time()-start_cpu)
```
