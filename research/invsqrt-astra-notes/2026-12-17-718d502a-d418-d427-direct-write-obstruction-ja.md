# 36Q 逆平方根 D418–427：内積をどこに書いても返せない場合の商空間証人

**親の更新なし。** [D386 認定版](https://github.com/corcondor/gvqcc/blob/6dbe47a570093e0312ea02515d48c8fc12e70b92/research/invsqrt-astra-notes/2026-12-17-718d502a-d386-two-erasures-one-product-ja.md)（SHA-256 `718d502a62d9e41dd51c332e5b48018690d6fc856d946b9376dcd47f9b4bf883`、1,391.4375 paid、58,636.018456、33角、平均6T）に対する必要条件の実験。行は KickMix のテキスト表現で宣言込み1始まり、記号 q は行の実行直前。候補は全域同値の手前で棄却、採用差0、公式再実行なし、提出なし。全回路の最小値や Lean 証明ではない。

## 動かした前提

[D239–241](https://github.com/corcondor/gvqcc/blob/51eeda1b9623af3f923a19915617152dc721e533/research/invsqrt-astra-notes/2026-12-16-f645cb0c-d238-d241-opposing-differences-ja.md) は既払い積の退避後、後続が読む値の復元費が問題だった。今回は出力全体を保存するのではなく、親の **特定の3出力** だけを要求し、中間の積の式と書込み先両方を変えた。用いたのは [Soeken §II (3)–(4)](https://arxiv.org/pdf/2005.01778) の XOR→AND 表現に、実回路で失う方向を追う制約を足したもの。[ATG §17.2 Fig.5](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/paper.pdf) は「どの時刻でどこまで運ぶか」の着想で、幾何価格を paid と同一視していない。測定位相は [KickMix §II.1 (1)](https://arxiv.org/html/2610.23832v2#S2.SS1) の HMR の意味から別勘定。

## D425：q27直書きの最小反例

L33104 `CCX q14 q3 q23`、L33153 `CCX q23 q4 q19` に挟まれた高2桁を考える。入口を A=q14, B=q3, e=q27, y=q4, z=q19、t=AB, α=e⊕t と置く。L33157の直前に要求する3出力は

- e（q27）、y′=y⊕α（q4）、z′=z⊕y⊕α⊕αy（q19）。

試案は L33104 の標的を q27 にして、q23 には L33065 の測定直前値 c4 を置く。この c4 を L33191 の再計算の代わりに使えれば、その発火だけで期待 0.5 paid を除けるが、c4 をここまで運べること自体も未証明。L33104 後に q3←B⊕A⊕α、q14←A⊕α⊕q1、q4←y⊕α、q19←z⊕(1⊕α)q4⊕α とすると、q4,q19 と q3⊕q27 は一致しても q3,q14,q27 に同じ t が残る。

- 最初の t=1 は x=5。b512=1 の L33165 `CZ q3 q14` の位相差は t(q3⊕q14⊕1) で最初に x=29。高側を他に変更せずに進めると L33635 `CCX q1 q3 q24` の積差は t·q1 で x=10。x=1…1799 を全て含めた。いずれも記した項の差であり全回路の位相異常とは言っていない。
- そのまま t を戻すには q14 消去前の生存値のアフィン張りでは不可、二次では可（元2制御で1積）。q14を消した後の固定断面では二次の階数622→623。1積の単純返済は粗利0.5を上回る。

## D426–427：第一積の因子も自由にした証明

4行とも、元の積生成口の35本の非零値に、既に消した作業線を**1本だけ**仮に戻して36本とする。別の clean 線なし、最初の積の前に他の値を捨てない。追加値の到達性には有利な緩和。既存の測定履歴を固定し、X/CX/SWAP と2積（CCX、または線形座標で同じ CSWAP）で上の e,y′,z′ を同じ出口までに返す。未計上の非線形復号、追加の事前消去、後段に渡す新しい出口契約は別問題。

|第1→第2積| (A,B,y,z) |仮に保持する値（HMR直前、各1個）|二次評価階数|
|---|---|---|---|
|32132→32174|23,22,32,0|32043,32103|652|
|32439→32487|15,32,0,3|32332,32385,32420|654|
|32759→32804|14,0,3,4|32637,32687,32723,32750|656|
|33104→33153|14,3,4,19|32962,33006,33049,33065,33095|655,655,657,657,655|

全14条件に共通する証人。到達点の部分集合上で V=span(1,36入力値) は37次元。Q₂は V と非定数36列の全2積の張り（667列）。t∉V、z′⊕z∉Q₂。ゆえに2積で実現するなら第1積 h=AB⊕p（p∈V）でなければならない。第2積が Q₂ 外の唯一の方向なので、第1積で y′ の新方向が必要だからである。

1. Q₂の列関係のどれにも B を含む二次項はない。従って h の二次係数行列の B 行は A の単位ベクトル。h がアフィン2因子の積ならこの行は2因子の線形部の張りに入る。因子の基底を取り直すと h=A(B⊕w) mod V。Aw∈V を満たす w∈V は span(1,A) だけ（核次元2）。従って元の因子の線形部は A,B を張り、p は span(1,A,B) に限られる。
2. 第2積は u(v⊕t) と書ける（u,v∈V。両因子に t があれば一方を XOR で消し、余りは線形読取りへ）。商写像 u→[ut] mod Q₂ の核は span(1,A,B) の3次元。z′ の条件から u は8候補。さらに z′⊕z⊕u(v⊕t)∈V+⟨t⟩ を解くと u=y または y⊕1、v∈e+span(1,A,B,u) の合計8組に限られる。
3. 物理書込み方向を V 上の線形汎関数 d（d(1)=0）で表す。第1積後に読めるのは w⊕d(w)h。制御を変えられないので d(A)=d(B)=0、従って d(p)=0。第2積を読むには d(u)=0,d(v)=1、すなわち **d(e)=1** が必要。一方、e を返すためには **d(e)=0** である。第2積は Q₂ 外で e の復号には使えず、t も V 外だからである。これで矛盾する。

従って、この閉じた2積モデル内で行ごとに保持位置を増やすより、**q27 の読取りそのものと次の高桁生成を同時に変える**か、入口の値を測定より前から作り変える必要がある。

## D418・D424：他の入口での制約

- L22129 の 5 本のキャリー c、和 Y（下のコード参照）、残りの側情報をすべて同時に使えると緩和しても V は38次元、Q₂は689次元。C=(q1⊕c5)Y5 とすると [Cw] の核は 1,Y5,q1⊕c5 のみ。書込みで変えない2制御と定数だけなので、q23 に C を直接書く際の q23·C 符号をこの辞書だけで無料にはできない。
- L32963 は q29=Y（x=1…63 で1）の符号化を別検討した。試験集合上の式 F=q2⊕q5⊕q8⊕q12⊕q33⊕q5q6⊕q5q33⊕q6q10⊕q10q11⊕q11q33 が0。q←q⊕dY の d を同区間の実使用線または F の台の非零線（q29以外）に限り、F の極化行列 M で Md=0, F(d)=1。raw=0 の X,CX,CCX,HMR,SWAP を L33286直前まで x=1…63 で再生。2²³通り中32通りは各出力差がその63点で定数。これは識別情報 Y の再生・測定返済・位相の成立を意味しない。費用への加算なし。

## 自己完結の検査 D425–427 / D418

Python 3.12、NumPy 2.3.5、KickMix 1.0.0。親を `strict_d386.kmb` として同じ場所に置き、`OPENBLAS_NUM_THREADS=1 python -B d427.py`。下のコードは UTF-8、末尾 LF、SHA-256 `e17f23507687df302a0f80d8dc6e7ed7e0cf78e64906c0354d81eb726875824b`。合法な12,768点（little-endian uint32 SHA-256 `83f37882912a7d1d7936a94af8c82280d04a41d4f8fe3b848a1cf64d82fc54b0`）、全HMR生値0と b512 だけ1の反例確認。部分集合での矛盾は全域解を棄却できるが、部分集合の一致を全域証明には用いない。状態は計算終了。

```python
import numpy as np, kickmix as km, hashlib
from itertools import combinations
from operator import xor
from functools import reduce
from pathlib import Path
N=3133452
f='strict_d386.kmb'
assert hashlib.sha256(Path(f).read_bytes()).hexdigest()=='718d502a62d9e41dd51c332e5b48018690d6fc856d946b9376dcd47f9b4bf883'
d=['']+str(km.Circuit.from_file(f)).splitlines()
def replay(raw=0,end=None,xx=None,lines=d):
 assert xx is not None
 q=[sum(((int(x)>>i)&1)<<j for j,x in enumerate(xx))for i in range(22)]+[0]*14;M=(1<<len(xx))-1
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

def rankker(a):
 R={};K0=[]
 for j,z in enumerate(a):
  v=matadd(R,z,1<<j)
  if v:K0.append(v)
 return R,K0

def matadd(R,z,m):
 while z and z.bit_length() in R:
  t,u=R[z.bit_length()];z^=t;m^=u
 if z:R[z.bit_length()]=z,m;return 0
 return m

def solve(R,z):
 m=0
 while z and z.bit_length()in R:
  t,u=R[z.bit_length()];z^=t;m^=u
 return None if z else m

def dim(A):
 R={};S=[]
 for q in A:
  n=len(R)
  matadd(R,q,1<<n)
  if len(R)>n:S.append(q)
 return S

def expr(v,a):return reduce(xor,(a[j]for j in loc(v)),0)

def loc(z):
 while z:b=z&-z;yield b.bit_length()-1;z^=b


rng=np.random.default_rng(1781)
xx=np.unique(np.concatenate([np.arange(1,1800),rng.integers(1,N+1,11000)]))
O=(1<<len(xx))-1

print('x',len(xx),hashlib.sha256(xx.astype('<u4').tobytes()).hexdigest())
table=[(32132,23,22,32,0,32179,[32043,32103]),(32439,15,32,0,3,32491,[32332,32385,32420]),(32759,14,0,3,4,32809,[32637,32687,32723,32750]),(33104,14,3,4,19,33157,[32962,33006,33049,33065,33095])]
J=[j for l,*_,h,ls in table for j in [l,h]+ls]
Q={j:q[:]for j,g,p,f,q,b in replay(0,end=33157,xx=xx,lines=d)if j in J}
def check(l,a,b,y,z,h,extras=()):
 qs=Q[l]
 V=dim([O]+qs+[Q[u][int(d[u].split()[1][1:])]for u in extras]);n=len(V)
 t=qs[a]&qs[b];t2=Q[h][z]^qs[z];assert (t2^((t^qs[27])&qs[y])^qs[y]^t^qs[27])==0
 W=V+[t];R=rankker(W)[0]
 assert len(R)==n+1 and solve(R,t2)==None
 W2=V+[x&y for x,y in combinations(V[1:],2)]

 assert n==37 and len(W2)==667
 S,K0=rankker(W2);assert solve(S,t2)==None
 J=list(combinations(range(1,n),2));ix=V.index(qs[b])
 assert all(ix not in J[i] for k in K0 for i in loc(k>>n))
 A=qs[a]; assert len(rankker(V+[A&v for v in V])[1])==2
 def reduce_col(z):
  r=0
  while z:
   j=z.bit_length()-1
   if j+1 in S:z^=S[j+1][0]
   else:z^=1<<j;r|=1<<j
  return r
 U=[reduce_col(u&t)for u in V]
 H,K=rankker(U);r=solve(H,reduce_col(t2));assert r!=None

 R0=rankker([O,qs[a],qs[b]])[0]
 assert len(K)==3 and all(solve(R0,expr(k,V))!=None for k in K)
 count=0
 for i in range(1<<len(K)):
  u=expr(r^expr(i,K),V)
  L,C=rankker(W+[u&v for v in V]);o=solve(L,t2^u&t)
  if o==None:continue
  P=rankker([O,qs[a],qs[b],u])[0]
  assert solve(rankker([O])[0],u^qs[y])!=None
  for j in range(1<<len(C)):
   v=expr((o^expr(j,C))>>(n+1),V);count+=1
   assert solve(P,v^qs[27])!=None
 assert count==8
 print(l,extras[0],len(S),len(K0),len(K),count)
for l,a,b,y,z,h,ls in table:
 for pc in ls: check(l,a,b,y,z,h,(pc,))
def fst(t):return int(xx[(t&-t).bit_length()-1]) if t else None
for m in (0,1<<512):
 Q={j:q[:]for j,g,p,f,q,b in replay(m,end=33635,xx=xx)
    if j in [33065,33104,33157,33166,33635]}
 q=Q[33104];t=q[14]&q[3];r=Q[33157]
 assert r[23]==t and r[3]==q[14]^q[3]^q[27]
 z=Q[33166];w=Q[33635]
 print('first differences t, CZ if active, next CCX:',fst(t),
   fst(t&(z[3]^z[14]^O)) if m else '-',fst(t&w[1]))
 P=r[:]; P[23]=Q[33065][14]
 for i in (3,14,27):P[i]^=t
 for i in (None,14):
  if i!=None:P[i]=0
  L=dim([O]+P)
  A=rankker(L+[x&y for x,y in combinations(L[1:],2)])[0]
  print('live, affine?, Q2, Q2? ',len(L),solve(rankker(L)[0],t)!=None,len(A),solve(A,t)!=None)

J=[(22131,7),(22139,15),(22148,30),(22168,9),(22177,15)]
K={j:q[:]for j,g,p,f,q,b in replay(0,end=22177,xx=xx)
   if j==22129 or j in dict(J)}
q=K[22129]
c=[K[j][i] for j,i in J]
Y=[q[i]^u for i,u in zip((33,12,20,8,26),c)]
V=[O]+[q[i]for i in range(36)if i not in [33,12,20,8,26,7,30,15,9]]+Y+c
C=(q[1]^c[-1])&Y[-1]
P=V+[x&y for x,y in combinations(V[1:],2)]
R={j:(v,0)for j,(v,m) in rankker(P)[0].items()}
n=len(R);I=[]
for i,v in enumerate(V):
 k=matadd(R,C&v,1<<i)
 if k:I.append(list(loc(k)))
print('D418',len(V),len(dim(V)),n,I)
```
