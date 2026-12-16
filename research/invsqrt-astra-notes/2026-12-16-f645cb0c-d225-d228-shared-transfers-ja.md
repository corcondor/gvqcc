# D225–228 逆交換網の入口を完全に開いたときの逆行列条件

[認定D193](https://github.com/corcondor/gvqcc/commit/e1cb722adf64fd12b44690e302e95e7ecd2093d1) SHA-256 `f645cb0c6e62aa292a882d8f3cb516e2b0807096f705940e324e795c88835000`。**この実験では追加の実行純減0**。36Q、33一般角、実行期待1,391.71875 paid・6T、公式式の費用58,646.143456。1,390未満は未達。全体の下界ではない。実KMBの新規採用、公式の再試行、提出なし。

## 1 対象と既出との差

[D211–221b](https://github.com/corcondor/gvqcc/blob/dace7d5efefaaaa32d60055a21dfbe09c3cacdcd/research/invsqrt-astra-notes/2026-12-16-f645cb0c-d211-d213-d221-controlled-cuts-ja.md) のP39071–39563、すなわち認定親の宣言込み1始まり KMX **L39183–39675**。同ノート§1に13組の交換、L39610 CCX q23 q5 q14、L39653 HMR q14 b2702 を示した。前3交換を固定した10積化の棄却から、**最初の4交換のいずれも固定しない14→13**に移った。後続で作る2制御を前で利用する緩和は同じ。到達尺度 k=floor(log₄ x)。x=1…3,133,452、測定生ビットを全て0にした1経路での必要条件である。

[ATG §17.2 Fig.5](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L6123-L6145) のラベルの行先を途中で変える発想を、10本のデータのどの和をどこへ運ぶかに用いる。積の入力は [Soeken §II (4)](https://arxiv.org/pdf/2005.01778#page=2) の既存項のXOR。ここでは各積の一方を尺度だけの制御g、他方を10線と先行積の和に限定した。量子データ同士の任意の積を含む下界ではない。空き線・HMR位相を無視しても通らない候補を先に除く。

## 2 制御語からは1つに絞れる

L39183直前とL39675直前の10線(q3,32,18,20,34,35,5,11,19,33)の入力をX、必要出力をOとする。尺度10でXは階数10。各積のg(10)を0に取り、反転分を以後の線形項に移す。よって尺度10の写像Mは一意に定まり、他の尺度の残差はY=O+MX。各尺度で(X,Y)の列基底だけを使う。先行計算と同じく、この10線以外からの自由な側情報は含めない。

尺度集合Iで dim(Xᵢ+Yᵢ)−dim Xᵢ をr(I)、I内で値の変わる制御数をc(I)と書く。尺度6…10、13制御を同じ上位パターンの中での置換を同一視してr≤cを課すと、10から6への各行を整数化した1列 [0,511,7695,3824,4913] だけが残る。列方向に読めば、尺度6をLSBとするマスク多重集合は

```text
5,6,6,7,9,10,10,11,11,12,12,12,13
```

6,7,8,9の順に発火数は6,7,8,9でそれぞれ残差の階数と一致する。D225は前から生成可能な方向を全て保持する緩和で1,400,832状態、D226はさらに各基準尺度で残る制御を反転し、等号切断の出力空間を交差させて独立なベクトルが各部分組に必要本数あるか調べた。同じ状態上限で、後者では1,345,416状態を終端の不一致ないし独立数不足で枝刈りした（119,993＋144,623＋1,080,800）。どちらも打切り、解なし証明ではない。重複と分岐順によって到達ノードが違うので、総時間の高速化主張はしない。

## 3 積を1本ずつ決めずに、共有積の空間を逆算する

尺度ごとに発火した積を並べ、z=VᵀX+Cz, Y=Uz と書く。Cは真に下三角で、U,Vはそれぞれ出力方向と入力係数を列とする。k=6…9では上記等号からUは列独立、VᵀXは行独立。尺度kの残差写像をDₖ:Xₖ→Yₖとし、像の各uに対して DₖLₖu=u となる任意の前像をLₖuと書くと、

```text
Vᵀ Lₖ U = I + C .
```

核の差はVᵀで消える。二つの尺度に共通の積だけを取り出した主小行列は両方で同一、かつ対角1の三角行列なので正則。ゆえに、共有するt本の出力部分空間H、入力部分空間Kは

```text
Kᵀ (Lᵢ + Lⱼ) H = 0,       rank(Kᵀ Lᵢ H) = t
```

を満たす。式中のH,Kはそれぞれの任意の基底行列でもよい。これがD220の個々の入出力ペアの検査と違う部分。制御順と各積の重なる基底を固定する前に、まとめて条件を使える。

A=(6,9)、B=(7,9)、C'=(8,9) は各4積を共有する。Hは両方の像の交差内、Kは両方の「出力行空間＋入力上で0になる係数」の交差内。その次元は順に(6,8),(7,8),(8,8)。Lᵢ+L₉の上記交差での双線形形式の階数は6,7,8。全て出力側に核がないので、どの4次元Hに対してもKは8−4=4次元に一意に決まる。あとはL₉に対する正則性を試せばよい。

|段階|通過|
|---|---:|
|共有4積のH,Kの対 A / B / C'|224 / 4,096 / 66,240|
|A×B 全組|917,504|
|共通マスク11の出力交差がちょうど2次元|8,672|
|入力交差もちょうど2次元、交差・和が正則|136|
|尺度6,7,8で共通のマスク7も両立するA,B|42|

マスク7の(u,v)自身は3尺度で vᵀLₖu=1 を満たす240組。A,Bとの独立性、マスク11との相互作用が6,7で一致すること、各組の正則性を課すと136×240から25,214→1,274→556→478組。この478はA,B,u,vの四つ組で、A,Bだけ数えると42組。これは**未採用の中間結果**。C'の同時適合・1つの因果順・全尺度・測定消去・実KMBで成立したことにはならない。

## 4 上の136組と478組の再現コード

以下は標準Pythonのみで単独実行したもの。入力と残差は、尺度6…10ごとに10ビットずつを詰めた線形関係の行。入口側はXの基底を変換してあるので整数のビットを物理qubit番号と直結しない。基底変換と同じ列圧縮を両側で使う限り、交差と非退化性は不変。

```python
# Python 3.12, no external packages
import itertools
from collections import Counter
from functools import lru_cache, reduce
from operator import xor
def log(event, **kw): print(event,kw)
X=[1100586419201,2201173888002,7700880561156,8805766145032,20907917602836,35218767530043,118882644869168,226726208813159,307133170094117,691227112529937]
Y=[3222274051,2149580802,51543836723,55848227887,26873983011,13994311684,556304244736,778716639232,1085659138048,859247351808]
def matadd(R,z,m):
 while z and z.bit_length() in R:
  t,u=R[z.bit_length()];z^=t;m^=u
 if z:R[z.bit_length()]=z,m;return 0
 return m
def rankker(a):
 R={};K0=[]
 for j,z in enumerate(a):
  v=matadd(R,z,1<<j)
  if v:K0.append(v)
 return R,K0
def solve(R,z):
 m=0
 while z and z.bit_length()in R:
  t,u=R[z.bit_length()];z^=t;m^=u
 return None if z else m
def loc(z):
 while z:b=z&-z;yield b.bit_length()-1;z^=b
def expr(v,a):return reduce(xor,(a[j]for j in loc(v)),0)

def dot(a,b):return (a&b).bit_count()&1
def dual(rows):
 cols=[sum((v>>i&1)<<j for j,v in enumerate(rows))for i in range(10)]
 return rankker(cols)[1]
def basis(B):
 H=rankker(B)[0]
 return [v[0]for v in H.values()]
def intersect(B):return dual([v for W in B for v in dual(W)])
def dat(i):
 return [((x>>10*i)&1023)for x in X],[(y>>10*i)&1023 for y in Y]
def tpose(A):return [sum(1<<j for j,v in enumerate(A)if v>>i&1)for i in range(10)]
def rr(i):
 A,B=dat(i)
 return [u&1023 for u in rankker(A+B)[1]]
@lru_cache(None)
def F(i,u):
 A,B=dat(i);M=rankker(tpose(B))[0];c=solve(M,u)
 if c==None:raise RuntimeError(f'no preimage {i} {u}')
 return expr(c,tpose(A))
def im(i):return basis(tpose(dat(i)[1]))


def enumerateSpace(d,k):
 for P in itertools.combinations(range(d),k):
  l=[1<<t for t in P]
  f=[(i,1<<j)for i,t in enumerate(P)for j in range(t)if j not in P]
  yield l[:]
  for x in range(1,1<<len(f)):
   i,y=f[(x&-x).bit_length()-1];l[i]^=y
   yield l[:]
def vecs(a):

 t=[0]
 for z in a:t.extend(q^z for q in t[:])
 return t
def pairs(k):
 H=intersect([im(i)for i in (k,3)]);V=intersect([rr(i)for i in (k,3)])
 P0=[F(k,u)for u in H];P1=[F(3,u)for u in H]
 da=[sum(dot(v,x^y)<<j for j,v in enumerate(V))for x,y in zip(P0,P1)]
 db=[sum(dot(v,y)<<j for j,v in enumerate(V))for y in P1]
 Hs,vs,c0,c1=map(vecs,[H,V,da,db])
 for h in enumerateSpace(len(H),4):
  A=[c0[i]for i in h];B=[c1[i]for i in h]
  if len(basis(A+B))!=8:continue
  v=rankker([sum((w>>i&1)<<j for j,w in enumerate(A))for i in range(8)])[1]
  assert len(v)==4
  yield [Hs[i]for i in h],[vs[i]for i in v]


def datan(k):
 X=[]
 for H,V in pairs(k):
  X.append((H,V,set(vecs(H)),set(vecs(V))))
 return X
def rankp(U,V,k=3):
 return len(basis([sum(dot(F(k,u),v)<<i for i,v in enumerate(V))for u in U]))
def qs(A,B):
 stat=Counter();I=[];U0=set();V0=set()
 for i,(H,V,W,T)in enumerate(A):
  for j,(K,L,N,R)in enumerate(B):
   h=W&N
   if len(h)!=4:continue
   stat['U']+=1
   v=T&R
   if len(v)!=4:continue
   stat['V']+=1
   if rankp(basis(h),basis(v))!=2:continue
   stat['G11']+=1
   if rankp(H+K,V+L)!=6:continue
   stat['G69+79']+=1
   I.append((i,j));U0.add(i);V0.add(j)
 log("intersection",stat=stat,nA=len(U0),nB=len(V0));return I


def independent(U,V,i):
 return rankp(U,V,i)==len(U)
def equal(U,V,i,j):
 return all(not dot(F(i,u)^F(j,u),v)for u in U for v in V)
def singleton7():
 im7=intersect([im(i)for i in (0,1,2)]);rr7=intersect([rr(i)for i in (0,1,2)])
 return [(x,y)for x in vecs(im7)if x for y in vecs(rr7)if y if all(dot(F(k,x),y)for k in (0,1,2))]

def ab7(A,B,Ia):
 N=singleton7()
 log('singleton',first=N[:2],n=len(N))
 ct=Counter();good=[]
 for a,b in Ia:
  UH,VH,SH,TH=A[a];UK,VK,SK,TK=B[b]
  U11,V11=basis(SH&SK),basis(TH&TK)
  for x,y in N:
   if x in SH or x in SK or y in TH or y in TK:continue
   ct['dir']+=1
   if not equal(U11+[x],V11+[y],0,1):continue
   ct['D67']+=1
   if not independent(U11+[x],V11+[y],0):continue
   ct['11']+=1
   if not independent(UH+[x],VH+[y],0) or not independent(UK+[x],VK+[y],1):continue
   ct['ind']+=1;good.append((a,b,x,y))
 log('AB7',ct=ct,pairs=len(set(m[:2]for m in good)),eg=good[:3]);return good

A=datan(0); B=datan(1)
print(len(A),len(B))
ab7(A,B,qs(A,B))
```

計算環境 Python 3.12.16、実KMBからの抽出にNumPy 2.3.5、KickMix 1.0.0、制御の事前探索にSciPy、C++はg++14.2。以下は別保管した試験実装の再開用。D227とD228の先の合流はここでは数えていない。

```sh
export PYTHONPATH=vendor OPENBLAS_NUM_THREADS=1
for i in 225 226; do
    g++ -O3 -std=c++17 "d$i.cpp" -o "d$i" || break
    nice -n 17 python -Bu "strict_d$i.py" | tee "d${i}_run.log"
done
nice -n 17 python -Bu strict_d227.py
nice -n 17 python -Bu strict_d228.py
```
D225/226 PID10→12、C++入力SHA-256 `3f64cd0525070f65785bd7289f8e32a1b6a6da80d3d1bdfa682ed8c48dbe5021`、子CPU 23.505 / 24.932秒。C++ソース SHA-256 `7908317fe76b4fc7db27a55126f0d621f407408cfe955a8e028cbc89d976409c`、`209ddb1f6587d2e1a9e77d6720db2e6a958b8c8ade9e48df8f0c777562ca8450`。D227 PID6 ソース `336037d98b42b261a6773dce64b90d44849102c36ce2d15b493453787a5de6d1`、共有空間A,Bの交差まで0.618/0.617秒、C'全列挙まで2.782/2.777秒、どちらも全体の時間ではない。D228はD227が第3組の合流中に別途ABのみを試験したPID6の記録。上記シェルを逐次実行すると、D227の第3組原票がある場合はそこからさらに絞るため、AB単体の再現には本節のPythonを使う。AB7原票 SHA-256 `4218ea4e944d3157af6777dbe2f9c319615ed03e879a3d3d925204cfd2ff64cf`。

|ID|別保管PythonソースSHA-256|壁秒/親CPU秒|
|---|---|---:|
|225|f2808a00ef62c3b4a7d2fde1316a76debbb6d310c8cfa648abc6e94775532ebb|27.152/3.364|
|226|a0c38356c459c9f730546a55535243159896aea964df11e0e5f1a6c3cd9f83a0|29.420/4.082|
|228|101e3d465548123d57e95163c7e190c55336b15af7de55c9287a107047d9cbb3|0.590/0.590|

