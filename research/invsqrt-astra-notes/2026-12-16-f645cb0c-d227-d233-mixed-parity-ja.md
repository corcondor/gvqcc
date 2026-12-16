# D227–D233　奇数桁と偶数桁の出口を同時にずらす案と、固定交換網を続けなかった理由

比較親 [認定D193](https://github.com/corcondor/gvqcc/commit/e1cb722adf64fd12b44690e302e95e7ecd2093d1) SHA-256 `f645cb0c6e62aa292a882d8f3cb516e2b0807096f705940e324e795c88835000`。**この実験群の全体純減は0**。36Q・33一般角・実行期待1,391.71875 paid、公式式費用58,646.143456のまま。1,390を切っていない。実KMBの採用・公式再実行・提出なし。Lは宣言を含むKMX行、1始まり。入力 x=1…3,133,452、測定生ビット全0の一つの合法履歴で必要条件を試す。+ は XOR。

## D233　奇数桁側から偶数桁側への組替え

[直前のD225–228](https://github.com/corcondor/gvqcc/commit/80acb7e06904e84671e0c0273ad375c2104f97d5) は10線の交換網の出口を固定した。[D108–112](https://github.com/corcondor/gvqcc/blob/7182226d42a80c0675e421e6a3673930a645caa8/research/invsqrt-astra-notes/2026-12-16-bd33a6d3-d108-d112-seven-pulses-ja.md) は逆の桁側で尺度とデータの積を作った。両者を跨ぎ、L39675の個別線を固定せずL41182の最終復元だけを課す。考え方は [ATG §17.2 Fig.5](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L6123-L6145) の経路途中で読み手と終点を変えるもの。幾何価格をpaid換算しない。[Soeken §II (4)](https://arxiv.org/pdf/2005.01778#page=2) のXOR因子として、後の算術が使う既存の値を引き戻す。

```text
J = (q0,1,2,4,6,10,12,16,21,22,26) @ L39607
ℓ = q22 + q2 + q6 + q26 + q16 @ L39607   (JのLSBからマスク1684)
  = q22 @ L39698
L39610 CCX q23 q5 q14 → CCX q23 (q5+ℓ) q14
δ=q23·ℓ
L39698 CCX q13 q22 q15
```

新しい因子はCXで合成後に戻す。q23は k=floor(log₄ x) のビットマスク414。途中の2本 q18,q35 がL39675でともにδだけずれるので XOR は保存される。ここでの2本はまだ符号化座標で、L41006以後の復号を経たL41182でq18=x₁₉、q35=x₁₅、q34=x₁₇。**δの台は123,384、最初の出力差x=17。** それだけでは清算できない証明ではない。

入口の定数と36線を X、L41182の36線をY、旧CCXの制御積列をPとする。この区間の有効な17積は次の通り。

```
39610 39618 39620 39698 39713 39727 39746 39770 39840
39874 40018 40171 40279 40361 40524 40696 40794
```

- 次元は X=28、X+Y=41、X+P=45。δをX+PからXORで作る式は、x=1…1,039で係数が残るが **x=1,040を加えると初めて矛盾**。全17積を同時に読めると仮定してもだめで、清算時刻だけを変えても解決しない。
- Dᵢ=q23·Jᵢ とすると X+P+D の次元は54。DからX+Pへ戻るマスクの核は1,2の張る2次元。δを単独で戻さず、旧P₀を P₀+D·h に変更し、残る任意の旧積1個を除く。h=1…2047の全てで、Xと変更後の16積からYをXOR生成できる組は0。これは他の積の**式を固定**した場合。非線形な出口の再符号化を否定しない。
- データが戻らないため [HMR補正](https://arxiv.org/html/2610.23832v2) §II.1 (1) に進まない。次は同じδの置き場でなく、q17の消去後に必要な符号を直接作る新しい出力を積空間に加える。

## 固定した旧交換網の続報と停止理由

D225–228の§3と同じ記号で、A,B,Cは尺度(6,9),(7,9),(8,9)の共有4積の入出力空間。D227完了分は A∩B が2次元、A∩C が1次元、B∩C が0で、共通のゲートに対応する部分と和の非退化性を入れて、181,129組。原票SHA-256 `11c105ae56a1efc81d863a9137f5b0e2d6d6d1f09fc95a1c8b2bb081302d09c7`。

D229はCとの連結前にA,Bと7番マスクから尺度6の6積の候補を列挙、**13,879,992件を数えたが大きな一時表の保存が容量不足で中断**。42組のA,B、376組のA,B,7の途中集計。実物の成功でも解なし証明でもない。全件を一つのJSONに再度出さない。D230は実行なし。

D231は生成順が共有できる必要条件を使った。S=A,B,C,A∩B,A∩Cについて、入力側と出力側の基底を Kₛ,Hₛ、尺度9の前像を L₉ として

```
Pₛ=Hₛ(Kₛᵀ L₉ Hₛ)⁻¹ Kₛᵀ L₉ .
```

同じ尺度の積の基底なら、Sに属する列はそのまま、属さない列の像は三角性からその列より後の積だけの線形結合。従って全てのPₛで、既に後ろへ置けた部分空間へ写る（または自己へ写る）列を終端から同時に追加できるはず。マスク7は尺度9で発火しないため別座標を使い、各共有尺度で同じ条件を付ける。入力側も逆向きに検査。A,B,C,7の結合475,428→共有整合227,635→相互依存など125,782→出力側38,636→入力側38,636。これは候補**ラベル**数で固有のA,B,Cは10,998通り。完全配線ではない。原票 `b6feca7991f15f56d4b76547495ee1c5f28c75c796ad09ecebe45bdac2ac727d`。同じ出口を保つ13積化は**未決で保存**。D232は既出の6レーンへの差の挿入と重なる。64通りの設定を再照合したがD193の既採用条件以外の純減はない。新規候補の数には入れない。

## D233　単独の必要条件の再生

Python 3.12、KickMix 1.0.0、乱数なし。下記を `parity233.py` に保存し、手元の認定親を引数に `python -B parity233.py strict_d193.kmb`。整数のbit0はx=1。原本を変更しない。下表は別途保管した計測時ファイルで、以下の短縮単独版のハッシュではない。

```python
import sys, itertools, hashlib, json
from functools import reduce
from operator import xor
from pathlib import Path
import kickmix
N=3133452;mask=(1<<N)-1
def plane(i):
 step=1<<i
 n=(N+1+step*2-1)//(step*2)
 bits=((1<<(step*2*n))-1)//((1<<step)+1)
 return ((bits<<step)>>1)&mask
def log(action,**kw):print(action,kw)
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(p):return str(kickmix.Circuit.from_file(str(p))).splitlines()
def replay(raw=0,end=None,xx=None,lines=None):
 if xx is None:q=[plane(i)for i in range(22)]+[0]*14; M=mask
 else:q=[sum(((int(x)>>i)&1)<<j for j,x in enumerate(xx))for i in range(22)]+[0]*14;M=(1<<len(xx))-1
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

cfile=sys.argv[1];d=[""]+read(cfile)
assert sha(cfile)=="f645cb0c6e62aa292a882d8f3cb516e2b0807096f705940e324e795c88835000"
I=[0,1,2,4,6,10,12,16,21,22,26];L=[22,2,6,26,16];M=(1<<N)-1
K=sum(1<<I.index(i)for i in L)
P=[];pc=[];seen=[]
for j,o,b,f,q,t in replay(0,end=41183,lines=d):
 if j==39607:X=[M]+q[:];E=[q[i]for i in I]
 if j==39610:
  assert d[j]=='CCX q23 q5 q14'and q[14]==0
  A=q[23];D=[A&e for e in E];ell=expr(K,E);delta=A&ell
  assert A==sum(((1<<(min(4**(k+1),N+1)-4**k))-1)<<(4**k-1)for k in range(11)if 414>>k&1)
 if 39610<=j<41182 and o=='CCX' and f:
  P.append(q[b[0]]&q[b[1]]);pc.append(j)
 if j==39698:assert d[j]=='CCX q13 q22 q15' and ell==q[22]
 if j==41182:Y=q[:]
assert len(P)==17
log("setup",sites=pc,ells=K,delta_n=delta.bit_count(),first=(delta&-delta).bit_length(),new_at_39675=[18,35],inputs=N)
def dim(a):return len(rankker(a)[0])
H,Z=rankker(X+P+D)
D01=[v>>(len(X)+len(P))for v in Z if v>>(len(X)+len(P))]
R=rankker(X+P)[0]
ans=solve(R,delta)
log("repaid",base=dim(X),total=len(R),base_j=dim(X+Y),merge=len(H),ell_kernel=D01,original=ans,return_products=[pc[z]for z in loc(ans>>len(X))]if ans is not None else [])
def witness(H,c):
 # exact ordinal of first input at which linear equations become inconsistent, using direct GF2 rows of pivot basis
 l=1;r=N
 while l<r:
  m=(l+r)>>1;w=(1<<m)-1
  if solve(rankker([a&w for a in H])[0],c&w)!=None:l=m+1
  else:r=m
 return l
if ans is None:log("first_obstruction",prefix=witness(X+P,delta))
# compare required outputs to allowed selectors and all chosen products, possibly omitting another already-paid product.
# project the all-11 family to quotient using coefficients in X+P+D.
V=[solve(H,w)for w in X+P+D+Y]
assert all(v!=None for v in V)
Xc=V[:len(X)];Pc=V[len(X):len(X)+len(P)];Dc=V[len(X)+len(P):-len(Y)];Yc=V[-len(Y):]
sols=[];offers=[]
for j in range(1,len(P)):
 T=Xc+[v for n,v in enumerate(Pc) if n not in (0,j)]
 A0=rankker(T)[0]
 B=rankker(T+Yc)[0]
 if len(B)-len(A0)>1:continue
 fit=[z for z in range(1,2048) if len(B)==len(A0) or (solve(B,Pc[0]^expr(z,Dc)) is not None and solve(A0,Pc[0]^expr(z,Dc))is None)]
 if fit:
  sols.append([pc[j],len(fit),fit[:4],K in fit])
  if K in fit:offers.append(pc[j])
log("end",omission=sols,omit_primary=offers,parent_unchanged=True)
```

|ID|測定用Python SHA-256|壁秒/親CPU秒|
|---|---|---:|
|227|336037d98b42b261a6773dce64b90d44849102c36ce2d15b493453787a5de6d1|910.793/910.195|
|229|707acbb01dddc01545573ee1341db1dcc0a71d4302a7cd39c222d1fb15076187|851.081/850.409|
|231|6f0b673ce441bd241534668a9a684ed979a678cfa6c64f90598cbf5923af8a60|2.872/2.438|
|232|1f2d9120016396fda427c69aee8f869a05e63be03ee3380bd882ac59cf473dc2|29.672/16.242|
|233|f60cdbc85f1ffb86b06ff65c836a6788d2582de8af5b33667c67ab5f6c436469|0.640/0.636|

D231の子C++（GCC 14.2・C++17、-O3）SHA-256 `b33ba11a9ca3cea929796bb57b0ea3f6a59931e9ba595ccff434ed474f907330`、子CPU0.429秒。D229は保存失敗前の計測値。小切断の通過率と全体速度を混同しない。
