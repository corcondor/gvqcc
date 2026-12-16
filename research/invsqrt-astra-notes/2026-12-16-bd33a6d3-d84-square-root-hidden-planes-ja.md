# D84　平方根の先頭3行：9積を8積に置き換えられない理由

**対象は逆平方根36Q内の整数平方根先頭部、入口と全データ出口を固定したXOR＋積モデル。** 第1〜2行は5積、第1〜3行は9積が必要。幅無制限、任意アフィン変換可、位相補正をすべて免除しても同じ。全8行の最小値、途中を見ずに別の出口を選ぶ方式、他の量子回路モデルの下界ではない。親D19iの実行期待1,391.9375 paid・58,654.018456、36Q・33一般角は不変。子なし、公式再検証や提出なし。

## 境界を固定する理由と限界

[D75 §1](https://github.com/corcondor/gvqcc/blob/a67e4009dcaa2c47816a256cc3a4a98b2124823a/research/invsqrt-astra-notes/2026-12-16-bd33a6d3-d75-predecessor-borrow-ja.md) で旧親の44積と現親の対応を確認したが、CX再配線のためテスト上の制御関数一致は0/44。旧SATの時間を延ばすのではなく、D19i SHA-256 `bd33a6d3e79f34871095017bd8af452a60fbd4ed3ed39869e708a8c3fa7ca5bb` から未知の積を2つ許した全体の生成空間を逆算した。宣言込みKMX 1始まり、右端を含まない。

- [Soeken §II 式(4)](https://arxiv.org/pdf/2005.01778#page=2) に合わせ、既知関数の任意XOR同士の積を1手とする。定数も許す。CSWAP(a,b)も1積 c(a⊕b) を両方にXORすればよい。
- [Khattarほか §II.1 式(1)](https://arxiv.org/html/2610.23832v2) のHMRは測定履歴固定時にデータ線を0にし、符号を残す。下界用には符号と作業線返却の追加コストを無視。データの同値を全入力・全履歴で課すなら、固定履歴×合法入力部分集合でも必要。測定で入力値を取り出して無料分岐する設定には適用しない。
- [Alhodali・Morse §2 Lemma 5](https://arxiv.org/html/2611.15992v1) の「積の因子を支持空間に制限する」に着想。ここは到達関係のある192点であり自由変数の外積分解そのものではない。以下では積を掛けた後の剰余が0かを利用して因子を拘束した。[Arithmetic tensor geometry 原稿の eq:unsigned-cut-rank](https://raw.githubusercontent.com/openai/math/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex) は加法部分群上の符号なし切断を扱う。192点はそうでないので、この補題や幾何価格をpaidに換算しない。

行境界 L956,989,1048,1129,1218,1322,1445,1581,1704 で累積CCXは 0,2,5,9,14,20,27,35,44。先頭3行の実命令は順に、左2線の積を末尾へXOR。

|行|CCX PC: 制御→対象|HMR PC、古典ビット（直後のCZで対応）|
|---|---|---|
|1|956:15,18→31 / 960:14,31→29|969,972: b1630–31|
|2|989:31,34→29 / 995:1,18→25 / 1001:15,25→23|1010,1014,1019: b1632–34|
|3|1048:31,35→29 / 1058:14,16→25 / 1067:1,34→23 / 1076:18,23→27|1086,1090,1095,1100: b1635–38|

## 反証用の合法入力

k行には n=2k+2、入力 x=i·2^(20−n)、2^(n−2)≤i<2^n を使用。乱数なし。3行はi=64,…,255。各関数をこの順の192ビットにする。BはL956直前の36線と1の張る空間。基底は1,q1,q8,q14,q15,q16,q18,q34,q35で次元9。L1129直前の36線を添えた空間Vで、Bを除く基底Yは出口q1,q8,q14,q16,q18,q34の6本（以下この順でLSBから係数）。R_d(X)はXの高々d個の積で張る空間。

まず X=B から X←V∩R₂(X) を反復。使える積を余分に認める緩和である。2行は48入力で出口の独立な新方向4に対し2方向で停止。4積なら全てV内でなければならず矛盾。親は5。

3行では X=C=B+⟨Y[10],Y[39]⟩ で停止（角括弧は係数マスク）。残りはg=q1、Z=(q8,q14,q18)。R₂,R₃,R₄(C)の次元は47,109,164。⟨g,Z⟩との交わりは順に0,⟨g⟩,⟨g⟩。

## 2隠れ積の分類

8積以下と仮定する。全中間関数の張る空間WはVを含み、次元は9+8以下。Cを最初から与えて従属な積を省けば新たな積は6手以下。k手で作れる関数はR_(k+1)(C)に入る。実際、最後の積から逆向きに式を代入するとブール関係 t²=t により1手につき各単項式の次数上昇は高々1。

従って先頭3手ではZの非零結合はまだ得られず、最後3手で3方向全部が要る。先頭3手の張る空間はCにgと**隠れ積2つ**を加えたもの。1手目はp、A=C+⟨p⟩、H=A+⟨g⟩と書く。最初の高次出力を F∈⟨Z⟩∖{0} とする。

1. g∈R₂(A)ならgを先に許す。もう1つの隠れ積hはHの2元の積と見なせる。gが実際には3手目であっても安全な緩和。
2. g∉R₂(A)なら2手目はh=uv（u,v∈A）。3手目の1積の両因子がhを含む場合もh²=hなので、アフィン分を移項して g=(h+a)b+c, a,b,c∈A と書ける。このとき hg=(1+a)g+c(1+a+h)。4手目の必要条件 F∈R₂(H+⟨h⟩) から、F∈R₃(A)+gA、すなわち **F∈R₃(C)+gC+p(R₂(C)+⟨g⟩)**。右辺でR₄(C)の外に出られるのはpgのみ。F≡pg mod R₄(C)となり、Fが一意に決まる。

第1積は定数と基底変換を除きC/⟨1⟩の2平面 i<j<i XOR j で足りる。同じ剰余ならAは同じ。174,251平面→非零160,778剰余。第1の場合19、第2の場合は粗いpg条件で5,808→太字の条件で1,368。

各Fに対し N(F,H)={ℓ∈H: ℓF∈R₃(H)} を取る。F∈R₂(H)+hHなら h=uv の両因子はN内（u·uv=uv）。第2の場合はさらにN(g,A)内でなければならない。gがR₂(A)に入らないので、この空間には定数を除いてu,v,bの少なくとも3独立方向が必要。これで残した2平面を実際に剰余検査した。
- 第2の場合 2,760平面→232。第1の場合 44,737平面→5,011→同じpでの重複を除き4,777。
- 5,009件をW/Vの非零3剰余 {p,h,p⊕h} で統合して**4,777空間**。W∩R₄(C)=H+⟨h⟩なので統合後も先頭3手の到達空間は不変。

## 最後の棄却と独立再生

D84dでは各Wの中でBから1積ずつ生成。現在のXに対し候補 y∈W∩R₂(X) の因子は ℓy∈R₂(X) を満たす。因子一つを列挙しもう一つを消去法で決定。実際に生成できた値はXへ加えてよい（使える関数が増えるだけで、常にW内）。親の9積空間は9手で再生、4,777空間は全て5手で停止。

D84eでは X=H+⟨h⟩ を最初から与え、R₂(X)内の最初の高次方向がq14だけと全件確認。y=q14が1積+Xで作れる必要十分条件は**ある非定数ℓ∈Xについてℓ=0と1の両側でyがそれぞれXの元と一致**すること。逆向きは y=L₀⊕ℓ(L₀⊕L₁)。必要な法線 ℓy∈R₂(X) の一次空間次元（定数を除く）は5が4,768件、6が9件。延べ148,375方向で両側通過0。先頭例はC（定数を除く）の係数16と64の積p、H（定数を含む）の26と64の積h。法線マスク4（Xから定数を除く）でℓ=1側の階数12→13。

### 監査用の独立な最小再生器

次のPythonは実際の192点の縮約式だけを使いD84b–eの否定を再生する。Bは入力iの8ビットと定数の係数、TはBへ9積を追加した基底。KMB配線そのものや原票は含めない。Python 3.12、標準ライブラリのみ、`python -B d84f.py`（assertを無効にしない）。標準出力は `160778 1387` と `4777 148375`。検証時SHA-256 `9ac3fab2d8646d3f618aa34d4c67745e642b82f6b1243f475ff736f936123c90`。

```python
from itertools import combinations
from functools import reduce
from operator import xor,and_
def lin(i,V):
    return reduce(xor,(x for j,x in enumerate(V) if i>>j&1),0)
def red(v,R):
    for j in R:
        if v>>j&1: v^=R[j]
    return v
def piv(V):
    R={}
    for x in V:
        while x:
            j=x.bit_length()-1
            if j not in R:
                R[j]=x;break
            x^=R[j]
    return {j:R[j] for j in sorted(R,reverse=True)}
def ker(V):
    R={};out=[]
    for i,x in enumerate(V):
        b=1<<i
        while x:
            j=x.bit_length()
            if j not in R:
                R[j]=(x,b);break
            y,c=R[j];x^=y;b^=c
        if not x:out.append(b)
    return out
def R(X,k):
    return piv(reduce(and_,v,M)for i in range(k+1)
               for v in combinations(X[1:],i))
def care(R,y,V):
    d=red(y,R)
    if not d:return True
    return not red(d,piv(red(v,R)for v in V))
def normal(R,y,X):
    return [lin(k,X)for k in ker([red(y&x,R)for x in X])]
def span(X):
    V=[0]
    for x in X:V+=[v^x for v in V]
    return V
def planes(X):
    V=span(X)
    for j in range(1,len(V)):
        for i in range(1,j):
            if i^j>j: yield V[i]&V[j]
M=2**192-1
X=[M]+[sum((j>>i&1)<<(j-64)for j in range(64,256))for i in range(8)]
B=[lin(i,X)for i in (1,384,2,128,65,8,33,16,4)]
T=B[:]
for i,j in [(16,64),(8,512),(33,160),(2080,2144),(1627,7722),
            (5,260),(16388,16421),(64630,49317),(12824,129660)]:
    T.append(lin(i,T)&lin(j,T))
Y=[lin(i,T)for i in (1546,251418,14968,235066,140291,207560)]
C=B+[lin(i,Y)for i in (10,39)]
g=Y[0];Z=[Y[i]for i in (1,2,4)]
V=piv(C+[g]+Z)
P,Q,D,E=[R(C,t)for t in range(1,5)]
assert list(map(len,[P,Q,D,E,V]))==[11,47,109,164,15]
assert [ker([red(x,r)for x in [g]+Z])for r in (Q,D,E)]==[[],[1],[1]]
F5={red(f,E):f for f in span(Z)[1:]}
J=piv(list(D.values())+[g&u for u in C])
# Tables for the linear maps p -> (uv*p mod J), (u*p mod Q).
def fast(R,X):
    Y=list(Q.values());K=sorted(Q,reverse=True)
    tables=[]
    for i in range(0,len(Y),5):
        L=[[0]*len(X)]
        for y in Y[i:i+5]:
            r=[red(y&u,R)for u in X]
            L+=[[a^b for a,b in zip(v,r)]for v in L]
        tables.append(L)
    def get(p):
        b=0
        for i,k in enumerate(K):
            if p>>k&1:p^=Y[i];b|=1<<i
        assert not p
        return [reduce(xor,v)for v in zip(*(a[b>>(5*j)&31]for j,a in enumerate(tables)))]
    return get
G1=fast(Q,C);G2=fast(J,list(Q.values())+[g])
seen=set();surv=[]
for p in planes(C[1:]):
    r=red(p,P)
    if not r or r in seen:continue
    seen.add(r)
    if not red(red(g,Q),piv(G1(p))):surv.append((p,None));continue
    f=F5.get(red(g&p,E))
    if f and not red(red(f,J),piv(G2(p))):surv.append((p,f))
print(len(seen),len(surv))
W=set();checks=0
for p,f in surv:
    A=C+[p];H=A+[g]
    U=normal(R(A,3),g,A[1:]) if f else H[1:]
    if f and len(U)<3:continue
    T=R(H,3);S=R(H,2);L=R(A,2)
    assert not ker([red(z,S)for z in Z])
    for y in ([f] if f else span(Z)[1:]):
        if red(y,T):continue
        for h in planes(normal(T,y,U)):
            if f and not care(L,g,[h&v for v in A]):continue
            if not care(S,y,[h&v for v in H]):continue
            key=tuple(sorted(red(v,V)for v in (p,h,p^h)))
            assert key[0]
            if key in W:continue
            W.add(key)
            A1=H+[h];T1=R(A1,2)
            assert ker([red(z,T1)for z in Z])==[2]
            for u in span(normal(T1,Z[1],A1[1:]))[1:]:
                checks+=1
                assert any(red(Z[1]&s,piv(v&s for v in A1))for s in (u,M^u))
print(len(W),checks)
```

元の実行はPython 3.12.16 / NumPy 2.3.5 / KickMix 1.0.0、低優先度1コア、各単発PID6。非公開親からは順に `for k in 84r 84b 84c 84d 84e; do PYTHONPATH=vendor nice -n 17 python -Bu strict_d$k.py || break; done`。中断時は直前のJSONのSHAを照合後に当該段から再実行。初版84は計測対象の空欄で例外になったため84rのみに訂正。初期共通ロガーの参照親は旧版、計算は各スクリプト冒頭でD19iのSHAをassertして固定。

|段|ソースSHA-256|wall/CPU秒|
|---|---|---|
|84r|488d2bcb826c0ad7003056ec6c8ea3dd4d1b271671b0770697b657802a0298e0|0.527/0.522|
|84b|ef28d6a66a7111d1a13e2500c25cbac689a625f678c3f7b00cb91f1ab4b588fa|4.927/4.916|
|84c|279faa9a55b084379589e53fc06e05cb4e77232303e2109b3c6d245593ceff50|6.495/6.490|
|84d|fde0a0652e09267cc451268a9586dada0d8f853cb067c61c76678cd8418574d4|5.107/5.088|
|84e|35a671946bf6714249eabdac2c632c7498e7ff8f2e0a7fa7312bbdd7b0a91027|2.466/2.462|

- 84b 剰余通過表 `09555f9ac1a73e2c75a5b09d0963131afea36f6a3efdb88e188c4d632b5a7737`
- 84c 2積の表 `240dc340106481b727ef63783fa159fcf07dd0562d0a6313bdcf79dd8b4658ea`
- 84d 最終空表 `4f53cda18c2baa0c0354bb5f9a3ecbe5ed12ab4d8e11ba873c2f11161202b945`

**次の前提**：L1129直前の36線を全て固定しない。第4行が読む q14、q35とキャリー、L1147およびL1179の補正を含めた観測条件へ広げる。同じ固定出口の8積探索は再走しない。
