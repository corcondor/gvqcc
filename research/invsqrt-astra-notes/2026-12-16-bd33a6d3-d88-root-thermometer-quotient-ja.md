# D88　平方根2桁をまとめるとき、3つの閾値を物理的に作らない方がよい理由

[D19i](2026-12-16-bd33a6d3-d19-reverse-five-angles-ja.md) SHA-256 `bd33a6d3e79f34871095017bd8af452a60fbd4ed3ed39869e708a8c3fa7ca5bb`。KMX宣言込み1始まり、[1201,1426) の6+7=13 CCXを検討。**同じ入口と出口を守り、三つの閾値をデータとして一度でも生成する方法は、測定・位相補正・幅を無料と仮定しても13積以上**。2桁の二進結果だけを直接作る方法は12積下界で、否定していない。全回路認定36Q、33一般角、期待実行1,391.9375 paid、費用58,654.018456に変更なし。子KMB・公式再実行・提出なし。

## 何を変えたか

[固定D85](https://github.com/corcondor/gvqcc/blob/63adedf7f709fba9b76689c73a88a01e92f6397e/research/invsqrt-astra-notes/2026-12-16-bd33a6d3-d85-four-row-observed-output-ja.md) の上位4行の隠れ積をここでは仮定しない。下の2行で、途中の余りを固定せず、4入力ビットから根の2桁 s を一括比較する。[V55Radix4.lean](https://github.com/corcondor/gvqcc/blob/13cad34b419651cfdba191a726433d5e9b7cd4aa/research/invsqrt36_nonlinear_lending/lean/V55Radix4.lean) の high_pair_affine は上位2ビットが同時に0でない条件で、two_slice_share は積の共用。ここでは s=0 も必要で、乗算のBooth符号化ではなく平方根の三つの閾値である。

[Muñoz-Coreas・Thapliyal、Algorithm 1、7–19行](https://arxiv.org/pdf/1712.08254#page=5) の非復元型では余りの符号で加減を変える。原論文に以下のKMX配線があるわけではない。[Soeken §II (4), §III冒頭](https://arxiv.org/pdf/2005.01778#page=2) のXOR/AND回路と次数下界を出力空間へ適用する。[Arithmetic tensor geometry の無符号切断式](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L6833-L6843) はアーベル符号についてで、今回の非線形集合の幾何価格をpaid換算していない。

## 入口と出口の整数表現

W(i,j,…) は q_i を最下位に並べた非負整数。⊕ はビットXOR。L1201直前に

- r=16+(W(18,15,14,1)⊕3)、U=(W(12,20,8,35,16,34)⊕30)−64 q18、u=W(6,5,10,33)
- R=U+(2r+1)(1−r mod 2)。正規部分では 0≤R≤2r、z=16(r²+R)+u。

s=⌊√z⌋−4r、s=2P+Q。t_j=[16R+u≥8rj+j²] として t₁=P⊕Q⊕PQ、t₂=P、t₃=PQ。R の高側閾値は順に ⌊r/2⌋, r, r+⌈r/2⌉、等号時の u の下限は 1+8(r mod 2),4,9−8(r mod 2)。閾値を保持してから消す場合、P,Q が同時に残れば [HMR符号](https://arxiv.org/html/2610.23832v2) は Z,CZ で直せる。この利点と閾値そのものを作る費用を分離した。

正規部で検算した物理出力：

|直前|根 a|符号付き余り V|
|---|---|---|
|1303|32+(W(34,18,15,14,1)⊕3)| (W(10,33,12,20,8,35,16)⊕62)−128q34 |
|1426|64+(W(16,34,18,15,14,1)⊕3)| (W(6,5,10,33,12,20,8,35)⊕126)−256q16 |

復元余りは V+(2a+1)(1−a mod 2)。K=r+1−(r mod 2)、σ=2(r mod 2)−1 とすれば V₁=4U+⌊u/4⌋−4σK−1、D=2σ+2[V₁≥0]−1、V₂=16U+u−8KD−D²。q9=q30=0 の3,133,437入力で両段の根・復元余り・符号付余りが全て一致した。q9のみ立つ7入力とq30のみ立つ8入力は両段とも全て不一致。x=1で r=24,R=17,u=4、単純式の(根,復元余り)=(97,83)に対し実回路(98,16)。x=2,4,6,7,10,11,13,15はRの範囲も満たさない。記録の degenerate は x−1。例外を古典ガードにすり替えない。

CCX は L1218(31,33→29),1224(18,12→25),1233(15,20→23),1243(14,8→27),1251(1,35→21),1257(16,21→24)、続いて L1322(31,5→29),1331(34,10→25),1339(18,33→23),1348(15,12→27),1360(14,20→21),1369(1,8→24),1374(35,24→7)。L1217に q30→q33、L1223に q9→q12 などの制御補正が入る。HMRはL1265,1269,1274,1279,1284,1289 と L1382,1386,1391,1396,1401,1406,1411 で b1644…1656。L10596 `CZ q15 q0 if b1644` をはじめ出口後にも103個のCZがこの履歴を使う。L1426 `CX q16 q31` 以降で余りも次段に入る。2段間の余りを外せてもこれらは無視できない。

## 正規部だけによる13積の下限

合法 x=64i, 4096≤i<16384 に限ると z=i、(r,R) の768通り×uの16通りの直積。入口の全36線と定数の階数は15で、1、r下位4ビット、U下位6ビット、uの4ビットだけで張れる。L1201までを全域ビット列係数の形式演算でも確認し、全データ線でHMRビット依存項が0。窓内の履歴依存はCZのみ。従って許可されたXOR/AND算術で同じ3閾値を実際に作る各固定履歴に次が成り立つ。

入口の(d−1)次以下の評価空間を V、出口データの張る空間を Y とする。h=dim(V+Y)−dim V。第(d−2)積までは V に属し、その後に作る各積が商の次元を高々1つ増やす。h>0なら積数≥d−2+h。t₃ を途中で作るときだけ Y に PQ も入れる（同時保持は不要）。

|d|2|3|4|5|6|7|8|9|10|11|12|13|
|---|---|---|---|---|---|---|---|---|---|---|---|---|
|h 出口のみ|8|7|6|6|6|6|5|5|4|3|2|1|
|h 出口とt₃|9|8|7|7|7|7|6|6|5|4|3|1|

d=9なら後者は7+6=13。単なる最大次数13の下界12に比べて1積強い。ハードウェア上でt₃を作らず測定の符号にPQが現れるだけの案や、入口・次段も一緒に変える案にはこの13を適用しない。

## 復試

次は標準Pythonのみの独立版。uについてメビウス変換し、uの次数jの係数ごとに(r,U)の d−1−j 次以下の評価空間を除く。全16成分を縦結合してから階数を取る。出力は上表と一致。

```python
from itertools import combinations
from functools import reduce
from operator import and_
def red(x,T):
    z=0
    while x:
        j=x.bit_length()
        if j in T:x^=T[j]
        else:z^=1<<(j-1);x^=1<<(j-1)
    return z
def basis(A):
    T={}
    for v in A:
        a=red(v,T)
        if a:T[a.bit_length()]=a
    return T
X=[(r,R)for r in range(16,32)for R in range(2*r+1)]
B=[r%16 + 16*((R-(2*r+1)*(1-r%2))%64)for r,R in X]
bp=[sum(((v>>i)&1)<<j for j,v in enumerate(B))for i in range(10)]
Mk=(1<<768)-1
T=[{}]+[basis(reduce(and_,p,Mk) for k in range(d+1)
              for p in combinations(bp,k))for d in range(11)]
O=[[0]*16 for _ in range(11)]
for i,(r,R) in enumerate(X):
    for u in range(16):
        n=16*R+u
        s=sum(n>=8*r*z+z*z for z in (1,2,3))
        W=(n-8*r*s-s*s-(8*r+2*s+1)*(1-s%2))%256
        t=W+256*s+1024*(s==3)
        for k in range(11): O[k][u]|=((t>>k)&1)<<i
for p in O:
    for h in (1,2,4,8):
        for u in range(16):
            if u&h:p[u]^=p[u^h]
for d in range(2,14):
    Y=[sum(red(p[i],T[max(0,min(11,d-i.bit_count()))])<<(768*i)
           for i in range(16))for p in O]
    print(d,len(basis(Y[:-1])),len(basis(Y)))
```

実回路版は Linux / Python 3.12.16 / NumPy 2.3.5 / KickMix 1.0.0、乱数なし。私有親KMBを照合し `PYTHONPATH=vendor OPENBLAS_NUM_THREADS=1 nice -n 17 python -Bu strict_d88.py`。PID6、wall/CPU 0.744/0.740 秒、終了。再開も同じコマンド。追加の形式確認は formal581.replace に初期22入力線・残り零、古典ビット零としたL1…1200を渡し、出力36辞書でキー0以外の有無を検査した。私有KMBと生ログは非掲載。

- strict_d88.py SHA-256 `117f2b4a1c2b2976e2d5ed7f2ba47f58eb8140927846c20f30a7f947a969888f`
- strict_common.py `cdf7bdace05202d2bc441f74927d81c6df7ad2763c54e608662dba08d77760ea`
- formal581.py `95916f1b51ed8792c8d8e9ddab71b54f0065841ba278c1aeaeca7461c3eb83aa`
- 実回路検証原票 `a4bb7508490ee2b1be89920dfdc3541aa77a0426c56861d719a32467c61a0493`

別途、D87の長期借用に伴う返却費を測る。ここで閉じた3閾値生成には条件を変えず戻らない。
