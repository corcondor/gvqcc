# D117–119r　b1354 の5積を4積にする際、別の3線へ負担を移せるか

対象 [D19i](./2026-12-16-bd33a6d3-d16-d19-official-both-salts-ja.md) SHA-256 `bd33a6d3e79f34871095017bd8af452a60fbd4ed3ed39869e708a8c3fa7ca5bb`、36Q、一般角33、6T、実行期待1,391.9375 paid、費用58,654.018456。Lは宣言込みKMXの1始まり。**採用なし、純減0。今回の条件で新規の全回路KMB、追加公式検証、提出はしていない。** 式の+はXOR。

## 固定点と変更点

[D41](https://github.com/corcondor/gvqcc/commit/3aa288390683770186bdc11cd03220d68824adf2) では h のみの変更、[D36](https://github.com/corcondor/gvqcc/commit/ee191cff3613851c01f6feca8f25de9db9cad838) は既存関数を基底にした消去、[D113–116](https://github.com/corcondor/gvqcc/commit/990eb987c1cc288eab5fa92f1921226f412cc9f6) は旧q9の後段払戻し。ここでは旧q9を運ばず、**pとhを同時に変え、pの役割を別の積の和・前段の積を使った積でも持てる**ようにした。入口のJ、最終の制御積C、後述の符号モデルは固定。

[ATG §17.2 Fig.5](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L6123-L6145)の配置変更から、符号を戻す位置で不要となる方向を運び続けないことを試す。幾何価格をpaid換算しない。計算上は[Khattarほか §II.1 (1)](https://arxiv.org/html/2610.23832v2)の測定結果に応じた補正、[Soeken §II (4)](https://arxiv.org/pdf/2005.01778)のXOR・AND表現、[Alhodali–Morse §6.1 補題12](https://arxiv.org/html/2611.15992v1)の積の正規化を参照。以下の到達集合と双対証人は実データから求めたもの。

L23922直前、B=(a,b,c,e,r,s,t,v,x,y,w)=(q1,q18,q21,q27,q16,q34,q35,q26,q12,q8,q20)。J=B と q14=k=(y+t)(t+w)。L23862のkは後でL24080にも使うので既存値とし、利得に入れない。b1354だけ1とした実履歴で全3,133,452入力を実命令から抽出しBの異なる1,554語を使う。もう一方の対応位置は370行前で[D41の比較](https://github.com/corcondor/gvqcc/commit/3aa288390683770186bdc11cd03220d68824adf2)ではBが同じ。履歴を固定した棄却であり全履歴合格の主張ではない。

```text
L23914  q23 z=1+s+t+r+(v+r)(r+k+w)  （周辺XORを含む）
L23922  q7 p=ab
L23932  q9 n=(r+x)(k+a+s+t)
L23941  q15 g=(a+t+v)(r+y+n)
L23951  q30 h=(z+p+r+s)(t+r+s+g)
L23957  HMR q15 b1356
L23973  q15 D=(b+c)(a+b+e)
L23985  q7 p+u、u=R(a+b+R+h)、R=r+s
L23995  CCZ q15 q1 q7、U=a+b+s
L24013  HMR q7 b1381
L24026  HMR q30 b1382
L24043  CCZ q23 q1 q8
```

全体の必要符号 Φ=1+a+b+pe+D(a+p)+DU(p+U+R)+C(a+b+R+h)、C=DUR。C=1は95語、h=1はその中の23語。残るEは1,459語。Cは**量子値であり古典分岐ではない**。現行のb1354発火時は7 CCX+1 CCZ+追加1/2 CCZ。5積z,p,n,g,hを4積にできれば、他の精算が増えない場合だけ発火時1、両側を合計した全体で0.5 paid、費用18の余地。以下はいずれも必要条件で棄却した。

## D117 と D118　先に外側で絞る

QjはJ上の次数j以下の単項式の評価列の張る空間、添字に集合をつければ制限。まずE上でQ2(J,D)+DU Q1(J)+P span(1,J,D,DU)にΦが入ることを要求。PはJの任意の2線形式の積。アフィン項の差は他の項に吸収し、マスク 0<i<j<(i XOR j) の2,794,155平面。D117は商空間を乱数seed117の64bit線形写像で一次選別する。この像に解がなければ元にもなく、解があっても必ず元で再判定。16平面だけがE上を通過（全て先頭の4軸だけ）。残る3積ではC上の新hはJ,Pで次数4以下。外側の全解での自由度を入れても16→0。親のP=pはC上の候補階数94、Φで95。

D118はPを任意の66次元二次係数として緩和。Pに掛かる非零の係数32,767通りのうち、Eを通れる26通り（核の次元7が24、24が2）、C上でQ4+P Q3を解ごとに合併して線形緩和しても0。任意の二次式そのものを無償と主張するものではない。

## D118s　独立な2積の和を使う場合

外側をさらに Φ∈Q4+DU M へ緩和。Mは先頭2積の非零な線形結合、各積はJから直接作る。Q4(E)の階数623。写像 M↦[DU M] mod Q4(E) は非対角66列の階数25、核41。右辺は非零で、特解はp。CではQ4(C)の階数90、pと核41個全てにQ3を掛け加えても94、Φを加えると95。

より局所的な反例は **C=1、r=1、y+t=1** の32語。b=1+a,c=a,e=s=0,t=1+y,k=t+w,p=0。独立な(a,v,x,y,w)が全32状態に到達し、

```text
Φ = a + vy + vy(1+a)(1+x)w
```

となる。1が15個でXORが1。Eを満たすMは全てこの32語でアフィン（定数込み階数6）。2積を作っても有効な二次方向はたかだか1つ。残る2積を使ったhはこの5変数で高々4次であり、XORが0になるので矛盾。物理入力Xの例をBの昇順に一つずつ：

```text
1354 1830 341 461 338 457 1363 1842
1346 114 334 1809 1345 1821 1334 113
339 1833 1367 462 1355 458 1366 1846
337 1826 1338 453 1347 1825 1337 1810
```

## D119r　2積目が1積目を読める場合

先頭をP（任意の二次式まで緩和）、次をN(P+m)とする。N,mはJの線形形式。Pが両入力に出ても P²=P を使い、1積目の足し戻しでこの形にできる。E上で許す符号を以下まで拡張する。

```text
Q4 + D(β+αU)NP + DU(ηP + αNm)
```

例えばPと次積の積は PN(1+m) でQ4に入る。α=0,β=1はNにηUを吸収しD型。α=1は(β,η)=(0,0),(0,1),(1,0),(1,1)をDU,DUP,DS,DSPと記す。残るα=β=0はD118sでPがアフィンにされるかEで矛盾。Nの定数はηとQ4へ、mの定数はQ4へ。従って各型4,095通り、各NでPの66係数と必要時のみmの12係数を線形に解く。下記が再生の核心（各列は到達語をbitset化、括弧内は商空間の剰余）。

```python
for N in nonzero_linear_forms(J):
    A = [rem_E(D & (beta ^ (alpha & U)) & N & f ^ eta & D & U & f)
         for f in pairs(J)]
    if alpha:
        A += [rem_E(D & U & N & x) for x in J]
    s, K = solve_with_kernel(A, rem_E(Phi))
    if s is None:
        continue
    # s,Kを先頭66成分で二次式に戻し、32語に制限
    if not any(rem_flat_Q2(N & quadratic(v)) for v in [s]+K):
        continue
```

ここでalpha,beta,etaは0または全bit 1、rem_EはE上のQ4商。NPが32点上で二次以下なら次積も二次以下、Pと次積の積も三次以下。2積残りで作れる三次以下の式（Jと先頭2積を変数とする）を展開しても4次以下。よってNPの三次成分が必要である。

|型|E上に解|32点でPに二次成分を持てる|同じ解空間でNPに三次成分を持てる|
|---|---:|---:|---:|
|D|52|36|0|
|DU|56|40|0|
|DUP|55|40|0|
|DS|52|36|0|
|DSP|51|36|0|

以上は固定したCと上記の外側符号・h生成のモデルに限る。Cの変更、既存の別時刻の値、他の位相経路には及ばない。次は4測定の合成とCの選択を分けて検討する。

## 再生原票

Python 3.12.16、NumPy 2.3.5、KickMix 1.0.0、GCC 14.2。D117親PID10、他PID6。117子はwall 0.599秒、CPU表示は整数化のため不採用、下表117のCPUはPython親のみ。118rはpを加えた階数を90とした誤ったassertで停止し、118sで94を直接測定。119はPの二次まで、119rはNPの三次まで。全て終了、再開時は各スクリプト独立実行。ソースと再生原票は別保管。

```sh
export PYTHONPATH=vendor OPENBLAS_NUM_THREADS=1
g++ -std=c++17 -O3 -march=native d117.cpp -o d117
for i in 117 118 118s 119 119r; do nice -n 17 python -Bu strict_d${i}.py; done
```

|版|Python SHA-256|wall/CPU (秒)|
|---|---|---:|
|117|c18e4fc73cec7d2c3fb642b50e7d8115542d1829a607a99aa900b4903c7672d6|1.315/0.712|
|118|9bce17c93b8a433c66c28e10ae86a2857a147fd8f5ea79d7741da4b349577293|1.641/1.636|
|118s|cca2169b8341dbc937c5492b82b9152bc4a071a4403c3323d4b39bbc1ef6d179|0.579/0.579|
|119|1f4da9c58c56b95593d3e7b43db8d815d98baeff13451bb54b77d1e774b5fd67|1.955/1.951|
|119r|4a50eae4d240143e32b40ddb0b2953888b0195f4075433563f345e6c783d6308|1.830/1.828|

```
be8dbc245bc4c1a80d547ad0b451b7564eb1ad7631bd1df95ba557ccad9e29e8 d117.cpp
be851ce1c73bf18515c10f7a4c2f0665440ae7c025d78db3b913c28270e103c2 strict_d117.jsonl
8d25dff20c780088add813e7cfcf3d6e344e82f5977cf31e2f289a567c6d44df strict_d118.jsonl
55b1f70b8814a85553a72e10b5f19a8e267886e54d664c9cf4565b71a1467624 strict_d118s.jsonl
55f370785f3a693fb7c1a483521959e82d3d64852226ccb887aa876c523cf891 strict_d119.jsonl
717f25acefadb003886ca139ba454aebac8b66d30ba5c808c07f671a2f3477c9 strict_d119r.jsonl
```
