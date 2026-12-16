# D105–107　積の書込み先と消去位置を変えたときの、2積の符号補正判定

基準は [D19i](./2026-12-16-bd33a6d3-d16-d19-official-both-salts-ja.md) SHA-256 `bd33a6d3e79f34871095017bd8af452a60fbd4ed3ed39869e708a8c3fa7ca5bb`、36Q・一般角33・実行期待1,391.9375 paid／58,654.018456。小幅でもpaidと費用が共に下がれば採用対象。以下いずれも不採用。全体差0。新KMB・公式再検査・提出はない。KMXは宣言込み1始まり、+はXOR。

## 既出との差と使用条件

[前回D103–104](https://github.com/corcondor/gvqcc/commit/55d15db786af8cd1b57712d54b8b69265272785d) の q25 を現在の位相基底で直すだけでなく、q23 を次段の座標へ置き換えた後、早く消す積とその代わりに残す積を変えた。[OpenAI ATG §17.2, Fig.5, (17.5)–(17.6)](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L6123-L6145) で制御の役割を最後に必要な場所で終わらせる配置と、[アーベル符号の切断](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L6805-L6837) を着想にした。幾何価格と paid の換算はしない。[Khattarほか §II.1 (1)](https://arxiv.org/html/2610.23832v2) の測定結果ごとの符号が清算対象。以下では raw b1985=1, 他0という**必要な1履歴**を取り、3,133,452入力で記録した。落ちた式はこの1履歴でも許容外。正例がこの履歴で合っただけでは採用しない。

## D105 未来値を先に作れるか

q[i]@L は命令Lの直前。Yは定数1と L33319 の q[5,6,10,11,12,20,26,33,35]。この9bitを下位から詰めると全512値。下記の低位関数は全入力で同じ9bitなら同じ値と確認。A=q15@33698, B=q25@33741, I=q7@33698, J=q8@33698, H'=q14@33698, K=q23@33741, R=q9@33915。L33657 CX q25 q23 の結果を早く持たせたい。右辺の q はL33319で読める。

    I=(q5+q12)(q10+q33)+q5+q10+q33
    K=q23+q25+I+q12+q20+q26+q35+q33+1
    d=I+q6+q33+q12+q20+q26
    H'=q26+d(K+q26)

全3,133,452で3式とも差0。q7,q30はゼロ。d=1は1,566,678入力。ところがL33583の実生存線に定数を含む階数は37。q23とq25の保持を外してもI,K,H'を加えると38、Jも加えると39。36線ではこのまま同時保持できない。

L33283で X=(1,q5,q6,q10,q11,q12,q20,q26,q33,q35,q8,q9,q24,q25,F=q31+q16)、W=Xに I,J,H'+A,R を追加。評価階数15→19。Aを入れると20。全体で A,H',K はいずれもXに対し最小次数3。d の両断面各256語でいずれも2次以下、d=0側のH'は線形。量子条件dは古典分岐ではない。XからA,I,J,H',Rを6積で全て出す固定XOR–ANDモデルなら、出力に必要な独立5方向以外に中間方向は高々1つ。Wを先に全て与えても、最初にWの外へ出る積はAを法Wでそのまま作れない（AはWでも最小3次）。よって任意の余分な1積 xy と次の1積でAを作る必要がある。両制御にxyが入る積も u v=u(u+v+1) で片側のみにできるから A=d'(xy+z)+e（x,y,z,e,d'∈span W）が必要。

(1+d')A∈Q₂(W) から得る非零核の次元2。d'=0側でAがアフィンになるd'マスクは 8720,36092 の2本。各d'=1側で A=xy+c に必要な xA,yA∈Q₂ の核次元は16。全非零 x を列挙し y,c を線形求解して両方0解。固定した全出力6積は無理でも、別出力や測定を使うアルゴリズム全般の下界ではない。

## D106f　Rを書かず、先に次のキャリーCを残す

L33749 CCX q25 q15 q9 を L34237 側で生成するなら、b1985=1でも後段をR不在にできる。B補正に元の残り L33767 CCX q25 q15 q24 と L33801 CCZ q25 q15 q24 の2 paid以内で済めば、L34096 の期待0.25分を除く余地。代替C=q30@33938。U=(Y,I,J,H'+A+F)。補正の入力は U,H',K および C（比較用に無し、旧Rも）。

B=(ab+d)(uv+e)+Q₂ の緩和形を判定。ここで各文字は入力の任意アフィン式、Q₂は同時点の2次以下。後段の別時点に現れる非線形値は含まない。q11軸をx、残りをVとすると、xを反転しても他の列は変わらない。D=ΔₓB, T=B|x=0 とすれば B=T+xD。D∉Q₂(V)である。

* 片方の積だけxを読むなら D=p(uv+e)+f。まず(1+p)D∈Q₂から候補pを絞る。各uで D∈span(V,pV,puV) を判定。C有無とも4通りのpから0解。
* 両積がxを読むなら P=(x+a)p+d, Q=(x+a+t+1)q+e とする。同じ積内のxは上と同じ正規化。必要条件は **D=pqt+qd+pe+f、T=dqt+aD+Q₂**。定数込みのp,qは定数分をd,e,f等へ移せる。例 p→p+1 のとき d→d+t, f→f+e。Tの差は q t² としてQ₂に入る。p=qまたは定数ならDが2次以下で不可。

下記は512点の評価列をビット整数にした再現用の判定部。XOR=^、積=&。失敗2行は微分式の段階で閉じる。正例は最初の成功時点で打切り、二式を同時に直接照合した。

```python
from itertools import combinations
def basis(v):
    b={}
    for a in v:
        while a:
            i=a.bit_length()
            if i not in b: b[i]=a; break
            a^=b[i]
    def has(a):
        while a and a.bit_length() in b: a^=b[a.bit_length()]
        return not a
    return has
def pairs(V,D,T):
    Q2=[a&b for a in V for b in V]
    Q3=basis([a&b for a in Q2 for b in V])
    masks=[0]
    for b in V[1:]: masks += [a^b for a in masks]
    ok=[]
    for p in masks[1:]:
        if not Q3(p&D): continue
        H=Q2+[p&a for a in Q2]
        if basis(H)(D) and basis(H+[D&a for a in V])(T): ok.append(p)
    for i,p in enumerate(ok):
        h=basis(Q2+[p&a for a in Q2])
        for q in ok[i+1:]:
            if not h(q&D): continue
            if basis(V+[u&v for u in (p,q,p&q) for v in V])(D):
                yield p,q
```

|V側の追加|pD∈Q₃の非零方向|D,Tの必要条件後|qDの必要条件後の検査ペア|D式成立|
|---|---:|---:|---:|---:|
|C|8191|881|130945|0|
|なし|2047|569|123313|0|
|R（正例、打切）|4095|2279|656135まで|1|

旧RではV=(U,H',K,R)からq11だけ外し、各列のマスクを下位からとる。p,q,t,d,e,a=3514,29802,596,8771,21216,7619で、B+PQ∈Q₂(V,x)を直接確認。この較正が落ちた初版（係数ゼロを空ピボットと誤認）は破棄した。上の値は修正版のみ。

## D107　逆にBを先に消してEを残す

Bの代わりにE=q8@33511を保持。Aを U,H',K,C,E で上と同じ2積にする必要条件を試した。9bitの一斉反転に対し各入力は不変か補数、Aは補数なので、補数になる列にq5を加え q5=0 側を残す。ℓ=q10+q33 の両断面を固定し、u=q11+q5 を微分軸にすると E の反転差はℓ。正規化後の E に uℓ を足す操作は各断面で線形。

|ℓ|元の入力数|定数込V階数|p方向→D,T後|検査ペア→D式成立|
|---|---:|---:|---:|---:|
|0|1,567,005|12|2047→569|104540→0|
|1|1,566,447|12|2047→488|2815まで→2（持上げ1件で打切）|

片側の積だけがuを読む場合もℓ=0で8方向から0解。ℓ=1だけ成立しても量子制御では使えない。したがって両配置ともこのモデルで棄却。別のサフィックス、別時刻での符号合成までは否定しない。次に別区間の7本の測定を、残る関数空間と未清算符号の組として解く。

## 再開

乱数なし。Python 3.12.16, NumPy 2.3.5, KickMix 1.0.0, GCC14。既存私有環境の基準親に対し、次を各1回。原票自体・私有KMBは非公開。

```sh
g++ -std=c++17 -O3 -march=native d106f.cpp -o d106f
export PYTHONPATH=vendor OPENBLAS_NUM_THREADS=1
for i in 105 106f 107; do nice -n 17 python -Bu strict_d${i}.py; done
```

d106f.cpp SHA-256: 9eab3a35e83a660cb1bca763b0434bdefdd7357572d724f419ff37316fe56dcc

|版/PID|コードSHA-256|原票SHA-256|wall/親CPU秒|
|---|---|---|---|
|105/6|f79086828719a1e6804f5bb8803eb999c52d34c3033fe165197f9148b3cbc088|3c3460ce7c5adb179eabe035acf913fa218f1d2fc60b1065b1a73ae2c3d2aab0|5.072/5.071|
|106f/10|938d68f277b11a1c83f96a9cebba7478bfa8df4cea9d61895d61e89b496305f2|d2af284f7727534b8893d6b2c3f7074ef96cf1f84663a7b89bc4f7f29ee99005|9.945/4.966（子CPU別計4.978）|
|107/6|5a33213b3f15d589858ef2cc7c80bb1ade206e6511ad54abebf1319d1e90a1cc|e7fb2dc9666841d8f8881651b73606177972709107174f021a973f2f8fb1416f|1.772/1.378（子CPU別計0.387）|