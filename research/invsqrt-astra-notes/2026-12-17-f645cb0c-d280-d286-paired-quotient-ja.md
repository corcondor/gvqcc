# D280–286｜逆平方根の4段をつなぐ商の差分と、別々の超平面で動いても1本の回路にならない例

[認定親 D193](https://github.com/corcondor/gvqcc/commit/e1cb722adf64fd12b44690e302e95e7ecd2093d1) `f645cb0c6e62aa292a882d8f3cb516e2b0807096f705940e324e795c88835000`。36Q・期待実行1391.71875 paid・期待費用58646.143456・一般角33。旧提出親とは別。**新しい実KMBと全体純減はなし。** 公式両saltの親原票は再走しない。3,133,452合法入力の生測定ゼロ履歴を固定して、必要条件の破れに使う。この履歴で成立しても他の履歴・符号の同値を証明した意味にならない。

KMX宣言込み1始まり。@ は命令実行直前。+ はXOR、積はAND。

## D280–282｜サフィックスが実際に初めて読む値

- L7651..7660でq24をq5,10,33,12,20,8,26,23,30,9へ書き、L7661..でq7は最初の9本へ入る。したがって次の8積はこの2線からは q7+q24 だけを読む。q9の差は L7728 `CCX q21 q30 q9` の **ターゲット** にしかなく、b340..346を読む最初の7測定へも出ない。q9+q24 はその後の第2方向として要る。q7,24に同じδを入れ、最初の9本に全部差が無いことを、両方の値を捨てられるとは言い換えない。
- L7732..7740で9本にδ、L7742..7752でq9のδが8本に打ち消し合い、q6,30,9,7,24に残る。L7753/4で q6 が q35,q5 へ伝搬。最初の有料積差は L7755 `CCX q35 q5 q21` で δ(1+q35+q5)、直後の q6 注入込みの q21 差は δ(q35+q5)。δ=q14·q15@7651は671,741入力で1、前者335,894入力（最初 x=3）、後者335,847入力（最初 x=35）。ここで返却しない案は不可。この最初の積差は全回路の出力誤りそのものを意味しない。
- L7571 `CCX q21 q9 q7` 直前を A=(q1,14,15,18,34,7,9,30,21,27)、L7583直前を B=同前8本、T=q24@7571+q24@7651+q7@7651 として、前に1積を書き、後の2積にその書込みを制御としては使わない案。実125ラベル。Q₂(V)は定数と一次・二次の評価空間。T は Q₂(A)+Q₂(B)（階数59）に入らず、後段が直列の場合の Q₂(A)+B+w Q₂(B) も、wをB上の非定数アフィン510通りで0件。前段の積を運ぶ別モデルは未否定。
- D281は前段を追加せずL7571自体を置換。q7以外のA上の面と0で43,436通り。δを後段 q1,14,15,18,34,9,30から1積で返せる非線形商は65。δも見える緩和でも残り2積に必要な超平面が無い。
- D282でL7582 HMR q27 b338の外部初読L10038を用い、q27をさらに持ち越す。逆に L7574 HMR q21 b339 は直後のL7575で必要。b338を遅らせた案・2線のXORの案で式の必要条件0。仮にb339を先に使えなくてもよいとしてq21を残した案も3面しかなく、実積の突合で0。符号補正や制御ビットを無料で遡及させていない。

## D283｜4段終端で初めて差を戻す

H=(7276,7376,7467,7571)。各Hで q7 に入れる親の積 p_i を変更し、W=(q1,14,15,18,34,9,30,21,27,23)@H_i の任意のアフィン2形式の積またはゼロを p'_i とする。差分 d_i=p_i+p'_i が毎回0とはしない。各段の後の q24 データは同じとする。従って後段のW変動はなく、全4段最後にだけ Σd_i が全時刻のWと定数の一次空間に入ればよいという緩和。

398ラベル、各段のアフィン次元10,11,11,11、和22、全二次を加えて131。ある d_i が他の3段の二次空間の和にも入らなければ落とす。43,436、174,252×3通りがそれぞれ512,32,8,1（異なる剰余496,32,8,1）へ。前後2段ずつのXORを衝突させると全体で2組。自明解と既出の中央1→2の1橋のみ。どれにも積を0にできる段がない。この判定は q24 の段間値またはW自体を変える回路には及ばない。

## D284｜q7の表現を任意の非線形関数でずらしても残る必要条件

j=(7296,7394,7488,7592)、k=(7333,7416,7513,7650)。Z=(q1,14,15,18,34)@j、s=q7@j、F=q24@j+q24@k（最初の段だけさらに q21@j を加える）。q7の代わりに s'=s+T(Z) があるとして任意の T を無料で許す。各段を2積で書けるか。Zの同じラベルに s が0,1とも到達する時、D(Z)=F(Z,0)+F(Z,1) は T で入れ替わらない。

並列2積なら D はアフィン。直列なら p=uv を次の積の片方または両方で使えるが p²=p なので F=l+w(B+uv)、各小文字とBは (Z,s') のアフィン式でよい。次の制約は s=0,1の片方しか到達しないラベルにも、**候補回路の定める延長D**について課す。未到達の親の値は仮定しない。

1. w=w₀+s' なら s'=w₀ と 1+w₀ を代入。Dは1積+アフィン、D=0側で F は l(Z,w₀) に等しくアフィン。
2. w=w₀ の場合、u=u₀+dᵤs' 等とおくと、D=dₗ+w₀(d_B+dᵤv₀+dᵥu₀+dᵤdᵥ)。Dがアフィンでないなら dᵤ か dᵥ が1。D=0側では s' を選んで内積uvを0にできるので、F はアフィン+w₀·アフィンでなければならない。w₀はDの同じ外側の因子であること。
3. 各行 Z のうち両値が出るラベル数11,13,13,15。1,2,4行はその上で D に1積+アフィンの延長なし。第3行に限り (13·Z)(20·Z)+30·Z が唯一の延長（下位から順にZに対応する整数マスク、真理値格納 0x39c9636c）。D=0 での F はアフィンでなく、Dは定数+1積でもない。従って第3行も不可。これは任意のTの生成費を無視した排除であり、別のZや別のFを与えるモデルの不可能証明ではない。

## D285–286｜1本の補助パリティをZへ足せば足りるか

Z,s,q24以外でゼロでない実線列 W、χ=α·W。T=T(Z,χ)として、χ=0,1別々に独立の2積式をまず許し、必要条件を通る場合だけ一つの物理式に戻す。χにsや書込先自身を混ぜる別モデルは範囲外。

```python
# label z=(Z,s) ごとに、実線パリティが一定になるαだけを列挙
for z in support:
    v = first_word[z]
    K = nullspace_GF2([w ^ v for w in words[z]])
    for a in span_without_zero(K):
        missing[a,1 ^ ((a & v).bit_count() & 1)] |= 1 << z
# 両側のどちらかで全ラベルが残れば、D284の矛盾がそのまま残る
for a in candidate_normals:
    sides = [support ^ missing[a,j] for j in (0,1)]
    if any(reject_by_D284(Z,s,F,S) for S in sides): continue
    if reject_by_D284(Z+[parity(a,W)],s,F,support_extended[a]): continue
    send_to_physical_synthesis(a)
```

|段|法線の総数|少なくとも1ラベルで一定|両側を別式とした必要条件を通過|単一式|
|--|--:|--:|--:|--:|
|0|268435455|1023|8|0|
|1|134217727|511|1|0|
|2|134217727|511|0|0|
|3|134217727|127|0|0|

第0段の8件は q16 に、∅、{9,23}、{9,30}、{23,30} のいずれかと任意の q21 をXORしたもの。第1段は q16 のみ。第0段は8件とも差分Dが1積+アフィンに入らない。第1段はDに4通りの延長が残るが全て D=0 の必要条件を満たさなかった。**単独で各面を通るのは両面が同じ係数で動くことではない。** 量子データで無料分岐した結果は採用しない。

### D284–286の独立再現

下のPythonは標準ライブラリのみ。四つの16進数は順に s=0,1の支持とその支持上で F=1 のビット集合。第0段の重複をまとめた4種類、第1段1種類はχを第6座標としたもの。親の実線からの抽出は上記j,kとW・全入力・ゼロ履歴を使用。

```python
def insert(r,x):
    while x:
        k=x.bit_length()-1
        if k not in r: r[k]=x;return
        x^=r[k]
def red(r,x):
    for k in sorted(r, reverse=True):
        if x>>k&1: x^=r[k]
    return x
def span(C):
    v=[0]
    for c in C:v += [c^x for x in v]
    return v
def inside(C,x):
    r={}
    for c in C: insert(r,c)
    return not red(r,x)
def test(line,n):
    a,b,f,g=[int(s,16)for s in line.split()]
    m=a|b; pairs=a&b; d=(f^g)&pairs; t=f|(g&~a)
    Q=[m]+[sum(1<<j for j in range(1<<n) if j>>i&1)&m for i in range(n)]
    A=span(Q); U=span(Q[1:]); assert not inside([v&pairs for v in Q],d)
    exts=set()
    for x in U[1:]:
        for y in U[1:]:
            if x<y<(x^y):
                exts.update((x&y)^z for z in A if ((x&y)^z)&pairs==d)
    for D in exts:
        V=[v&~D for v in Q]
        assert not inside(V,t&~D)
        for w in A[2:]:
            if inside([m]+[u&w for u in Q],D):
                assert not inside(V+[w&v for v in V],t&~D)
    return len(exts)
R="""d3fccf3d 3cf33fc7 11140515 10111105
5f2c3df7 e2dff7db 54041446 42565652
b6f7f7d9 5f2e4dbf 32323218 43224132
5f394dff b3f7f7de 6310471 30717148
d3cccf3cc3fccc3d 3c333fc33cf333c7 1104051401140415 1011110110111105
d3dccf3cc3fccd3d 3c333fc33cf333c7 1114051401140515 1011110110111105
d3eccf3dc3fccc3d 3c733fc33cf333c7 1104051501140415 1011110110111105
d3fccf3dc3fccd3d 3c733fc33cf333c7 1114051501140515 1011110110111105
5f281df41f2429f7 e0dff6dbe2dff70b 5400144414040046 4056565242565602"""
assert [test(s,5+int(i>=4))for i,s in enumerate(R.splitlines())]==[0,0,1,0,0,0,0,0,4]
```

## 実行と読み残し

既存環境1コア、Python 3.12・NumPy・KickMix 1.0.0。実験側 `PYTHONPATH=vendor OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 nice -n 10 python -Bu strict_dNNN.py`、NNN=280..286、入力順1..3,133,452、乱数なし。D283 1.249秒、D284 2.159秒、D285 9.068秒、D286 0.812秒（実機上のこの判定のみ。seedや初期化を揃えた別方式との速度比較ではない）。実験用ソースSHAは下記。上の切り出しは独立の簡易再現で、同じバイト列ではない。Boolean恒等式のLean草案は未型検査。算術上必要な式で止まったので全履歴・KMB採点は新規実行していない。

```
9ab29592d9dc7da0ce1065ddf4a3abb0cf890319231a0500120db28aa489a43f  strict_d280.py
6e697b9d4a764dc8247c5946ee8b2c4c1fc9d1e26c6b6e06ffc2d7e95894c79d  strict_d281.py
10ac22e2620461a12731897dc129a778d722aa49fa9ca4c50a60144b5b2e66ef  strict_d282.py
2155b5dd3721af3d8839c9bb783a21563da1f60175a968970d7071f5a52129e0  strict_d283.py
1e3765da1dc392f0698ad2d772cb7c76875ec347c81aac1cb5689877bbfa9569  strict_d284.py
f1f8b16f9e26a70dacd2a3d6c37a4567d8e9d107a9b3e49ad36738c1ed0bf2d6  strict_d285.py
5abfb17995172d6a54efbae8fd5898e681ff32f8a5ca1f7f4623a0b19be5a3cc  strict_d286.py
```

## 比較した実装・原票のうち判断を変えたもの

「別の実サフィックスで二線の個別値が要る時刻と、XORだけで足りる時刻を分け、対角・HMR・回転を別に確認。4段のq7を各段独立で戻すことを仮定しない」が今回の指示。比較表は**本文・差分・該当関数・原票の該当部を実読した範囲**で、全PRや過去の全入力を再実行した意味ではない。PCは各資料の親に属し、D193へ直接足さない。

|固定資料／関数・原票|時刻×線×値／算術・位相・消去|旧固定条件・反例|新たに変えた座標／残した条件|
|--|--|--|--|
|[#652 実差分](https://github.com/corcondor/gvqcc/pull/652/files)・[Lean dual_coin_transport](https://github.com/corcondor/gvqcc/blob/fe718208437bf78b64b3d25756a9064e21b6c610/research/invsqrt_joint_measurement_syndrome/JointSyndrome.lean)・[rebuild.py](https://github.com/corcondor/gvqcc/blob/fe718208437bf78b64b3d25756a9064e21b6c610/research/invsqrt_joint_measurement_syndrome/rebuild.py)・[receipt.json](https://github.com/corcondor/gvqcc/blob/fe718208437bf78b64b3d25756a9064e21b6c610/research/invsqrt_joint_measurement_syndrome/receipt.json)|旧親op24023/4、CX(30,34)の後で測定しb1387をb1388により反転|測定の基底変更で1432.75→1432.75、公式改善なし|b339はL7575で即座に必要。b338は外での最初の読取りがL10038。逆順を仮定した式と合法性は分けた|
|[#663 hmr_swap.cpp](https://github.com/corcondor/gvqcc/blob/0d50dda246bc14b4d5a8212e2df22cd156081ef0/research/dqi_hmr_transfer24/hmr_swap.cpp) の touches・[別課題の共同生成例](https://github.com/corcondor/gvqcc/blob/53fb475b8e6d7c3985549d6b68439b9ba918e4fb/research/chemistry-3179r-notes/2026-12-16-adaptive-heads-08-ja.md)|旧op142279393..142458882は許された位相読取りだけを置換。Bank5はPC15491 q46の消去と因子の保持を同じ切断で決めた|他種目の単価・幅は移植できない|HMRを跨いだ差、古典制御、以後の最初の算術差を分け、商の新しい座標を選ぶ|
|[D193](https://github.com/corcondor/gvqcc/commit/e1cb722adf64fd12b44690e302e95e7ecd2093d1)・stage() 9e06e319、形式原票1eed1867、native5a2f4d61、公式4b39db51|旧L17209のCCZをb474で分け、L17251/17264/17446の既払いゲートとq25,q31の共通差で返した|区間75/4→149/8。全入力×形式履歴・65,536 native・公式各200,540,928いずれも保存原票に基づく|同じCCZを再削減しない。終端でのみ共同差を返す発想を新規4行に使用|
|[D239–241](https://github.com/corcondor/gvqcc/commit/51eeda1b9623af3f923a19915617152dc721e533)・design() 6966dc1dと診断0254fda5、bound原票8b693fa6|別のL19254–24170。旧q24とb6108係数を失う|11 CCZを消した粗利5.5でも固定した返済が6積以上。別境界には適用不可|D280はq7,q24を1本の商と別の観測に分ける。後で2本必要なら復元を残す|
|[D246–256](https://github.com/corcondor/gvqcc/commit/7a71f0a2e6dd4a832e64ca835e052916bb8c35e8)・coords(), proposal(), cells(), take(), main()と原票|前の3行でq14·q15をq36へ一度書き、3回の商を2積ずつへ、b1706で解放。**37Qの区間のみ**22→20|他35線固定のq7単独消去はL7333 x=116382,116624で衝突。L7592からの3積化は10,795初積面が不成立。D254は隣同士で差を返した。D256は17本の未接触線のみ|q7を消さず、L7571以前の積・測定を遅らせる候補と4行だけの終端契約を試す。さらに生成費を緩めた任意のq7符号化を検査|
|[D263–276](https://github.com/corcondor/gvqcc/commit/dc490f4f303cd7efeff10e77d5f24e4ccc08b0b8)・[D277–279b](https://github.com/corcondor/gvqcc/commit/3f98e0e97df89c786c0bdc7e4a41b151045be24b)|旧q8,q9の窓、またはL30979でq15を貸してL31572で再生|q8+q9だけでは後の測定で不足。5ラベルのうち4つを保持しても返済が閉じない|その2窓は再走せず、商に必要な二次の方向そのものを先に解いた|

一次式は [KickMix §II.1(1), §III.1.3](https://arxiv.org/html/2610.23832v2#S2.SS1)、[Soeken (4)](https://arxiv.org/abs/2005.01778) のXOR–ANDモデル、[ATG §17.2 Fig.5、(17.5)–(17.6)](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/paper.pdf)。最後のものはラベルが役割を終えた座標を変える着想で、幾何価格をpaidに置き換えていない。
