# 逆平方根36Q D325 / D329：符号の確定前に積を消さず、確定後に別の段へ空き線を渡す

[D193](https://github.com/corcondor/gvqcc/commit/e1cb722adf64fd12b44690e302e95e7ecd2093d1) から **D325で1/128、D329で合計1/32の実行期待paid減**。後者の全回路で費用は −1.125。いずれも36Q、古典6,112bit、33一般角、期待T=6。公式検証器2 salt通過、未提出。この2件の差を足すのではなく、**同じCCXを省ける測定条件が4倍に広がった**。1,390未満の目標は未達。

|実KMB|命令数|静的paid|反応深さ|期待実行paid|期待費用|
|:--|--:|--:|--:|--:|--:|
|D193|42,045|1,484|1,306|1,391.71875|58,646.143456|
|D325|42,471|1,492|1,323|1,391.7109375|58,645.862206|
|D329|43,239|1,492|1,323|1,391.6875|58,645.018456|

静的規模と深さは悪化する。改善対象はあくまで実行paidと公式費用。以下のLは **D193の宣言23行込みKMX、1始まり**。記号 + はXOR。

## なぜ同点から下がったか

* [D316–323の式と同点回路](https://github.com/corcondor/gvqcc/commit/4a1ee4dfa605050728636ce2f7a7ad5da33f7a43) はL33716–34980の1,265行で F→F′, U→T とし、後段が読む R,E,G を同じに保った。L34063でq15に生じたc4をL34073の直前で SWAP q7 q15、L34130のHMR q25 b1614後の再生成 L34132 CCX q18 q3 q25 を省いた。しかしGを早く作ると、元のq5を使ってその生成因子を返すためにq31を先に消す必要が生じ、HMR q30 b2030 の条件付きCCZが1個増えた。粗利と追加費が各1/2で相殺された。
* 発想の変更点は、Gの有無で **時間と物理座標を分ける**こと。[Arithmetic tensor geometry, §17.2 Fig.5](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/paper.pdf) の、制御の役目を終えた所で座標を戻し不要な先へ運ばない考えを応用。幾何価格をpaidとは置かない。[Soeken, 式(4)](https://arxiv.org/abs/2005.01778) の二入力積とアフィン座標で値を作り、[KickMix, §II.1 式(1)・§III.1.3](https://arxiv.org/html/2610.23832v2#S2.SS1) のHMR符号と[測定消去の因果性 §2.3](https://arxiv.org/html/2110.08973v3#S2.SS3) を別に扱った。過去の[PR #652](https://github.com/corcondor/gvqcc/blob/fe718208437bf78b64b3d25756a9064e21b6c610/research/invsqrt_joint_measurement_syndrome/JointSyndrome.lean)の履歴基底変換は今回は不要で、同じ名前の独立測定ビットを対応付ける。旧条件の範囲は[対入力補題](https://github.com/corcondor/gvqcc/commit/2269ca512972a8ec20af6cc4e2d13eca5f991786)・[PR比較台帳](https://github.com/corcondor/gvqcc/commit/1543a0ad205d5512b8b6a4b6dccdba3b54239758)。以上は実際に使った箇所で、全枝・全資料を通読したとの主張ではない。

### D325（最初の実改善）

xᵢ=qᵢ@33716。L34258 HMR q23 b2008 が消す値は W=x23+x25+x12+x20+x26+x35+x33+1。b2008=1 の場合は前と同じくGをq25へ早く置く。残差は (x5+x6)(x5+x10)(G+x5+x12+x20) と共存する線のZ・CZで返る。**b2008=0 ではこの符号を払う理由がない**。Gの生成をL34574–34584まで戻せば、それまでq25は0。以下はその枝だけの操作。

1. L34360の HMR q7 b2012 の前で SWAP q7 q25。q25に q18·q4 を保存し、q7は0を測る。b2012 の位相は不要。
2. L34428 HMR q15 b1617 の直後に、b1617=1なら `CX q14 q25; Z q25; CZ q1 q19; CZ q19 q25; CX q14 q25`。従来の L34430 CCX q18 q4 q15 が不要。最後に元の CX q1 q19、HMR q25 b2014、CZ q18 q4 if b2014。ここでq25を物理的に戻す。
3. L34579のGをここで生成し、最後の CX q31 q20 で従来表現に整列。b2008=1の場合はGを再生成せず SWAP q25 q30。確定した古典値だけで選ぶ。量子述語の値を読んだものとはしない。

b2032 を一時的に使って g=¬b1985·¬b474·¬b514·¬b512·¬b2010 を保持し、区間出口で戻す。入口は0。g=1 が1/32。先の相殺を残したまま、b2008=0 かつ b1617=1 で追加1個省くから 1/32×1/4=1/128。全ガードの同時従属を含む下の計算でも区間133/4→4255/128。

### D329（通せる測定履歴を4倍にした）

D325ではb514とb512が0でなければ既存の位相を払えなかった。変更したのは **同じ時点で払うという制約**。HMR q25 b1985 が済んだ後の1箇所と有料積が生成された時点で、共存する線のZまたはCZを列に置く。b2008が分かる前なら2つの世界に同じ列、分かった後で経路が異なるときだけ異なる列を許す。旧符号と新符号のXORを各タグでまとめ、2つの世界を縦に結合して解く。

生成用には 1..512 と乱数seed 327（1..3,133,452から7,800個）の和集合8,294点。1,794列、評価空間の次元1,310。[b474,b514,b512,b2010] のLSB順15非零マスクで通ったのは2,4,6だけ。2は323項、4は277項、6は274項。2と4をそれぞれ別タグで挿入し、合計31時点。6は両方が立つケースの別解で、二重計上しない。g=¬b1985·¬b474·¬b2010 だけでよくなり、1/8×1/4=1/32。区間133/4→1063/32。1,265→2,459行、後続は親のL34981から一字も変えず変位+1,194。

## 照合原票

3,133,452点をビット列とし、HMRの測定ラベルを独立なブール変数として保持。親と子の区間出口で量子36本（作業線込み）、古典6,112本、全測定単項式に対する相対位相係数の差0。物理的な測定の出現順は変わるが、同一ラベルに対する履歴で補正まで比較する。窓内にZ_POWはなく、外側はバイト化前のKMXが同一。これは有限入力の計算機証明で、Leanで型検査したものではない。

Native KickMix別再生 65,536点（生成乱数seed1453、simulator seed175、パネルuint64 SHA-256 `f0fd11ccabbb937a690cfc78394e0d9dd97d945f778ac78146901fe6939de8e4`）。親1,391.7087860107422、D325 1,391.6912994384766、D329 1,391.6688690185547。データ復元不一致・作業線残留・相対位相不一致は全て0。これは補助検査で、正式な両saltの代用ではない。

|実回路|salt|結果|実行paid平均|費用|秒（583チャンク）|
|:--|:--|:--|--:|--:|--:|
|D325|default|PASS|1391.7108798708662|58645.86192242872|305.74|
|D325|notebook|PASS|1391.7102581573772|58645.83623166298|307.08|
|D329|default|PASS|1391.6877516244465|58645.025644539346|315.52|
|D329|notebook|PASS|1391.6882311425227|58645.041405731|317.74|

各行200,540,928 shots、各回路で計401,081,856 shots、全行で worst_x=716、worst_error_over_tolerance=0.9985689384124458、rotation_eps=3.034714522048628e-13。公式の ProblemSpecInvSqrt.for_n_p(10,shots_per_x=64)、batch_size=5376、salt は表の通り。公式検証器の各チャンク実行を低優先度・4ワーカーで順次配布、候補SHAに紐づくチェックポイントあり。スコア関数・乱数・入力は変更しない。運転コマンド（運転用ラッパーを使う場合）は各候補について1回だけ `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 nice -n 17 python -Bu d11_certify.py CANDIDATE.kmb VERIFIER_DIR --shots 64 --batch 5376 --workers 4 --salts default notebook`。復帰も同一コマンド、同一候補SHA、該当saltの未処理チャンクだけ。公式側標準呼出しは `verify(km.Circuit.from_file(path), ProblemSpecInvSqrt.for_n_p(10,shots_per_x=64), salt=salt, batch_size=5376)`。

### SHA-256 と生成記録

```
D193 KMB     f645cb0c6e62aa292a882d8f3cb516e2b0807096f705940e324e795c88835000
D325 KMB     56b4e67d0e5a49294712b601d9bba0db34bfb622ede3643b17e8e08936d1e1de 447988 bytes
D329 KMB     ec4a13492a7ae1923a0eb79c85f187b69efdb4c77a7cc789b1b6fa1665127723 453760 bytes
D325 source  d21790f13367e0d90ca0a78bd6b39e6a4af640326134bd7df77674b9fdadd67a PID6 23.701 CPU / 23.746 wall s
D329 source  8c4d0ccf28f85a979eab11ea33250640377ef2b9c2b640f7e41f2e69b0e63d74 PID6 5.476 CPU / 5.484 wall s
D325 native  d807b690c67c9ee69bf6b53e0bccc3949800aba46dd0a3a5b605f151b52d27f3
D329 native  bcd27309bf44e74b5033c772604eb13d873973cede60db7ae82305730448915f
official     ddef520dec6b68d1cf0a6f328ddd36d79eb84570b9192cf3f7acaf073f06733a
scheduler    e33ade6e8ce0de28c8828544fb98dacd9b26e735fd5b7aedc23ebaeb18557c0e
D325 default 227032655b3d47ee1453d50b8208002ebb07561c6c5fe6456f89c5d598be43ad
D325 notebook 9ab33ad666b1165d8ee010b30635fbe107653821e7c9a1ead42536390eb74cec
D329 default 096997b6520ac5ad3fe7b789305c1f3e549576c5fc098e9d7e6b6ad00cc610e1
D329 notebook dcc5795a2a2afd01c6d4576e738790aefea9ba7b4593fb101dec29223587efe2
```

## 独立再生コード

Python 3.12.16、NumPy 2.3.5、KickMix 1.0.0。下記を `rebuild_d329.py` に保存、親を所有する環境で `OPENBLAS_NUM_THREADS=1 nice -n 17 python -Bu rebuild_d329.py D193.kmb`。再生スクリプトの実行時SHA-256 `ab6b968afac76674ff56c89770544caf675b86c4471ec36297dd0e4b491c0ff9`。候補をメモリ内で直列化して両方のKMBハッシュを確認し、最後にD329の全域証明を再実行した。期待出力の末尾は `3133452 133/4 1063/32 33`。末尾の33は非零符号係数の数で角度個数ではない。D325の全域検査も再生するなら `window=variant()` の直前に `w325=window` を保存し、最後に `U=act(w325,*A[:2],True); assert U[:3]==V[:3] and avg(U[3])==Fraction(4255,128)` を加える。入力・実バイナリの添付なし。

```python
import sys,hashlib,kickmix as km
h=lambda b:hashlib.sha256(b).hexdigest()
source=sys.argv[1]
assert h(open(source,'rb').read())=='f645cb0c6e62aa292a882d8f3cb516e2b0807096f705940e324e795c88835000'
d=['']+str(km.Circuit.from_file(source)).splitlines()
assert len(d)==42069 and d[34132]=='CCX q18 q3 q25'
delta=[
(33716,33716,'CX q25 q23;CZ q15 q22 if b474;CZ q15 q34 if b514;CZ q15 q32 if b514;CZ q15 q27 if b514;CZ q11 q15 if b512;CZ q15 q31 if b512;CZ q15 q25 if b512;CZ q15 q16 if b512;CZ q3 q15 if b512;HMR q15 b1613;CZ q11 q23 if b1613;CZ q11 q35 if b1613;CZ q11 q25 if b1613;CZ q23 q35 if b1613;CZ q23 q25 if b1613;Z q25 if b1613;CZ q25 q26 if b474;CZ q25 q34 if b474;CZ q25 q27 if b474;CZ q23 q25 if b474;CZ q25 q35 if b474;Z q25 if b474;CZ q18 q25 if b474;CZ q16 q25 if b474;Z q25 if b514;CZ q18 q25 if b514;CZ q16 q25 if b514;Z q25 if b512;CZ q18 q25 if b512;CZ q1 q25 if b512;HMR q25 b1985;BIT_INVERT b2010;PUSH_CONDITION if b2010;BIT_INVERT b512;PUSH_CONDITION if b512;BIT_INVERT b514;PUSH_CONDITION if b514;BIT_INVERT b474;PUSH_CONDITION if b474;BIT_INVERT b1985;PUSH_CONDITION if b1985;BIT_INVERT b2032;POP_CONDITION;BIT_INVERT b1985;POP_CONDITION;BIT_INVERT b474;POP_CONDITION;BIT_INVERT b514;POP_CONDITION;BIT_INVERT b512;POP_CONDITION;BIT_INVERT b2010;BIT_INVERT b2032;PUSH_CONDITION if b2032'),
(33740,33741,''),
(33772,33804,''),
(33805,33825,'BIT_INVERT b2032;PUSH_CONDITION if b2032;CX q10 q5;CX q5 q10;CX q12 q10;CCX q5 q10 q7;CX q12 q10;CX q5 q10;CX q10 q5;CX q10 q5;CX q12 q5;CX q20 q5;X q5;CX q5 q20;CX q33 q20;X q20;CCX q5 q20 q14;X q20;CX q33 q20;CX q5 q20;X q5;CX q20 q5;CX q12 q5;CX q10 q5;CX q7 q14;CX q20 q10;X q10;CX q7 q5;CX q10 q5;CX q14 q5;CX q20 q5;X q5;CCX q10 q5 q8;X q5;CX q20 q5;CX q14 q5;CX q10 q5;CX q7 q5;X q10;CX q20 q10;CX q5 q8;CX q12 q23;CX q20 q23;CX q26 q23;CX q35 q23;CX q33 q23;X q23;CX q11 q31;CX q20 q14;CX q26 q14;CX q33 q14;CX q35 q14;CX q8 q14;CX q31 q14;CX q14 q31;PUSH_CONDITION if b66;Z q5;Z q10;Z q33;CZ q5 q10;CZ q5 q33;CZ q10 q12;CZ q12 q33;POP_CONDITION;PUSH_CONDITION if b78;Z q5;Z q10;Z q33;Z q23;CZ q5 q10;CZ q5 q33;CZ q10 q12;CZ q12 q33;POP_CONDITION;PUSH_CONDITION if b79;Z q5;Z q20;Z q26;Z q35;Z q31;CZ q5 q10;CZ q5 q33;CZ q6 q20;CZ q6 q26;CZ q10 q12;CZ q10 q20;CZ q10 q33;CZ q12 q20;CZ q12 q26;CZ q12 q33;CZ q12 q23;CZ q20 q26;CZ q20 q23;CZ q26 q33;CZ q26 q23;CZ q8 q23;POP_CONDITION;PUSH_CONDITION if b67;Z q20;Z q26;Z q35;Z q31;CZ q10 q12;CZ q10 q33;CZ q12 q33;POP_CONDITION;HMR q7 b2021;PUSH_CONDITION if b2021;Z q5;CZ q5 q10;CZ q5 q12;CZ q10 q12;POP_CONDITION;POP_CONDITION'),
(34073,34073,'BIT_INVERT b2032;PUSH_CONDITION if b2032'),
(34076,34076,'POP_CONDITION;BIT_INVERT b2032;PUSH_CONDITION if b2032;SWAP q7 q15;POP_CONDITION'),
(34131,34131,'BIT_INVERT b2032;PUSH_CONDITION if b2032'),
(34143,34143,'POP_CONDITION;POP_CONDITION;BIT_INVERT b2032;PUSH_CONDITION if b2032;Z q7 if b1614;CZ q1 q4 if b1614;CZ q4 q7 if b1614;CX q1 q4;CX q24 q7;HMR q7 b2002;CZ q18 q3 if b2002;HMR q25 b2004'),
(34224,34224,'BIT_INVERT b2032;PUSH_CONDITION if b2032'),
(34240,34240,'POP_CONDITION;POP_CONDITION;BIT_INVERT b2032;PUSH_CONDITION if b2032;PUSH_CONDITION if b1999;Z q5;Z q20;Z q26;Z q35;Z q31;CZ q5 q10;CZ q5 q33;CZ q6 q20;CZ q6 q26;CZ q10 q12;CZ q10 q20;CZ q10 q33;CZ q12 q20;CZ q12 q26;CZ q12 q33;CZ q12 q23;CZ q20 q26;CZ q20 q23;CZ q26 q33;CZ q26 q23;CZ q8 q23;POP_CONDITION'),
(34259,34259,'BIT_INVERT b2032;PUSH_CONDITION if b2032'),
(34294,34294,'POP_CONDITION;BIT_INVERT b2032;PUSH_CONDITION if b2032;PUSH_CONDITION if b2008;CX q10 q8;CX q20 q8;CX q26 q8;CX q31 q8;CX q35 q8;X q8;CX q8 q10;CX q12 q10;CX q20 q10;CX q33 q10;CCX q8 q10 q25;CX q33 q10;CX q20 q10;CX q12 q10;CX q8 q10;X q8;CX q35 q8;CX q31 q8;CX q26 q8;CX q20 q8;CX q10 q8;CX q8 q25;CX q12 q25;CX q20 q25;CX q26 q25;CX q31 q25;CX q33 q25;CX q35 q25;X q25;CX q6 q5;CX q5 q6;CX q10 q6;CX q6 q10;CX q12 q10;CX q20 q10;CX q25 q10;CCZ q5 q6 q10;CX q25 q10;CX q20 q10;CX q12 q10;CX q6 q10;CX q10 q6;CX q5 q6;CX q6 q5;NEG;Z q6;Z q10;Z q12;Z q33;Z q8;CZ q5 q12;CZ q5 q26;CZ q5 q33;CZ q5 q35;CZ q5 q31;CZ q5 q25;CZ q6 q10;CZ q6 q12;CZ q6 q26;CZ q6 q33;CZ q6 q35;CZ q6 q31;CZ q10 q20;CZ q10 q33;CZ q10 q25;CZ q12 q20;CZ q12 q33;POP_CONDITION;POP_CONDITION'),
(34303,34303,'BIT_INVERT b2032;PUSH_CONDITION if b2032'),
(34305,34305,'POP_CONDITION;BIT_INVERT b2032'),
(34312,34312,'BIT_INVERT b2032;PUSH_CONDITION if b2032'),
(34313,34313,'POP_CONDITION;BIT_INVERT b2032'),
(34360,34360,'BIT_INVERT b2032;PUSH_CONDITION if b2032'),
(34362,34362,'POP_CONDITION;BIT_INVERT b2032;PUSH_CONDITION if b2032;PUSH_CONDITION if b2008;HMR q7 b2012;CZ q18 q4 if b2012;POP_CONDITION;BIT_INVERT b2008;PUSH_CONDITION if b2008;SWAP q7 q25;HMR q7 b2012;POP_CONDITION;BIT_INVERT b2008;POP_CONDITION'),
(34429,34429,'BIT_INVERT b2032;PUSH_CONDITION if b2032'),
(34441,34441,'POP_CONDITION;POP_CONDITION;BIT_INVERT b2032;PUSH_CONDITION if b2032;PUSH_CONDITION if b2008;PUSH_CONDITION if b1617;CCX q18 q4 q15;CX q14 q15;Z q15;CZ q1 q19;CZ q19 q15;POP_CONDITION;CX q1 q19;CX q14 q15 if b1617;HMR q15 b2014;PUSH_CONDITION if b1617;CZ q18 q4 if b2014;POP_CONDITION;POP_CONDITION;BIT_INVERT b2008;PUSH_CONDITION if b2008;PUSH_CONDITION if b1617;CX q14 q25;Z q25;CZ q1 q19;CZ q19 q25;CX q14 q25;POP_CONDITION;CX q1 q19;HMR q25 b2014;CZ q18 q4 if b2014;POP_CONDITION;BIT_INVERT b2008'),
(34501,34501,'BIT_INVERT b2032;PUSH_CONDITION if b2032'),
(34524,34524,'POP_CONDITION;BIT_INVERT b2032;PUSH_CONDITION if b2032;HMR q8 b2020;PUSH_CONDITION if b2020;Z q5;CZ q5 q10;CZ q5 q12;CZ q5 q33;CZ q5 q31;CZ q10 q20;CZ q12 q20;CZ q12 q33;CZ q12 q31;POP_CONDITION;CX q33 q30;POP_CONDITION'),
(34535,34535,'BIT_INVERT b2032;PUSH_CONDITION if b2032'),
(34555,34555,'POP_CONDITION;BIT_INVERT b2032'),
(34565,34565,'PUSH_CONDITION if b2032;PUSH_CONDITION if b56;Z q5;CZ q5 q10;CZ q5 q12;CZ q5 q20;CZ q5 q33;CZ q10 q20;CZ q12 q20;CZ q20 q33;POP_CONDITION;POP_CONDITION'),
(34574,34574,'BIT_INVERT b2032;PUSH_CONDITION if b2032'),
(34585,34585,'POP_CONDITION;BIT_INVERT b2032;PUSH_CONDITION if b2032;PUSH_CONDITION if b2008;SWAP q25 q30;POP_CONDITION;BIT_INVERT b2008;PUSH_CONDITION if b2008;CX q12 q25;CX q33 q25;CX q10 q25;CX q31 q25;CX q31 q20;CCX q25 q20 q30;CX q31 q30;CX q31 q25;CX q10 q25;CX q33 q25;CX q12 q25;CX q31 q20;POP_CONDITION;BIT_INVERT b2008;HMR q31 b2031;PUSH_CONDITION if b2031;Z q5;CZ q5 q10;CZ q5 q12;CZ q5 q20;CZ q5 q33;CZ q10 q12;CZ q10 q20;CZ q10 q33;CZ q12 q20;CZ q12 q33;CZ q20 q33;POP_CONDITION;POP_CONDITION'),
(34883,34883,'BIT_INVERT b2032;PUSH_CONDITION if b2032'),
(34925,34925,'POP_CONDITION;BIT_INVERT b2032;PUSH_CONDITION if b2032;HMR q30 b2030;PUSH_CONDITION if b2030;CX q33 q12;CX q33 q10;X q10;CX q20 q25;CX q12 q25;CX q33 q25;CCZ q12 q10 q25;CX q33 q25;CX q12 q25;CX q20 q25;X q10;CX q33 q10;CX q33 q12;Z q12;CZ q10 q12;CZ q10 q20;CZ q12 q33;CZ q20 q33;POP_CONDITION;POP_CONDITION'),
(34934,34934,'BIT_INVERT b2032;PUSH_CONDITION if b2032'),
(34981,34981,'POP_CONDITION;BIT_INVERT b2032;BIT_INVERT b2010;PUSH_CONDITION if b2010;BIT_INVERT b512;PUSH_CONDITION if b512;BIT_INVERT b514;PUSH_CONDITION if b514;BIT_INVERT b474;PUSH_CONDITION if b474;BIT_INVERT b1985;PUSH_CONDITION if b1985;BIT_INVERT b2032;POP_CONDITION;BIT_INVERT b1985;POP_CONDITION;BIT_INVERT b474;POP_CONDITION;BIT_INVERT b514;POP_CONDITION;BIT_INVERT b512;POP_CONDITION;BIT_INVERT b2010'),
]
T=d[:]
for i,j,s in reversed(delta): T[i:j]=s.split(';') if s else []
window=T[33716:33716+1691]
assert h(('\n'.join(window)+'\n').encode())=='73bf3c53da766fbb9f48bfe8096c0fe9fb96a29ff32f28e0128cd0718096bba5'
assert T[33716+1691:]==d[34981:]
test=km.Circuit('\n'.join(T[1:])+'\n')
assert str(test).splitlines()==T[1:]
print(len(test),test.num_qubits,test.num_bits,test.reaction_depth())

import io
stream=io.BytesIO()
test.to_file(stream,format='kmb')
assert h(stream.getvalue())=='56b4e67d0e5a49294712b601d9bba0db34bfb622ede3643b17e8e08936d1e1de'
print(len(stream.getvalue()),h(stream.getvalue()))

import numpy as np
from functools import reduce
from operator import xor
N=3133452
def g(b,t):return [f"PUSH_CONDITION if b{b}"]+t+["POP_CONDITION"] if t else []
def log(stage,**kw):print(stage,kw)
def replay(raw=0,end=None,xx=None,lines=d):
 if xx is None:raise ValueError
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

flags=[474,514,512,2010]
xx=np.unique(np.r_[np.arange(1,513),np.random.default_rng(327).integers(1,N+1,size=7800)]).astype('int32')
M0=(1<<len(xx))-1
o=d[33716:34981]
a=window
i=a.index('BIT_INVERT b2032')-10;assert a[i:i+21]==a[-21:]
a=a[:i]+['BIT_INVERT b2032']+a[i+21:-21]+['BIT_INVERT b2032']
def decode(lines,q,m=0,pool=None):
 q=q[:];v=[0]*len(flags);J={};labels=[];stack=[];B=[0]*6112;f=1
 def put(j,I):
  if pool is not None and j<a.index('BIT_INVERT b2032')+1:return
  for i in I:
   if not q[i]:continue
   for k,w in enumerate(q):
    if q[i]&w:
     if pool is not None:pool[(j,i,k)]=q[i]&w
 
 put(0,range(36))
 for j,u in enumerate(lines,1):
  op,*args=u.split()
  if op=='POP_CONDITION':f=stack.pop();continue
  w=f
  if 'if' in args:
   b=int(args[-1][1:]);args=args[:-2]
   if f and b in flags:
    assert op in ('Z','CZ','PUSH_CONDITION') and f==1,(j,op,f)
    w=2+flags.index(b)
   else:w=f and B[b]
  if op=='PUSH_CONDITION':stack.append(f);f=w;continue
  if not w:continue
  p=[int(g[1:])for g in args]
  if w>=2:
   assert op in ('Z','CZ');v[w-2]^=q[p[0]]&q[p[-1]];continue
  if pool is not None and j==a.index('BIT_INVERT b2032')+1:
   pool[(j,-1,-1)]=M0;put(j,range(36))
  if op=='BIT_INVERT':
   assert p[0] not in flags;B[p[0]]^=1
  elif op=='HMR':
   q[p[0]]=0;B[p[1]]=m if p[1]==2008 else 0
  elif op=='X':q[p[0]]^=M0
  elif op=='CX':q[p[1]]^=q[p[0]]
  elif op=='SWAP':q[p[0]],q[p[1]]=q[p[1]],q[p[0]]
  elif op=='CCX':q[p[2]]^=q[p[0]]&q[p[1]];put(j,p[2:])
  else:assert op in ('Z','CZ','CCZ','NEG')
 assert not stack and f==1
 return q,v,J,labels

def joint():
 for j,g,p,f,q,b in replay(0,33716,xx,lines=d):
  if j==33716:break
 x,r,J,L=decode(o,q)
 pools=[{},{}];v=[]
 for m in [0,1]:
  y,s,P,V=decode(a,q,m,pools[m]);assert x==y
  v.append([p^q for p,q in zip(r,s)])
 keys=list(dict.fromkeys(list(pools[0])+list(pools[1])))
 k0=a.index('HMR q23 b2008')+1
 L=len(xx);X=[];Y=[]
 for key in keys:
  a0=pools[0].get(key,0);a1=pools[1].get(key,0)
  if a0==a1:
   X.append(a0^(a1<<L));Y.append((*key,-1))
  else:
   assert key[0]>k0
   if a0:X.append(a0);Y.append((*key,0))
   if a1:X.append(a1<<L);Y.append((*key,1))
 R=rankker(X)[0];out={}
 for k in range(1,16):
  target=expr(k,v[0])^(expr(k,v[1])<<L)
  z=solve(R,target)
  if z is not None:out[k]=[Y[j]for j in loc(z)]
 return R,Y,out

def variant():
 R,Y,out=joint()
 log('joint',q2=len(R),n=len(Y),hit=[(m,len(z))for m,z in out.items()])
 assert sorted(out)==[2,4,6]
 seq=[];posts={}
 for k,b in [(2,514),(4,512)]:
  for j,i,h,m in out[k]:
   assert (j,m) in [(741,1),(1200,0)] or m==-1
   cmd='NEG' if i==-1 else f'Z q{i}' if i==h else f'CZ q{i} q{h}'
   posts.setdefault(j,{}).setdefault(b,[]).append(cmd)
 marker=['BIT_INVERT b2032']
 for n in [1985,474,2010]:marker=[f'BIT_INVERT b{n}']+g(n,marker)+[f'BIT_INVERT b{n}']
 mark=0
 for j,x in enumerate(a,1):
  if x=='BIT_INVERT b2032':mark^=1
  if j in [33,len(a)]:seq+=marker
  else:seq.append(x)
  if j in posts:
   assert mark
   seq+=g(2032,[op for b,c in posts[j].items() for op in g(b,c)])
 print('positions',len(posts));return seq

window=variant()
assert h(('\n'.join(window)+'\n').encode())=='2b79783c8dd25a3b95477cb00b2ce0f1cd38bc31ad6de960e0d21ca88d60da78'
full=d[1:33716]+window+d[34981:]
child=km.Circuit('\n'.join(full)+'\n')
assert str(child).splitlines()==full
stream=io.BytesIO()
child.to_file(stream,format='kmb')
assert h(stream.getvalue())=='ec4a13492a7ae1923a0eb79c85f187b69efdb4c77a7cc789b1b6fa1665127723'
print(len(child),child.num_qubits,child.num_bits,child.reaction_depth(),len(stream.getvalue()),h(stream.getvalue()))
from fractions import Fraction
from itertools import combinations
from collections import Counter
from functools import reduce
from operator import or_
N=3133452;M=(1<<N)-1
def plane(k):
    p=1<<k
    v=((1<<p)-1)<<p;p*=2
    while p<=N:v|=v<<p;p*=2
    return (v>>1)&M
ONE={0:M}
def add(a,b):
    z=a.copy()
    for i,v in b.items():
        w=z.get(i,0)^v
        if w:z[i]=w
        else:z.pop(i,None)
    return z
def mul(a,b):
    if a==ONE:return b
    if b==ONE:return a
    z={}
    for i,v in a.items():
        for j,w in b.items():
            k=i|j;t=z.get(k,0)^(v&w)
            if t:z[k]=t
            else:z.pop(k,None)
    return z
def act(lines,q,b,observe):
    q=q[:];b=b[:];s={};g=ONE;stack=[];used={};cost=Counter()
    for t in lines:
        op,*v=t.split()
        if op in ('APPEND_TO_REGISTER','REGISTER'):continue
        if op=='POP_CONDITION':g=stack.pop();continue
        u=g
        if 'if' in v:u=mul(u,b[int(v[-1][1:])]);v=v[:-2]
        if op=='PUSH_CONDITION':stack.append(g);g=u;continue
        if op=='Z_POW':assert not observe;continue
        p=[int(z[1:])for z in v]
        if observe and op in ('CCX','CSWAP','CCZ'):
            assert all(x==M for x in u.values())
            cost[tuple(sorted(u))]+=1
        if op=='BIT_INVERT':b[p[0]]=add(b[p[0]],u)
        elif op=='HMR':
            i,j=p;coin={1<<j:M}
            assert not mul(used.get(j,{}),u)
            used[j]=add(used.get(j,{}),u)
            if observe:s=add(s,mul(mul(coin,u),q[i]))
            q[i]=add(q[i],mul(q[i],u))
            b[j]=add(b[j],mul(u,add(coin,b[j])))
        elif op in ('X','CX','CCX'):
            for i in p[:-1]:u=mul(u,q[i])
            q[p[-1]]=add(q[p[-1]],u)
        elif op in ('SWAP','CSWAP'):
            if op=='CSWAP':u=mul(u,q[p[0]])
            z=mul(u,add(q[p[-2]],q[p[-1]]))
            for i in p[-2:]:q[i]=add(q[i],z)
        else:
            assert op in ('Z','CZ','NEG','CCZ')
            if observe:
                for i in p:u=mul(u,q[i])
                s=add(s,u)
    assert not stack
    return q,b,s,cost
def avg(h):
    def single(c):
        idx=list(bits(reduce(or_,c,0)))
        outcomes=0
        for m in range(1<<len(idx)):
            n=sum(1<<j for t,j in enumerate(idx)if m>>t&1)
            outcomes+=sum((n&v)==v for v in c)&1
        return Fraction(outcomes,1<<len(idx))
    return sum(n*single(c)for c,n in h.items())
def bits(x):
    while x:j=x&-x;yield j.bit_length()-1;x^=j
Q=[{0:plane(i)}for i in range(22)]+[{}for _ in range(14)]
B=[{} for _ in range(6112)]
A=act(d[1:33716],Q,B,False)
V=act(d[33716:34981],*A[:2],True)
W=act(window,*A[:2],True)
assert V[:3]==W[:3] and avg(V[3])==Fraction(133,4) and avg(W[3])==Fraction(1063,32)
print(N,avg(V[3]),avg(W[3]),len(V[2]))

```
