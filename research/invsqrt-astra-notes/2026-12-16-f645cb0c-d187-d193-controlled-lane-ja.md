# D187–D193　既払いの交換を途中だけずらし、実行するCCZを1/8減らした

親は [D127b](https://github.com/corcondor/gvqcc/blob/ed6f4b198e284cbd68d5634d3c46f615708f4072/research/invsqrt-astra-notes/2026-12-16-f5c0dfdb-d124-d127b-seeded-product-official-ja.md)。記法はすべて親KMXの宣言込み1始まり。**全回路で期待実行1,391.84375→1,391.71875 paid、公式式による期待費用58,650.643456→58,646.143456。** 目標1,390未満には未到達。公開順位の更新や提出ではない。

|全回路|親 D127b|子 D193|
|---|---:|---:|
|実行期待 paid|1,391.84375|1,391.71875|
|公式式の期待費用|58,650.643456|58,646.143456|
|幅・古典ビット数|36Q・6,112|同じ|
|一般角・実行期待T|33・6|同じ|
|反応深さ|1,306|1,306|
|静的有料数|1,484|1,484|
|命令数|41,933|42,045|
|bytes|444,642|445,162|

```
D127b f5c0dfdba2438f2251b896e266e176490f76b62f25c4d4536ec5edfa52b69c2b
D193  f645cb0c6e62aa292a882d8f3cb516e2b0807096f705940e324e795c88835000
```

## 何を外したか

[D17a](https://github.com/corcondor/gvqcc/commit/8915a35edc2b20cfc97a037afec4573520bd0ad5)の7角度の合成では2つの測定結果で三次補正を三者択一にした。[D137–142](https://github.com/corcondor/gvqcc/blob/7182226d42a80c0675e421e6a3673930a645caa8/research/invsqrt-astra-notes/2026-12-16-f5c0dfdb-d137-d142-angle-product-closure-ja.md) は角度側の測定線と積の差替え、[D100–101](https://github.com/corcondor/gvqcc/commit/f2d963f3fd6dac93a69892eee8009f4060e467f2) は6レーンの伝送と同時に保持する線を扱った。今回は角度・測定・交換の数も順も変えない。**既存の位相補正が値を読む間だけ、交換先の2線の値を変える。** その2線を本来の算術が更新する箇所で、既に支払っている積の因子をずらして元に戻す。

[Arithmetic tensor geometry §17.2、Fig.5 と (17.5)–(17.6)](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L6123-L6145) で読み手に応じて運ぶ経路の終点を別にする考え方を、2線の復元場所を別々に選ぶ設計に使った。価格の不等式そのものをpaidに移してはいない。[Khattarほか §II.1 (1)](https://arxiv.org/html/2610.23832v2) のHMR符号と [Soeken §II (4)](https://arxiv.org/pdf/2005.01778) の積のアフィン因子を、以下では実命令に対応させる。既存の原理の応用で、定理の初出は主張しない。

## 1　対象となる符号と期限

以下の + はXOR、積はAND。L17231のXの直前に
`(s,h,C,D,x)=(q13,q17,q14,q28,q1)`、測定ビットは
`(m,n,p)=(b293,b294,b474)`。親ではそれぞれ L17054,17121,9651 で生成済み。L17206の直前で3個とも独立な生の測定記号。量子データによる無料分岐ではない。

```text
f=xsh, g=xs(h+C+D), Q=s(1+h).
(m,n)=(1,0): L17209 CCZ q1 q13 q17          → f
      (0,1): L17218 CCZ q1 q13 q17          → g  （一時的にq17にC+D）
      (1,1): L17227 CCZ q1 q13 q14          → f+g（一時的にq14にD）
      (0,0): なし
```

変更は `m=1,n=0,p=1` のときだけL17209を飛ばす。L17206–12内の既存の否定nを利用し、L17209をその場で「pを反転、CCZ if p、pを反転」にする。後段ではm,nが戻った後の同じ条件を使用し、各挿入直後に必ず否定nを戻す。後の二つのCCZには触れない。

## 2　一つの積を二つの座標に仮置きする

下表のCXには上の実測定条件を付ける。中央の命令は親のまま、無条件。右欄はその命令と挿入CXが全て終わった後の親との差。

|PC|前に挿入|既存命令|後に挿入|差 (q25,q31)|
|---|---|---|---|---|
|17251|CX q17 q25|CSWAP q13 q25 q31|CX q17 q25|(Q,Q)|
|17264|CX q13 q22|CCX q17 q22 q25|CX q13 q22|(0,Q)|
|17446|CX q13 q32|CCX q17 q32 q31|CX q13 q32; CX q13 q31|(0,0)|

L17231でq17は1+h、L17436で1+h+sになる。したがって最終行の増分は `s(1+h+s)+s=Q`。q22とq32は毎回返り、q25とq31の差もそれぞれ最終更新で消える。空き作業線の追加はなく、この差が生きている間にHMR・回転はない。

親のCZをそのまま動かすと、L17252–63のq25および L17320,17363,17373,17397,17437–45のq31が差を読む。交換の前後で q10+q33 と q8+q26 の和は保たれ、b514の項はL17262と17445で相殺。p=1での合計差は

```text
Q(x+s+q5+q6+q12+q20) + b512·Q .
```

よって L17231 直前に q13 と q1,2,5,10,11,20,33 の各CZ、Z q13、CZ q13 q17、そのZと最後のCZをさらにb512時に1回ずつ。L17340,17367,17467,17478 直前にそれぞれ q13 と q2,10,11,33 のCZを置く。これも全て `m=1,n=0,p=1` の中だけ。

理由は別の2レーン `(A,U,B,V)=(q2,q6,q11,q5),(q10,q12,q33,q20)`。各々CSWAPと自分のCCXが済み、後続のCXをまだかけない瞬間の値をA′,B′とすると

```text
A′=A+s(A+B)+(1+h)U,  B′=B+s(A+B)+(1+h+s)V,
s(A+B+A′+B′+V)=Q(U+V).
```

したがって挿入分は `sx+Q+b512·Q+Q(q5+q6+q12+q20)`。既存CZの差を足せば `Qx+sx=xsh=f`。元の有料符号をちょうど生成し、他の測定値はそのまま。これは入力上での偶然の一致に頼らない恒等式。**単にL17209を削るだけではfの差が残る**。

## 3　再生成コード

親のSHA、挿入後の読み戻し、子のSHAまで確認。下記を `strict_d193_recipe.py`（UTF-8、LF、末尾改行あり）として `python -Bu strict_d193_recipe.py strict_d127b.kmb fresh.kmb`。KickMix 1.0.0。別ファイルへ再生成してバイト比較済み。コードSHA-256 `32c300f18e9ebd81473dcb1c8d029d793e17dd418a82349a2ffe418a44d0d2f4`。

```python
from pathlib import Path
import hashlib, sys
import kickmix as km
from collections import defaultdict
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
src,dst=sys.argv[1:]
assert sha(src)=='f5c0dfdba2438f2251b896e266e176490f76b62f25c4d4536ec5edfa52b69c2b'
d=['']+str(km.Circuit.from_file(src)).splitlines()
def guard(b,t):
 return [f'PUSH_CONDITION if b{b}']+t+['POP_CONDITION']
def sel(t):
 return ['BIT_INVERT b294']+guard(293,guard(294,guard(474,t)))+['BIT_INVERT b294']
def stage():
 x=defaultdict(list)
 x[17231]+=[f'CZ q{min(i,13)} q{max(i,13)}' for i in [1,2,5,10,11,20,33]]
 x[17231]+=['Z q13','CZ q13 q17','Z q13 if b512','CZ q13 q17 if b512']
 for j,u in [(17340,2),(17367,10),(17467,11),(17478,33)]:
  x[j].append(f'CZ q{min(u,13)} q{max(u,13)}')
 for j,a,t in [(17251,17,25),(17264,13,22),(17446,13,32)]:
  for k in [j,j+1]:x[k].append(f'CX q{a} q{t}')
 x[17447].append('CX q13 q31')
 out=[]
 for j in range(17206,17564):
  if j in x:out.extend(sel(x[j]))
  if j==17209:
   assert d[j]=='CCZ q1 q13 q17'
   out+=['BIT_INVERT b474',d[j]+' if b474','BIT_INVERT b474']
  else:out.append(d[j])
 return out
assert not Path(dst).exists()
z=d[1:17206]+stage()+d[17564:]
c=km.Circuit('\n'.join(z)+'\n')
c.to_file(dst,format='kmb')
assert str(km.Circuit.from_file(dst)).splitlines()==z
assert sha(dst)=='f645cb0c6e62aa292a882d8f3cb516e2b0807096f705940e324e795c88835000'
print(sha(dst),len(c),c.num_qubits,c.num_bits,c.reaction_depth())
```

## 4　棄却から実装まで

|段階|それまでと変えた条件|判定|
|---|---|---|
|D187|D140の2経路、測定6個の基底取替えと後続L41933までの因果的な符号を許した|δ=72、7140ともに不成立|
|D188|L17020の後〜L17121の5積に対し、その間のHMRを2個から1,3,4,5個へ変えた|同じ26候補方向の2線計算で経路0|
|D189|ラベルの座標を変える。L16970の s,h,C,D,Q,QD から任意の4次元を保持|651空間中627が衝突。残り24も f,g,f+g のどれも2次にならない|
|D190r|後段の6レーンの途中の差をQにする。マスク64個。既存の各ガードの寄与も独立に取る|L17121の測定後、符号単体はいずれも不成立。**既存CZの読みの差を含めると**32マスクに発火削減の候補|
|D192|L17231以後の局所だけで解き、既存ガードの寄与を個別に返す|下位2ビットが01または10の32マスクを試し、1,5,25,29の4個に解。補正命令15,44,31,35。同じ発火条件なので効果は合算しない|
|D193|マスク1を実命令化|上記の恒等式、全入力・全履歴で差0、別ファイルへの再生成も一致|

D187の旧係数Aは L17020,17054,17121,17159,17194,17200 の各HMRの直前の値に、2番目だけ f、3番目だけ g を足した6個。D140経路の新しい係数Dでは2,3番目をL17049,17112の回転引数に変更。各iで `Dᵢ + Σⱼ uⱼ Aⱼ` がiの測定後に使える無償空間に入る非零6ビットuの個数は63,0,0,63,63,63。無償でない最後の1個を共通有料符号と仮定しても、各経路126通りのどれも残り5個を「無償、またはその同じ符号＋無償」にできない。履歴の可逆性を課す手前の段階。固定2経路の試験であり、別の中間値を認めた一般下界ではない。

D189の衝突例は4方向 `(Q,C,h,s)` と `(x,q31,q3,q11,q33,q26,q7)` を残したとき、入力7,975と2,041,583。旧符号化は8と0で、Dの区別が失われる。参照の1,040語は親の全入力・生測定0。D187,190r,192の候補生成には1…32,768と `np.random.default_rng(1410828).choice(3133452-32768,24576,replace=False)+32769` の57,344点（uint32 LEのSHA-256 `82fb5093add271b0cac1774d4eb1aef48aeb7282cb21ac090f61938a92de0faa`）。この段階の合格は全履歴の証明ではない。D187はL17122から、D190rはL17563から、[D144](./2026-12-16-f5c0dfdb-d143-d145-separated-t-placements-ja.md) と同じ型の同時生存Z/CZとSによる線形関係の符号も含めた後段辞書（23,698列→階数18,687、22,905列→階数18,021）。PUSH内部専用線等は追加しない。D190初版はL17216–28の一時的な条件付きCXで履歴非依存の仮定が壊れ停止。戻ってからのみ新しい位相を置くよう訂正した。L17055からならgを無償にできるが、nの生成はL17121なのでその案は使わない。

## 5　全域とネイティブ照合

1. L17206–17563の358命令を470命令に。前後は同一。新470命令（各命令末尾LF）のSHA-256 `1ee9336dee4648f5d9b577ecb8490267fd06ea9c486f979a39e118c7f6349a37`。全3,133,452入力をビット列化し各生HMRを独立形式変数にして接頭部を再生、各量子線・古典ビット・符号相を測定変数の多項式で比較。入口で m,n,p が独立な生変数、出口で全36線および古典6,112、符号の非零差が全て0。変更区間の一般角もTも0。従って以降に渡る値と位相が一致。区間内の実行は親75/4、新149/8（8通りのうち19が5通り、18が3通り）。原票SHA-256 `1eed18675b837b066e17e871405476bfb58f7be91218804ad28a1bc167592e9e`、PID 6。
2. 独立のKickMixネイティブ65,536件。NumPy seed 1453、最初4,096入力、別途 D17a のL16532の (q0,2,10,8,9,1,25) と4進桁の組1,038代表を続けて差し替え、末尾は最後の256入力、Simulator seed 175。入力パネルSHA-256 `f0fd11ccabbb937a690cfc78394e0d9dd97d945f778ac78146901fe6939de8e4`。実行平均1391.83544921875→1391.7087860107422、Tは両方5.992950439453125、一般角33、データ、作業線、位相の不一致0。原票SHA-256 `a1923304c7ec2ece890716015ce663111edeb2783eb1567e77d3868c619a46c4`、PID 14。

Linux、Python 3.12.16、KickMix 1.0.0、NumPy 2.3.5、GCC 14.2.0。探索の記録は下表。D191は別系統の分母検査として別記。公開は再生成コードと手順・式。親子の非公開回路・生ログは含めない。検証済みの版を上書きしない。

```sh
# 探索環境でのコマンド。実KMBの再生成だけなら上の短いコードでよい。
export PYTHONPATH=vendor OPENBLAS_NUM_THREADS=1
for i in 187 188 189 190r 192 193; do
  nice -n 17 python -Bu "strict_d$i.py" || exit
done
nice -n 17 python -Bu strict_d193native.py strict_d193.kmb strict_d127b.kmb "$verifier_dir"
```

|D|Python SHA-256|wall/CPU 秒|
|---|---|---:|
|187|6c0b5e1ece27443552d1665b06b378aa5696204e915a24bf2b48d1974c2fd319|24.754/8.515|
|188|b735f19ded597cf1f069dc248c871b7b897c159959400cb0dabc9e09751e8476|1.123/1.122|
|189|cdd167a29f7bf07bb4d4431b214056a110c999b2e76b036b66f46558678beab9|1.523/1.517|
|190r|6fdd98860391306a09d3da983d7775194862f67e92732e7a08300a06bc3d48f5|54.437/39.497|
|192|fadbd1f625f2906215a0557ac1e50009996c8fae2d604bf164a6d49c2d1628a9|12.285/12.204|
|193|9e06e3197174a9c5b3721762c8a0dff3427f31859594815db58e5fbb929661bd|1.218/1.218|
|193native|1d9bd112bdebeec03f1f745a0e837bcaa9e7d6d0d5c628a8ba46a9eed72a7e6e|2.410/2.405|


## 6　同じ実KMBでの公式両salt

親と同一の検証器 SHA-256 `ddef520dec6b68d1cf0a6f328ddd36d79eb84570b9192cf3f7acaf073f06733a`、既存並列実行用コード `e33ade6e8ce0de28c8828544fb98dacd9b26e735fd5b7aedc23ebaeb18557c0e`。同じ入力、判定式、回路自己SHA、salt別64回。低優先度4ワーカー、各583/583チャンク、シェルPID 2、exit 0、CPU秒は実行器で未計測。

|salt|判定|検証shots|実測paid|実測費用|実測T|経過秒|
|---|---|---:|---:|---:|---:|---:|
|default|PASS|200,540,928|1391.7189729170896|58646.15002252169|5.99983792834548|318.88|
|notebook|PASS|200,540,928|1391.718828916559|58646.147520987426|6.000135982217056|315.95|

両者とも親よりpaidと費用が低い。最大paid 1,484。最悪の入力716、誤差/許容誤差 0.9985689384124458、rotation_eps 3.034714522048628e-13。公式合計401,081,856ショット。SHAの異なる回路どうしの標本差を厳密な期待差とは扱わない。

```sh
# 完了済み。再開のときは同じ回路・同じバッチ・同じsaltの原票に限る。
nice -n 17 env MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Bu d11_certify.py strict_d193.kmb "$verifier_dir" --shots 64 --batch 5376 --workers 4 --salts default notebook
```

```
c23df84690df5769cef692eac6bcc1b37604bed66c18ef0f1bc6137d29604647  default-64-chunks.jsonl
3e22635cd91c7397adc404b7f7e5c68d18c5a672c3371a32ea6e6f5e02c88e9f  default64.json
8392d759ea66b8b2a58520e721867417613eb245f11bc772a1150fd871c3b6f7  notebook-64-chunks.jsonl
60c8d60143491235c4df20185c17081b40ae5c3d87b8827a9d2d9a352a1a24c5  notebook64.json
```

各チャンク原票には到着順を含む。次は、測定の前に現れる同じ2線を固定的に抱えず、異なる2積の間だけ値をずらし、元の補正が読む三次成分を変える。親のL21595→21629、L22322→22387がその検査対象。
