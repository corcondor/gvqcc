# D124–127b　使い終えた積を、新しい積の書込み先の初期値にする

基準 [D19i](./2026-12-16-bd33a6d3-d16-d19-official-both-salts-ja.md) SHA-256 `bd33a6d3e79f34871095017bd8af452a60fbd4ed3ed39869e708a8c3fa7ca5bb`。Lは宣言込みKMXの1始まり。親のL23910–24085（176命令）を147命令に置換した子 D127b SHA-256 `f5c0dfdba2438f2251b896e266e176490f76b62f25c4d4536ec5edfa52b69c2b`、444,642 bytes、41,933命令、36Q、古典6,112、一般角33、平均6T。反応深さは1,304→1,306。静的有料数ではなく、**全回路の実行期待1,391.9375→1,391.84375（−3/32 paid）、公式式による期待費用58,654.018456→58,650.643456（−3.375）**。この版自体はまだ1,391を切っていない。Kaggleへの提出処理は行わない。生の回路や入力列は掲載しない。

## 何が効いたか

[前回D123](https://github.com/corcondor/gvqcc/commit/af89c5407cce96a511bfc8e4267dd98c45affee7)では後段に必要な値を先にq26へ書き込んだが、従来の積のXORだけでは無償で全部消せなかった。ここでは **q14の値kをq26だけでなくq9にも加えてから、元のq14を測定する**。q9は後で本当に作る積P2の書込み先なので、kを別に持ち続けるための空き線は不要。q14を別の新しい積Dに使えて、親で先に消していたq15を今度はq30の測定まで保持できる。したがって親 L24043 の条件付きCCZをCZで置き換えられる。上書きする積を変え、q15の符号を後から直さなくて済むようにした点が単なる測定順の変更と違う。

[Arithmetic tensor geometry §17.2 Fig.5、式(17.5)–(17.6)](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L6123-L6145)では別の座標を復元する時点で制御側の経路を終える。これを「どの線に加えて何時返すか」の設計に使った。幾何価格をpaid換算したわけではない。[Khattarほか §II.1 (1)](https://arxiv.org/html/2610.23832v2)の測定ビットmによる位相補正、[Soeken §II (4)](https://arxiv.org/pdf/2005.01778)の積とXOR、[Alhodali–Morse §6.1 補題12](https://arxiv.org/html/2611.15992v1)の積の正規化を参照。以下の候補数はこの回路上の計算で、文献の定理ではない。

## サフィックスから必要な値を絞る

[固定した実命令と従来の不成立範囲](https://github.com/corcondor/gvqcc/commit/5894b505261973525a73c0132eb44c1b9946a8ee)。+はXOR。親L23922直前に

```text
(a,b,c,e,r,s,t,v,x,y,w)=(q1,q18,q21,q27,q16,q34,q35,q26,q12,q8,q20)
k=(y+t)(t+w)  [q14]
z=1+s+t+r+(v+r)(r+k+w)     [L23914の積と前後のXOR]
p=ab  [L23922]
n=(r+x)(k+a+s+t)           [L23932]
g=(a+t+v)(r+y+n)           [L23941]
h=(z+p+r+s)(t+r+s+g)       [L23951]
D=(b+c)(a+b+e)             [L23973]
U=a+b+s, R=r+s, C=DUR, u=R(a+b+R+h)
Φ=1+a+b+pe+D(a+p)+DU(p+U+R)+C(a+b+R+h)
```

この補正でhが必要なのはC=1の点だけ。合成用にb1354のみ1の履歴で全3,133,452入力を取ると、上記11ビットの到達1,554語のうちC=1は95語。そのうちt=1の46語でh=0、t=0の49語でh=1が23語。ゆえに前者で必ず消える形 H=(1+t)P3 とし、残り49語でのみP3を合成できる。Cもtも量子値であり、頻度に応じた無料の古典分岐とは扱わない。C=1では r=a+b、s=e=1+r、c=1+b、p=a(1+r)。**合成用断面と合否判定の全入力・全履歴は別**。

## 不成立から成功に移った条件

- D124：v′=v+k として (a,r,t,v′,x,y,w) で並列2積Z,Nを作り、必要ならpをXOR。h=δ+τN+Z(F+A(N+E))、δ,F,A,Eはアフィン、τは定数。2線形式の張る平面は整数マスク 0<i<j<(i XOR j) を1回ずつ使う。5,334選択をアフィン差で5,148にまとめ、Zのアフィン項込1,317,888候補。(1+Z)h の4次以下条件で25,312、Z=0での2次条件で6,916、Z=1での3次条件で1,159、Nの必要条件で852、最終N照合3,524件で該当なし。D125は未実行で、否定結果に含めない。
- D126：49語に絞り X=(a,r,v′,x,y,w)、P1=L1 L2+αp、P2=L3 L4+E、P3=F+ℓP2。L1,L2はX上の線形、L3,L4,ℓは(X,P1)上、ℓは定数シフト可、E,Fは(X,P1,p)上のアフィン。P1の1,302選択→アフィン差で1,212。hの3次必要条件で449、ℓ=0でのF可解620組、ℓ=1での二次条件100組。L3,L4の各2,667平面で該当なし。
- D127：P1の加算とE,Fに**既払いk**を許した。P1の2,604選択→2,240、同じ順に1,144→1,644組→149組→kを使う式256件（ラベル数、異なる回路数ではない）。k=ywはt=0の49語では二次。ℓ=0でh=F、ℓ=1でh+L3 L4=E+Fの二つの線形方程式からE,Fを求めた。最初の式は次のもの。

```text
q26←v′、b1354=1のときq9←k、HMR q14 b1768
q7=p
q23=P1=(r+v′)(r+x)+p
q9=P2=k+(a+y)(a+r+P1)+r+v′
q15=P3=1+a+r+(a+v′+w)P2
q30=H=(1+t)P3
q14=D, q7←p+R(a+b+R+H)
```

親L23969–24025はq15の代わりにq14を使い、Dとq7を従来のb5977,b1381で消去。q30の結果b1382への補正は(1+t)P3のCZ。続けてq15をb1356、q9をb1357、q23をb1767で消す。P2の補正に必要なkは (y+t)(t+w) のCZ、P1のpはabのCZで済む。各積の測定後に必要な因子が実線に残ることが重要。HMRの呼出し順は変わるので、同じ順番の乱数列を固定して同一とは言わず、各結果ラベルを対応させた全履歴の恒等式を使う。

D127aは最終CXの向きを誤った。x入力=1かつ全測定0でq8,q20,q35に差が出たため、位相だけ一致しても棄却。実KMBを別途KMXに書き戻し、L24084 は `CX q20 q35`、L24085 は `CX q20 q8` と確認し、D127bではq35=t、q20=w、q8=y+t+w、q26=v′+r+wとした。

## 全回路の判定

変更部の前後を含む親L22931–24086について、入力xの各ビットを全合法入力を並べたビット列、測定結果を独立な形式変数とする。XORは同じ単項式の係数をXOR、積は変数集合の和集合、係数はAND。条件付き更新は差分にガードを掛け、HMRは該当時だけ符号に測定値×消去前の関数を加算し、線を0にする。両側で全36線、古典6,112ビット、相対位相の差はいずれも0。変更範囲の一般角0、他の命令は同じ。実行回数に効く b325,b331,b1315,b1354,b1382,b2147 の生履歴について、当該大区間の平均229/16→455/32。L23110–23134の古典分岐 b6101 の確率3/8、その中のb1354とb1382がともに1の確率1/4。よって全体の差−3/32は親のL24043の寄与に一致する。b6102はq23が前段から占有されるため、このパッチをそのまま適用できない。

別検査：KickMix 1.0.0、65,536件、NumPy default_rng(1453)、simulator seed=175、先頭4,096・既存射影1,038・末尾256を含む同じパネルSHA-256 `f0fd11ccabbb937a690cfc78394e0d9dd97d945f778ac78146901fe6939de8e4`。親→子の実測paidは1,391.9285278320312→1,391.83544921875、Tはいずれも5.992950439453125。データ、作業線、位相の差0。

## 単体の再生成コード

以下を reproduce.py に保存し、手元にある上記SHAの親を strict_d19i.kmb とする。KickMix 1.0.0、Python 3.12.16。既存の子は上書きしない。別読み戻しで同一命令列を確認した。

```python
from pathlib import Path
from hashlib import sha256
import kickmix as km
src=Path("strict_d19i.kmb")
dest=Path("strict_d127b.kmb")
assert sha256(src.read_bytes()).hexdigest()=="bd33a6d3e79f34871095017bd8af452a60fbd4ed3ed39869e708a8c3fa7ca5bb"
d=[""]+str(km.Circuit.from_file(str(src))).splitlines()
assert d[24084:24086]==["CX q20 q35","CX q20 q8"]
def line(i,j):
 return d[i:j+1]
def guard(b,t):
 return [f'PUSH_CONDITION if b{b}']+t+['POP_CONDITION']
def ext(i,*v):return [f'CX q{j} q{i}' if j!=36 else f'X q{i}' for j in v]
def phase(i,j,v,w,t=None):
 C0=ext(i,*v)+ext(j,*w)
 return C0+([f'CCX q{i} q{j} q{t}']if t!=None else [f'CZ q{i} q{j}'])+C0[::-1]
def stage():
 # v'=q26=v+k, k copied to q9 only when b1354. q14 is now spare.
 kc=phase(8,20,[35],[35])
 seed=ext(26,14)+['CX q14 q9 if b1354','HMR q14 b1768']+guard(1768,kc)
 # q7=p, q23=P1, q9=P2, q15=P3, q30=H, q14=D.
 p1=(26,12,[16],[16])
 p2=(8,16,[1],[1,23])
 p3=(20,9,[1,26],[])
 h=(35,15,[36],[])
 cf=line(23922,23926)+phase(*p1,23)+ext(23,7)+phase(*p2,9)+ext(9,26,16)+phase(*p3,15)+ext(15,36,1,16)+phase(*h,30)
 cf+=[ln.replace('q15','q14')for ln in line(23969,24025)]
 cf+=['HMR q30 b1382']+guard(1382,phase(*h))
 cf+=['HMR q15 b1356']+guard(1356,phase(*p3)+['NEG','Z q1','Z q16'])
 cf+=['HMR q9 b1357']+guard(1357,phase(*p2)+kc+['Z q26','Z q16'])
 cf+=['HMR q23 b1767']+guard(1767,phase(*p1)+['CZ q1 q18'])
 return seed+guard(1354,cf)+ext(8,35,20)+ext(26,16,20)
patch=stage()
assert len(patch)==147
assert sha256(("\n".join(patch)+"\n").encode()).hexdigest()=="f1f85227a9440941fb40ca20351836c6087cac2f2431a311277696f51ac583f4"
c=km.Circuit("\n".join(d[1:23910]+patch+d[24086:])+"\n")
if not dest.exists():
    c.to_file(str(dest),format="kmb")
assert str(km.Circuit.from_file(str(dest)))==str(c)
assert sha256(dest.read_bytes()).hexdigest()=="f5c0dfdba2438f2251b896e266e176490f76b62f25c4d4536ec5edfa52b69c2b"
print(len(c),c.num_qubits,c.reaction_depth(),len(dest.read_bytes()))
```

## 実行記録

NumPy 2.3.5、Python 3.12.16。探索部は乱数なし。試験ごとに独立実行、PID6、nativeはPID5。D127aはガードで停止し実KMBを出力せず、D127bを両salt後に採用。試験スクリプトの識別子、原票は別保管。単体再生成には上記のみを使える。

```sh
export PYTHONPATH=vendor OPENBLAS_NUM_THREADS=1
for i in 124 126 127 127b; do nice -n 17 python -Bu strict_d${i}.py; done
nice -n 17 python -Bu strict_d127native.py strict_d127b.kmb strict_d19i.kmb "$verifier_dir"
```

|版|Python SHA-256|wall/CPU秒|
|---|---|---:|
|124|65fabed6691632540d54595b673768d410aa1e4aa44f1c0e783ce738fad47be5|4.178/4.173|
|126|efbfd6e2fae9445cbc1c0f910050d0279ca8743bea8b288093047371e25475a3|1.783/1.780|
|127|2a7a7a6cb7da5ed1e82a3ca82a12dd8d54123d21f332570630edb2a7b3ee960a|3.565/3.564|
|127a|3a414d2337c66309dd67653efc62189e36214f1434efbfb65c7ae7aa883f4bbe|2.982/2.981|
|127b|3aaa318aa7d0f8049b345bcda9f80dce46f38ca6ef28b31b11ca532e04012d3c|2.505/2.504|
|127native|c5eb04bc440f79576dbca0fe424faf6f33a5c660fb7fc7a8a7d1482daa69a4e8|2.347/2.346|

```
3be7fba44c909cc565225de0dc7b64b382db64c9373305533c1ff1cd1d0871a9 strict_d124.jsonl
c15bd4770bce6a661e23a595acc804855ac987d8cc561e5bccf8e4d9b90b431a strict_d126.jsonl
025fe7709f18b8e6991b0bad2482f46cf8ec73364972626f0ce56268b25608df strict_d127.jsonl
747cf819f9fed3c16f2ca8ea4e5c42b0d3810ec0f7e8e948caf7394af51e516c strict_d127a.jsonl
d1d9985e20e0841818f3edc32ca1ff561e282b1852cd0bc2b8e22442e01bb300 strict_d127b.jsonl
2cd42e9729dfc7072fb95e71f5166379e78da70030d0f8c6a2097f8925492cb8 strict_d127native.jsonl
```

## 公式検証完了、提出作業なし

同じ実KMBのSHAを検証器の自己SHAで照合。既存の公式検証器 `ddef520dec6b68d1cf0a6f328ddd36d79eb84570b9192cf3f7acaf073f06733a` の各バッチを保存・再開する既存ディスパッチャ `e33ade6e8ce0de28c8828544fb98dacd9b26e735fd5b7aedc23ebaeb18557c0e` を使用。計算式・乱数種・ゲート・判定条件は変更しない。既定saltは空文字列。4ワーカーを低優先度で順次二系列、各583/583チャンク。全3,133,452入力×64ショット×2、計401,081,856ショット。シェルPID2、exit 0。CPU秒はこのランナでは未計測。下表の経過は各系列のチャンク処理時間。

|salt|判定|shots|実測paid|実測費用|実測T|経過秒|
|---|---|---:|---:|---:|---:|---:|
|default|PASS|200,540,928|1391.8435853852236|58650.6373434141|5.999979266077795|293.62|
|notebook|PASS|200,540,928|1391.8449299835693|58650.68475803462|5.999869163864645|313.87|

最大paid 1,484。両者とも最悪の入力716、許容誤差に対する比 0.9985689384124458、rotation_eps 3.034714522048628e-13。前掲の親も両系列で実測paid・費用がこの子より高い。この結果は同条件での検証であり、公開順位の更新ではない。

```sh
# 同じSHA、バッチ・shots・saltのときだけ既存チャンクを再利用する。正常完了済みなので再走不要。
nice -n 17 env MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -Bu d11_certify.py strict_d127b.kmb "$verifier_dir" --shots 64 --batch 5376 --workers 4 --salts default notebook
```

```
e12a0d5db87d35e4047776059c5b33723a1745f8d1d8a721b300117ad03ca199  default-64-chunks.jsonl
6d476b58b9cee1af75002f9d10122b07f772ba0bc0a8c135a69daf5f5044d642  default64.json
c721ea1440e6ee791b725068820297db11324c144aa5a6afcdd81d580b275000  notebook-64-chunks.jsonl
4f802cf6c035b8035ceb4f8901d14fff6bd67f062186870bc210969f8cca9652  notebook64.json
```

チャンク原票のハッシュは到着順を含むので別環境の合否は順序を除いて比較する。次に別枝のL23552で既にq23を占める積をどう使うかを調べる。単に同じ147命令を移すと追加1積が必要なため採用しない。
