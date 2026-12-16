# D246–D256｜上位商3行に同じ積を供給する。36本目と37本目を取り違えない

**比較親：[D193 の実命令と両salt原票](https://github.com/corcondor/gvqcc/blob/e1cb722adf64fd12b44690e302e95e7ecd2093d1/research/invsqrt-astra-notes/2026-12-16-f645cb0c-d187-d193-controlled-lane-ja.md)**。KMB SHA-256 `f645cb0c6e62aa292a882d8f3cb516e2b0807096f705940e324e795c88835000`、36Q、期待 1391.71875 paid、33一般角、期待費用 58646.143456。保存原票の実費は default 58646.15002252169、notebook 58646.147520987426、両方PASS。親を再走していない。

本稿の減少は**幅を1本余分に許した区間**に限る。36Qの全回路改善は0。新規の公式実行、提出はなし。L番号は親のKMXで宣言込み1始まり、区間は半開、@L はその命令の直前。

## 1. 一次資料・近傍の案と切替条件

- [KickMix §II.1, §III.1.3](https://arxiv.org/html/2610.23832v2#S3.SS1.SSS3)：HMRの符号と古典制御を保存する。比較は回路幅を掛けた費用であり、局所のCCX数ではない。
- [Tensor Decomposition for Non-Clifford Gate Minimization v2 Fig.2–3](https://arxiv.org/html/2602.15285v2)：基底変更で同じ平面の余分な低次項をアフィン項側へ戻す。この区間は蓄積先が次の算術入力を動かす。CNOT+CCZ層の同値だけでCCXの書換えやHMR越しの同値は主張しない。
- [ATG §17.2 Fig.5](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L6108-L6145)：同じ関数をどの座標に置きどこで返すか、という問題設定を借りる。幾何価格の数値をpaidに置換していない。
- [#652 実差分](https://github.com/corcondor/gvqcc/pull/652/files)・固定 [JointSyndrome.lean](https://github.com/corcondor/gvqcc/blob/fe718208437bf78b64b3d25756a9064e21b6c610/research/invsqrt_joint_measurement_syndrome/JointSyndrome.lean) の `dual_coin_transport`、[rebuild.py](https://github.com/corcondor/gvqcc/blob/fe718208437bf78b64b3d25756a9064e21b6c610/research/invsqrt_joint_measurement_syndrome/rebuild.py)、[receipt.json](https://github.com/corcondor/gvqcc/blob/fe718208437bf78b64b3d25756a9064e21b6c610/research/invsqrt_joint_measurement_syndrome/receipt.json)。旧親では2測定を終えてから古典側を m←m⊕n として (m⊕n)f ⊕ n(f⊕g)=mf⊕ng を使える。原票は 1432.75→1432.75、native/officialとも未実行。D193のb290をb1701等で遡って補正することは認めない。古典ラベルの対応は恒等とし各HMR直後に同じ位置のZ/CZで払う。q7の全消去はL7333で x=116382 と116624が衝突するので、q7を保ったまま生成式を変える。
- [D238–241](https://github.com/corcondor/gvqcc/blob/51eeda1b9623af3f923a19915617152dc721e533/research/invsqrt-astra-notes/2026-12-16-f645cb0c-d238-d241-opposing-differences-ja.md)：他の線を固定したときに限り同じ状態への衝突を不可能証明に使える。別の座標も変更できる合成は排除しない。

## 2. 実命令から作った出力契約

旧D19iの該当PCとD193は同じ。[6395,7629) はCCX 94、CCZ 0。末端のL7629 `CCX q27 q21 q24` も含めると95。平方や三乗と一括で呼ばず、ここでは上位商の切替を抽出した。

|i|j..k|Zの到達状態数（/64）|二次・三次・四次評価行列の階数|親の商更新積数|
|---|---|---:|---|---:|
|0|7296..7333|43|21,36,42|3|
|1|7394..7416|45|22,41,45|3|
|2|7488..7513|45|22,42,45|3|
|3|7592..7650|47|22,41,47|4|

Z=(q1,q14,q15,q18,q34,q7)@j。F_i=q24@j ⊕ q24@k、最初だけさらに q21@7296 をXOR。L7300..7316で q21 は q24 を含む17線に書かれ、L7317にHMR q21 b290。この別用途を削ってはいない。4出力ともZ上で最低4次。従って、Zと定数だけを入力にして無料をアフィン配線に限れば、2つの二入力積では3次までなので足りない。

D246は、3行をまたいで値が不変な先頭5線だけで補助積Gを一度作る。独立2形式の組はGL(2,2)で同一視し (31·30)/6=155 面。各行で

    R = u v
    F_i = ℓ ⊕ W (B ⊕ R)

（u,v,W,B,ℓ は Z,G のアフィン式）または並列2積を判定。3行を同時に満たしたのは次の3面。

1. q14·q15
2. q15·(q1⊕q14⊕q18)
3. (q1⊕q14⊕q15)·(q1⊕q18)

D249の実配置：L7300..7317を先に実行、追加q36にGを書き込む。Rは各行q27、W(B⊕R)はq24へ直書き。b1701,b1703,b1705で測定したRは直後のCZで、最後のGはb1706のCZで消す。ゼロのq21へのHMR b1702,b1704を残し、b290を含む全ラベルと履歴を揃えた。独立な測定ビットの多項式の各係数を3,133,452入力のビット列で持ち、旧新の全線・古典・符号・角度を比較。3案とも差ゼロ。中間2行の加算部を含む [7296,7513) は22→20 paid。**37Qなら同じ角度でも (58646.143456/36−2)·37=60201.202996 で高い**。追加線を無償扱いしていない。

### 区間生成器

Python 3.12、kickmix 1.0.0。下を `diag249.py` として `python -B diag249.py parent.kmb`。親のKMBは別途必要。未採用のため区間テキストのSHAだけを出す。追加q36は物理的に37本目。このコードは生成器であって全称証明器ではない。

```python
import sys,hashlib,kickmix as km
p=sys.argv[1]
assert hashlib.sha256(open(p,'rb').read()).hexdigest()=='f645cb0c6e62aa292a882d8f3cb516e2b0807096f705940e324e795c88835000'
d=['']+str(km.Circuit.from_file(p)).splitlines()
T0=[7296,7394,7488];T1=[7333,7416,7513];ids=[1,14,15,18,34,7]
SOLS={'(2, 4)': {'7296': ['ser', 33, 77, 6, 128, 3], '7394': ['ser', 39, 69, 19, 0, 142], '7488': ['ser', 9, 33, 135, 10, 130]}, '(4, 11)': {'7296': ['ser', 10, 38, 146, 74, 3], '7394': ['ser', 39, 69, 19, 8, 134], '7488': ['ser', 9, 37, 143, 2, 138]}, '(7, 9)': {'7296': ['ser', 8, 37, 136, 20, 3], '7394': ['ser', 32, 69, 5, 130, 6], '7488': ['ser', 15, 32, 212, 78, 76]}}
def loc(z):
 while z:
  b=z&-z;yield b.bit_length()-1;z^=b
def direct(i,u,v,typ,qs,a=None,bit=None):
 # actual linear CNOT pivot pair including constant
 Q1=[x for x in loc(u>>1)];pivot=Q1[0]
 q,r=qs[pivot],None
 direct1=[f'CX q{qs[b]} q{q}' for b in Q1[1:]]+([f'X q{q}']if u&1 else [])
 if v>>(pivot+1)&1:v^=u^(1<<(pivot+1))
 ix=[x for x in loc(v>>1) if x!=pivot]
 assert ix,(u,v,typ)
 idx=ix[0];r=qs[idx]
 direct2=[f'CX q{qs[b]} q{r}'for b in loc(v>>1)if b!=idx]+([f'X q{r}']if v&1 else [])
 t=direct1+direct2
 if typ=='phase':post=[f'CZ q{q} q{r} if b{bit}']
 else:post=[f'CCX q{q} q{r} q{a}']
 return t+post+t[::-1]
def row(spec,H,bit):
 qs=ids+[H,27];g,a,b,c,e,t=spec;assert g=='ser';return direct(0,2*a,2*b,'prod',qs,27)+direct(0,c,e^256,'prod',qs,24)+([f'X q24']if t&1 else[])+[f'CX q{qs[p]} q24'for p in loc(t>>1)]+[f'HMR q27 b{bit}']+direct(0,a*2,b*2,'phase',qs,bit=bit)
def proposal(s,H=36):
 a,b=s
 C=SOLS[str((a,b))];qs=ids[:5]
 first=d[7300:7318]+direct(0,a*2,b*2,'prod',qs,H)
 out=[]
 for k,bit in enumerate([1701,1703,1705]):
  j=T0[k];t=T1[k];out+=row(C[str(j)],H,bit)
  if k<2:out+=[f'HMR q21 b{bit+1}']+(['X q7','CX q1 q7']if k==1 else[])+d[t:T0[k+1]]
  else:out+=[f'HMR q{H} b1706']+direct(0,2*a,2*b,'phase',qs,bit=1706)
 return first+out

def sig(lines):return hashlib.sha256(('\n'.join(lines)+'\n').encode()).hexdigest()
print('parent',sig(d[7296:7513]))
for h in [(2,4),(4,11),(7,9)]:
 rows=proposal(h)
 print(h,sig(rows),sum(t.startswith('CCX ') for t in rows))
```

再生成・独立読戻しの区間SHA（改行LF・末尾改行あり）：

```
parent b18147874dfa89595c7eb2d136ffd5d17a63d40553b94e9a532d4e64b24cf28f
(2,4) 4ed40871ede96fe7669d7ed92d3d0594cc5a12338db4b7fb9ae49e9aadeffa8a
(4,11) 79de5e17ea5f2245bae7f25fb15c4cafb011a260766a0550f8ed7ac26363f855
(7,9) 6897abf7601959d278a1f15f6a55b0f46b245cb48d41108316457b1948da45e2
```

## 3. 36Qの制約を加えると何が壊れるか

|試験|外した仮定／具体命令|判定、次に変える条件|
|---|---|---|
|D247–248|q7←q7⊕G、または上位6線に同一の積をずらす可逆変換。|5入力上の二次斉次部1023種、1積の可逆シア2170種。2行以上で2積直書きが揃わない。同じ置き場所の増量はしない。|
|D249–251|L7318以降接触しない17線の1本を空ける。|L7333の他35線への射影が単射なのは q22,31 だけ。両方とも値そのものの復元を外し、最初に読む積だけ直書きしても下記の矛盾。|
|D252|q7の消去、または q7⊕G を保ち他の因子も併用。|q7消去でL7333に266組の衝突。最初の x=116382/116624、L7416でも同じ、L7513は74483/74656。上位5変数の積を q7 に重ねるだけの方式も除外。|
|D253|最終CCXと商を3積で共同生成。|L7276と最初の商を8入力53状態の同じ境界で作ると商は最低5次（3積では不可）。L7376,7467は75,77状態で4次だが、旧q7更新値を基本出力として与えても、初積10795平面＋最後の1積に一致なし。|
|D254|L7276 `CCX q34 q15 q7` とL7376 `CCX q14 q9 q7` の第1因子へ q1 を追加。|差 q1·q15@7276 ⊕ q1·q9@7376 は x=3 で初めて非零（全710690入力）。前後各々の因子・上位5線・2本の桁 XOR を基底にしても、次の既払い積の変更で返せる非零商は (7276,7376),(7376,7467),(7467,7571)で0,1,0。中央の代表1件も2積に落ちず。この辞書限定。|
|D255|前段のHMR直前、q27,q21を含む全生存アフィン値を許す。|L7380でF1の二次空間の階数662。hF1 が二次となる非零アフィン h は q14 のみ。しかし q14=0 で二次階数622→623。2積では不可。|
|D256|q7をそのままに、任意の非空の未使用線XORを使う。|下記のファイバー証人で 2^17−1 通りを同時棄却。さらに別の同時読出しを許すときは判定をやり直す。|

**D251 と D255 の必要条件。** 2入力積2回でデータを書けば、並列2積なら高々二次、直列で三次成分があるなら F=ℓ⊕w(B⊕uv)（小文字とBはアフィン）に整理できる。従って h=1⊕w は非零、hF は二次以下、さらに h=0 に制限した F も二次以下。ここでは量子ビットの条件を測っていない。二つの評価集合を代数的に検査しただけ。

q22,31を読まない案で初めて必要になるのは K=ab⊕(a⊕b)t。q22なら t=q22⊕q10、a=q35,b=q32、L8343のCCXからL8353のb403へ。q31なら t=q31⊕q5、a=q35,b=q22、L8416からL8426のb410へ。それぞれ未供給のままなら x=1 が反例。L7513から該当加算直前までの他線アフィン値と上記3種類のG・Rまで同時に与える緩和でも、候補 h は1⊕a⊕b のみ。a⊕b=1 で q22 は8210点上で階数7648→7649。q31 は8118点では二次に見えたが13291点で8674→8675。抽出は 1..4096 と NumPy default_rng(202612167296) の [4097,3133452] から12288点（後者の拡張では22528点）、重複あり。部分集合の矛盾なので全域解の不存在に使えるが、標本一致を全域の同値には使っていない。

D255 は 1..4096 と 4097+317k（k≥0、合法範囲）の13968入力。L7380直前の全36線＋定数の張る空間をVとし、[V, V·V, F1·V] の依存式から h を取る。順に消去したとき最初に得る300点の双対証人は最大 x=1210。L7333–7394の全時刻を同時に使える緩和でも唯一の h がどちらかの必要条件で落ちる。他のガード・測定を変えて発火を分けた場合は別モデル。実行時にPUSH単独行L7472の辞書を誤参照したため、その先の未検査部分はPUSH/POPの制御行を除いて継続。エラーを棄却数に含めていない。

## 4. D256：17線から1本を借りても働かない理由

実験の問い：**元の値を消さず、未接触のどれか1本あるいはそのXOR T にGを重ね、H=T⊕Gを補助値として各Fを2積で書けないか。** T を作るアフィン配線、G の生成・返済まで無料に緩和した必要条件を先に試した。

    W=[0,2,3,4,5,6,10,11,13,17,19,22,25,28,29,31,32] @L7318
    z=q1+2q14+4q15+8q18+16q34+32q7 @j （整数ラベル）
    D_z=span{W(x)⊕W(x₀) : Z(x)=Z(x₀)=z}

全 3,133,452 x で F0,1,2 の各43,45,45クラスの **全てで dim D_z=17**。この事実だけで任意の非零αについて T=α·W は、各zで両値を取る。G=G(z)をどの関数に変えても H=0 の上に全zが残る。もしFを(Z,H)の2積で書ければ、H=0に代入したZの三次式があるはずだが、次の各16点では全ての三次以下の平方自由単項式の和が0、Fの和は1。

```
F0: 2 3 4 5 8 9 14 15 32 33 38 39 42 43 44 45
F1: 0 2 4 6 24 26 28 30 40 42 44 46 48 50 52 54
F2: 4 6 12 14 21 23 29 31 32 34 40 42 49 51 57 59
```

この論法は、TのほかにWの別の方向を読める場合、または別時点のキャリーを共同生成する場合を除外しない。特に W の三次以上の相関がないとは言っていない。次はZだけを入力として固定せず、既払い積の生成と返済を別の後段観測に移す。

実行：既存環境1コア、Python 3.12、NumPy、KickMix 1.0.0。D246 2.90秒、D249 8.94秒、D251 29.72秒＋7.04秒、D254 1.21秒、D256 1.91秒（後者は射影・ランク検査込み、全回路合成や公式実行の速度ではない）。公開した上の区間生成器と、手元の実験ソースのハッシュを区別する。ここで確認したのは #652 の当該差分・原票と固定ノート、関連節・図であり、他の全PR・全論文や旧CIを通読・再実行したという意味ではない。新しいLean型検査も行っていない。

```
434a225495351a85210f3613ab641bf2bceecdae96e397566fb010fa0302156e  strict_d246.py
e8fc4fdc79dee6c1fc7cc772ae8d169eddf40e7caecfe625064ab40c9aa49894  strict_d247.py
56164b8bbcfbb60ea4a66cbe1511df7172e0bf288acb5b4bccf8d0b6cebc353c  strict_d248.py
66af69b48ec0558dfbf7ad9c5634668f3c3c4a9ed2705af06c33a29e42b0d327  strict_d249.py
ac79a50a12963cce20610f3f640306b86096af8e6f81e23499ac2eb44260015a  strict_d250.py
37ada2e6faa6f13b5e975569996bbffc5dc285e99be6e5621383b94cdcd85c81  strict_d251.py
4b5f28f5db5e8d4fe6585b4f361441316171b47335a9708b3b332c8de2732b09  strict_d251b.py
1fdd37cb2f1ce275eda213302292ea0a2c53aa99467e99edab80658ac62d673d  strict_d252.py
f3c2693375cba6e7f685a3862928b039c75dd6e78ce2ed86a0bf12fbf5b534ff  strict_d253.py
63939028b748b706ccec5c0cf2c5a47cf280087f129efeaae7ec8b51140d53f1  strict_d254.py
f9d9f8f7d76b5c0c0180707b97013a435900ecfa5ef2c0b722ae5a5cc1f6814a  strict_d255.py
4fb978dcf37c7ff07af64f0d4c74d9b57dfcd713f059f192c9ef86d77cb5afa4  strict_d255b.py
337a4a70f0b66aee09836dde01c94fb2141566446c6af82c266ed9621334ff77  strict_d256.py
```
