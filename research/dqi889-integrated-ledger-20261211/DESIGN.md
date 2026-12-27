# 889Q DQIの短縮経路で復号・位相・逆計算を共有する設計
生の70症候をロケータと残差に可逆変換し、その状態から公開マスクの位相を付与して症候を復元します。開発対象は `61c77130` の短縮系統です。このDraftは設計と[機械可読台帳](ledger.json)を提供します。新規全KMB（KickMixの回路バイナリ）の生成、Native KickMixによる新規回路の実行、公式検証はいずれも未実施です。第一段階は同一の候補で889量子ビット以下、公式 `default` と `notebook-verification` の**それぞれ**で平均実行paidが315,000未満、各102,400ショットで全誤り0です。次の目標は両saltで285,000以下です。 [現行方針][agents]

## 確認した回路と再利用する部品

paidは検証器が数えるToffoli相当命令の費用です。台帳の `static_paid` はバイナリ内の静的個数、`executed_paid_per_shot` は実行時の1ショット当たりの費用です。CCX個数、古典有限体乗算数、公式採点値も個別に記録します。台帳ではGitのベース・ヘッド、親KMB、候補KMBのハッシュを別々に参照します。`null` は値が未確認か、その記録に適用できないことを示します。理由は隣接する説明に記載します。

| 確認対象 | 確認結果と適用範囲 |
|---|---|
| 現行889Q短縮版 `61c77130` | 非圧縮SHA-256は `61c7713015369f36f30b464253113cb68a5405c0d5a75efe8926db049ac82f85`。確認した保存済み公式800バッチの集計原票では、defaultは平均284,658.62703125 paid／位相7,034件、notebookは284,640.03322265625 paid／位相7,067件。位相誤りの12,001件は5,176 paidの最短帯、2,100件は中間帯の重み35です。帯は原票の事後集計です。回路内の分岐は保存された命令・条件スタックで同定します。再構成記録と原票は確認済みで、この作業では同SHAの実バイナリを再取得していません。 [公式集計原票を含む再構築ZIP][parentzip] · [重み・費用帯別の再集計][hankel] |
| 889Qの後続研究 | 70語を保つPadéのCPU版は702件で一致しました。固定次数列の物理版は抽出往復だけで1,151,580 paidで、強制次数落ち64件中32件の位相が誤りました。V2では889Qで全テープを生成しましたが、920,529実行paidと位相退行が残りました。最新の二剰余類Loewnerでは、生症候の基底変換と最初のピボット、右側35係数からロケータ・分子を生成する末尾を実KMBで確認しています。一般再帰の中間部と競技マスク位相は未接続です。時間・空間の別研究ではPadéの局所部品と次数2の全オラクルでCIが成功しています。 [詰め込みPadé][packed] · [V2][packed-v2] · [BMのCI][bm] · [Loewnerの物理計測][loewner-physical] · [次数2の実KMB検証][time-space] |
| #672のCIと実原票 | PRヘッド `6483963a`、Actionsがチェックアウトしたマージ参照 `f071455b`。対象3ワークフロー・5ジョブの成功を確認しました。#655の比較バイナリと#672のバイナリを成果物ZIPから読み出し、ZIPと非圧縮KMBのSHA-256を照合しました。測定は900Qの固定次数列の位相段です。詳細は下記と台帳に記載します。 [#672の実行][ci672] · [#655の比較実行][ci655] · [解析ツールの実行][cianalysis] |
| 900Q位相研究の最新確認点 | 研究枝の確認時点の先端は `80a63939`（2026-12-11 17:59 JST）です。`cb13a9ca` は平方根座標への変換を4,026点に接続しました。同一1,024入力では親子とも平均315,770.99414 paidで、公式defaultに復元誤り3件が残ります。剰余による根走査の省略は480件の代数照合です。先端の `a88fc6e2` は13個の42-CCX積を置き換えた物理結果で、同一入力でのpaid差は0、公式はdefaultに復元1件、notebookに位相1件です。 [平方根留数][wronskian] · [剰余の研究][phase-study] · [半次数カラツバ実測][karatsuba] |
| 高費用の比較回路 | 889Qの `6ebfd9a4` は両salt各102,400ショットで記録された6軸の誤りが0、平均は約334,134／334,134 paidです。正解比較に使えます。`def25a7d` は別の短縮派生で、再生成・公式先頭のNative試験までの記録があります。NORMAL走査には非線形仕事を省いたダミー列が確認され、強制NORMALの512件中254件で位相が誤りました。この診断を `61c77130` の最短帯の原因と同一視する根拠はありません。 [正解比較][reference] · [再生成とNative原票][def25] · [NORMALの物理監査][dummy] |

根の走査、三角積、逆元は同じ演算を複数の研究で扱っています。後継への切替は、入力の係数順・基底、使用する物理線、復元する状態、測定で生じる位相を照合して決めます。以下は台帳で関連付けた実装の候補です。

| 作業 | 引き継ぐ実装と使い分け |
|---|---|
| 可変次数での復号 | #303の可変付値と詰め込み除算を用います。#338の特異Hankel残差・階数条件は検査用に使います。#661の射影衝突と固定次数列の反例を回帰に固定します。70語を104語以上へ展開する方式や、古典側に入力依存の次数列を渡す方式は費用・幅・実行条件の審査で除外します。 [#303][p303] · [#338][p338] · [#661][p661] |
| 三角積・共通除算 | #213のモニック鍵方程式と#394の三角更新はどちらも147体積・6,174 CCXですが、線と演算順が異なります。後退転置、または前進三角更新のどちらに一致するかを切断面で決めます。#326→#329→#333→#335の順に、奇数次数の戻し、商の保存、交互配置、非単位GCDと偶数次数を引き継ぎます。 [#213][p213] · [#394][p394] · [#326][p326] · [#329][p329] · [#333][p333] · [#335][p335] |
| 共通ピボットと位相 | 構造の一致する箇所で#669の2右辺と終端随伴行列、#671の3積と隅の補正、#672の最後まで保持する射影係数を使います。#665の625,991→624,299と#671の624,299→613,127は実験用の897Q全回路の測定で、広い入力群の位相誤りが残ります。#673の2走査と#676の固定次数版は、位相の接続方法と失敗反例を引き継ぎます。 [#665][p665] · [#669][p669] · [#671][p671] · [#672][p672] · [#673][p673] · [#676][p676] |
| 位相の最終作用 | #308で0 paidだったのは公開済みの双対係数からの局所縮約です。#438の剰余式と#444の汚れた係数線での位相作用を利用し、独立の誤り振幅列を作りません。#444の34,429 paidは分解済み因子と変換済みマスクが前提です。#246と#655の走査は振幅を出力レジスタへ置かない方式の参照です。 [#308][p308] · [#438][p438] · [#444][p444] · [#246][p246] · [#655][p655] |

### #672で確定した検証範囲

`Deferred projective Euclid stage` の[実行ログ][job672]と[成果物][art672]で、変換・走査・逆変換は120,540 + 45,045 + 120,540 = **286,125 paid**、29,783,035命令、70,005 HMRです。HMRは量子線の測定とリセットを行う命令です。成果物の `deferred_stage.kmb` はSHA-256 `81810f1d0b58fda73389ce03ae221a1654cc2b5342a76128a34421ce6e180d88`。独立C++で64件、Native KickMix 1.0.0で同じ64件を初期測定seed 37と217で検証しています。比較対象の[#655成果物][art655]も同じfixtureのハッシュで、900Q、300,717 paid。局所Lean監査は剰余合同式と費用式を対象とし、解析ツールの成功は同じ全回路の検証を追加するものではありません。 [Leanジョブ][lean672] · [解析ツール原票][artanalysis]

ここでの入力は、モニックで平方因子を持たない次数35のロケータと分子です。重み0〜35を含むfixtureも固定Euclid次数列 `[16,…,0]` に適合するように作られています。#676で次数列を制限しない入力では256実行中66件の復元誤りが残りました。生の70症候への接続と一般入力での公式判定は依然として未検証です。 [入出力の定義][p655] · [固定次数列の反例][p661] · [未選別入力の原票][p676]

## 提案する物理インターフェース

DQI（Decoded Quantum Interferometry）の外部契約は、有限体 $K=\mathrm{GF}(2^{12})$、多項式基底 `0x1053` で $S_j=\sum_a e_a a^{j+1}$（$j=0,\ldots,69$）。支持は相異なる非零元を最大35個、振幅 $e_a$ は支持上で非零とします。公開マスク `E_k` は検証器の順番 $a=\alpha^k$ で並ぶ4,095個の12ビット語です。求める作用は、マスクが定めるビット内積の符号を掛け、全70症候を復元することです。新規バイナリの量子・古典レジスタ名とビット順を検証器と照合します。 [公式検証器][verifier]

提案するABIは、各中間値をどの物理線に置いて次の処理に渡すかを定めます。下表は**候補の割付**です。既存バイナリの区間に差し込む際は、対象のSHA、命令切断位置、各線の生存区間とクリーン状態を添付し、対応する区間の入出力を確認します。

| 量子・古典線 | 入口 | 復号後・位相直前 |
|---|---|---|
| `q0..419` | `S0..S34`、1語12ビット | ロケータ $P_0,\ldots,P_{d-1}$、残りは0。モニックな先頭係数は暗黙。 |
| `q420..839` | `S35..S69`、1語12ビット | 重み付き残差分子 $N_0,\ldots,N_{d-1}$、残りは0。走査方式でのみ $V=N/(P')\bmod P$ に可逆更新。 |
| `q840..851` | 0 | 射影係数 $g$ を保持。位相作用が終わるまで、または保持した係数から復元可能な区間まで使用。 |
| `q852..863`、`q864..875` | 0 | 逆元のXOR先 `I` と積の一時語 `T`。消去と借用を区間ごとに記録。 |
| `q876..881`、`q882..887`、`q888` | 0 | 次数または走査位置の6ビット、次数差または境界の6ビット、保留中の述語1ビット。次数差の6ビットはPadéの半長35以内に限定。 |
| `b0..49139`、`b49140..` | 公開マスク、その他0 | 公開マスクの基底変換は復元。後続領域は測定結果と一時古典演算に使い、結果返却時に消去。 |

上限は840データ線と49作業線です。重み35ではデータ線に空き係数がありません。例えば21クリーン線を使う#655の逆元XORは、次数・境界を保持したまま $g$（12線）と `I`（12線）を同時に保つと枠を超えます。ロケータまたは保存済み商から再導出できる時点で2種類のメタデータを先に逆計算し、`q864..884` を逆元の作業線に使います。逆元の作業線を消去した後、必要なメタデータを復元します。再導出できない区間の候補は、V2で用いた12作業ビット・87 paidの逆元です。入力・出力先と退役前縁が重ならないことを照合してから使います。走査では#655の11作業線を `q852..862` に写し、射影係数の線は借用しません。#669の57線と#672の60線を丸ごと持ち込む構成は幅検査で落とします。 [逆元・入力配置][p655] · [射影係数の作業線][p672] · [#669の物理ABI][p669] · [コンパクト逆元][packed-v2]

## 演算順と正当性の不変量

### 1. 生症候を詰め込みPadéで可逆に変換する

$F(z)=\sum_{j<70}S_jz^j$ と置きます。合法入力に対し
$D(z)=\prod_a(1+az)$、$R(z)=[D F]\bmod z^{70}$ は $D(0)=1$、$\deg R<\deg D=d$ を満たします。相異なる非零支持と非零振幅から $\gcd(D,R)=1$ です。2候補を交差乗算すると差の次数は69以下で、下70係数が0なら差は0です。従って最小の対は一意で、$R/D\bmod z^{70}$ が生症候を再現します。重み0では $D=1,R=0$ と扱います。この段階で固定消去点に対応する残差だけを残すと、#661のように相異なる合法入力が衝突します。 [#303のPadé][p303] · [#661の合法衝突][p661] · [70語の再構成][packed]

- 有効長 $2q$ の前縁で最初の非零の位置 $v<q$ と値 $a$ を求めます。$U=F/(az^v)$ の逆級数を計算し、$U^{-1}=H+z^{v+2}F'$、$H_0=1$ とします。`[0^v,a,H_1,…,H_(v+1)]` を元の $2(v+1)$ 語に残し、後ろの $2(q-v-1)$ 語を同じ処理に渡します。全ゼロの尾はその場で終端します。 [前縁の保存形式][packed]
- 末尾から戻り、次の対が $(D',R')$ なら $D=HD'+z^{v+2}R'$、$R=az^vD'$ を形成します。分母側を `[H_1,…,H_(v+1),R'_0,…]` と並べ、$D'_j H_{i-j}$ を係数 $i$ の**降順**でXOR加算します。これで低い方の元の $H$ を保持したまま同じ領域を更新できます。分子側の高い係数は $D'_j$ を $a$ でスケールします。逆変換では $v=\mathrm{ord}(R)$ と $a=R_v$ を取り出し、スケールを戻し、三角更新を昇順で打ち消します。
- 可変長の制御は、固定語位置を昇順に走査し、既に保存したフレームの長さから境界述語を求める方式を基準にします。逆向きの走査では未変更の先行フレームから同じ境界を再計算します。候補は分岐ごとに回路を複製せず、#303の中間積と#394の平衡な三角更新をまとめて適用します。大きな区間ではBMのブロック履歴復元を使って、保持した係数から複数段の商を再生できるか検査します。境界の計算・消去とブロック結合を含む物理スケジュールが未実装です。除数が零のときの除算部分は恒等操作へ拡張し、保持した入力からガードを再計算して解除します。 [大小の可変次数窓][p303] · [三角更新][p394] · [ブロック履歴][bm]
- 位相側へ渡す座標に、$P(X)=X^dD(1/X)$ と $N(X)=X^{d-1}R(1/X)$ をその場で並べ替えます。$N(a)=e_a aP'(a)$ です。各境界で転置の係数順と物理ビット順を検査します。半次数の処理へ進む前に、$P,N$ が元の70症候を一意に復元することと、残差を保持する各作業線が借用されていないことを確認します。

抽出のもう一つの実装候補は、二剰余類Loewnerの物理部品を再利用する経路です。35症候と評価値の可逆線形変換から、右側35点の行を階数1の係数で表し、その係数と次数を残します。既知の行列式により最上段の左側を組み立てず、既存の末尾でパディングを施したロケータと分子を片道10,316 paidで生成できます。末尾の測定は`q0..839` に係数を置き、49作業線を全て解放する局所ABIです。候補へは2つの係数バンクを交換し、次数を零点の多重度から復元し、両多項式に同じ零点パディングが掛かることを照合します。再帰中間部が未実装なので接続費を仮計上せず、同じ生症候からの順逆と競技マスク位相を出力できた時点でPadé経路と比較します。 [CPU段の概略][loewner] · [測定した物理末尾][loewner-physical]

### 2. 次数落ち・非単位GCDを保ち、2本の右辺を同じ演算で処理する

半次数の分割で $P=A^2+XB^2$ と $N=C^2+XE^2$ を使います。Frobenius平方根は固定の二元線形変換です。正しい平方因子なしの $P$ では $\gcd(A,B)=1$、$P'=B^2$ です。ただしEuclid途中のゼロピボット、次数落ち、パディングを含むドナー座標ではこの仮定を流用できません。#335の一般化を用い、$H=\gcd(A,B)$ をモニックにした各区間で、右辺 $p$ ごとに $\rho=p\bmod H$ と $\deg u<\deg B-\deg H$ を保存します。合同式
$A u=p+\rho \pmod B$ は、$A/H$ が $B/H$ と互いに素であることを使って解きます。逆向きに $p=\rho+Au\bmod B$ を復元でき、外側の商も保存してあれば元の語が戻ります。$\rho$ は次数が落ちた区間から退役する係数位置に残します。$H=1$ と $\rho=0$ はその区間で証明できる場合に使います。 [非単位GCDと残差][p335] · [半次数の代数][p326]

1. $B$ を法とする $A^{-1}C$ と $A^{-1}E$ の2右辺を同じ商列で処理します。$B$ が非零定数のときは定数でのスケールとして処理します。$A$ 側のピボットが零でも2×2の行列式が非零なら、#669と同じ型の随伴行列で2右辺を処理します。行列式も零なら#335の残差を保つ次数落ちへ進みます。空の右辺や零の先頭係数を非零として正規化しません。 [#329の商列][p329] · [#669の終端][p669] · [#335の次数落ち][p335]
2. 長方形の交差区間では#213/#394の転置補間を使います。2本の更新で入力が対になった区間には#671の3積を適用し、補間の隅に残る1項も加えます。走査版で得た商を $t,u$ とすると、$V'=F^2+XJ^2$ の各半分は $F=(C+At)/B+Xu$、$J=(E+Au)/B+t$ です。これで $N=B^2V'+P(t^2+Xu^2)$ となり、$V=V'\bmod P$ を得ます。#669そのものの第二右辺は公開マスクから作る双対ベクトルです。走査版の分子の奇数側と同じデータとして配線しません。 [2右辺の合同式][p326] · [転置積][p213] · [実KMBの三角積][p394] · [3積と隅の補正][p671]
3. #672の更新規約で同じ非零の射影係数 $g$ を2本に持たせ、$A u_g=g(p+\rho)\pmod B$ を保ちます。各再帰段では必要な高次の商だけを整列させ、最後の2右辺に共通の逆元を1回供給します。終端で同じ $g$ を復路まで保持します。作業語のHMRを使う場合は、測定結果 $m$ ごとの位相 $(-1)^{m\cdot\mathrm{old}}$ を、生存中のピボットと積を使う条件付きZ/CZで相殺します。未検証の汚れた線を測定して次数や分岐を選びません。履歴の各独立ビットについて補償が成り立つことを、代数とゲート列の両方で検査します。 [射影係数の規約][p672] · [測定と復元の共有][p669]

### 3. 公開マスクを既存の係数に作用させる

各公開語をトレース双対の $M(a)$ に写し、$C_{\mathrm{mask}}(a)=M(a)/a$ を補間します。補間の入力は公開マスクだけです。秘密のロケータ $P$ に依存する演算は回路内で行います。$d>0$ では正解位相の指数は

$$
\phi=\operatorname{Tr}\left([X^{d-1}]\bigl((C_{\mathrm{mask}}N)\bmod P\bigr)\right)
=\operatorname{Tr}\left(\sum_{j<d} (C_{\mathrm{mask}}\bmod P)_j S_j\right).
$$

左辺の係数はLagrange補間により $\sum_{P(a)=0}C_{\mathrm{mask}}(a)N(a)/P'(a)$ です。同じ式は有理関数 $C_{\mathrm{mask}}N/P$ の無限遠での $X^{-1}$ の係数として得られます。共通因子を含む一時表示では、分子と分母を同じ因子で変換し、分母の先頭係数を含めて計算します。平方根座標は公開マスクを同じ双対規約で変換したときだけ使います。 [#308の双対作用][p308] · [#438の剰余式][p438] · [平方根留数と共通因子][phase-study]

- **最初の全回路候補では走査を許容します。** 前段の $V$ を既存の係数線上で評価し、$P(a)=0$ の場所だけで $\operatorname{Tr}(C_{\mathrm{mask}}(a)V(a))$ を作用させます。#655の4,095点の走査順とHMR補償を参照します。各点に振幅や支持を保存する新規の出力線は設けません。#444の2根の直接作用は因子の物理対応とスケール証明がある区間で使えます。900Qの走査を引用する場合は作用の参照値に限り、候補の費用は別に計測します。 [逆元を含まない走査][p655] · [#444の因子と位相][p444]
- **走査を省く案は同じ係数配置で比較します。** 参照構成は $W\leftarrow N$ を同じ線で開始し、公開係数 $c_i$ ごとに $\operatorname{Tr}(c_i[X^{d-1}]W)$ を作用させ、$W\leftarrow XW\bmod P$ と更新します。真の $P$ は $X^{4095}-1$ を割るので、4,095回の更新で元の $N$ に戻ります。更新自体の逆は $P(0)\ne0$ から存在します。循環による復元はこの仮定を満たす区間に限ります。逐次更新は費用比較の参照です。候補では $4095=35\cdot117=3^2\cdot5\cdot7\cdot13$ を使い、公開係数を $C_{\mathrm{mask}}(X)=\sum_{r<35}X^r C_r(X^{35})$ に分けます。35項の双対作用をブロックごとに先に縮約し、変換の転置を分子側に適用します。単独の35語の双対ベクトルを追加で保持せず、ブロックを分子の同じ線へ作用させて戻します。密な任意マスクで走査より低費用になるかは未計測です。 [密なマスクの接続費用][phase-study] · [35点剰余類の参照][loewner]
- 既存の系統射影位相を保つ区間では、固定消去多項式 $G$ に対し $C_{\mathrm{mask}}=H_{\mathrm{pub}}+G K_{\mathrm{pub}}$ と公開側で分け、$N$ から差分だけを計算できます。$G$ の残差で元の支持が一意に定まるという仮定は置きません。#676の周期性で証明した一剰余類のガードを使う場合も、ガード外は本提案の同じ可変次数復号で処理します。公開マスクによる分岐と回路内の合法性述語の費用・位相を別々に検査します。 [差分位相の参照][residual] · [#676の部分領域][p676]

### 4. 同一の中間状態から逆計算する

位相処理後に同じ $P,V,g$（走査版）、または $P,N$（剰余版）が残ることを確認します。正規化、三角積、Euclidの商の整列を逆にたどり、元の $P,N$ に戻します。次に $D,R$ の係数順を戻し、Padéの逆で70症候を復元します。各HMRは逆回路用に導出した補償付きの命令列を使います。出力は入力症候と同じ840ビット、補助線は全て初期値、公開マスクも初期値です。最終位相のみ $\phi$ が残り、私用測定ビットの消去を検査します。局所の位相等価性だけでは中間状態の一致を主張しません。

設計中の代数の確認として、重み0〜35ごとに無作為に生成した入力と先頭係数が相殺される入力、$X^{35}+1$ の支持を持つ入力の計73件を独立のCPU計算で試しました。最大付値34まで上記の三角更新と逆、密な公開係数による逐次更新、4,095回での係数復元が一致しました（生成seed `2026121101`）。量子の境界制御、ブロック縮約、HMR、幅と実行paidはこの試験の範囲外です。

## 幅と実行paidの配分案

以下は**同じ候補の重複しない区間に割り当てた予算**です。区間の親参照や退役した処理の費用を足しません。往復の数字は両方向の上限を独立に検査するための枠です。物理実行で逆方向の費用が異なる場合は、原票に両方の値を記録します。

| 区間 | 第一段階の目安（paid／ショット） | 後続（paid／ショット） |
|---|---:|---:|
| 70症候と $P,N$ の変換（往復） | 128,000（片道64,000） | 108,000（片道54,000） |
| 2右辺・射影係数・逆元の共有（往復） | 132,000（片道66,000） | 124,000（片道62,000） |
| 公開マスク・直接位相、走査または剰余 | 46,000 | 45,000 |
| 各変換に含めていない分岐・HMR補償 | 5,000 | 5,000 |
| 接続と余裕 | 3,000 | 3,000 |
| 合計 | **314,000** | **285,000** |

#672の参考変換は片道120,540 paidで、ここでの片道66,000を超えています。889QのV2の商片道69,790と走査45,045を同じ費用で全域化できると仮定すると、315,000の残りは抽出往復130,375 paid未満です。さらにLoewnerの末尾だけを採用する費用枠では、未実装の中間部に片道54,871 paidまでを配分できます。どちらも接続前の試算です。#303の古典平均約1,988体乗算を単純に42倍しただけで約83,500 paid相当になります。抽出には再帰の行列と境界述語を減らす変更が必要です。走査を省く候補では、密マスクの前処理、変換、消去まで含む実測が46,000以内かを先に判定します。幅889、命令数と古典ビットの上限、反応深さも候補バイナリの同じ原票に記録します。 [V2の係数境界][packed-v2] · [Loewnerの条件付き予算][loewner-physical] · [#303の古典計測][p303] · [#672の物理実行][job672]

短縮経路を保持した差し替えでは、各saltで実際に実行した全ショットから経路別の費用と失敗を合計します。量子的な条件を通る確率をゲート費用に掛けて節約を計上しません。異なるABIの `6174`、`14592`、`11172` や、900Qの走査費用はこの予算への加減算に使いません。 [#676の加算できない実測][p676] · [短縮経路の費用原票][hankel]

## 実装の順番と採否

1. **親の固定と切断面の検査。** `61c77130` の再構築鎖は `0414dcc9` と `d5ede444` を使います。再構築ソース・保存済み原票を取得し、実バイナリを生SHAで照合してから差し替えを始めます。入口、最短、通常・重み35、戻りの命令区間と入出力線を記録します。同じSHAに戻る恒等差し替えを先に検査します。旧 `2abc4bb8` では恒等差し替えを確認していますが、空の短縮部が固定256件の位相誤りを20→22に増やしました。 [再構築鎖][release] · [物理差し替えの反例][splice]
2. **可変次数の抽出と戻し。** 70語の境界レジスタのみで往復する部品を出力し、独立C++の多項式参照と係数・残差を比較します。半次数側はまずHMRを使わない実装で正しさと幅を調べます。その後、逆元や位相補償の共有を同じ入出力契約で差し替えます。採る部品は両方向でデータ線・補助線が一致し、全次数パネルに対する実行費用・最大幅が測れるものです。
3. **反例を固定して位相を接続。** 重み0、全重み0〜35の未知支持、付値34、特異Hankelの両チャートが零になる例、非単位GCDの非零残差、複数段の次数落ち、#661の次数35と射影衝突、#676のMöbius再座標反例とガード外、#669の交代2×2終端、#671の `FusedBack` の新規誤りを含めます。`61c77130` の `W35-14/243`、比較原票の `notebook-80117`、作業線が汚れた入力と同じビットで異なるHMR結果も試します。遮断の可否は有理分子と位相の参照で判定し、検証用の支持やseedを回路の入力にしません。 [#661][p661] · [#676][p676] · [短縮版原票][hankel] · [局所境界部品][boundary]
4. **全KMBを生成して先に保存。** 非圧縮KMBと圧縮ファイルを別々にSHA-256で固定します。ソース、依存固定、ビルドコマンド、親と候補のSHA、切断位置、線の対応をまとめ、リポジトリの大容量成果物領域など期限に依存しない場所に実バイナリを保存します。別の場所へ再取得して展開し、非圧縮SHA・幅・レジスタを照合します。差分や生成スクリプトだけの保存は実KMBの保存として扱いません。バッチごとの原票も同様に保存します。 [保存順と成果物要件][agents]
5. **Nativeで固定回帰の後、候補自身のSHAで公式検証。** 親・候補の同じ症候、マスク、初期測定seedで、修復・新規・継続誤りのレーンを全軸で保存します。HMRの順番が変わる場合は、初期seedを合わせた試験と、共通の測定事象を番号で対応させた診断を別記します。厳格なLean 4.35.0で式と前提を検証し、Nativeは実KMBの値・位相・全線の復元を検査します。各saltで判断する公式実行には親や手動seedを用いません。 [検証器のSHAとsalt規約][verifier] · [局所証明と実KMBの区別][p672]

公式実行の例です。下記は、固定した公式検証器、同じSHAの標準形式KMB、既定の信頼度を使います。別途同じ公式入力・コインを用いる監査で、症候の復元、採点用位相と生位相、補助線、公開マスク、私用古典線、各演算種別と実行paidを記録します。静的個数や採点器のPASS表示だけで判定せず、両saltの全レーンの誤り0と平均実行費を確認します。 [公式検証器][verifier] · [原票集計の参照][boundary]

~~~sh
python verify_submission_dqi.py candidate.kmb --num-shots 102400 --batch-size 256
python verify_submission_dqi.py candidate.kmb --num-shots 102400 --batch-size 256 --salt notebook-verification
~~~

採否は同一候補の幅・両salt実行費・誤り・再取得可能な実KMBの組で決めます。公式結果で新規誤りが1件でもあれば、原因とその入力を回帰表へ追加します。固定次数列だけの成功、ガード外の恒等動作、従来の高費用復号器への切り戻しは短縮経路の修復に数えません。各反例・部品の後継は台帳の対応する項目へ追記します。

[agents]: https://github.com/corcondor/gvqcc/blob/e8c0efccc5161a2bd80edd72807e845f06bdb637/AGENTS.md
[hankel]: https://github.com/corcondor/gvqcc/blob/239c92347299a5fc270383a253d7c5d6023ae86b/research/889q-selective-risk-20261211/RESULT.md
[boundary]: https://github.com/corcondor/gvqcc/blob/770363d70609d7d2e607e869c5d40dea56d294c8/research/889q-selective-risk-20261211/BOUNDARY_KERNEL_RECEIPT.md
[packed]: https://github.com/corcondor/gvqcc/blob/0255e6aa0c0ea6027902d5b3d6133221011fa15c/research/dqi889-packed-syndrome-20261211/RESULT.md
[packed-v2]: https://github.com/corcondor/gvqcc/blob/479045b1305a7d078c02d87d922925f3a2bc8a03/research/dqi889-packed-dual-v2-20261211/RESULT.md
[bm]: https://github.com/corcondor/gvqcc/blob/7c1d91ce10bacd38e8db039a7002379f086def66/research/dqi889-bm-block-history-20261211/CI_RESULT.md
[loewner]: https://github.com/corcondor/gvqcc/blob/ba403e56fd10ba6f2edc76077a619e28fbf62b2c/research/dqi889-loewner-chart-20261211/RESULT_JA.md
[loewner-physical]: https://github.com/corcondor/gvqcc/blob/d401946066b99b20e537c170ed5dcd654a9b8a0b/research/dqi889-loewner-chart-20261211/physical/RESULT_PHYSICAL_JA.md
[time-space]: https://github.com/corcondor/gvqcc/actions/runs/48752985013
[reference]: https://github.com/corcondor/gvqcc/blob/6967ca4bf4277c1a37a27ed5837f2f1a7c882307/research/dqi-6ebfd9a4-reference-audit-20261211/README.md
[def25]: https://github.com/corcondor/gvqcc/blob/277a2ed3b838e76f5eeebe1b31073f7fa0be40ca/research/889q-def25a7d-measurement-transport-20261211/REBUILD_AND_NATIVE_SPOT_JA.md
[dummy]: https://github.com/corcondor/gvqcc/blob/afbca1e79dfea874e2cc82efee520cdfadf7a668/research/889q-normal-dummy-scan-audit-20261211/RESULT.md
[wronskian]: https://github.com/corcondor/gvqcc/blob/80a63939e5dcae6b731d20e4f00600e607930069/research/dqi900-paid-reduction-20261210/WRONSKIAN_FULL_RESIDUE.md
[phase-study]: https://github.com/corcondor/gvqcc/blob/80a63939e5dcae6b731d20e4f00600e607930069/research/dqi900-paid-reduction-20261210/PHASE_REDUCTION_STUDY.md
[karatsuba]: https://github.com/corcondor/gvqcc/blob/80a63939e5dcae6b731d20e4f00600e607930069/research/dqi900-paid-reduction-20261210/HALF_BEZOUT_KARATSUBA.md
[ci672]: https://github.com/corcondor/gvqcc/actions/runs/47848975380
[ci655]: https://github.com/corcondor/gvqcc/actions/runs/47848975199
[cianalysis]: https://github.com/corcondor/gvqcc/actions/runs/47848974970
[job672]: https://github.com/corcondor/gvqcc/actions/runs/47848975380/job/146732262275
[lean672]: https://github.com/corcondor/gvqcc/actions/runs/47848975380/job/146732261590
[art672]: https://github.com/corcondor/gvqcc/actions/runs/47848975380/artifacts/16074010149
[art655]: https://github.com/corcondor/gvqcc/actions/runs/47848975199/artifacts/16072768663
[artanalysis]: https://github.com/corcondor/gvqcc/actions/runs/47848974970/artifacts/16071863644
[residual]: https://github.com/corcondor/gvqcc/blob/ae037a350e5c9046b7010cfdc0c8613acd2d7e2c/research/dqi889-residual-phase-reuse/RESULT.md
[splice]: https://github.com/corcondor/gvqcc/blob/fc722e25dd39f9418a9a9d969076451c552767c9/research/dqi889-short-splice-diagnostic/README_JA.md
[release]: https://github.com/corcondor/gvqcc/releases/tag/dqi889-rank-completion-20261209
[parentzip]: https://github.com/corcondor/gvqcc/releases/download/dqi889-rank-completion-20261209/GVQCC_10db553c_rebuild_chain.zip
[verifier]: https://github.com/corcondor/gvqcc/blob/80a63939e5dcae6b731d20e4f00600e607930069/research/dqi900-paid-reduction-20261210/source/base/work/guarded-uncompute/prior/verify_submission_dqi.py
[p213]: https://github.com/corcondor/gvqcc/pull/213
[p246]: https://github.com/corcondor/gvqcc/pull/246
[p303]: https://github.com/corcondor/gvqcc/blob/c427a0bc4361bf558edff8cab6696f04a04f5d11/research/dqi_adaptive_halfgcd/RESULTS.md
[p308]: https://github.com/corcondor/gvqcc/blob/4504c563799b2337b0d28f1dffd9b0a8b09f5bd6/research/dqi_direct_mask_adjoint/RESULTS.md
[p326]: https://github.com/corcondor/gvqcc/blob/606bdddbd4cd3f7b5604341fde90252581e426ec/research/dqi_frobenius_packed_return/README.md
[p329]: https://github.com/corcondor/gvqcc/blob/3de79debaa6c77cc21fa4a82bf16d06398cc9a74/research/dqi_frobenius_packed_return/PACKED_CONTINUANT.md
[p333]: https://github.com/corcondor/gvqcc/blob/f3a8ee75aa207e0f41d836085b18ed7f64367eff/research/dqi_frobenius_packed_return/ODD_RETURN.md
[p335]: https://github.com/corcondor/gvqcc/blob/83032947133ae3bf79eb869d3a880509b763f65b/research/dqi_frobenius_packed_return/SINGULAR_GCD.md
[p338]: https://github.com/corcondor/gvqcc/pull/338
[p394]: https://github.com/corcondor/gvqcc/blob/09c4ae1cfaf848cc511f387ba22447b1724fe668/research/dqi316k_balanced_elliptic/README.md
[p438]: https://github.com/corcondor/gvqcc/blob/84d778e57b3d9213cf32cf5e91d0ffc491a4f838/research/dqi_weighted_dirty_quotient/README.md
[p444]: https://github.com/corcondor/gvqcc/blob/b9959eac69ac12c03cdfac7cebdd884cabb2a99a/research/dqi_direct_residue_echo/README.md
[p655]: https://github.com/corcondor/gvqcc/blob/e56029ffbfd56d24cd727bd56c76089d41415082/research/dqi_half_forney_integrated/README.md
[p661]: https://github.com/corcondor/gvqcc/blob/b392e79c1c4b937180acad5435cd16e3a6f5db3b/research/dqi_general_interface/README.md
[p665]: https://github.com/corcondor/gvqcc/blob/4499472b3cb360868a1e417163f1c694047eae1c/research/dqi_schur_raws_terminal_897q/README.md
[p669]: https://github.com/corcondor/gvqcc/blob/d3e9fbc483aad0326399d4638b641c5ddb89f9ff/research/dqi_mixed_gauge_phase_block/README.md
[p671]: https://github.com/corcondor/gvqcc/blob/23cbd176bd7f65232ddf4bf4ba3c5914429101a6/research/dqi_joint_dual_convolution/README.md
[p672]: https://github.com/corcondor/gvqcc/blob/6483963a8f3d709504de4e7828683c8d4bdddaf8/research/dqi_half_forney_integrated/DEFERRED.md
[p673]: https://github.com/corcondor/gvqcc/blob/a9a53b53f543e047d394b784076b77c09be38981/research/dqi_dirty_moment_polarization/README.md
[p676]: https://github.com/corcondor/gvqcc/blob/b2d3220577357a0dd34c44ab5a41dbdb9a6e3fa9/research/dqi_weighted_moment_seam/README.md
