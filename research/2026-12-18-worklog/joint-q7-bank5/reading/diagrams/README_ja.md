# 二つのテンソル幾何教材を逆平方根と化学の回路に使う

**判断の要点**　q7 では到達点上で同じ値を取り出せる条件と、その値を測定して消した後の位相を分けて検査する。化学の Bank 5 では、各積を何本の出力に使えるかと、後続の積が同時に何個の独立な関数を要求するかを同時に測る。以下は教材の読解と既存の回路実験への適用であり、新しい提出結果の主張は含めない。

## 読んだ範囲

- [unaoya の入口](https://unaoya.github.io/tensor-geometry/) にある公開済みのノート5編の目次から全48節を開き、解説本文と式を確認した。取得行は基本編3,870行、行列積127行、数論952行、アデール149行、abc 152行。計5,250行の各ページについて、Web 抽出行の0番から最終番号までに欠番がないことを照合した。表の「Web 行」はこの取得時の範囲で、ナビゲーション、空行、コードも含む。原HTMLの行番号とは異なる。基本編の目次番号9・13・17・28は本文の見出しがそれぞれ12・9・16・22だった。以下は目次順で、URLと節名を併記した。
- [実験の一覧](https://unaoya.github.io/tensor-geometry/animations/tensor-to-hodge/) は確認した。96件の対話実験の個別操作、図の画像全点の照合、Lean コードの全行精読や実行、外部参考文献全点の通読は含まない。入口で準備中とされた有限フーリエ変換・格子の状態和・拡張リーマン予想・モノドロミーの4件は原論文へのリンクで、公開されたノートの章数に含めていない。入口には文章とコードのAI執筆、編集者による確認の限界が明記されている。以下の定理番号は教材の記述を探すためのもので、原論文の主張の正否を独立に検証したものではない。
- [kentoo8 の教材](https://github.com/kentoo8/penrose-cards) は Markdown 全文を確認した。章ごとの対応は末尾に記載した。

## q7 を消すための境界条件

[テンソル幾何 §21](https://unaoya.github.io/tensor-geometry/euclidean-geometry/sec-copy-label.html) と [数論 §9](https://unaoya.github.io/tensor-geometry/arithmetic-tensor/sec-copy-label.html) の複写では、同じ添字が各複写元から個別に読めることを要する。数論 [§11](https://unaoya.github.io/tensor-geometry/arithmetic-tensor/sec-boundary-flux.html) の方向別の添字選択も、選んだ添字の全割当てに一意の補完が必要になる。D1560 でまず使えるのは、この仮定を実際の到達点に限定した次の必要条件である。

1. 境界に残すビット列を $X$ とする。各到達点を $X$ でまとめ、各組内で $h=q7$ が一定か調べる。これは $h$ が $X$ の関数であることと同値。複数のレジスタを合わせて初めて決まる $h$ に、各レジスタ単独から読める共有ラベルの式を適用しない。
2. 後段で必要な量が $h$ 単独でなければ、同じ試験を後段の**出力と位相を含む作用**について行う。生測定結果を $m$ として $h$ を HMR で消すと、符号 $(-1)^{mh}$ の補正が必要になる。出力だけを合わせた表では検査が足りない。例えば測定後に使える各時刻の線形・二次位相の評価列を集めて張る空間を $C$ とする。対象とする測定枝で $mh$ の評価列が $C$ に入れば、その枝の符号はこの列の線形結合で表せる。物理的に許される条件分岐と実行時刻で各項を実装できることも別に確認する。
3. $X$ だけの単独復元を再試行する前に、付近にある積 $p$ を追加できるか調べる。$h=A(X)\oplus p B(X)$ と書く。全次数を $k$ 以下に緩める場合は $\deg A\le k$、$\deg B\le k-1$ とする。同じ $X$ で $p=0,1$ の両方が出て $h$ が共通なら $B(X)=0$ が必要。$p$ が一意ならその値を代入する。これは線形方程式だけで判定できる。次数条件を通っても、必要な積の本数、計算順、補助線の寿命、符号の消去が未確定である。

**D1560 での具体例**　以下は既存の q7 監査（proof.py、circle.py、threshold_rank.cpp、threshold_and.cpp）で得た数値。宣言込み1始まりの行番号を使う。D を下位から (q35,q16,q34,q21,q18,q1,q27)、Y を (q23,q26,q8,q20,q12,q33,q10) とする。L18220 は D と Y の先頭6本で4,223点、L21034 は D と Y 全7本で5,867点に集約できる。7次以下の評価列を法とする関数空間は順に49次元と78次元。7積で8次を達成するときの最高次部分の外積条件と、必要なら次次数の条件も加えると、いずれもこの座標からの単独復元は8積以上になる。

L21034 で Y の末尾を捨てると1組で衝突する。代わりに q23 を除く6本の同時反転を核とする射影を使うと4,984点で $h$ が一意になる。この核は直後に q7 を加える方向と一致する。ここが後段の作用に合わせて中間値を変える候補になる。閾値表を7ビット全部作ってから比較する方式はこの出口で5積以上と6積以上を順に要する。この合計11を、既存積を使う方法や別の座標の下界にはできない。

## Bank 5 で三方向の共有と幅を同時に評価する

[行列積 §1](https://unaoya.github.io/tensor-geometry/matrix-multiplication/sec-cost.html) の例3と [penrose-cards 第11章](https://github.com/kentoo8/penrose-cards/blob/main/README.md#L1622-L1746) を GF(2) の関数表に移す。低位ラベルを $x$、残りを $y$、書込み先のベクトルを $w_j$ とする。分離した積 $u_j(x)v_j(y)$ を作れれば、$w_j$ で指定した複数の出力へ一度に再利用できる。混合制御を使った一つの積が、この三方向でランク1とは限らない。例えば

$$
(a(x)\oplus b(y))(c(x)\oplus d(y))
=ac\oplus bd\oplus ad\oplus bc
$$

では純粋な項が二つ、混合した項も二つ現れる。すべて同じ書込み先を共有する。混合項を分けて数えても、対応する paid が求まるとは限らない。純粋な残差を他の出力で吸収できるかと、混合項の書込み先を共通にできるかが合成時の制約になる。

既存の Bank 5 診断（make5.py、wide_check.py、window5.py）は1,219点を $8\times144+67$ に分け、一行 $x=5$ を保留して残りで制御を解き、保留分を補完した。頭部の積は低位4、純高97、混合33、尾部は94で計228。元の229に対して1積の候補だが、全保持で180Qを要し、ANGLE の128Qに収まらない。

固定した生成順について、時刻 $t$ より後の全制御式を、生成済みの積に掛かる係数だけに制限して行列 $M_t$ を作る。これらの方向を線形な基底変換だけで保つときに必要な本数が $r_t=\operatorname{rank}_{\mathbb F_2} M_t$ になる。将来の未生成積や真理値の恒等式を使って制御式を変更できる場合は、この行列自体が変わる。既存候補は132積生成時に22個の尾部積を処理しても $r_t=132$。固定46本に加えて新しい積を別の線へ作ると $46+132+1=179$ 本を要する。全保持180Qとは測った時点が異なる。

この生成モデルを続けるなら、新しい積を別の線へ生成する時刻で **$r_t\le81$** が必要。最適化では、先に使う尾部積を選び、その両制御を生成済みの部分空間に入れ、処理後に後続が要求する方向を減らす。単なる順序交換に加え、保留行の補完、純高基底、混合制御の選択も一緒に変える。線の再利用時にはその時点の測定位相の実装を確認する。81という値はこの46本を固定し、新しい線を1本必要とする場合に限る。

## 切断を下界にする場合の注意

[基本編 §26](https://unaoya.github.io/tensor-geometry/euclidean-geometry/sec-price-sums.html) の二つの導線の例では、切断ごとに大きい項を選べば異なる項を足すことになる。回路でも、同じ積に依存する任意の二つの切断の下界をそのまま足すと重複し得る。有限回路で別に証明できる弱い条件は次の通り。

各切断 $c$ で不足する独立出力を $b_c$ とし、候補積 $j$ を一度使ったときに補える方向数の上限を $a_{cj}$ とする。各切断で $b_c\le\sum_j a_{cj}n_j$ を実際に証明したときだけ、$n_j$ を使用数として次が使える。

$$
\lambda_c\ge0,\quad \sum_c\lambda_c a_{cj}\le1\quad(\forall j)
\quad\Longrightarrow\quad \sum_c\lambda_c b_c\le\sum_jn_j.
$$

各切断の不等式に重みを掛けて足せば従う。実行確率の異なる候補には、その枝の実行費を一度だけ計上するように右側の単位費を置き換える。幅については時刻ごとに制約を課す。この計算は教材の漸近価格を有限の paid に換算する仮定を必要としない。特に、到達点の部分表しかないときに、空欄をゼロと決めた行列の階数で全補完の下界を代用することは避ける。

## unaoya の各節と参照箇所

### テンソル幾何（28節）

| 目次番号と節リンク | Web 行 | 要点と前提 |
|---|---:|---|
| [1 この文書について](https://unaoya.github.io/tensor-geometry/euclidean-geometry/sec-about.html) | 0–59 | 原論文の主な範囲は §2–5。平均幅定理の一般の証明は省略。後続の節には見通しの説明がある。 |
| [2 テンソル](https://unaoya.github.io/tensor-geometry/euclidean-geometry/sec-tensor.html) | 0–88 | 各サイトの基底と成分を固定する。未使用点の一次元因子は自然に付け足せる。 |
| [3 制限](https://unaoya.github.io/tensor-geometry/euclidean-geometry/sec-restriction.html) | 0–133 | サイトごとの線形写像で得られる方向が制限の順序を決める。回路で実行できる可逆操作はさらに限られる。 |
| [4 直和とテンソル積](https://unaoya.github.io/tensor-geometry/euclidean-geometry/sec-operations.html) | 0–98 | 直和は各点で同一の枝を選ぶ。テンソル積は添字を組にする。通常の和とは演算を分ける。 |
| [5 テンソルの半環](https://unaoya.github.io/tensor-geometry/euclidean-geometry/sec-semiring.html) | 0–73 | 相互に制限できるテンソルを同一視した半環。二点への特殊化では行列の階数で分類できる。 |
| [6 テンソルランク](https://unaoya.github.io/tensor-geometry/euclidean-geometry/sec-rank.html) | 0–64 | 命題16。対角テンソルを局所写像で変換できる最小のラベル数が純テンソル分解の長さに等しい。 |
| [7 スペクトル点と値段](https://unaoya.github.io/tensor-geometry/euclidean-geometry/sec-spectral.html) | 0–427 | 定義18、例21–23、解釈25、命題32、例36。独立な導線の積と共有添字を区別する。全平坦化階数が同じでも一般の価格を決めきれない。 |
| [8 順序付き半環の比較定理](https://unaoya.github.io/tensor-geometry/euclidean-geometry/sec-ordered-comparison.html) | 0–104 | 定理38。全スペクトル点での狭義の比較を、冪に共通する整数倍つきの制限へ移す。証明に凸錐と極点を使う。 |
| [9 値段から制限へ](https://unaoya.github.io/tensor-geometry/euclidean-geometry/sec-comparison.html) | 0–155 | 比較定理をテンソルに適用する際の整数倍は直和の本数。単一コピーで作業線が足りるとはいえない。 |
| [10 体の取り替え](https://unaoya.github.io/tensor-geometry/euclidean-geometry/sec-field.html) | 0–166 | 補題41。体の拡大でスペクトル点を延ばす。標数2の体から実数へこの操作では移れない。 |
| [11 正確な延長](https://unaoya.github.io/tensor-geometry/euclidean-geometry/sec-extension.html) | 0–167 | 定理44。既存の価格を保って中間点や重みつきの星の中心を加える。重みを変えると最適な中心も変わり得る。 |
| [12 配置と添字の移動](https://unaoya.github.io/tensor-geometry/euclidean-geometry/sec-placement.html) | 0–280 | 命題53・57。添字移動による価格差を距離と次元の対数で抑える。補題59は固定配置での価格の上限と Zariski 閉包を扱う。 |
| [13 スペクトル空間](https://unaoya.github.io/tensor-geometry/euclidean-geometry/sec-spectral-space.html) | 0–95 | 定義46、例49。有限の各点集合で正規化の倍率とスペクトル点を組にする。未使用点の追加で変わらないのは正規化後の価格。 |
| [14 距離の完備化](https://unaoya.github.io/tensor-geometry/euclidean-geometry/sec-completion.html) | 0–41 | 命題65。配置についての連続性から完備化の各点に価格が一意に延びる。 |
| [15 基点つきの超極限](https://unaoya.github.io/tensor-geometry/euclidean-geometry/sec-ultralimit.html) | 0–89 | 命題67、解釈69–70。距離と価格に共通の縮尺を掛けて超極限を取る。配置間の比較を同時に保つ役割がある。 |
| [16 一本の脚を動かすときの値段の凸性](https://unaoya.github.io/tensor-geometry/euclidean-geometry/sec-one-index.html) | 0–277 | 命題72–73、補題75。外積の生成・消滅順序を交換する恒等式と隣接次数の次元比を使い、冪の極限で凸性を導く。 |
| [17 同時凸性と測地的な延長](https://unaoya.github.io/tensor-geometry/euclidean-geometry/sec-joint-convexity.html) | 0–222 | 命題76、解釈77、系79。周辺確率を固定したまま端点選択を相関させられる。二端を同期した場合は分離の確率をゼロにできる。 |
| [18 CAT(0) 空間とその例](https://unaoya.github.io/tensor-geometry/euclidean-geometry/sec-cat0.html) | 0–209 | 定義86、命題87。中点の二乗距離による条件を平面、木、双曲平面、正定値行列、建物の例で比較する。 |
| [19 交差の恒等式とノルムの剛性](https://unaoya.github.io/tensor-geometry/euclidean-geometry/sec-crossing.html) | 0–152 | 定理94は二つの項で別々の切断を使う。整数係数の分解で漸近指数を調整する。補題97はノルム平面の剛性に使う。 |
| [20 非正曲率](https://unaoya.github.io/tensor-geometry/euclidean-geometry/sec-curvature.html) | 0–182 | 定理100、補題102、解釈106。中点と四点の不等式から長方形を埋めるには距離の等号条件が必要。論理線の配置に自動では成立しない。 |
| [21 共通ラベルの複写](https://unaoya.github.io/tensor-geometry/euclidean-geometry/sec-copy-label.html) | 0–142 | 命題108、系110。非零成分上で各点から同じ組番号が読めるときに複写を評価できる。共有価格の劣モジュラ性には集合の交わりが要る。 |
| [22 有限点集合の平均幅](https://unaoya.github.io/tensor-geometry/euclidean-geometry/sec-mean-width.html) | 0–122 | 定義111、命題112。単位線分を基準に射影幅を平均する。ガウス表示を使うと等長埋め込みでの不変性が分かる。 |
| [23 平均幅の定理](https://unaoya.github.io/tensor-geometry/euclidean-geometry/sec-statement.html) | 0–64 | 定理113。ユークリッド空間全体の等長な像に載る対角テンソルの価格は平均幅に選択肢数の対数を掛けたもの。 |
| [24 三角形の値段と平均幅の応用](https://unaoya.github.io/tensor-geometry/euclidean-geometry/sec-width-examples.html) | 0–158 | 例114、解釈115–117。平面三点の共有は半周長。独立な三辺との比は2で、他のスペクトル点を調べたことにはならない。 |
| [25 切断ランクの積分と平均幅](https://unaoya.github.io/tensor-geometry/euclidean-geometry/sec-cut-prices.html) | 0–47 | 定義119、解釈120。超平面の位置と方向について切断階数の対数を積分する。独立な共有添字の積なら各添字の寄与に分けられる。 |
| [26 切断の積分と和の評価](https://unaoya.github.io/tensor-geometry/euclidean-geometry/sec-price-sums.html) | 0–111 | 例121、解釈122–123。隣り合う区間に導線を置くと、支配的な項が切断で交替する。切断の積分と最大化の順序で値が変わる。 |
| [27 Lean の場所](https://unaoya.github.io/tensor-geometry/euclidean-geometry/sec-lean.html) | 0–41 | 対応する Lean 宣言の索引。平坦な領域、三角形上界、平均幅で仮定が異なる。 |
| [28 参考文献](https://unaoya.github.io/tensor-geometry/euclidean-geometry/sec-refs.html) | 0–76 | Euclidean geometry、ATG、Strassen 等の出典一覧。スペクトル点ごとの対数と全点での最大値を区別する。 |

### 行列積の計算量と三脚木（4節）

| 目次番号と節リンク | Web 行 | 要点と前提 |
|---|---:|---|
| [1 行列積の計算量とテンソルランク](https://unaoya.github.io/tensor-geometry/matrix-multiplication/sec-cost.html) | 0–33 | 定義1–2、例3、定理4。有限体でも有理関数として一致を求める。線形形式の積を複数出力で使い回す例と、教材が述べる漸近指数を分けて読む。 |
| [2 値段の比較からランクの下界へ](https://unaoya.github.io/tensor-geometry/matrix-multiplication/sec-wires.html) | 0–17 | 解釈6。三本の独立な辺の全長と、三点で一ラベルを共有する価格の比がランク評価の指数に現れる。 |
| [3 三脚木から指数 9/4 が出る理由](https://unaoya.github.io/tensor-geometry/matrix-multiplication/sec-tripod.html) | 0–22 | 命題7、解釈8。等腕で得る共有価格の下界と、その値を達成することは別の主張。後者が指数9/4の議論に要る。 |
| [4 三脚木の排除から重複判定へ](https://unaoya.github.io/tensor-geometry/matrix-multiplication/sec-lists.html) | 0–51 | 解釈9、定義10、定理11。回路を表すネットワークの大きさと体積を区別し、圧縮の反復と重複判定下界を比較する。 |

### 数論テンソル幾何（11節）

| 目次番号と節リンク | Web 行 | 要点と前提 |
|---|---:|---|
| [1 近似を許すと、テンソルはどこまで安くなるか](https://unaoya.github.io/tensor-geometry/arithmetic-tensor/sec-approximation.html) | 0–130 | 例1、解釈2。近似値に二進絶対値で小さい項と通常の絶対値で小さい項を加える。本文は定理1.1の詳しい証明を扱わない。 |
| [2 二種類の誤差と分母の制約](https://unaoya.github.io/tensor-geometry/arithmetic-tensor/sec-constraints.html) | 0–146 | 定義3、例5–7。分母、合同の桁数、相対フロベニウス誤差を分ける。通常誤差ゼロの単位行列には偶奇の判定が使える。 |
| [3 近似しても残るランク](https://unaoya.github.io/tensor-geometry/arithmetic-tensor/sec-rank-bound.html) | 0–236 | 定理8・13、例12。小行列式の整除性とノルムの上界を組み合わせる。中間階数を整数に切り上げると強くなる例がある。 |
| [4 幾何的な値段と一コピー当たりの下界](https://unaoya.github.io/tensor-geometry/arithmetic-tensor/sec-cut-integral.html) | 0–110 | 定義15、定理17、系18。近似による価格の節約を評価し、合同精度に対する分母桁数の比と相対誤差が消える極限を取る。 |
| [5 誤差を許したテンソルの制限](https://unaoya.github.io/tensor-geometry/arithmetic-tensor/sec-modular.html) | 0–129 | 定義23。テンソル冪、直和個数、各成分の誤差、局所写像の係数を同時に制約する。例24は係数の丸めを扱う。 |
| [6 合同条件付きスペクトル点による判定](https://unaoya.github.io/tensor-geometry/arithmetic-tensor/sec-modular-test.html) | 0–43 | 定理29、解釈30。候補の否定には一つの違反で足りる。比較を肯定するには対象のスペクトル点をすべて調べる必要がある。 |
| [7 平面全体で使える値段](https://unaoya.github.io/tensor-geometry/arithmetic-tensor/sec-modular-plane.html) | 0–31 | 定理31。合同条件に対して単調な価格の存在を述べる。これ以降は数体での比較への準備を含む。 |
| [8 配置を動かすと値段はどれだけ変わるか](https://unaoya.github.io/tensor-geometry/arithmetic-tensor/sec-moving-legs.html) | 0–28 | 解釈33。脚の移動費による評価と、線分に沿って全脚を動かすときの凸性を区別する。 |
| [9 共有する添字をもう一点に複写する](https://unaoya.github.io/tensor-geometry/arithmetic-tensor/sec-copy-label.html) | 0–30 | 解釈34。全複写元で同じ組番号を読めれば、複写先を増やすごとの平均幅の差が相殺する。 |
| [10 合同条件付きの比較に距離を持ち込む](https://unaoya.github.io/tensor-geometry/arithmetic-tensor/sec-modular-distance.html) | 0–24 | 解釈35。比較関係を決めた後、同じ配置で材料と目標を測る。中点の追加時にも既存の価格を保つ。 |
| [11 格子の内部を縮約したあとに残る下界](https://unaoya.github.io/tensor-geometry/arithmetic-tensor/sec-boundary-flux.html) | 0–34 | 解釈36。格子の内部を縮約し境界で残る情報を方向ごとに測る。選択した脚の全割当に一意の補完が要る。 |

### アデール比較（付録 A から4節）

| 目次番号と節リンク | Web 行 | 要点と前提 |
|---|---:|---|
| [1 一つのテンソルをすべての素点で測る](https://unaoya.github.io/tensor-geometry/adelic-comparison/sec-product.html) | 0–64 | 定義1–2、定理4。無限素点ではユークリッドノルム、有限素点では最大値を使う。局所の上界と全素点の期待値の総和を比べる。 |
| [2 A.2　係数を数体に広げ、平面上の値段を選ぶ](https://unaoya.github.io/tensor-geometry/adelic-comparison/sec-modular-choice.html) | 0–32 | 定理6–7。係数を数体に移す段階と、全配置に整合する斉次で極小な価格を選ぶ段階を分ける。 |
| [3 A.3　安く近似すると、どれだけ誤差が残るか](https://unaoya.github.io/tensor-geometry/adelic-comparison/sec-height-estimate.html) | 0–23 | 解釈9–10。各素点の近似をまとめるために、共通の尺度、格子上の縮約、トレース、合同と丸めを使う。 |
| [4 A.8　近似の限界から積不等式へ](https://unaoya.github.io/tensor-geometry/adelic-comparison/sec-product-inequality.html) | 0–26 | 解釈11–12。各テンソルで別々に最適化した後、有限個の制約を分離定理とコンパクト性で共通分布に移す。 |

### abc 予想（1節）

| 目次番号と節リンク | Web 行 | 要点と前提 |
|---|---:|---|
| [1 例外が無限にあると何が起こるか](https://unaoya.github.io/tensor-geometry/abc/sec-abc.html) | 0–151 | 定義4、定理5・6・8、解釈10。間隔の広い例外列から三つの行列を作る。差の消去と恒等行列の復元に由来する上下の評価を比べる。長方形の縦横の射影は同時凸性を使える配置。剰余体の比較は大きな素数に向かう極限で、固定 GF(2) の結論には使えない。 |

## kentoo8 の解説

[リポジトリ](https://github.com/kentoo8/penrose-cards) の本文は README.md 1ファイル。Git blob は `a76d02c9fded66c49a76d102b2bb12f61629f151`。保存版と GitHub 取得版のオブジェクトID一致を確認し、冒頭・本文・末尾の参考資料を含む1,746行を読んだ。以下の番号は Markdown 原文の1始まりの行番号。

| 箇所 | 何を検査に使えるか |
|---|---|
| [導入と1章](https://github.com/kentoo8/penrose-cards/blob/main/README.md#L1-L209) | 各脚には固有のラベル集合がある。脚の個数、表の要素数、平坦化した行列の階数は別々に記録する。 |
| [2章](https://github.com/kentoo8/penrose-cards/blob/main/README.md#L210-L313) | 接続にはラベル集合の一致が要る。図上の交差は情報の共有を意味しない。回路の矩形では物理線IDと論理値の世代を区別する。 |
| [3章](https://github.com/kentoo8/penrose-cards/blob/main/README.md#L314-L445) | 内部添字を結ぶと両端の値は一致する。入力の相関を無視した直積には、到達しない状態が混じる。 |
| [4章](https://github.com/kentoo8/penrose-cards/blob/main/README.md#L446-L665) | 内部の割当てに関する有限和は集計順を選べる。4.5の集計順の自由は量子回路の非可換な命令を交換する許可にはならない。 |
| [5章](https://github.com/kentoo8/penrose-cards/blob/main/README.md#L666-L880) | 5.6、5.9、5.11が部分置換の根拠。外に接続される全脚の値ごとに作用を合わせる。q7 の HMR 符号や Bank 5 の書き込み先も外部の観測に含める。 |
| [6章](https://github.com/kentoo8/penrose-cards/blob/main/README.md#L881-L1158) | 端点固定と、線の長さに選択肢数の底2対数を掛ける費用。レジスタの占有時間を比較する着想になる。6.6のように比較対象を限定した最小値を明記する。 |
| [7章](https://github.com/kentoo8/penrose-cards/blob/main/README.md#L1159-L1290) | 共有変数の価格に凸包の半周長が現れる。7.4の三地点の例では具体的な接続費と幾何的な下界に差がある。共有ラベルがあっても36線で保持できる保証はない。 |
| [8章](https://github.com/kentoo8/penrose-cards/blob/main/README.md#L1291-L1391) | 実数で小さい差と合同条件で許される差を分ける。8.4は漸近定理への導入。ここでの二つの誤差は逆平方根の許容角度とHMR位相の組に置き換えられない。 |
| [9章](https://github.com/kentoo8/penrose-cards/blob/main/README.md#L1392-L1534) | 9.2は切断した脚の選択肢数の積が平坦化階数を上から抑えることを示す。9.3–9.4はこの対数を平行線の位置や方向で積分する。有限個の切断から制約を集める動機になる。 |
| [10章](https://github.com/kentoo8/penrose-cards/blob/main/README.md#L1535-L1621) | 整数合同、2の冪を分母に持つ数の精度、独立反復、実行列のフロベニウス誤差を個別に検討。10.4の単位行列に対する相対誤差の結論を GF(2) に流用しない。 |
| [11章と結語](https://github.com/kentoo8/penrose-cards/blob/main/README.md#L1622-L1746) | 三方向の双線形分解と二分割の行列階数の役割を対照。11.4–11.5は三脚と球面テンソルを使う論文の方針紹介。指数の独立検証やこの回路での削減率の計算には用いていない。 |
