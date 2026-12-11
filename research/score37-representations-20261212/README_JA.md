# 37点に向けた計算表現の実験

2026-12-12 JST。出発点は二剰余類の全B再帰を測った `bff021d8bfb2c899b3f40caccf4e7109301adbf1`。三課題の新しい表現を、公表済みの手法と同じ入力条件で比較した。全DQIの生70症候から位相・逆計算までと、InvSqrtの全位相回路への統合が残っている。今回の部分回路と数値計算による暫定結果を37点の成績には算入しない。

## 37点の費用配分

参照スコア33.71001と同じ三課題の条件で37に達するには、公式費用積を0.7562605947倍にする。DQIは同じ反復係数を仮定し、900Q・315,834 paidから下表の候補へ移る。InvSqrtとChemistryの費用を同率で削る場合を示す。 [Kaggleの評価ページ](https://www.kaggle.com/competitions/google-verifiable-quantum-circuit-compilation/overview/evaluation) [参加者の評価式の解説](https://zenn.dev/gixo/articles/kaggle-vqcc-invsqrt-qubit-reduction)

| DQI候補 | 旧DQI費用に対する比 | InvSqrt・Chemistryそれぞれの必要削減 |
| --- | ---: | ---: |
| 889Q・315,000 paid | 0.973128 | 11.844% |
| 889Q・285,000 paid | 0.880450 | 7.321% |
| 889Q・260,000 paid | 0.803217 | 2.967% |
| 889Q・250,000 paid | 0.772324 | 1.045% |

InvSqrtが同じ換算ゲート費用で36Qから34Qになり、Chemistryが3%改善するなら、260,000 paidのDQIで889Qの場合は37.33921、900Qの場合は37.03435。誤り率・反復係数、公式のコスト計上が同じ場合の試算である。 [計算原票](evidence/budget.json)

## DQI の Welch–Berlekamp 評価点更新

Tang・Hanの再帰型Modular Approachを、二剰余類35+35と、64点のアフィン部分空間に6点を加えた同じ70点の問題として実装した。両入力配置に同じ分割順を使い、係数畳み込みと評価・点ごとの積・補間を比較した。先行の二剰余類は残差の移送に同じ二行の消去を使う。今回は加法点配置とブロック結合部の実回路を比較に加えた。論文の古典測定はGF(4096)の(4096, 3584)符号の結果で、DQIのpaidへの換算は行っていない。 [Tang・Han §III-D/E](https://arxiv.org/html/2207.11079) [先行の二剰余類再帰](../dqi889-loewner-chart-20261211/fraction_free/RESULT_JA.md) [B側35点の物理測定](../dqi889-loewner-chart-20261211/full35/RESULT_JA.md)

評価点集合を \(A\)、その根多項式を \(M_A\) とし、\(T\) を \(M_A(X)\sum_{j=0}^{69}S_jX^{-j-1}\) の多項式部分とする。評価点で \(T(a)=aM'_A(a)r_a=r_a/Z(a)\) を得る。有限体の全非零点の根多項式 \(X^{4095}-1=M_A Z\) から \(aM'_A(a)Z(a)=1\) が従う。最小次数ロケータ \(P\)、WB剰余 \(B\)、症候の分子 \(N\) は \(PT=M_A N+B\) で照合した。WB剰余を位相部に渡す際には、この関係を含む変換が必要になる。

全36重みと特異な \(X^{35}+1\) を含む145入力で、モーメントを独立に生成し、\(P\) と上の剰余関係の一致を確認した。以下は入力ごとに多項式を詰めた参照計算で、平均paidには変換していない。

| 点配置・結合 | 平均転送積 | 平均結合積 | 平均合計 | 最大合計 |
| --- | ---: | ---: | ---: | ---: |
| 二剰余類・係数 | 770 | 2,001.46 | 2,771.46 | 5,056 |
| 二剰余類・評価 | 770 | 1,001.68 | 1,771.68 | 2,617 |
| 加法点・係数 | 770 | 2,415.23 | 3,185.23 | 5,056 |
| 加法点・評価 | 770 | 1,203.16 | 1,973.16 | 2,617 |

実KMBで以下を計測した。入口は合法145件と任意の生70語32件、結合は出力をあらかじめ任意値にした128件を使用した。入口と評価方式の結合には逆回路も作成し、全値、位相、作業線の不一致は0件。回路カーネルに公開位相マスク用レジスタはない。

| 片道KMB | Q | paid | 命令数 |
| --- | ---: | ---: | ---: |
| 生70症候から70評価値 | 840 | 0 | 352,088 |
| 次数6の選択行の結合・係数方式 | 816 | 8,232 | 242,648 |
| 同じ結合・評価方式 | 816 | 2,184 | 689,128 |

現状の位相部184,625 paidと端部片道10,316 paidを採用すると、260,000未満にする中間部の枠は片道27,371 paid。この転送スケジュールは770積を各42 paidの実装で置くと32,340 paidとなり、結合や選択制御を加える前に枠を超える。結合部の実測は局所改善を確認した。全抽出には、生存期間が重なる二行の可逆転送と量子データによるピボット・次数選択、右35語の生成と位相への接続が必要になる。 [生成・検証コード](wb_fma.py) [実測原票](evidence/wb.json)

## InvSqrt の高基数更新

公開のSyed生成器とahoirgのノートは、指数正規化、平方根、係数読出し、非復元型除算を組み合わせている。ここではDigit-by-Roundingの上位桁による選択を参考に、7ビットの切捨て除数と11ビットの切捨て分子で商を求め、正確な残差で最大1段補正する方式を作った。8回の基数8と末尾の基数2を使う。テーブル係数や既存位相角の再探索は実施していない。 [Buttsらの論文](https://www.acsel-lab.com/arithmetic/arith20/papers/ARITH20_Butts.pdf) [Syedの生成器](https://www.kaggle.com/datasets/syed3000/vqcc-own-circuit-portfolio) [ahoirgの提出ノート](https://www.kaggle.com/code/ahoirg/qcc-submit-verify-and-package)

- 全3,133,452入力で整数残差の不変条件を満たした。25ビットの計算結果を公式の丸め済み64ビット位相参照と比較し、違反0件。最大の許容差使用率は99.9259%、最小余裕は \(795{,}471\times2^{-64}\) ターン。位相ゲートの合成誤差はここに含まれない。
- 桁選択 \(\min(\lfloor n/a\rfloor,7)\) の可逆KMBは27Q・726 paidと34Q・282 paid。両方とも全131,072組とその逆計算で不一致0件。入力線を残す素直な末尾の配置は、入力22、商26、残差47の計95本を使う。桁選択のみでも内側7回で1,974 paidとなる。参加者が報告した37Q全回路の静的1,553 Toffoliと比べても、現行の桁選択器から全回路の費用改善は見込めない。 [参加者の全回路結果](https://zenn.dev/gixo/articles/kaggle-vqcc-invsqrt-qubit-reduction) [全入力の原票](evidence/invsqrt.json) [実KMBの原票](evidence/selector.json)

## InvSqrt の Tensor Train

既存V39のテンソルは既存KMBの到達可能なブール状態と位相修正を分解している。今回は入力22ビットの関数全体をTT-SVDで分解し、計算する固定小数点行列の幅も測った。生入力を直接入れる場合は最大ランク8、30小数ビットの誤差 \(7.39\times10^{-6}\)。偶数べきで仮数を正規化すると最大ランク6、30小数ビットの誤差 \(4.48\times10^{-8}\) で全合法入力の相対許容差を満たす。各成分を同時に保持する実装は仮数入力や積の一時領域を数えずに185ビットを要する。34Qへの収容と可逆化は未達。 [既存のV39](https://github.com/corcondor/gvqcc/blob/588e45a8ad9ca13c26005a20069f49432a5f01ed/research/invsqrt36_nonlinear_lending/V39_TENSOR_FACTOR.md) [全入力の原票](evidence/invsqrt.json)

## Chemistry のSOS双対

公式検証器はシフトを内部で固定し、両誤差を0.020 Ha以下、\(E_\mathrm{gap}>3.914898\)、\(\Lambda>49\) としている。実ANGLE 15本から復元した入力 \(X\) を固定し、\(A(z)=A_0-\sum_c z_cX_c\) に対して次の双対を実装した。先行のギャップ継続法・係数フィットに加え、固定角度と固定 \(X\) の部分問題に数値上下界を出す。 [公式検証器のピン](https://github.com/Inzainos/quantum-circuit-compilation/tree/4277c767440df9efb8a90860ae2ce47028e46ba9/verifiers/dfthcsos) [Rubin・Low・DePrince §IV](https://arxiv.org/html/2602.05069v2) [先行 #153](https://github.com/corcondor/gvqcc/pull/153)

\[
\begin{aligned}
g(z)&=c+\tfrac12\|z\|^2+2\,\mathrm{Tr}(-A(z))_+,\\
d(\rho)&=c-\langle\rho,A_0\rangle-\tfrac12\|\mathcal X^\top\rho\|^2,\qquad 0\preceq\rho\preceq2I.
\end{aligned}
\]

この緩和の数値上下界は \(3.74977523 \le \inf g\le3.74977889\) Ha。公式の精度条件・ギャップ下限を除いた部分問題の結果である。元の配列は \(E_\mathrm{gap}=3.914898000050016\)、\(\Lambda=282.4248831898\)。\(\Lambda\)を固定したギャップだけの公式費用削減上限は比で約 \(6.34\times10^{-12}\)。検証器の数値部分で下限近くまで動かした試行も同じ桁に収まった。同じギャップとTQで3%削減するなら \(\Lambda\) を約265.8493まで下げる必要がある。 [数値原票](evidence/sos.json)

2体因子では、各DFTHCブロックの \(w,W\) をC方向に同じ直交行列で回すと、二体Gram、\(\sum W_cX_c\)、\(\|W\|^2\) を保てる。この自由度で \(\Lambda\) のL1項を下げるため、絶対値の符号が変わる点とその間の停留点から各2列回転の最小値を計算した。9ブロックの8,910対すべてで減少0。各ブロックの係数行列の最小特異値は0.0619以上で、この係数行列の直交回転だけで列を消せるような近似零方向も見えなかった。 [直交回転のコード](copy_rotation.py) [実測原票](evidence/rotation.json)

## Chemistry の混合QROM

Loseyらの分解は疎なブロックと密なブロックを別の形式で扱い、異なる読出し器の費用も数える。競技内で同じ効果を検査するため、固定DFTHC形式で2ビットアドレスごとのアフィン項・二次項を一回のQROM走査で出すKMBを作った。先行のアフィン差分パッチに加え、表全体に必要な非線形項を数えた。公開実装のGivens角の連続再フィットは再実行していない。 [Loseyら §III-C](https://arxiv.org/html/2611.05603v1) [先行のアフィン差分](../../chemistry_affine_loader_v3_report.md) [参加者のDFTHCフィット](https://github.com/manwithacat/vqcc-tools/tree/main/tools/dfthc-refit) [参加者の公開コードとノート](https://github.com/nasir26/vqcc-kaggle)

実データからANGLE 15本を再構成し、パディングを含む2,048アドレス各2個のdirty出力で、読み出しと逆計算を照合した。位相と補助線を含め誤り0。公式と同じ復号・費用関数でも出力語は一致した。候補はANGLE 55Qで旧ANGLE 128Qより狭いが、全体は別工程の作業線が支配して405Q。各バッチ305個の有効タイルがすべて二次項を必要とした。共有走査と分離走査の片道費用はともに23,025 Toffoli、旧回路は3,185 Toffoli。公式費用の計算値は \(2.4278\times10^8\) から \(9.9586\times10^8\)。この表では、角度語の疎密を利用した削減は確認できなかった。 [ANGLE KMBの生成器](mixed_qrom.py) [全15本のSHAと原票](evidence/mixed_qrom.json)

## 再現

Python 3.12、KickMix 1.0.0、NumPy、SciPy、threadpoolctl。ChemistryとInvSqrtの整数位相照合にはピン留めした公式検証器を使用する。Chemistryの元NPZ SHA-256は原票に記載している。元の参照積分と元NPZは各自の公式・研究用データを指定する。

```bash
mkdir -p run
python wb_fma.py run/wb
python digit_selector.py run/selector
python invsqrt.py run/invsqrt.json --official-root "$OFFICIAL"
python sos_dual.py "$OFFICIAL" "$CHEM/submission.npz" run/sos
python copy_rotation.py "$OFFICIAL" "$CHEM/submission.npz" run/rotation
python mixed_qrom.py "$OFFICIAL" "$CHEM/submission.npz" run/loader
```

実KMBのZIPはDQI入口・結合とInvSqrt桁選択の前進・逆計算を収録している。DQIの試験入力とNative原票も収録。Chemistryの派生ANGLE KMBは生成コマンドと各回路のSHA-256を保存した。 [実KMB・試験入力・Native原票](evidence/score37-kmb.zip) [ZIPのSHA-256](evidence/archive.json)

実装コミット `a7d98b3b3fb4132dcbdb8a43afca1d969600ab04` のCIは2ジョブとも成功。Lean 4.35.0で5つの恒等式を検査し、DQIの全5本でNative計738件と独立C++の原票が一致した。CIの原票をブランチへ退避し、GitHubから取得したKMB ZIPのSHA-256も照合した。 [Leanソース](Representations.lean) [CI](https://github.com/corcondor/gvqcc/actions/runs/48842766010) [Lean・独立再生の原票](evidence/ci-receipts.zip)
