# DQI研究の必須方針 — 285k短縮デコーダーの全実装と公式検証

## 2026-12-11 JST 10:50 — 段階目標の明示変更（所有者指示）

所有者は「いきなりやれとは言ってない315kを切れればいい」と明示した。直近の開発・採用判定では、889Q以下、**両saltそれぞれ平均実行paid < 315,000、各102,400ショットで全誤り0**を第一段階の完成条件とする。285,000以下はその後の研究目標であり、第一段階の完成を妨げない。過去の285k必須の文言はこの第一段階の費用条件に限り読み替える。実KMB・生成器・検証原票の永続保存、同一入力/seedの回帰、未知支持・全重み、誤りゼロ、幅制約、無断採用・提出・マージ禁止は維持する。誤り修復のため演算部品を減らし、正しい中間量を直接配線で共有する。局所結果やCPU試作で完成を称しない。費用緩和は未検証回路の採用を認めるものではない。

## 最新GPTセッションの実装・実測

GPT（ChatGPT）の実測報告を新しい順に記載する。新しい実測を確認したら、対象・検証範囲・原票を添えてこの節の先頭を更新する。

### 2026-12-12 JST — B側35点の全再帰とA[2]への転送を物理測定（費用超過）

B側35点をすべて処理する889Q回路は片道807,364 paid。続くA[2]に35点分の同次更新を作用させ、残差の両成分を得るまで810,750 paid。A[2]への追加3,386 paidには逆元がない。B側の射影座標では向きの切り替えに630回の条件付き逆元を発行し、628,740 paidを消費した。全重みと特異例を含む554入力で前進・逆計算を照合した。Native 2シード・独立C++各12,072ショットで不一致0件、Lean 9定理とCI成功。GitHubから実KMB 8本を再取得してSHA-256を照合した。右側35係数と次数への全抽出、全DQI、公式両saltは未達。 [実KMB・生成器・原票](research/dqi889-loewner-chart-20261211/full35/RESULT_JA.md)

### 2026-12-12 JST — 49本の作業線でB側の同次残差を次へ渡した

B側の未処理点を1点1語で保持し、共有3語から両成分を復元する889Q回路を実装した。B[2]の2成分をB[3]の消去に実際に使う積和は、ピボット選択と零判定の共有で88,336→6,744 paid。生の70症候から3ピボットを実行し、ピボット情報を保持してB[3]・B[34]の各2成分を出す回路は片道19,614 paid、逆計算込み39,228 paid。15本の実KMBを重み0〜35と特異例を含む487入力で照合し、Native 2シード・独立C++各7,305回の全検査軸で誤り0件。Lean 8定理とCI成功。全35点の再帰、全抽出の片道、全DQIと公式両saltは未計測。 [実測・実KMB・原票](research/dqi889-loewner-chart-20261211/fraction_free/handoff/RESULT_JA.md)

### 2026-12-11 JST — 二剰余類の正規化なしの転送（部分実装）

A側35点の制約を取り込む変換は840Q・0 paid。A側2点を処理した後のB側の最初の残差の復元は882Q・152 paid。B側のピボットを処理した後、残り34点の非ピボット行に係数マスクを作用させる回路は889Q・752 paid。右側35語を与えられた共通係数で一括正規化する回路は889Q・4,094 paid。有限体上の階数1再帰は重み0〜35の288件で右側35係数と次数が一致し、実測した部分KMBは2シードと独立KMB再生で各13,072件すべて一致した。固定の第1成分だけでは区別できない重み4の2入力を保存した。階数1の参照実装は1入力あたり3,331積で、全抽出の物理配線と片道paid、全DQI、公式両saltは未達。 [実KMB・原票・Lean](research/dqi889-loewner-chart-20261211/fraction_free/RESULT_JA.md)

### 2026-12-11 JST — 70症候から右剰余類への物理抽出（費用条件未達）

生の70症候から先頭35症候、右剰余類35係数、補次数を返す889Qの可逆抽出を計測した。重み0〜35の288件を Native KickMix と独立再生器で確認し、片道2,854,616 paid。889Qの全KMBで公式入力の両salt各102,400ショットを完走し、復元・位相・補助線・公開マスクの誤りは各0件。平均 paid は default が6,995,219.54583984375、notebook-verification が6,995,218.63716796875。連分数縮約を使ったこの実験は315kの費用条件を満たさず、採用対象ではない。実KMB、非圧縮SHA-256、生成器、全800バッチの原票、Lean CI を研究ブランチに保存した。 [実測と再現手順](research/dqi889-loewner-chart-20261211/raw_extract/RESULT_JA.md)

### 2026-12-11 JST — 二剰余類 Loewner の実KMBとパディング（研究ブランチ）

- 最上段の右35点は、左転送の公開行列式を階数1の係数に掛けて分母列を得る。右側の35係数と6ビットのパディング量を受けるロケータ生成は889Q・4,142 paid／片道、分子生成は840Q・6,174 paid／片道。位相部の入口で49作業線を解放した。Loewner行列マスクの位相は840Q・0 paid。
- 独立C++ 10,616回、Native KickMixは同じ10,616入力を2 seedで実行し、値・位相・作業線・マスクの誤りが各0件。Lean 4.35.0の23定理とKMB再生成の[CIが成功](https://github.com/corcondor/gvqcc/actions/runs/48752497188)。
- 生の70症候から右側の35係数と次数を作る再帰中間部、競技用位相部への統合と公式両saltは未実施。V2の184,625 paidを仮定した場合、315,000未満までに中間部へ割り当てられるのは片道54,871 paid。[実測、実KMB、SHA、生成コード、原票](research/dqi889-loewner-chart-20261211/physical/RESULT_PHYSICAL_JA.md)

### 2026-12-11 JST — 誤り修復を目的とする共有の優先順位

所有者の指摘：誤りが残るなら単なる接続数・paid削減は目的を満たさない。共有は誤りをなくすために用いる。既存の正しい中間状態を復号・位相作用・逆計算・分岐判定の共通入力とし、同じ情報の独立再計算や不整合な別チャートへの切替を避ける。修復した入力・新規誤り・未修復入力を同一入力/seedで記録し、位相・値の正当性を優先する。等価な置換のみで既存誤り134→134の結果は不採用。単なる接続数増加は修復実績ではない。

- 別セッションの `62f12e8a` は、公開マスクが syndrome 双対空間に属する場合のみ生症候から直接符号を作用させ、残りは既存完全復号へ送る正確な切替。独立C++全KMB比較4608件で候補誤り0（Native/公式未実施）。4096件の平均334,132.44 paid。通常経路も停止した高費用の比較例であり、285k短縮版の代替・採用基準変更ではない。 [記録](https://github.com/corcondor/gvqcc/blob/research/889q-62f12e8a-error-first-20261211/research/889q-62f12e8a-error-first-20261211/RESULT.md)
- 二元症候写像 H について m=H^Tβ+ν なら位相指数 m^T e=β^T S+ν^T e。第1項は元の840量子線を直接共有できるが、第2項には未知支持の情報が必要。任意マスクに対し ν=0 を仮定しない。独立一様な49140ビットマスクが840次元双対空間に属する確率は2^(-48300)であり、一般入力の低費用化にはならない。 [残差位相再利用の既存研究](https://github.com/corcondor/gvqcc/blob/research/889q-residual-phase-reuse-20261211/research/dqi889-residual-phase-reuse/RESULT.md) は局所実装段階であり、全回路の結果ではない。
- 継続対象は既存の短縮復号経路内で残差・ピボット・ロケータ等を実際に共有して誤りを修復すること。局所位相器の反復、全復号への差し戻し、親回路との等価性だけを修復として数えない。889Q以下、両salt平均285000以下、公式各102400件で全誤り0の採用条件は維持する。これは研究優先順位の記録で、新規KMBを実装・検証した報告ではない。

### 2026-12-11 JST — 既存積の物理線キャッシュ（未採用）

- 親は回収できた歴史的短縮版 `2abc4bb8`、現行61c77130ではない。新規全KMB `de9f096e` は889Q、静的625,893→625,875 paid。既存CCXの前後からCXで積を保持し18箇所のCCXをCXに置換、CCZの直接再利用は0。追加HMRで乱数消費順が変わる。Native同一1,536件の親子4軸出力差0、自然位相誤り88→88、重み別46→46。公式salt先頭512件ずつは位相誤り32/34、全公式・Lean未実施。48項追跡は10静的paid減のみ、直接線・時間移送だけの走査は0減。再試行の代替成果としない。
- [生成器・18接続CSV・Native原票](https://github.com/corcondor/gvqcc/tree/aa63928e8bcb36184eec77800b466972f61b9e34/research/dqi-live-wire-affine-reuse-20261211)。実KMBの圧縮版はVercelの永続スナップショット `snap_TZEonbWuVqx6bt9SuxnLb7DgbB2H`（`dqi-live-wires-20261211`、`/tmp/live-wires/cached.kmb.zst`、保存期限7日）に生成済みファイルを含む。停止時スナップショット作成を確認、再開・再読取は未実施。GitHubへの実バイナリ収録はしていない。生SHA・圧縮SHA・固定親からの再現手順はREADME。要求された大規模な位相直接接続と285k修復は未達。

### 2026-12-11 JST — 61c77130の誤り集中、局所HMR、独立全回路の不採用・保存失敗

- **現行短縮版 `61c77130` は未修復。** 保存原票204,800件では位相誤り14,101件（最短経路12,001、通常経路重み35で2,100）。最短経路は全位相誤りの85.11%。費用帯は事後分類であり物理的分岐条件ではない。 [二重Hankelの研究記録](https://github.com/corcondor/gvqcc/blob/research/889q-selective-risk-two-hankel-20261211/research/889q-selective-risk-20261211/RESULT.md)
- **境界HMRは局所部品に限定。** 889Q、2,877→1,439静的paid、独立KMB再生18,432件で不一致0との実測記録。全DQI接続・Native・公式は未実施。1,438の削減を全回路の実行paidから直接引かない。 [局所生成器・原票](https://github.com/corcondor/gvqcc/tree/25d8efcf9028f3cdfaf95fa694efebeff602fd5c/research/889q-selective-risk-20261211)
- **独立全回路 `edc3c0a4` は費用超過で不採用。** 889Q、122,067,121命令、7,154,529 paid。Native各salt先頭256件と独立重み別256件、計768件で4軸誤り0。根探索を廃止しておらず285k短縮版の修復ではない。公式204,800件・Lean未実施。一時環境の期限切れで実KMBを退避できなかった。差分再生成器、入力ソースZIP固定SHA、検証スクリプト、実測原票のみ保存済み。再構築レシピの再実行は未確認。 [固定コミットの再現資料](https://github.com/corcondor/gvqcc/tree/5f1786c7cb9062ac8b62f86f27a5111f0c498378/research/dqi889-standalone-edc3c0a4-20261211)
- **継続対象は5,176 paidの最短経路の一般復号と位相直接計算。** 真の支持点を根とするP、マスクのトレース双対補間Mに対してQ = X^4094 M mod P、位相 = Tr(Σ Q_k S_{k+1})（S_j = Σ e_i x_i^j、非零支持点）。根列挙を避ける恒等式だが、ロケータ構築と剰余演算の可逆低費用実装は未達。7.15M paid系統の再試作や局所判定器の反復を代替成果にしない。285k/889Q/公式両salt誤り0の採用条件は維持する。

### 2026-12-10 JST — 二段のEuclid次数落ち補正と同一入力の実測

- **`d74d72ab`（889Q、前版と同じパディング入力）。** 同じ次数列外516件の位相誤りが前版 `78c12b36` の174件から160件に減った。固定512件の位相・復元誤り0件、平均実行284,893.84 paid。HMRに対する実行paid期待値は284,919.5から284,896に減った。
- **`f5f8f043`（889Q、正規化済みロケータ・分子）。** 次数2〜9の補正で、次数列外516件では174件から116件、独立の466件では158件から108件に減った。実行paid期待値は283,222.5。
- **`14f3129a`（889Q、正規化済みロケータ・分子）。** 次数7を補正した後に次数3が落ちる例を直し、次数2〜16対応版で同じ516件と独立の466件の位相誤りがともに0件。実行paid期待値は312,391.5。両比較で新規位相誤り・復元誤りは0件。いずれも生の70症候への接続は未実施で、公式の両saltは0ショット。 [実測と適用範囲](research/dqi889-pivot-phase/SPLIT_SELECTOR_JA.md) · [原票](research/dqi889-pivot-phase/split_selector_receipt.json)

### 2026-12-10 JST — パディング置換の削減と次数3・4の欠落補正

- **`b7a77fa7`（次数3追加、889Q）。** 固定512件で位相・復元誤り0件、平均実行283,076.62 paid。比較親 `0b62707c` の284,550.84 paidから1,474.22減。命令数24,484,432、静的286,142 paid。独立支持65,536件のうち次数列外242件のNative対比較では位相誤り96件から89件、新規0件。
- **`78c12b36`（次数3・4追加、889Q）。** 同じ対比較で位相誤り96件から85件、新規0件。固定512件で位相・復元誤り0件、平均実行284,902.80 paid、命令数24,512,768。両版とも位相計算部品で、生の70症候への接続と公式両saltは未実施。 [実測と検証範囲](research/dqi889-pivot-phase/RESULT.md) · [原票](research/dqi889-pivot-phase/scatter_pivot_receipt.json)

### 2026-12-10 JST — 次数7・2の欠落を補正した位相計算部品 `0b62707c`

- **889Q、25,070,268命令、静的287,476 paid。** 固定512件で平均実行284,550.84 paid。比較親 `e36b8491` から命令数は19.1%減り、位相誤りは1件から0件、復元誤りは0件。独立支持65,536件のうち次数列外249件のNative対比較では位相誤り120件から104件、新規0件。入力はパディング済みロケータと分子。生の70症候への接続と公式両saltは未実施。 [実測と検証範囲](research/dqi889-pivot-phase/RESULT.md)

### 2026-12-09 21:02 JST — 位相計算部品のNative実測とCPU復号試作

- **位相計算部品をNative KickMix 1.0.0で検証。** 889Q、重み0〜35を各1件ずつ試した36件で位相・モーメント復元・補助線の誤りは各0件。中間状態の比較は4,212件すべて一致した。1ショットあたり1,789,716 paidで、費用超過により不採用。検証時はロケータ多項式と35個のモーメントを与え、公開マスクの変換を検証側で行った。70症候からの復号を含む全KMBへの統合、公式両salt、Leanは未実施。同セッションでは低費用親回路 `17085402` の非圧縮SHA-256も照合した。 [Native実測原票](https://github.com/corcondor/gvqcc/blob/cd1c84ec86dac5a6cde2c6f802ee5815e6e54261/research/dqi889-mobius-raw-moments/streamed_cyclic_native_receipt.json) · [検証範囲](https://github.com/corcondor/gvqcc/blob/cd1c84ec86dac5a6cde2c6f802ee5815e6e54261/research/dqi889-mobius-raw-moments/RHS_GAUGE_STREAMED_NATIVE_NOT_ADOPTED.md)
- **CPU復号試作。** 同じ144入力で平均有限体乗算回数が2,860.3472回から2,580.125回に減り、位相誤りは0件。全KMBでの実行paidは未計測。公式両saltとLeanは未実施。 [CPU実測原票](https://github.com/corcondor/gvqcc/blob/cd1c84ec86dac5a6cde2c6f802ee5815e6e54261/research/dqi889-mobius-raw-moments/rhs_gauge_radix_phase_receipt.json)

### 2026-12-09 21:01 JST — 全KMB `da44e560` の独立C++実測

- 比較対象 `2abc4bb8` と同じ889Q。公開マスク参照に7+5ビットの部分集合メビウス反転を用い、短縮経路1回あたりのpaidを8,394から8,060に削減した（334 paid減）。全命令数は179,493,552から179,321,490に減少。候補の非圧縮SHA-256は `da44e5600d2cc79fc386edea3e1a991177b4c54167232841742fe8646ae38cec`。
- 独立C++ KMBインタープリタで同一の512ショットを比較し、平均paidは288,327.5625から288,280.59375に減少した。この比較では平均285,000 paid以下の条件は未達。位相誤りは26件のままで、新規位相誤りは0件。復元・補助線・公開マスクの誤りは各0件。一般の未知支持復号器は未実装。Native KickMix・公式両salt・Leanは未実施で、回路は未採用。 [全KMBの実測記録](https://github.com/corcondor/gvqcc/blob/0c517ec6c519edfbdc55d9f724812eda99dc8a22/research/889q-short-rank35-20261209/short-mobius-da44e560/RESULT.md)

### 2026-12-09 16:42 JST — 先行するCPU復号試作

- 共通の144件と追加の631件で位相誤り0件（計775件）。この追加検証の対象は先行版。 [先行版の比較と追加検証](https://github.com/corcondor/gvqcc/blob/0cd7059cfa5973be6ec471e89fe4e5866ee2e21e/research/dqi889-mobius-raw-moments/JOINT_SCHUR_DIVISOR_REDUCTION_NOT_ADOPTED.md)

この後に提案されたノルム合同類による縮約は設計段階で、全KMBの実装と実行paidは未検証。

## 2026-12-11 JST — 位相の独立計算を再設計する（設計仮説・未実装）

所有者の指摘：「そもそも位相計算をするのが悪いだろ」。必要なのは正しい対角位相作用であり、位相ビットや全4095点の振幅を別途生成することではない。最短経路の復号・座標変換・位相作用を一体化する方針を優先検討する。

- あるチャート t で誤りベクトル e = A_t y が成り立つとき、二元内積 m^T e = (A_t^T m)^T y による双対輸送で、誤りベクトルや位相ビットを明示的に生成しない作用を構成できる。A_t が量子データ依存ならコヒーレントな制御が必要で、古典側に無償移送できるとは限らない。
- 任意の公開マスクに対する位相作用は必須。マスク単位ベクトルに対する作用は誤りベクトルの各ビットを識別するため、支持情報への依存性自体は除去できない。
- 根列挙や後段の位相専用計算を繰り返すのではなく、短縮復号の消去・基底変換に位相作用を融合し、逆計算と共通化する。最短経路の未知支持の正当性と任意マスクへの対応を同時に確かめる。
- これは設計方針と代数的恒等式の記録であり、新規KMB、費用削減、公式検証成功の主張ではない。285k/889Q/公式両saltの誤りゼロ条件は維持する。

## 最優先・非交渉条件

2026-12-09 JST、リポジトリ所有者の明示指示に基づく。以後のDQI関連の全セッション・AIエージェント・PRに適用し、所有者が明示的に変更するまで有効。2026-11-28の316k系統限定指示は本指示で更新・置換する。

- **開発対象は既に平均285,000 paid以下を達成している最新の短縮版全DQI回路。その短縮デコーダーそのものを書き換えて誤りをなくす。** 旧332k/334k/316k系統、旧ドナー、完全復号への差し戻しで開発を代替しない。古い系統は数学・実装・比較の参照に限定する。親回路の再検証は新規実装ではない。
- 作業開始前に **GPT（ChatGPT）の最新セッション・共有成果物を優先して** 実KMB、生成ソース、非圧縮SHA-256、分岐仕様、誤り・費用原票を回収し、時系列と系譜を照合する。GitHubは成果の蓄積先であり、更新が遅れている場合はGPT側の検証済み新情報を優先する。取得できない場合は共有成果物、リリース、ライブラリ、既存再現経路から復元を試み、取得できないことを成功と扱わない。
- **確率的整数論（約数関数、素数・素因数分解、乗法指標、剰余類・合同構造、有限体の乗法群 4095 = 3^2 × 5 × 7 × 13 等）を短縮版の復号アルゴリズム自体の再設計・縮約に用いる。** 単なるトレース置換、乱数による探索、既存局所ゲートの置換、根探索だけのCPU高速化、固定34点だけの補完、既知の解を外部から与える方法で代替しない。必要なら新しい数学を構築し、入力依存の選択と正確な補完・検証・逆計算を回路内で実現する。確率的手法を使っても誤りゼロ条件を緩めない。
- 全重み0〜35・未知支持・特異ケースを扱い、元の70症候から未知支持・振幅の復元または等価な位相計算、位相付与、シンドローム・補助線・公開マスクの復元まで短縮版全KMBに統合する。通常経路との接続を維持し、全体平均費用を評価する。外部CPUでの入力依存復号や検証入力・seedを利用した特例化は禁止。
- **完成条件は同一の新規全回路で同時達成：889Q以下、defaultおよびnotebook-verificationの両saltそれぞれ平均実行paid 285,000以下、各102,400ショットで復元・位相・補助線・公開マスクの誤り0。** Native KickMixで同一入力・初期測定seedの回帰と全重み・既存反例の検査を行い、候補自身のSHAを用いた公式両saltの全検証まで実行する。256件だけでは完成扱いしない。数学的正当性を厳密に検討し、Leanの証明・CIを記録する。
- **成果は新規全KMB、再現生成ソース、親子SHA、Native/公式実測原票、幅・命令数・平均paid・誤り内訳、反例、再現手順で示す。** CPU結果、部分KMB、親回路再計測、試算、古い回路のPASS、計画だけを完成・改善と報告しない。条件未達や実行不能は具体的な数値・阻害箇所とともに明記し、未達をPASSと偽らない。
- **成果物の保存を検証に先行させる。** 一時環境で全KMBを生成した時点で、KMB本体・生成器・依存関係・再現コマンド・SHA-256を永続領域（GitHubのリリース等、大容量に対応する領域）へ退避し、再取得とハッシュ照合を行う。検証原票もバッチごとに退避し、保存先をGitHubの記録へ追記する。期限切れ後の復旧や所有者への再添付依頼を通常の手順にしない。実バイナリが未保存ならその状態を明記し、再生成コードのみで保存完了と称さない。実行環境の寿命と保存時間を先に見積もる。
- 毎回同じ確認・失敗・旧版の探索を繰り返さない。GitHub上の既存研究を最初に引き継ぎ、結果と失敗理由をGitHubに蓄積する。提出可能な全KMBの完成を最優先とする。所有者の明示許可なく競技提出・採用・マージしない。
- 最新のGPT成果から、誤り修復と費用削減を分けて測り、両方を同一の新規全KMBで達成する。局所改善は引き継ぐが、それのみで終了しない。旧版の誤り率を新候補に流用せず、新候補自身の公式検証で判定する。

## 旧研究の参照

- #678は歴史的記録であり、新規開発の起点・現行誤り率・現行限界の根拠として使用しない。 [旧研究記録 PR #678](https://github.com/corcondor/gvqcc/pull/678)
- `2abc4bb8`、`10db553c`、`81aef7bc` は歴史的参照点とする。

## English summary for automated coding agents

**Prioritize the latest GPT session artifacts and verification receipts over stale GitHub research summaries; PR #678 is historical, not the current development baseline or error estimate. Develop the newest existing <=285k mean-paid shortened DQI lineage only. Rewrite the shortened decoder itself using probabilistic number theory (divisor functions, primes, factorization, multiplicative characters, congruence classes, and the GF(4096) multiplicative group).** Do not substitute old 316k/332k/334k circuits, a full-decoder fallback, parent-only verification, CPU-only root finding, or a local phase kernel for the requested implementation. Support unknown locations and all weights 0–35, integrate syndrome-to-phase-to-restored-syndrome processing into a real full KMB, and verify actual candidate SHA with Native KickMix, same-input/measurement-seed regressions, and both official salts (102,400 shots each). Acceptance requires Q <= 889, mean executed paid <= 285000 on each salt, and zero restoration/phase/ancilla/public-mask errors. Preserve code, artifact hashes, full receipts, Lean evidence, and repro instructions. The older 316k-only directive is superseded. No adoption, merge, or competition submission without owner authorization.
