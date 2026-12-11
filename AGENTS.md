# DQI研究の必須方針 — 285k短縮デコーダーの全実装と公式検証

## 最新GPTセッションの実装・実測

GPT（ChatGPT）の実測報告を新しい順に記載する。新しい実測を確認したら、対象・検証範囲・原票を添えてこの節の先頭を更新する。

### 900Q比較研究 — ロンスキアン平方根留数の全回路への接続

`cb13a9ca` は900Qの全KMBです。同一入力と測定seedの1,792件で位相・量子出力・paidが親と一致しました。候補自身の公式両saltと4,026区間の有限体基底の照合を記録しました。 [測定と再現](research/dqi900-paid-reduction-20261210/WRONSKIAN_FULL_RESIDUE.md)

### 900Q比較研究 — 位相判定6箇所の全幅化

`4795d053` の全900Qで位相判定6箇所を復元しました。同一の通常分布204,800件で前回の位相誤り2件が消え、採点費用は両saltで約0.45%減りました。候補自身のSHAを使う公式値、全KMBの差分、有限体座標変換の導出を記録しました。 [全回路の測定と数学](research/dqi900-paid-reduction-20261210/DQI_SCORE_EXACT_CHECKS.md)

### 900Q比較研究 — 測定対象移送の復元修正

- **`ecc4edfd` は900Q・248,226,140命令。** 元の70症候から始まる全回路を公式の各102,400ショットで検証しました。既定saltは復元0・位相0、Notebookは復元1・位相0です。平均実行paidはそれぞれ315,821.71、315,823.19です。
- **`20156fae` は900Q・149,019,937命令。** 64乗で座標を変えた全回路では、公式の復元誤りが両saltで各1件でした。位相誤りは既定1件、Notebook 0件です。両saltで復元誤り0件の目標は未達です。 [900Q比較研究の公式結果と原票](research/dqi900-paid-reduction-20261210/RESTORATION.md)

### 2026-12-09 21:02 JST — 位相計算部品のNative実測とCPU復号試作

- **位相計算部品をNative KickMix 1.0.0で検証。** 889Q、重み0〜35を各1件ずつ試した36件で位相・モーメント復元・補助線の誤りは各0件。中間状態の比較は4,212件すべて一致した。1ショットあたり1,789,716 paidで、費用超過により不採用。検証時はロケータ多項式と35個のモーメントを与え、公開マスクの変換を検証側で行った。70症候からの復号を含む全KMBへの統合、公式両salt、Leanは未実施。同セッションでは低費用親回路 `17085402` の非圧縮SHA-256も照合した。 [Native実測原票](https://github.com/corcondor/gvqcc/blob/cd1c84ec86dac5a6cde2c6f802ee5815e6e54261/research/dqi889-mobius-raw-moments/streamed_cyclic_native_receipt.json) · [検証範囲](https://github.com/corcondor/gvqcc/blob/cd1c84ec86dac5a6cde2c6f802ee5815e6e54261/research/dqi889-mobius-raw-moments/RHS_GAUGE_STREAMED_NATIVE_NOT_ADOPTED.md)
- **CPU復号試作。** 同じ144入力で平均有限体乗算回数が2,860.3472回から2,580.125回に減り、位相誤りは0件。全KMBでの実行paidは未計測。公式両saltとLeanは未実施。 [CPU実測原票](https://github.com/corcondor/gvqcc/blob/cd1c84ec86dac5a6cde2c6f802ee5815e6e54261/research/dqi889-mobius-raw-moments/rhs_gauge_radix_phase_receipt.json)

### 2026-12-09 21:01 JST — 全KMB `da44e560` の独立C++実測

- 比較対象 `2abc4bb8` と同じ889Q。公開マスク参照に7+5ビットの部分集合メビウス反転を用い、短縮経路1回あたりのpaidを8,394から8,060に削減した（334 paid減）。全命令数は179,493,552から179,321,490に減少。候補の非圧縮SHA-256は `da44e5600d2cc79fc386edea3e1a991177b4c54167232841742fe8646ae38cec`。
- 独立C++ KMBインタープリタで同一の512ショットを比較し、平均paidは288,327.5625から288,280.59375に減少した。この比較では平均285,000 paid以下の条件は未達。位相誤りは26件のままで、新規位相誤りは0件。復元・補助線・公開マスクの誤りは各0件。一般の未知支持復号器は未実装。Native KickMix・公式両salt・Leanは未実施で、回路は未採用。 [全KMBの実測記録](https://github.com/corcondor/gvqcc/blob/0c517ec6c519edfbdc55d9f724812eda99dc8a22/research/889q-short-rank35-20261209/short-mobius-da44e560/RESULT.md)

### 2026-12-09 16:42 JST — 先行するCPU復号試作

- 共通の144件と追加の631件で位相誤り0件（計775件）。この追加検証の対象は先行版。 [先行版の比較と追加検証](https://github.com/corcondor/gvqcc/blob/0cd7059cfa5973be6ec471e89fe4e5866ee2e21e/research/dqi889-mobius-raw-moments/JOINT_SCHUR_DIVISOR_REDUCTION_NOT_ADOPTED.md)

この後に提案されたノルム合同類による縮約は設計段階で、全KMBの実装と実行paidは未検証。

## 最優先・非交渉条件

2026-12-09 JST、リポジトリ所有者の明示指示に基づく。以後のDQI関連の全セッション・AIエージェント・PRに適用し、所有者が明示的に変更するまで有効。2026-11-28の316k系統限定指示は本指示で更新・置換する。

- **開発対象は既に平均285,000 paid以下を達成している最新の短縮版全DQI回路。その短縮デコーダーそのものを書き換えて誤りをなくす。** 旧332k/334k/316k系統、旧ドナー、完全復号への差し戻しで開発を代替しない。古い系統は数学・実装・比較の参照に限定する。親回路の再検証は新規実装ではない。
- 作業開始前に **GPT（ChatGPT）の最新セッション・共有成果物を優先して** 実KMB、生成ソース、非圧縮SHA-256、分岐仕様、誤り・費用原票を回収し、時系列と系譜を照合する。GitHubは成果の蓄積先であり、更新が遅れている場合はGPT側の検証済み新情報を優先する。取得できない場合は共有成果物、リリース、ライブラリ、既存再現経路から復元を試み、取得できないことを成功と扱わない。
- **確率的整数論（約数関数、素数・素因数分解、乗法指標、剰余類・合同構造、有限体の乗法群 4095 = 3^2 × 5 × 7 × 13 等）を短縮版の復号アルゴリズム自体の再設計・縮約に用いる。** 単なるトレース置換、乱数による探索、既存局所ゲートの置換、根探索だけのCPU高速化、固定34点だけの補完、既知の解を外部から与える方法で代替しない。必要なら新しい数学を構築し、入力依存の選択と正確な補完・検証・逆計算を回路内で実現する。確率的手法を使っても誤りゼロ条件を緩めない。
- 全重み0〜35・未知支持・特異ケースを扱い、元の70症候から未知支持・振幅の復元または等価な位相計算、位相付与、シンドローム・補助線・公開マスクの復元まで短縮版全KMBに統合する。通常経路との接続を維持し、全体平均費用を評価する。外部CPUでの入力依存復号や検証入力・seedを利用した特例化は禁止。
- **完成条件は同一の新規全回路で同時達成：889Q以下、defaultおよびnotebook-verificationの両saltそれぞれ平均実行paid 285,000以下、各102,400ショットで復元・位相・補助線・公開マスクの誤り0。** Native KickMixで同一入力・初期測定seedの回帰と全重み・既存反例の検査を行い、候補自身のSHAを用いた公式両saltの全検証まで実行する。256件だけでは完成扱いしない。数学的正当性を厳密に検討し、Leanの証明・CIを記録する。
- **成果は新規全KMB、再現生成ソース、親子SHA、Native/公式実測原票、幅・命令数・平均paid・誤り内訳、反例、再現手順で示す。** CPU結果、部分KMB、親回路再計測、試算、古い回路のPASS、計画だけを完成・改善と報告しない。条件未達や実行不能は具体的な数値・阻害箇所とともに明記し、未達をPASSと偽らない。
- 毎回同じ確認・失敗・旧版の探索を繰り返さない。GitHub上の既存研究を最初に引き継ぎ、結果と失敗理由をGitHubに蓄積する。提出可能な全KMBの完成を最優先とする。所有者の明示許可なく競技提出・採用・マージしない。
- 最新のGPT成果から、誤り修復と費用削減を分けて測り、両方を同一の新規全KMBで達成する。局所改善は引き継ぐが、それのみで終了しない。旧版の誤り率を新候補に流用せず、新候補自身の公式検証で判定する。

## 旧研究の参照

- #678は歴史的記録であり、新規開発の起点・現行誤り率・現行限界の根拠として使用しない。 [旧研究記録 PR #678](https://github.com/corcondor/gvqcc/pull/678)
- `2abc4bb8`、`10db553c`、`81aef7bc` は歴史的参照点とする。

## English summary for automated coding agents

**Prioritize the latest GPT session artifacts and verification receipts over stale GitHub research summaries; PR #678 is historical, not the current development baseline or error estimate. Develop the newest existing <=285k mean-paid shortened DQI lineage only. Rewrite the shortened decoder itself using probabilistic number theory (divisor functions, primes, factorization, multiplicative characters, congruence classes, and the GF(4096) multiplicative group).** Do not substitute old 316k/332k/334k circuits, a full-decoder fallback, parent-only verification, CPU-only root finding, or a local phase kernel for the requested implementation. Support unknown locations and all weights 0–35, integrate syndrome-to-phase-to-restored-syndrome processing into a real full KMB, and verify actual candidate SHA with Native KickMix, same-input/measurement-seed regressions, and both official salts (102,400 shots each). Acceptance requires Q <= 889, mean executed paid <= 285000 on each salt, and zero restoration/phase/ancilla/public-mask errors. Preserve code, artifact hashes, full receipts, Lean evidence, and repro instructions. The older 316k-only directive is superseded. No adoption, merge, or competition submission without owner authorization.
