# DQI研究の必須方針 — 285k短縮デコーダーの全実装と公式検証

2026-12-09 JST、リポジトリ所有者の明示指示に基づく。以後のDQI関連の全セッション・AIエージェント・PRに適用し、所有者が明示的に変更するまで有効。2026-11-28の316k系統限定指示は本指示で更新・置換する。

## 最優先・非交渉条件

- **開発対象は既に平均285,000 paid以下を達成している最新の短縮版全DQI回路。その短縮デコーダーそのものを書き換えて誤りをなくす。** 旧332k/334k/316k系統、旧ドナー、完全復号への差し戻しで開発を代替しない。古い系統は数学・実装・比較の参照に限定する。親回路の再検証は新規実装ではない。
- 作業開始前に **GPT（ChatGPT）の最新セッション・共有成果物を優先して** 実KMB、生成ソース、非圧縮SHA-256、分岐仕様、誤り・費用原票を回収し、時系列と系譜を照合する。GitHubは成果の蓄積先であり、更新が遅れている場合はGPT側の検証済み新情報を優先する。#678は歴史的記録であり、新規開発の起点・現行誤り率・現行限界の根拠として使用しない。2abc4bb8、10db553c、81aef7bcも歴史的参照点とする。取得できない場合は共有成果物、リリース、ライブラリ、既存再現経路から復元を試み、取得できないことを成功と扱わない。
- **確率的整数論（約数関数、素数・素因数分解、乗法指標、剰余類・合同構造、有限体の乗法群 4095 = 3^2 × 5 × 7 × 13 等）を短縮版の復号アルゴリズム自体の再設計・縮約に用いる。** 単なるトレース置換、乱数による探索、既存局所ゲートの置換、根探索だけのCPU高速化、固定34点だけの補完、既知の解を外部から与える方法で代替しない。必要なら新しい数学を構築し、入力依存の選択と正確な補完・検証・逆計算を回路内で実現する。確率的手法を使っても誤りゼロ条件を緩めない。
- 全重み0〜35・未知支持・特異ケースを扱い、元の70症候から未知支持・振幅の復元または等価な位相計算、位相付与、シンドローム・補助線・公開マスクの復元まで短縮版全KMBに統合する。通常経路との接続を維持し、全体平均費用を評価する。外部CPUでの入力依存復号や検証入力・seedを利用した特例化は禁止。
- **完成条件は同一の新規全回路で同時達成：889Q以下、defaultおよびnotebook-verificationの両saltそれぞれ平均実行paid 285,000以下、各102,400ショットで復元・位相・補助線・公開マスクの誤り0。** Native KickMixで同一入力・初期測定seedの回帰と全重み・既存反例の検査を行い、候補自身のSHAを用いた公式両saltの全検証まで実行する。256件だけでは完成扱いしない。数学的正当性を厳密に検討し、Leanの証明・CIを記録する。
- **成果は新規全KMB、再現生成ソース、親子SHA、Native/公式実測原票、幅・命令数・平均paid・誤り内訳、反例、再現手順で示す。** CPU結果、部分KMB、親回路再計測、試算、古い回路のPASS、計画だけを完成・改善と報告しない。条件未達や実行不能は具体的な数値・阻害箇所とともに明記し、未達をPASSと偽らない。
- 毎回同じ確認・失敗・旧版の探索を繰り返さない。GitHub上の既存研究を最初に引き継ぎ、結果と失敗理由をGitHubに蓄積する。提出可能な全KMBの完成を最優先とする。所有者の明示許可なく競技提出・採用・マージしない。

## GPT側の新しい研究記録（2026-12-09 JST）

- 実KMBの確認済み参照点: [da44e560](https://github.com/corcondor/gvqcc/blob/research/889q-short-mobius-da44e560/research/889q-short-rank35-20261209/short-mobius-da44e560/RESULT.md)。非圧縮SHA-256 `da44e5600d2cc79fc386edea3e1a991177b4c54167232841742fe8646ae38cec`。889Q、短縮経路8394→8060 paid（-334）、全179493552→179321490命令。独立C++ KMBインタープリタによる同一512ショットで平均288327.5625→288280.59375 paid、位相誤り26→26、復元・補助線・公開マスクの誤り0、新規位相不一致0。7+5ビット部分集合メビウス反転による物理的改善であるが、一般の未知支持復号器ではなく、公式両salt・Native KickMix・Leanは未実施。採用済み・285k達成・公式スコア更新と扱わない。
- 別GPTセッションの数論的メビウス反転＋二項係数CPU復号の報告は、775件で誤り0、平均2860有限体乗算。別の889Q Native中間状態検査の報告は4212/4212一致、1789716 paid。これらは会話報告段階であり、同一全KMBの成果とは混同しない。元の生成ソース・実KMB・原票を回収してから統合判断する。
- 最新のGPT成果から、誤り修復と費用削減を分けて測り、両方を同一の新規全KMBで達成する。局所改善は引き継ぐが、それのみで終了しない。旧版の誤り率を新候補に流用せず、新候補自身の公式検証で判定する。
- この節は研究引継ぎの更新であり、下記の採用条件の緩和、回路の採用・提出・マージではない。より新しいGPT側の実測があれば更新する。

## English summary for automated coding agents

**Prioritize the latest GPT session artifacts and verification receipts over stale GitHub research summaries; PR #678 is historical, not the current development baseline or error estimate. Develop the newest existing <=285k mean-paid shortened DQI lineage only. Rewrite the shortened decoder itself using probabilistic number theory (divisor functions, primes, factorization, multiplicative characters, congruence classes, and the GF(4096) multiplicative group).** Do not substitute old 316k/332k/334k circuits, a full-decoder fallback, parent-only verification, CPU-only root finding, or a local phase kernel for the requested implementation. Support unknown locations and all weights 0–35, integrate syndrome-to-phase-to-restored-syndrome processing into a real full KMB, and verify actual candidate SHA with Native KickMix, same-input/measurement-seed regressions, and both official salts (102,400 shots each). Acceptance requires Q <= 889, mean executed paid <= 285000 on each salt, and zero restoration/phase/ancilla/public-mask errors. Preserve code, artifact hashes, full receipts, Lean evidence, and repro instructions. The older 316k-only directive is superseded. No adoption, merge, or competition submission without owner authorization.
