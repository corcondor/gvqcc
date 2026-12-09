# DQI研究の必須方針 — 285k短縮デコーダーの全実装と公式検証

2026-12-09 JST、リポジトリ所有者の明示指示に基づく。以後のDQI関連の全セッション・AIエージェント・PRに適用し、所有者が明示的に変更するまで有効。2026-11-28の316k系統限定指示は本指示で更新・置換する。

## 最優先・非交渉条件

- **開発対象は既に平均285,000 paid以下を達成している最新の短縮版全DQI回路。その短縮デコーダーそのものを書き換えて誤りをなくす。** 旧332k/334k/316k系統、旧ドナー、完全復号への差し戻しで開発を代替しない。古い系統は数学・実装・比較の参照に限定する。親回路の再検証は新規実装ではない。
- 作業開始前に最新のGitHub PR・研究記録（2026-12-09時点では [#678](https://github.com/corcondor/gvqcc/pull/678)）と他セッションの成果を照合し、最新の適格な短縮版の実KMB、生成ソース、非圧縮SHA-256、分岐仕様、誤り・費用原票を取得する。2abc4bb8、10db553c、81aef7bcは歴史的な低費用参照点であり、最新版があるならそちらを優先する。取得できない場合はリリース、ライブラリ、既存再現経路から復元を試み、取得できないことを成功と扱わない。
- **確率的整数論（約数関数、素数・素因数分解、乗法指標、剰余類・合同構造、有限体の乗法群 4095 = 3^2 × 5 × 7 × 13 等）を短縮版の復号アルゴリズム自体の再設計・縮約に用いる。** 単なるトレース置換、乱数による探索、既存局所ゲートの置換、根探索だけのCPU高速化、固定34点だけの補完、既知の解を外部から与える方法で代替しない。必要なら新しい数学を構築し、入力依存の選択と正確な補完・検証・逆計算を回路内で実現する。確率的手法を使っても誤りゼロ条件を緩めない。
- 全重み0〜35・未知支持・特異ケースを扱い、元の70症候から未知支持・振幅の復元または等価な位相計算、位相付与、シンドローム・補助線・公開マスクの復元まで短縮版全KMBに統合する。通常経路との接続を維持し、全体平均費用を評価する。外部CPUでの入力依存復号や検証入力・seedを利用した特例化は禁止。
- **完成条件は同一の新規全回路で同時達成：889Q以下、defaultおよびnotebook-verificationの両saltそれぞれ平均実行paid 285,000以下、各102,400ショットで復元・位相・補助線・公開マスクの誤り0。** Native KickMixで同一入力・初期測定seedの回帰と全重み・既存反例の検査を行い、候補自身のSHAを用いた公式両saltの全検証まで実行する。256件だけでは完成扱いしない。数学的正当性を厳密に検討し、Leanの証明・CIを記録する。
- **成果は新規全KMB、再現生成ソース、親子SHA、Native/公式実測原票、幅・命令数・平均paid・誤り内訳、反例、再現手順で示す。** CPU結果、部分KMB、親回路再計測、試算、古い回路のPASS、計画だけを完成・改善と報告しない。条件未達や実行不能は具体的な数値・阻害箇所とともに明記し、未達をPASSと偽らない。
- 毎回同じ確認・失敗・旧版の探索を繰り返さない。GitHub上の既存研究を最初に引き継ぎ、結果と失敗理由をGitHubに蓄積する。提出可能な全KMBの完成を最優先とする。所有者の明示許可なく競技提出・採用・マージしない。

## English summary for automated coding agents

**Develop the newest existing <=285k mean-paid shortened DQI lineage only. Rewrite the shortened decoder itself using probabilistic number theory (divisor functions, primes, factorization, multiplicative characters, congruence classes, and the GF(4096) multiplicative group).** Do not substitute old 316k/332k/334k circuits, a full-decoder fallback, parent-only verification, CPU-only root finding, or a local phase kernel for the requested implementation. Support unknown locations and all weights 0–35, integrate syndrome-to-phase-to-restored-syndrome processing into a real full KMB, and verify actual candidate SHA with Native KickMix, same-input/measurement-seed regressions, and both official salts (102,400 shots each). Acceptance requires Q <= 889, mean executed paid <= 285000 on each salt, and zero restoration/phase/ancilla/public-mask errors. Preserve code, artifact hashes, full receipts, Lean evidence, and repro instructions. The older 316k-only directive is superseded. No adoption, merge, or competition submission without owner authorization.
