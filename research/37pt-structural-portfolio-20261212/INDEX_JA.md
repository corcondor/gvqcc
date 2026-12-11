# GVQCC 37点研究：実KMB・生成器・検証原票の索引

33.71の元の比較ポートフォリオ（過去のローカル公式評価）と今回の研究回路を区別する。リンクは固定コミット。研究用、未採用、未提出。

| 系列 | 成果物と原票 | 検証の到達点 |
|---|---|---|
| 37点の費用予算・5方式比較 | [総合台帳・計算コード・基準原票](https://github.com/corcondor/gvqcc/tree/6ea49e7874fc9d63ccaad3f111e0ca5e2db7226a/research/37pt-structural-portfolio-20261212) | 目標費用を逆算。33.71更新なし。 |
| DQI 評価点入口 | [KMB 5本と生成器](https://github.com/corcondor/gvqcc/tree/3f48c1ead3818f0554c5d427850b323692d729f8/research/dqi-wb-evaluation-20261211) | 840Q・線形変換0 paid。871Qの初回ピボットまで。 |
| DQI 2点一括 | [KMB 5本とNative原票](https://github.com/corcondor/gvqcc/tree/f956337935d3b2c3b980c271dd6ea9ebd434f77b/research/dqi-wb-two-point-delayed-20261212) | 889Q・第4ピボット選択まで2,297 paid/方向。 |
| DQI 第4更新と残差共有 | [KMB 14本とNative原票](https://github.com/corcondor/gvqcc/tree/00f1b4a2d45cdb063e43d0e3a23da745c0fb36bf/research/dqi-wb-four-point-shared-20261212) | 同じ889Q・同出力で往復28,448→18,848。70点全復号・公式未実施。 |
| InvSqrt 高基数 | [KMB 6本・限定範囲の公式検証器原票](https://github.com/corcondor/gvqcc/tree/c66d94dadf2b758d569605e55e56e8a9ecbf77f4/research/invsqrt-radix8-exact-residual-20261211) | radix-8全KMBは競争費用超過。 |
| InvSqrt TT | [31Q全KMB・全合法入力各1回の両salt原票](https://github.com/corcondor/gvqcc/tree/e7c3b0e7eb67b1c39c85398d43f59eb6b5a56a8b/research/invsqrt-qtt-phase-20261211) | PASSだが競争費用超過。 |
| InvSqrt 補正3次・積を保存しない位相 | [KMB 17本・コード・Native原票・全域数値モデル](https://github.com/corcondor/gvqcc/tree/8e93b70cdd18734479a91e61a122126ac36997a8/research/invsqrt-cubic-phase-no-product-20261212) | 34Q局所位相はToffoliゼロ、154精密回転。22Qの8区間統合は基準費用超過。 |
| InvSqrt 補正3次・入力からの接続 | [34Qの実KMB6本・生成器・Native原票](https://github.com/corcondor/gvqcc/tree/8bd4650ab52f00f8329bc0da40d8f4d7c3c9d6cb/research/invsqrt-cubic-delta-connected-20261212) | 固定3区間で入力から生成・位相・復元。共有QROMで392 Toffoli削減。全域選択と公式は未達。 |
| InvSqrt 2区間を可逆切替・補正ROMなしの数値モデル | [34Qの実KMB6本・生成器と64区間の数値原票](https://github.com/corcondor/gvqcc/tree/24034d45c40dd8540c837f4e61cca1478a59210e/research/invsqrt-two-chart-shared-phase-20261212) | 2区間全入力×2seed PASS。共有版でも基準費用超過。ROMなし数値モデルは全正規化格子で超過0。 |
| InvSqrt 区間共通の曲率 | [32–34Q実KMB5本と原票](https://github.com/corcondor/gvqcc/tree/4d688638c025b7829cc0af2f6216f4af1dadc1d1/research/invsqrt-universal-curvature-kmb-20261212) | 同じ2区間で費用試算70,481→64,335。全域スコア・公式は未達。 |
| InvSqrt チェビシェフ・二進三進混合 | [#685 34Q全KMB・コード・原票](https://github.com/corcondor/gvqcc/tree/1a06e4adf1c79ccb8c8328e3d1fad5f5867bde99/research/invsqrt-streamed-phase-20261212/narrow) | 809精密回転・3,485 paid・両salt公式PASS。競技基準超過。 |
| InvSqrt 競技親の33→32回転 | [コード・実回路トレース原票・反証](../invsqrt-32rot-selective-20261212/README_JA.md) | 528組と角度再調整を検査。最小2角は両境界で二次以下の判定不可。合格32回転版なし。 |
| InvSqrt キャリー境界への位相移設 | [実回路再生成器・両salt原票・探索コード](../invsqrt-early-carry-phase-20261212/README_JA.md) | 対象2角を41・585命令前に移設。全入力各1ショットで両salt PASS。費用削減なし。 |
| InvSqrt 混合基数と値の取り方 | [KMB・再現コード・比較原票](../invsqrt-radix-value-order-20261212/README_JA.md) | #685の34Qで3,485→3,441 paid、809回転を維持。競技基準は未更新。 |
| InvSqrt 整数ミニマックスと決定木の横断集計 | [最適化コード・KMB・89本の統合CSV](../invsqrt-joint-integer-minimax-20261212/JOINT_MINIMAX_JA.md) | 固定スケジュールの係数最適化。決定木なし331,203.93。別ブランチの決定木版324,189.88が最良。 |
| Chemistry SOS | [親再生とC44候補の原票](https://github.com/corcondor/gvqcc/tree/6b122ff386b78e2c3e865addee01088474b27ad4/research/chemistry-v2rdm-projector-20261211)・[最終追加実験](https://github.com/corcondor/gvqcc/blob/0f83f9cb5654b24e1c0fa5a0eaadda70816dbc9b/research/chemistry-v2rdm-projector-20261211/refit_followup.txt) | 親は公式両salt PASS。新C44は最良20.8630 mHaで不合格。 |
| Chemistry 混合QROM | [新規KMB 15本・生成器・両salt原票](https://github.com/corcondor/gvqcc/tree/f8b5940f35c74eab429c44639be9581920821f06/research/chem-mixed-shared-qrom-20261211) | 公式両salt各78,016 PASS、費用+21.15%。 |

旧61c77130の回収と既存889Q修復は別系統。研究回路を同一の提出物と扱わず、旧原本を再公開しない。mainへのマージ・Kaggle提出なし。
