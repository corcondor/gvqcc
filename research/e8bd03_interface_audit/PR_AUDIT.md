# #350以降のPR監査台帳

固定基準は e8bd03bfe1a10ecccb313aa3aa94f0380ead8b43 です。以下の費用や全回路結果は各PRの報告値であり、今回の全回路再実測値ではありません。今回取得した差分、証明、CIの実ログを同梱しました。

取得時点の対象は#350〜#392の42件です。開いているPR、閉じたPR、並行ブランチを区別せず取得しました。監査自身のPRとして除外した番号は[387]です。取得エラーは0件でした。正確な取得時刻と全SHAは [audit_index.json](audit_index.json) にあります。

| PR | 直接の親 | 成果の範囲 | 接続時に監査する条件 | 当該SHAに関連するPR用CI |
|---|---|---|---|---|
| [#350](https://github.com/corcondor/gvqcc/pull/350) | b0b465257833 | 全回路の報告 | 零入力shadowと短い厳密判定 | 取得した実行は成功 |
| [#351](https://github.com/corcondor/gvqcc/pull/351) | 04aa81efde58 | 局所回路 | 再帰復帰時の逆元キャッシュ | 取得した実行は成功 |
| [#352](https://github.com/corcondor/gvqcc/pull/352) | ae173b31a1e1 | 局所葉と後段 | GF(8)ノルムで根判定を制御 | 取得した実行は成功 |
| [#353](https://github.com/corcondor/gvqcc/pull/353) | #350 | 全回路の診断報告 | 特異chartの座標シフト | 取得した実行は成功 |
| [#354](https://github.com/corcondor/gvqcc/pull/354) | #350 | 全回路の報告 | 新しい乱数によるToeplitz56判定 | 取得した実行は成功 |
| [#355](https://github.com/corcondor/gvqcc/pull/355) | 67c150e4e6f8 | 解析のみ | 到達可能なノルム関係と位相観測 | 取得した実行は成功 |
| [#356](https://github.com/corcondor/gvqcc/pull/356) | #353 | 全回路の報告 | 厳密な二次ghostとToeplitz32 | 取得した実行は成功 |
| [#357](https://github.com/corcondor/gvqcc/pull/357) | #351 | 全回路の報告 | 公開マスクの厳密guard費用 | 取得した実行は成功 |
| [#358](https://github.com/corcondor/gvqcc/pull/358) | #353 | 全回路と局所回路の報告 | 8基点ゲージと条件付き三次位相 | 取得した実行は成功 |
| [#359](https://github.com/corcondor/gvqcc/pull/359) | 7e4c8d8987e2 | 局所証明と解析 | GF(4)のノルムとpolar関係 | 取得した実行は成功 |
| [#360](https://github.com/corcondor/gvqcc/pull/360) | #354 | 全回路selectorと別の局所核 | 厳密軌道とGF24残差 | 取得した実行は成功 |
| [#361](https://github.com/corcondor/gvqcc/pull/361) | #358 | 全回路の報告 | 56ビット判定と二次chartと三次位相 | 取得した実行は成功 |
| [#362](https://github.com/corcondor/gvqcc/pull/362) | #355 | 全回路と局所回路の報告 | 排他的な位相分岐の共用 | 取得した実行は成功 |
| [#363](https://github.com/corcondor/gvqcc/pull/363) | #357 | 全回路と別の局所核 | 外積とゲージとghostのCRT | 取得した実行は成功 |
| [#364](https://github.com/corcondor/gvqcc/pull/364) | #360 | 局所回路 | 8回の有限体評価による残差判定 | 取得した実行は成功 |
| [#365](https://github.com/corcondor/gvqcc/pull/365) | #360 | 全回路の報告 | 固定した不変量の軌道と三次位相 | 取得した実行は成功 |
| [#366](https://github.com/corcondor/gvqcc/pull/366) | #359 | 全回路と局所回路の報告 | 到達可能guardを9個から3個へ共用 | 失敗あり |
| [#367](https://github.com/corcondor/gvqcc/pull/367) | #356 | 全回路と局所回路の報告 | 情報消失前のchartとHMR位相返済 | 失敗あり |
| [#368](https://github.com/corcondor/gvqcc/pull/368) | 7e4c8d8987e2 | 局所回路 | 残差が零の座標を作業線に借用 | 取得した実行は成功 |
| [#369](https://github.com/corcondor/gvqcc/pull/369) | #361 | 全回路と別の局所核 | 重複根を含むCRTと離散輸送 | 取得した実行は成功 |
| [#370](https://github.com/corcondor/gvqcc/pull/370) | #362 | 全回路の報告 | 軌道と厳密な支持数による採否 | 取得した実行は成功 |
| [#371](https://github.com/corcondor/gvqcc/pull/371) | #366 | 全回路の報告 | 三次ghostと36ビット判定 | 取得した実行は成功 |
| [#372](https://github.com/corcondor/gvqcc/pull/372) | #367 | 全回路と局所回路の報告 | 位相観測の随伴と座標輸送 | 取得した実行は成功 |
| [#373](https://github.com/corcondor/gvqcc/pull/373) | #364 | 局所回路 | rank99のGF24拡大体残差核 | 取得した実行は成功 |
| [#374](https://github.com/corcondor/gvqcc/pull/374) | #363 | 全回路と局所回路の報告 | 軌道と三項共用と三次shadow | 取得した実行は成功 |
| [#375](https://github.com/corcondor/gvqcc/pull/375) | #367 | 別々の2全回路の報告 | 4026項guard費用と情報消失前の位相 | 取得した実行は成功 |
| [#376](https://github.com/corcondor/gvqcc/pull/376) | 7e4c8d8987e2 | 全回路と局所回路の報告 | 厳密軌道と疎な二次/三次ghost | 取得した実行は成功 |
| [#377](https://github.com/corcondor/gvqcc/pull/377) | #360 | 別々の2全回路の報告 | Hybrid12ゲージと三次Toeplitz36 | 取得した実行は成功 |
| [#378](https://github.com/corcondor/gvqcc/pull/378) | #371 | 全回路と局所回路の報告 | GF(8)/GF(16)支持数とselector圧縮 | 取得した実行は成功 |
| [#379](https://github.com/corcondor/gvqcc/pull/379) | #372 | 全回路の報告 | #360軌道を#372の実観測器へ接続 | 取得した実行は成功 |
| [#380](https://github.com/corcondor/gvqcc/pull/380) | #369 | 全回路の報告 | CRT48とguard予備費と到達可能共用 | 失敗あり |
| [#381](https://github.com/corcondor/gvqcc/pull/381) | #372 | 固定基準の生成元に関する報告 | 安全な軌道採否と疎な二次漸化式 | 取得した実行は成功 |
| [#382](https://github.com/corcondor/gvqcc/pull/382) | 7e4c8d8987e2 | 全回路と局所解析の報告 | shadow古典線の生存解析 | 取得した実行は成功 |
| [#383](https://github.com/corcondor/gvqcc/pull/383) | #379 | 全回路の診断報告 | q548の反例と別の28ビット判定 | 取得した実行は成功 |
| [#384](https://github.com/corcondor/gvqcc/pull/384) | #377 | 局所核と別の全回路の報告 | 混合次数のFrobenius評価とサンプル軌道 | 取得した実行は成功 |
| [#385](https://github.com/corcondor/gvqcc/pull/385) | e8bd03bfe1a1 | 固定基準に直接比較した全回路の報告 | 30基点の厳密支持数と全域予備費とshadow生存解析 | 取得した実行は成功 |
| [#386](https://github.com/corcondor/gvqcc/pull/386) | e8bd03bfe1a1 | 固定基準用の変換器と別の診断 | 分岐を含むアフィン関係と古典線の生存解析 | 取得した実行は成功 |
| [#388](https://github.com/corcondor/gvqcc/pull/388) | #385 | 実テープ用の変換器と局所回路 | 既存量子線が保持する積の厳密な再利用 | 失敗あり |
| [#389](https://github.com/corcondor/gvqcc/pull/389) | #385 | 完全一致再生成した全回路の報告 | Exact30の復元と8基点の厳密な拡張 | 取得した実行は成功 |
| [#390](https://github.com/corcondor/gvqcc/pull/390) | #389 | 全回路の命令圧縮 | 共有線形演算とスコープ内生存解析 | 取得した実行は成功 |
| [#391](https://github.com/corcondor/gvqcc/pull/391) | #389 | 全回路の命令圧縮とnative比較 | Toeplitz漸化式の共有線形演算 | 取得した実行は成功 |
| [#392](https://github.com/corcondor/gvqcc/pull/392) | 7e4c8d8987e2 | 499M以内の全回路の報告 | Hybrid12の候補抽出と厳密支持数採択 | 取得した実行は成功 |

PRイベントのCIには、GitHubが合成したマージ参照の検査が含まれます。headそのものの局所再検査は、別途記録した元ソースのSHAで識別します。ジョブのないpush失敗も原データに残し、回路テストの失敗と同一視しません。

## 各PRの差分と採否の判断

以下の判断は、この監査で設けた接続条件に対する解釈です。原典にない削減量や全入力の正しさは追加していません。

### #350: Gray128: full phase-repair guard 1618 → 778 paid, conditional HMR

合法な復元済みシンドロームという前提を境界で証明する必要があります。採用版より778静的paid多い報告です。

原典: [PR #350](https://github.com/corcondor/gvqcc/pull/350)、[固定SHAのソース](https://github.com/corcondor/gvqcc/tree/bd5314dfbebc293974277f3d511f9ce0da215b96)。差分の起点は `b0b465257833c9a33164959d1a61bf10a9d29a2f`、終点は `bd5314dfbebc293974277f3d511f9ce0da215b96` です。

取得した差分は3ファイルです。 [原差分](evidence/pr350/diff.patch.gz)、[変更後ソース](evidence/pr350/changed_sources.zip)、[CI・コメント・レビューの原データ](evidence/pr350/github.json.gz) に保存しました。

- [.github/workflows/dqi-short-zero-guard.yml](https://github.com/corcondor/gvqcc/blob/bd5314dfbebc293974277f3d511f9ce0da215b96/.github/workflows/dqi-short-zero-guard.yml) — SHA-256 `b58b1cf2568c3f4d558da05dc4241420e6afebbf762642a66749b64439a0037d`。
- [research/dqi_cutoff18_strict/ShortZeroGuard.lean](https://github.com/corcondor/gvqcc/blob/bd5314dfbebc293974277f3d511f9ce0da215b96/research/dqi_cutoff18_strict/ShortZeroGuard.lean) — SHA-256 `a1426431d209242ac675f89b7d6b1204f646b30c062ec5a2edcfa47cff880803`。
- [research/dqi_zero_shadow/SHORT_GUARD_RESULTS.md](https://github.com/corcondor/gvqcc/blob/bd5314dfbebc293974277f3d511f9ce0da215b96/research/dqi_zero_shadow/SHORT_GUARD_RESULTS.md) — SHA-256 `f7e23ce9885d76e75142cfbf5103fc767848386c6c1aed4d7b45ce9cbfe4724f`。

PR用CIの実行結果:

- [.github/workflows/dqi-kickmix-runtime.yml](https://github.com/corcondor/gvqcc/actions/runs/46191674223)：push、failure。
- [.github/workflows/dqi316k-joint-crt.yml](https://github.com/corcondor/gvqcc/actions/runs/46191675062)：push、failure。
- [.github/workflows/dqi-kickmix-runtime.yml](https://github.com/corcondor/gvqcc/actions/runs/46191257217)：push、failure。
- [.github/workflows/dqi316k-joint-crt.yml](https://github.com/corcondor/gvqcc/actions/runs/46191258167)：push、failure。
- [Exact zero-input shadow phase audit](https://github.com/corcondor/gvqcc/actions/runs/46185363380)：pull_request、success。
- [Adaptive half-GCD unified strict Lean audit](https://github.com/corcondor/gvqcc/actions/runs/46185363673)：pull_request、success。
- [Validate DQI analysis tools](https://github.com/corcondor/gvqcc/actions/runs/46185363412)：pull_request、success。
- [Short zero guard strict proof](https://github.com/corcondor/gvqcc/actions/runs/46185363447)：pull_request、success。
- [DQI 316k affine padding strict repair algebra](https://github.com/corcondor/gvqcc/actions/runs/46185363394)：pull_request、success。
- [.github/workflows/dqi-kickmix-runtime.yml](https://github.com/corcondor/gvqcc/actions/runs/46185358902)：push、failure。
- [.github/workflows/dqi316k-joint-crt.yml](https://github.com/corcondor/gvqcc/actions/runs/46185357963)：push、failure。

今回の元ソースの局所再検査:

- `research/dqi_cutoff18_strict/ShortZeroGuard.lean`：MathlibがこのPCにないため実行不可。[ログ](logs/lean-pr350-ShortZeroGuard.log)。元ソースの表示対象は7宣言です。

### #351: D08/D09: zero-remainder pivot cache across recursive blocked GCD

零剰余の空き語と子再帰の参照範囲が必要です。可変次数の制御を含む全回路への接続は未実装です。

原典: [PR #351](https://github.com/corcondor/gvqcc/pull/351)、[固定SHAのソース](https://github.com/corcondor/gvqcc/tree/c54ba3090300c695aded879e9429e5acd21f1c86)。差分の起点は `04aa81efde58ffff3436c54ece2af8e3a853bc51`、終点は `c54ba3090300c695aded879e9429e5acd21f1c86` です。

取得した差分は3ファイルです。 [原差分](evidence/pr351/diff.patch.gz)、[変更後ソース](evidence/pr351/changed_sources.zip)、[CI・コメント・レビューの原データ](evidence/pr351/github.json.gz) に保存しました。

- [.github/workflows/dqi-parked-pivot.yml](https://github.com/corcondor/gvqcc/blob/c54ba3090300c695aded879e9429e5acd21f1c86/.github/workflows/dqi-parked-pivot.yml) — SHA-256 `391c0de4092cd4cee7988736c7930be305c525acef3e5b574c29a08dcad40f94`。
- [research/dqi_cutoff18_strict/ParkedPivot.lean](https://github.com/corcondor/gvqcc/blob/c54ba3090300c695aded879e9429e5acd21f1c86/research/dqi_cutoff18_strict/ParkedPivot.lean) — SHA-256 `a9c83c28a947aff6d54f9ee0f30de6b1ed6c84706971af67d29ee4c424426b4f`。
- [research/dqi_frobenius_packed_return/parked_residue.py](https://github.com/corcondor/gvqcc/blob/c54ba3090300c695aded879e9429e5acd21f1c86/research/dqi_frobenius_packed_return/parked_residue.py) — SHA-256 `dc27a51d08312e35627789c7e7dc783807bb0105f5b61511df0a4528fd370e13`。

PR用CIの実行結果:

- [.github/workflows/dqi-kickmix-runtime.yml](https://github.com/corcondor/gvqcc/actions/runs/46193661117)：push、failure。
- [.github/workflows/dqi316k-joint-crt.yml](https://github.com/corcondor/gvqcc/actions/runs/46193660154)：push、failure。
- [Packed quotient and continuant native strict audit](https://github.com/corcondor/gvqcc/actions/runs/46189617253)：pull_request、success。
- [Parked pivot residue GCD native and Lean](https://github.com/corcondor/gvqcc/actions/runs/46189617275)：pull_request、success。
- [Validate DQI analysis tools](https://github.com/corcondor/gvqcc/actions/runs/46189617147)：pull_request、success。
- [Frobenius packed return native and strict algebra](https://github.com/corcondor/gvqcc/actions/runs/46189617075)：pull_request、success。
- [Adaptive half-GCD unified strict Lean audit](https://github.com/corcondor/gvqcc/actions/runs/46189617142)：pull_request、success。
- [DQI 316k affine padding strict repair algebra](https://github.com/corcondor/gvqcc/actions/runs/46189617184)：pull_request、success。
- [.github/workflows/dqi316k-joint-crt.yml](https://github.com/corcondor/gvqcc/actions/runs/46189594542)：push、failure。
- [.github/workflows/dqi-kickmix-runtime.yml](https://github.com/corcondor/gvqcc/actions/runs/46189595284)：push、failure。

今回の元ソースの局所再検査:

- `research/dqi_cutoff18_strict/ParkedPivot.lean`：MathlibがこのPCにないため実行不可。[ログ](logs/lean-pr351-ParkedPivot.log)。元ソースの表示対象は3宣言です。

### #352: D10/D11: 80-paid root-gated Forney leaf and 887Q post-locator stage

後段だけで327600静的paidという報告です。全回路317994への直接置換の削減として加算できません。

原典: [PR #352](https://github.com/corcondor/gvqcc/pull/352)、[固定SHAのソース](https://github.com/corcondor/gvqcc/tree/4a3c8edc53e3ec384492417e69f8644c159d1987)。差分の起点は `ae173b31a1e136b0bf8b7687e240becf7aa12fde`、終点は `4a3c8edc53e3ec384492417e69f8644c159d1987` です。

取得した差分は5ファイルです。 [原差分](evidence/pr352/diff.patch.gz)、[変更後ソース](evidence/pr352/changed_sources.zip)、[CI・コメント・レビューの原データ](evidence/pr352/github.json.gz) に保存しました。

- [.github/workflows/dqi-d10d11-tower-forney.yml](https://github.com/corcondor/gvqcc/blob/4a3c8edc53e3ec384492417e69f8644c159d1987/.github/workflows/dqi-d10d11-tower-forney.yml) — SHA-256 `5b2ba725ef0c85b39522b7332b757f204d64051832127054057a633a969049a5`。
- [research/dqi_d10d11_tower_forney/Proof.lean](https://github.com/corcondor/gvqcc/blob/4a3c8edc53e3ec384492417e69f8644c159d1987/research/dqi_d10d11_tower_forney/Proof.lean) — SHA-256 `f552ee6d2460d0b291fcb43d227df33f6c22a6665e687f40b957c7ac10dc8ab9`。
- [research/dqi_d10d11_tower_forney/RESULTS.md](https://github.com/corcondor/gvqcc/blob/4a3c8edc53e3ec384492417e69f8644c159d1987/research/dqi_d10d11_tower_forney/RESULTS.md) — SHA-256 `4184f717777cf400ca2a03a352689f765842b64324b2d911f533477c05cc38ab`。
- [research/dqi_d10d11_tower_forney/emit.py](https://github.com/corcondor/gvqcc/blob/4a3c8edc53e3ec384492417e69f8644c159d1987/research/dqi_d10d11_tower_forney/emit.py) — SHA-256 `6149b5210ba240c48d8c35097cf284fb104d5534c1231e121b1d6a99e1531d6f`。
- [research/dqi_d10d11_tower_forney/stage.cpp](https://github.com/corcondor/gvqcc/blob/4a3c8edc53e3ec384492417e69f8644c159d1987/research/dqi_d10d11_tower_forney/stage.cpp) — SHA-256 `3c85716653f9fb53b386cd58ff464b004b4be28c318a5b64d6f7a78e0ccdd157`。

PR用CIの実行結果:

- [D10 D11 tower Forney leaf](https://github.com/corcondor/gvqcc/actions/runs/46190088022)：pull_request、success。
- [Validate DQI analysis tools](https://github.com/corcondor/gvqcc/actions/runs/46190088081)：pull_request、success。
- [.github/workflows/dqi-kickmix-runtime.yml](https://github.com/corcondor/gvqcc/actions/runs/46190085504)：push、failure。
- [.github/workflows/dqi316k-joint-crt.yml](https://github.com/corcondor/gvqcc/actions/runs/46190084578)：push、failure。

今回の元ソースの局所再検査:

- `research/dqi_d10d11_tower_forney/Proof.lean`：成功。[ログ](logs/lean-pr352-Proof.log)。元ソースの表示対象は6宣言です。

### #353: D12–D15: fused chart-shift repair 138→35 paid, measured full diagnostic

局所138→35は親318270→318167の比較です。固定基準からの103削減ではありません。

原典: [PR #353](https://github.com/corcondor/gvqcc/pull/353)、[固定SHAのソース](https://github.com/corcondor/gvqcc/tree/7b9a45df6146748234e754c850f0c4cb9fb67c93)。差分の起点は `bd5314dfbebc293974277f3d511f9ce0da215b96`、終点は `7b9a45df6146748234e754c850f0c4cb9fb67c93` です。

取得した差分は2ファイルです。 [原差分](evidence/pr353/diff.patch.gz)、[変更後ソース](evidence/pr353/changed_sources.zip)、[CI・コメント・レビューの原データ](evidence/pr353/github.json.gz) に保存しました。

- [research/dqi_task5_chart_shift/ChartShift.lean](https://github.com/corcondor/gvqcc/blob/7b9a45df6146748234e754c850f0c4cb9fb67c93/research/dqi_task5_chart_shift/ChartShift.lean) — SHA-256 `f8c7535cb6dd0a8c5f415010ca5690eef1fbcd4a846164854eda89e6340b22c4`。
- [research/dqi_task5_chart_shift/RESULTS.md](https://github.com/corcondor/gvqcc/blob/7b9a45df6146748234e754c850f0c4cb9fb67c93/research/dqi_task5_chart_shift/RESULTS.md) — SHA-256 `3e4944c49921b19498f00cc89cf5c42eadd38d63e4ebe016d7f3405fb1f7e2ac`。

PR用CIの実行結果:

- [.github/workflows/dqi-kickmix-runtime.yml](https://github.com/corcondor/gvqcc/actions/runs/46193849763)：push、failure。
- [.github/workflows/dqi316k-joint-crt.yml](https://github.com/corcondor/gvqcc/actions/runs/46193850732)：push、failure。
- [.github/workflows/dqi316k-joint-crt.yml](https://github.com/corcondor/gvqcc/actions/runs/46193334547)：push、failure。
- [.github/workflows/dqi-kickmix-runtime.yml](https://github.com/corcondor/gvqcc/actions/runs/46193333493)：push、failure。
- [Validate DQI analysis tools](https://github.com/corcondor/gvqcc/actions/runs/46191336968)：pull_request、success。
- [.github/workflows/dqi-kickmix-runtime.yml](https://github.com/corcondor/gvqcc/actions/runs/46191325334)：push、failure。
- [.github/workflows/dqi316k-joint-crt.yml](https://github.com/corcondor/gvqcc/actions/runs/46191324423)：push、failure。

今回の元ソースの局所再検査:

- `research/dqi_task5_chart_shift/ChartShift.lean`：MathlibがこのPCにないため実行不可。[ログ](logs/lean-pr353-ChartShift.log)。元ソースの表示対象は0宣言です。

### #354: Toeplitz56: randomized phase-guard 778→54 paid (research, not submission)

零出力の位相補正です。上流の値復元68件は解決しません。

原典: [PR #354](https://github.com/corcondor/gvqcc/pull/354)、[固定SHAのソース](https://github.com/corcondor/gvqcc/tree/7538197fbf64a1cb0f6ca5fbe10005a86d796790)。差分の起点は `bd5314dfbebc293974277f3d511f9ce0da215b96`、終点は `7538197fbf64a1cb0f6ca5fbe10005a86d796790` です。

取得した差分は3ファイルです。 [原差分](evidence/pr354/diff.patch.gz)、[変更後ソース](evidence/pr354/changed_sources.zip)、[CI・コメント・レビューの原データ](evidence/pr354/github.json.gz) に保存しました。

- [.github/workflows/toeplitz56.yml](https://github.com/corcondor/gvqcc/blob/7538197fbf64a1cb0f6ca5fbe10005a86d796790/.github/workflows/toeplitz56.yml) — SHA-256 `cc4dae627b8211e127e4bf4ad30e2d39f8e9922065ae136615c59c089598537e`。
- [research/toeplitz56/RECEIPT.md](https://github.com/corcondor/gvqcc/blob/7538197fbf64a1cb0f6ca5fbe10005a86d796790/research/toeplitz56/RECEIPT.md) — SHA-256 `1d65ffedfc62771a343b99722ea1b43d066fddc2fb2774d96e62a7a8d593c185`。
- [research/toeplitz56/ToeplitzGuard.lean](https://github.com/corcondor/gvqcc/blob/7538197fbf64a1cb0f6ca5fbe10005a86d796790/research/toeplitz56/ToeplitzGuard.lean) — SHA-256 `58a81873021f4b0e7c288729a147ef652a2ff511361d7d072a68701e8e71dc2f`。

PR用CIの実行結果:

- [Toeplitz56 strict Lean audit](https://github.com/corcondor/gvqcc/actions/runs/46193107752)：pull_request、success。
- [Validate DQI analysis tools](https://github.com/corcondor/gvqcc/actions/runs/46193107730)：pull_request、success。
- [.github/workflows/dqi-kickmix-runtime.yml](https://github.com/corcondor/gvqcc/actions/runs/46193104427)：push、failure。
- [.github/workflows/dqi316k-joint-crt.yml](https://github.com/corcondor/gvqcc/actions/runs/46193103674)：push、failure。

今回の元ソースの局所再検査:

- `research/toeplitz56/ToeplitzGuard.lean`：成功。[ログ](logs/lean-pr354-ToeplitzGuard.log)。元ソースの表示対象は8宣言です。

### #355: Gray128 D01–D04: 24 exact reachable Frobenius norm identities and physical observer audit

値だけのrank低下を位相観測まで保存する変換と区別します。paid削減は報告されていません。

原典: [PR #355](https://github.com/corcondor/gvqcc/pull/355)、[固定SHAのソース](https://github.com/corcondor/gvqcc/tree/06c49edbc5db0683919dd49ddb3288e58b4c724d)。差分の起点は `67c150e4e6f8b41698600cacc9704b10875d06f0`、終点は `06c49edbc5db0683919dd49ddb3288e58b4c724d` です。

取得した差分は1ファイルです。 [原差分](evidence/pr355/diff.patch.gz)、[変更後ソース](evidence/pr355/changed_sources.zip)、[CI・コメント・レビューの原データ](evidence/pr355/github.json.gz) に保存しました。

- [research/dqi_gray128_reachable_norm/RESULTS.md](https://github.com/corcondor/gvqcc/blob/06c49edbc5db0683919dd49ddb3288e58b4c724d/research/dqi_gray128_reachable_norm/RESULTS.md) — SHA-256 `95c412f9b0f5afc8ac563ec38e2d62ed9d09a090ccf442c854bdc0fdf545b3f4`。

PR用CIの実行結果:

- [.github/workflows/dqi-kickmix-runtime.yml](https://github.com/corcondor/gvqcc/actions/runs/46195395764)：push、failure。
- [.github/workflows/dqi316k-joint-crt.yml](https://github.com/corcondor/gvqcc/actions/runs/46195395026)：push、failure。
- [Validate DQI analysis tools](https://github.com/corcondor/gvqcc/actions/runs/46192547331)：pull_request、success。
- [.github/workflows/dqi316k-joint-crt.yml](https://github.com/corcondor/gvqcc/actions/runs/46192536562)：push、failure。
- [.github/workflows/dqi-kickmix-runtime.yml](https://github.com/corcondor/gvqcc/actions/runs/46192535709)：push、failure。

このPR差分には新しいLeanファイルがありません。

### #356: Research: reversible exact ghost chart before Toeplitz32, and cross-task audit

24次元の残差部分空間を分離する変換です。32次元への射影は残りの状態に対して確率的です。

原典: [PR #356](https://github.com/corcondor/gvqcc/pull/356)、[固定SHAのソース](https://github.com/corcondor/gvqcc/tree/584c779140543b34951c176b3d51c21f6f0feba9)。差分の起点は `7b9a45df6146748234e754c850f0c4cb9fb67c93`、終点は `584c779140543b34951c176b3d51c21f6f0feba9` です。

取得した差分は2ファイルです。 [原差分](evidence/pr356/diff.patch.gz)、[変更後ソース](evidence/pr356/changed_sources.zip)、[CI・コメント・レビューの原データ](evidence/pr356/github.json.gz) に保存しました。

- [.github/workflows/hybrid-ghost-chart.yml](https://github.com/corcondor/gvqcc/blob/584c779140543b34951c176b3d51c21f6f0feba9/.github/workflows/hybrid-ghost-chart.yml) — SHA-256 `fe4ea58a21b84969d1668b8e4832bb7caae047ab321b27560e71c6d69ff3cfb2`。
- [research/hybrid_ghost_toeplitz/HybridChart.lean](https://github.com/corcondor/gvqcc/blob/584c779140543b34951c176b3d51c21f6f0feba9/research/hybrid_ghost_toeplitz/HybridChart.lean) — SHA-256 `dfbceba325246492b949aa69c54bdc3f2ad0ba8ee41f9639484f2f0c6d95bd21`。

PR用CIの実行結果:

- [.github/workflows/dqi316k-joint-crt.yml](https://github.com/corcondor/gvqcc/actions/runs/46196461750)：push、failure。
- [.github/workflows/dqi-kickmix-runtime.yml](https://github.com/corcondor/gvqcc/actions/runs/46196460531)：push、failure。
- [Hybrid ghost chart strict proof](https://github.com/corcondor/gvqcc/actions/runs/46193434297)：pull_request、success。
- [Validate DQI analysis tools](https://github.com/corcondor/gvqcc/actions/runs/46193434270)：pull_request、success。
- [.github/workflows/dqi-kickmix-runtime.yml](https://github.com/corcondor/gvqcc/actions/runs/46193370286)：push、failure。
- [.github/workflows/dqi316k-joint-crt.yml](https://github.com/corcondor/gvqcc/actions/runs/46193369336)：push、failure。

今回の元ソースの局所再検査:

- `research/hybrid_ghost_toeplitz/HybridChart.lean`：成功。[ログ](logs/lean-pr356-HybridChart.log)。元ソースの表示対象は8宣言です。

### #357: D08/D09: exact guard-cost geometric selector on full Gray128

1312件で792 executed paid減という報告です。別selectorと同じ区間なので削減を加算できません。

原典: [PR #357](https://github.com/corcondor/gvqcc/pull/357)、[固定SHAのソース](https://github.com/corcondor/gvqcc/tree/8a4b2d1dca28c5c9a55823e5f3ef1dc3cce1c197)。差分の起点は `c54ba3090300c695aded879e9429e5acd21f1c86`、終点は `8a4b2d1dca28c5c9a55823e5f3ef1dc3cce1c197` です。

取得した差分は1ファイルです。 [原差分](evidence/pr357/diff.patch.gz)、[変更後ソース](evidence/pr357/changed_sources.zip)、[CI・コメント・レビューの原データ](evidence/pr357/github.json.gz) に保存しました。

- [research/dqi_exact_guard_cost/RESULTS.md](https://github.com/corcondor/gvqcc/blob/8a4b2d1dca28c5c9a55823e5f3ef1dc3cce1c197/research/dqi_exact_guard_cost/RESULTS.md) — SHA-256 `b3003f6efb62baf241ff4836c3ba6b65a2a87900af0a6b6afa877b49ed90b1d9`。

PR用CIの実行結果:

- [.github/workflows/dqi316k-joint-crt.yml](https://github.com/corcondor/gvqcc/actions/runs/46195497265)：push、failure。
- [.github/workflows/dqi-kickmix-runtime.yml](https://github.com/corcondor/gvqcc/actions/runs/46195496370)：push、failure。
- [Validate DQI analysis tools](https://github.com/corcondor/gvqcc/actions/runs/46193699555)：pull_request、success。
- [.github/workflows/dqi-kickmix-runtime.yml](https://github.com/corcondor/gvqcc/actions/runs/46193689591)：push、failure。
- [.github/workflows/dqi316k-joint-crt.yml](https://github.com/corcondor/gvqcc/actions/runs/46193688650)：push、failure。

このPR差分には新しいLeanファイルがありません。

### #358: D12–D15: exact dual-gauge selector and conditional cubic synthesis; measured full paid reduction

同じ位相区間を扱う#362/#363と重なります。既存失敗レーンの位相も変化しています。

原典: [PR #358](https://github.com/corcondor/gvqcc/pull/358)、[固定SHAのソース](https://github.com/corcondor/gvqcc/tree/5bc2d942be1f2bc81b1807f706605997a23b63a7)。差分の起点は `7b9a45df6146748234e754c850f0c4cb9fb67c93`、終点は `5bc2d942be1f2bc81b1807f706605997a23b63a7` です。

取得した差分は3ファイルです。 [原差分](evidence/pr358/diff.patch.gz)、[変更後ソース](evidence/pr358/changed_sources.zip)、[CI・コメント・レビューの原データ](evidence/pr358/github.json.gz) に保存しました。

- [.github/workflows/dqi-task5-gauge8.yml](https://github.com/corcondor/gvqcc/blob/5bc2d942be1f2bc81b1807f706605997a23b63a7/.github/workflows/dqi-task5-gauge8.yml) — SHA-256 `e1659741140634d384f1d6b5f063b3fdab1c1e06282d24a064439f724de7f1fb`。
- [research/dqi_cutoff18_strict/Task5Gauge8.lean](https://github.com/corcondor/gvqcc/blob/5bc2d942be1f2bc81b1807f706605997a23b63a7/research/dqi_cutoff18_strict/Task5Gauge8.lean) — SHA-256 `e3c352e26d63f0b8e874c9a77b1847020a9143cadd686ef7da1f8eb8a94c9058`。
- [research/dqi_task5_gauge8/RESULTS.md](https://github.com/corcondor/gvqcc/blob/5bc2d942be1f2bc81b1807f706605997a23b63a7/research/dqi_task5_gauge8/RESULTS.md) — SHA-256 `de17597d9bb7f78d5ed4c0fef74ff40cac2acdad849b6daaa96d1c98aca77e9a`。

PR用CIの実行結果:

- [.github/workflows/dqi-kickmix-runtime.yml](https://github.com/corcondor/gvqcc/actions/runs/46195148486)：push、failure。
- [.github/workflows/dqi316k-joint-crt.yml](https://github.com/corcondor/gvqcc/actions/runs/46195149244)：push、failure。
- [Validate DQI analysis tools](https://github.com/corcondor/gvqcc/actions/runs/46194200284)：pull_request、success。
- [DQI Task5 gauge8 and cubic laws](https://github.com/corcondor/gvqcc/actions/runs/46194200305)：pull_request、success。
- [Adaptive half-GCD unified strict Lean audit](https://github.com/corcondor/gvqcc/actions/runs/46194200295)：pull_request、success。
- [DQI 316k affine padding strict repair algebra](https://github.com/corcondor/gvqcc/actions/runs/46194200281)：pull_request、success。
- [.github/workflows/dqi316k-joint-crt.yml](https://github.com/corcondor/gvqcc/actions/runs/46194186098)：push、failure。
- [.github/workflows/dqi-kickmix-runtime.yml](https://github.com/corcondor/gvqcc/actions/runs/46194187027)：push、failure。

今回の元ソースの局所再検査:

- `research/dqi_cutoff18_strict/Task5Gauge8.lean`：MathlibがこのPCにないため実行不可。[ログ](logs/lean-pr358-Task5Gauge8.log)。元ソースの表示対象は6宣言です。

### #359: DQI D05-D07: GF(4) joint norm tensor certificate and whole-tape audit

共同テンソルに対する証明です。全回路のpaid改善や復元修復は報告されていません。

原典: [PR #359](https://github.com/corcondor/gvqcc/pull/359)、[固定SHAのソース](https://github.com/corcondor/gvqcc/tree/8581a0b4f42478b92ad9cd9582aba7762b375277)。差分の起点は `7e4c8d8987e236d70f61e237baea5e59cd252368`、終点は `8581a0b4f42478b92ad9cd9582aba7762b375277` です。

取得した差分は4ファイルです。 [原差分](evidence/pr359/diff.patch.gz)、[変更後ソース](evidence/pr359/changed_sources.zip)、[CI・コメント・レビューの原データ](evidence/pr359/github.json.gz) に保存しました。

- [.github/workflows/dqi-d05-d07-joint-norm.yml](https://github.com/corcondor/gvqcc/blob/8581a0b4f42478b92ad9cd9582aba7762b375277/.github/workflows/dqi-d05-d07-joint-norm.yml) — SHA-256 `73eb3749b44e25921026cc3d30c4944eb95acb2b77f1972532d40b006de85cd2`。
- [research/dqi_d05_d07_joint_norm/JointNorm.lean](https://github.com/corcondor/gvqcc/blob/8581a0b4f42478b92ad9cd9582aba7762b375277/research/dqi_d05_d07_joint_norm/JointNorm.lean) — SHA-256 `3ded07bfef242462a6f3fa0ad5da8906aed40dbfdb580436f4ceb0179c38bdf8`。
- [research/dqi_d05_d07_joint_norm/README.md](https://github.com/corcondor/gvqcc/blob/8581a0b4f42478b92ad9cd9582aba7762b375277/research/dqi_d05_d07_joint_norm/README.md) — SHA-256 `8b603e3bd84b749d249845357c8996e64d00290957ddda884f9196db110301b9`。
- [research/dqi_d05_d07_joint_norm/verify_norm_kernel.py](https://github.com/corcondor/gvqcc/blob/8581a0b4f42478b92ad9cd9582aba7762b375277/research/dqi_d05_d07_joint_norm/verify_norm_kernel.py) — SHA-256 `2a2777b472d95ea0a1c4e952e803ed51797322aca8807bf531295e17611aa8ab`。

PR用CIの実行結果:

- [DQI D05-D07 joint norm certificate](https://github.com/corcondor/gvqcc/actions/runs/46194225863)：pull_request、success。
- [Validate DQI analysis tools](https://github.com/corcondor/gvqcc/actions/runs/46194225780)：pull_request、success。

今回の元ソースの局所再検査:

- `research/dqi_d05_d07_joint_norm/JointNorm.lean`：成功。[ログ](logs/lean-pr359-JointNorm.log)。元ソースの表示対象は8宣言です。

### #360: D10-D11: Gray128 Exact8 dual gauge and 852-CCX joint randomized residual oracle

selectorと852-paidの局所核は別の成果です。残差核を全回路に接続する物理境界は未証明です。

原典: [PR #360](https://github.com/corcondor/gvqcc/pull/360)、[固定SHAのソース](https://github.com/corcondor/gvqcc/tree/1d0710b59cb89697615619061346331d1e293fff)。差分の起点は `97e8fcab7f0cb09df0235aa954f5ce1f51d5fa40`、終点は `1d0710b59cb89697615619061346331d1e293fff` です。

取得した差分は4ファイルです。 [原差分](evidence/pr360/diff.patch.gz)、[変更後ソース](evidence/pr360/changed_sources.zip)、[CI・コメント・レビューの原データ](evidence/pr360/github.json.gz) に保存しました。

- [.github/workflows/dqi-d10d11-joint-sketch.yml](https://github.com/corcondor/gvqcc/blob/1d0710b59cb89697615619061346331d1e293fff/.github/workflows/dqi-d10d11-joint-sketch.yml) — SHA-256 `8edf9cc58e2468f58ffe72d062f990fd35e6d53ad7fc35458ecb405822a733d6`。
- [research/dqi_d10d11_joint_sketch/Proof.lean](https://github.com/corcondor/gvqcc/blob/1d0710b59cb89697615619061346331d1e293fff/research/dqi_d10d11_joint_sketch/Proof.lean) — SHA-256 `f7b6b4782d8d77f2a32652d6776c2a2122eea5b9736c18688e874765312c2b64`。
- [research/dqi_d10d11_joint_sketch/README.md](https://github.com/corcondor/gvqcc/blob/1d0710b59cb89697615619061346331d1e293fff/research/dqi_d10d11_joint_sketch/README.md) — SHA-256 `0160e302ca6775b9a78fa92de2b2062b2dea555b6f45abace2e4d1bd379eba93`。
- [research/dqi_d10d11_joint_sketch/sources.tar.gz.b64](https://github.com/corcondor/gvqcc/blob/1d0710b59cb89697615619061346331d1e293fff/research/dqi_d10d11_joint_sketch/sources.tar.gz.b64) — SHA-256 `a5d62fcbcba9950b5eafc92521ec0bdf5b753a283a84e040d70bc66c665d903d`。

PR用CIの実行結果:

- [.github/workflows/dqi-kickmix-runtime.yml](https://github.com/corcondor/gvqcc/actions/runs/46199866257)：push、failure。
- [.github/workflows/dqi316k-joint-crt.yml](https://github.com/corcondor/gvqcc/actions/runs/46199865241)：push、failure。
- [.github/workflows/dqi316k-joint-crt.yml](https://github.com/corcondor/gvqcc/actions/runs/46195984862)：push、failure。
- [.github/workflows/dqi-kickmix-runtime.yml](https://github.com/corcondor/gvqcc/actions/runs/46195983953)：push、failure。
- [.github/workflows/dqi-kickmix-runtime.yml](https://github.com/corcondor/gvqcc/actions/runs/46195950752)：push、failure。
- [.github/workflows/dqi316k-joint-crt.yml](https://github.com/corcondor/gvqcc/actions/runs/46195949873)：push、failure。
- [DQI D10D11 joint sketch research](https://github.com/corcondor/gvqcc/actions/runs/46194430617)：pull_request、success。
- [Validate DQI analysis tools](https://github.com/corcondor/gvqcc/actions/runs/46194430513)：pull_request、success。
- [.github/workflows/dqi316k-joint-crt.yml](https://github.com/corcondor/gvqcc/actions/runs/46194412308)：push、failure。
- [.github/workflows/dqi-kickmix-runtime.yml](https://github.com/corcondor/gvqcc/actions/runs/46194411192)：push、failure。

今回の元ソースの局所再検査:

- `research/dqi_d10d11_joint_sketch/Proof.lean`：成功。[ログ](logs/lean-pr360-Proof.log)。元ソースの表示対象は0宣言です。

### #361: DQI: fuse Toeplitz56 zero-phase repair, ghost chart and cubic/gauge optimizations

shadowを変更後の実テープから再生成する必要があります。静的318030は採用版より36多い報告です。

原典: [PR #361](https://github.com/corcondor/gvqcc/pull/361)、[固定SHAのソース](https://github.com/corcondor/gvqcc/tree/8f855e263e0566d1ce765f1e20fa164696cba195)。差分の起点は `5bc2d942be1f2bc81b1807f706605997a23b63a7`、終点は `8f855e263e0566d1ce765f1e20fa164696cba195` です。

取得した差分は3ファイルです。 [原差分](evidence/pr361/diff.patch.gz)、[変更後ソース](evidence/pr361/changed_sources.zip)、[CI・コメント・レビューの原データ](evidence/pr361/github.json.gz) に保存しました。

- [.github/workflows/dqi-task5-fused56.yml](https://github.com/corcondor/gvqcc/blob/8f855e263e0566d1ce765f1e20fa164696cba195/.github/workflows/dqi-task5-fused56.yml) — SHA-256 `792cfbf820a6c011c5da80c39535b7628c9d148891652ee8783cb708080eb7ad`。
- [research/dqi_task5_fused56/ChartFusion.lean](https://github.com/corcondor/gvqcc/blob/8f855e263e0566d1ce765f1e20fa164696cba195/research/dqi_task5_fused56/ChartFusion.lean) — SHA-256 `138e7e851cb4a4fa11c4b0d3cc6b4e0a58af59163fa5ded3bee6d34a1f4d0b28`。
- [research/dqi_task5_fused56/RESULTS.md](https://github.com/corcondor/gvqcc/blob/8f855e263e0566d1ce765f1e20fa164696cba195/research/dqi_task5_fused56/RESULTS.md) — SHA-256 `8f6abaa33ee74a4b26364157e243810f356a85de80237cdb79ecff8dcc598ac7`。

PR用CIの実行結果:

- [.github/workflows/dqi-kickmix-runtime.yml](https://github.com/corcondor/gvqcc/actions/runs/46197384284)：push、failure。
- [.github/workflows/dqi316k-joint-crt.yml](https://github.com/corcondor/gvqcc/actions/runs/46197383396)：push、failure。
- [Validate DQI analysis tools](https://github.com/corcondor/gvqcc/actions/runs/46195263434)：pull_request、success。
- [DQI Task5 fused56 chart](https://github.com/corcondor/gvqcc/actions/runs/46195263512)：pull_request、success。
- [.github/workflows/dqi316k-joint-crt.yml](https://github.com/corcondor/gvqcc/actions/runs/46195248806)：push、failure。
- [.github/workflows/dqi-kickmix-runtime.yml](https://github.com/corcondor/gvqcc/actions/runs/46195248025)：push、failure。

今回の元ソースの局所再検査:

- `research/dqi_task5_fused56/ChartFusion.lean`：成功。[ログ](logs/lean-pr361-ChartFusion.log)。元ソースの表示対象は5宣言です。

### #362: Gray128: exact exclusive phase frame mux 317994 -> 317958 static paid

静的36減でも実行paidは不変という報告です。静的数だけでスコア改善とはしません。

原典: [PR #362](https://github.com/corcondor/gvqcc/pull/362)、[固定SHAのソース](https://github.com/corcondor/gvqcc/tree/cfc31d847fa197062521736904455a7a7aca8d7b)。差分の起点は `06c49edbc5db0683919dd49ddb3288e58b4c724d`、終点は `cfc31d847fa197062521736904455a7a7aca8d7b` です。

取得した差分は4ファイルです。 [原差分](evidence/pr362/diff.patch.gz)、[変更後ソース](evidence/pr362/changed_sources.zip)、[CI・コメント・レビューの原データ](evidence/pr362/github.json.gz) に保存しました。

- [.github/workflows/dqi-gray128-cubic-mux.yml](https://github.com/corcondor/gvqcc/blob/cfc31d847fa197062521736904455a7a7aca8d7b/.github/workflows/dqi-gray128-cubic-mux.yml) — SHA-256 `8c0b87f505b08a7cf880689926a3cc2243116f5b7508705e719a31693e18cfda`。
- [research/dqi_gray128_cubic_mux/FrameMux.lean](https://github.com/corcondor/gvqcc/blob/cfc31d847fa197062521736904455a7a7aca8d7b/research/dqi_gray128_cubic_mux/FrameMux.lean) — SHA-256 `d45059bd27025899e37954d3baa5ed8606679105658dd4fc01b4f1177abeb125`。
- [research/dqi_gray128_cubic_mux/RESULTS.md](https://github.com/corcondor/gvqcc/blob/cfc31d847fa197062521736904455a7a7aca8d7b/research/dqi_gray128_cubic_mux/RESULTS.md) — SHA-256 `81b5d149dc65431d06eb3454990a1ac08c43b0b263d97d7eb50cf71eb94cafcd`。
- [research/dqi_gray128_cubic_mux/check_normalized.py](https://github.com/corcondor/gvqcc/blob/cfc31d847fa197062521736904455a7a7aca8d7b/research/dqi_gray128_cubic_mux/check_normalized.py) — SHA-256 `ccaf4852ed925539821e879f71b47ae50a34a304dcb2cb716ed74a46ed989d5c`。

PR用CIの実行結果:

- [.github/workflows/dqi-kickmix-runtime.yml](https://github.com/corcondor/gvqcc/actions/runs/46197590607)：push、failure。
- [.github/workflows/dqi316k-joint-crt.yml](https://github.com/corcondor/gvqcc/actions/runs/46197591725)：push、failure。
- [Gray128 exclusive phase frame mux](https://github.com/corcondor/gvqcc/actions/runs/46195918451)：pull_request、success。
- [Validate DQI analysis tools](https://github.com/corcondor/gvqcc/actions/runs/46195918357)：pull_request、success。
- [.github/workflows/dqi316k-joint-crt.yml](https://github.com/corcondor/gvqcc/actions/runs/46195831251)：push、failure。
- [.github/workflows/dqi-kickmix-runtime.yml](https://github.com/corcondor/gvqcc/actions/runs/46195830397)：push、failure。

今回の元ソースの局所再検査:

- `research/dqi_gray128_cubic_mux/FrameMux.lean`：成功。[ログ](logs/lean-pr362-FrameMux.log)。元ソースの表示対象は6宣言です。

### #363: Joint Gray128 exterior/gauge fusion and quadratic–cubic ghost CRT projection

#357と同じselectorが重なります。例示した三次ghostを実テープの不変量と同一視できません。

原典: [PR #363](https://github.com/corcondor/gvqcc/pull/363)、[固定SHAのソース](https://github.com/corcondor/gvqcc/tree/253c37cfb428ad05b06249dd50097234dd322a50)。差分の起点は `8a4b2d1dca28c5c9a55823e5f3ef1dc3cce1c197`、終点は `253c37cfb428ad05b06249dd50097234dd322a50` です。

取得した差分は3ファイルです。 [原差分](evidence/pr363/diff.patch.gz)、[変更後ソース](evidence/pr363/changed_sources.zip)、[CI・コメント・レビューの原データ](evidence/pr363/github.json.gz) に保存しました。

- [.github/workflows/dqi-joint-ghost-crt.yml](https://github.com/corcondor/gvqcc/blob/253c37cfb428ad05b06249dd50097234dd322a50/.github/workflows/dqi-joint-ghost-crt.yml) — SHA-256 `021d48cb6a47d00b7323c6e4c7a60163fb438501da14caa38eb462a642a5909f`。
- [research/dqi_cutoff18_strict/GhostCRT.lean](https://github.com/corcondor/gvqcc/blob/253c37cfb428ad05b06249dd50097234dd322a50/research/dqi_cutoff18_strict/GhostCRT.lean) — SHA-256 `a4dfab80a5c9432fd4c10f93580663f31f62c283d5366e78070524d8eb21a235`。
- [research/dqi_joint_exterior_ghost/RESULTS.md](https://github.com/corcondor/gvqcc/blob/253c37cfb428ad05b06249dd50097234dd322a50/research/dqi_joint_exterior_ghost/RESULTS.md) — SHA-256 `f168fbc32b5eb1f228cab7532b47530f0c0b0b2c0ca54065247747baa34f22d0`。

PR用CIの実行結果:

- [.github/workflows/dqi-kickmix-runtime.yml](https://github.com/corcondor/gvqcc/actions/runs/46199453284)：push、failure。
- [.github/workflows/dqi316k-joint-crt.yml](https://github.com/corcondor/gvqcc/actions/runs/46199452180)：push、failure。
- [Validate DQI analysis tools](https://github.com/corcondor/gvqcc/actions/runs/46195992172)：pull_request、success。
- [Adaptive half-GCD unified strict Lean audit](https://github.com/corcondor/gvqcc/actions/runs/46195992185)：pull_request、success。
- [DQI 316k affine padding strict repair algebra](https://github.com/corcondor/gvqcc/actions/runs/46195992165)：pull_request、success。
- [Joint ghost CRT algebra](https://github.com/corcondor/gvqcc/actions/runs/46195992218)：pull_request、success。
- [.github/workflows/dqi-kickmix-runtime.yml](https://github.com/corcondor/gvqcc/actions/runs/46195976440)：push、failure。
- [.github/workflows/dqi316k-joint-crt.yml](https://github.com/corcondor/gvqcc/actions/runs/46195975595)：push、failure。

今回の元ソースの局所再検査:

- `research/dqi_cutoff18_strict/GhostCRT.lean`：MathlibがこのPCにないため実行不可。[ログ](logs/lean-pr363-GhostCRT.log)。元ソースの表示対象は5宣言です。

### #364: Toeplitz Field8: joint residual 852→758 paid at 888Q; 746 at 900Q

900Qの746-paidは残差核の局所費用です。全回路の総paidから差し引けません。

原典: [PR #364](https://github.com/corcondor/gvqcc/pull/364)、[固定SHAのソース](https://github.com/corcondor/gvqcc/tree/4f02df1a837d313f7e80301078def315d10d91bb)。差分の起点は `1d0710b59cb89697615619061346331d1e293fff`、終点は `4f02df1a837d313f7e80301078def315d10d91bb` です。

取得した差分は3ファイルです。 [原差分](evidence/pr364/diff.patch.gz)、[変更後ソース](evidence/pr364/changed_sources.zip)、[CI・コメント・レビューの原データ](evidence/pr364/github.json.gz) に保存しました。

- [.github/workflows/toeplitz-field8.yml](https://github.com/corcondor/gvqcc/blob/4f02df1a837d313f7e80301078def315d10d91bb/.github/workflows/toeplitz-field8.yml) — SHA-256 `c3ee0b26c191ab734feea986b086f3122fa4647fce0e2acf693a8a0a8173b4ba`。
- [research/toeplitz_field8/Field8.lean](https://github.com/corcondor/gvqcc/blob/4f02df1a837d313f7e80301078def315d10d91bb/research/toeplitz_field8/Field8.lean) — SHA-256 `a54a58f1ed04f74410ff38b0be43257a3193a70b9f035d51c9aa86f92a111d71`。
- [research/toeplitz_field8/RESULTS.md](https://github.com/corcondor/gvqcc/blob/4f02df1a837d313f7e80301078def315d10d91bb/research/toeplitz_field8/RESULTS.md) — SHA-256 `f8a3bd6fb14ee289d5bcc675c969763ba08b76a8623044ab45ecc0ee8f181d37`。

PR用CIの実行結果:

- [.github/workflows/dqi-kickmix-runtime.yml](https://github.com/corcondor/gvqcc/actions/runs/46199730760)：push、failure。
- [.github/workflows/dqi316k-joint-crt.yml](https://github.com/corcondor/gvqcc/actions/runs/46199729925)：push、failure。
- [Validate DQI analysis tools](https://github.com/corcondor/gvqcc/actions/runs/46196032604)：pull_request、success。
- [Toeplitz Field8 local strict proof](https://github.com/corcondor/gvqcc/actions/runs/46196032732)：pull_request、success。
- [.github/workflows/dqi316k-joint-crt.yml](https://github.com/corcondor/gvqcc/actions/runs/46196027642)：push、failure。
- [.github/workflows/dqi-kickmix-runtime.yml](https://github.com/corcondor/gvqcc/actions/runs/46196026645)：push、failure。

今回の元ソースの局所再検査:

- `research/toeplitz_field8/Field8.lean`：成功。[ログ](logs/lean-pr364-Field8.log)。元ソースの表示対象は9宣言です。

### #365: D16: fixed-invariant orbit and cubic phase fusion on complete Gray128

1312件で22 executed paid減という報告です。#360の全探索版より優れるという比較ではありません。

原典: [PR #365](https://github.com/corcondor/gvqcc/pull/365)、[固定SHAのソース](https://github.com/corcondor/gvqcc/tree/5e7b6e0e431ac4e0c329523883a7c7d57ed23933)。差分の起点は `1d0710b59cb89697615619061346331d1e293fff`、終点は `5e7b6e0e431ac4e0c329523883a7c7d57ed23933` です。

取得した差分は4ファイルです。 [原差分](evidence/pr365/diff.patch.gz)、[変更後ソース](evidence/pr365/changed_sources.zip)、[CI・コメント・レビューの原データ](evidence/pr365/github.json.gz) に保存しました。

- [.github/workflows/dqi-d16-orbit-cubic.yml](https://github.com/corcondor/gvqcc/blob/5e7b6e0e431ac4e0c329523883a7c7d57ed23933/.github/workflows/dqi-d16-orbit-cubic.yml) — SHA-256 `9d1a3ec12d47c6641fd1e97829b06bac1e458e791285ca02267f05c67c1cf4c6`。
- [research/dqi_d16_orbit_cubic/PhaseObserver.lean](https://github.com/corcondor/gvqcc/blob/5e7b6e0e431ac4e0c329523883a7c7d57ed23933/research/dqi_d16_orbit_cubic/PhaseObserver.lean) — SHA-256 `221d66e93dfc36c0d4291e0881df62a7941cb43b676d8bd6c82edc9420cffd6c`。
- [research/dqi_d16_orbit_cubic/RESULTS.md](https://github.com/corcondor/gvqcc/blob/5e7b6e0e431ac4e0c329523883a7c7d57ed23933/research/dqi_d16_orbit_cubic/RESULTS.md) — SHA-256 `530c1b7ea8912444d51249bfada8ea5d81f5fc0d372643b8e8f87d4371ff5307`。
- [research/dqi_d16_orbit_cubic/gf4_joint.cpp](https://github.com/corcondor/gvqcc/blob/5e7b6e0e431ac4e0c329523883a7c7d57ed23933/research/dqi_d16_orbit_cubic/gf4_joint.cpp) — SHA-256 `b56e31d4c278036ca3dfeeae14078a84ad5bdf97aba790c9894c48b6f7ce3407`。

PR用CIの実行結果:

- [D16 local observer identities and GF4 quotient audit](https://github.com/corcondor/gvqcc/actions/runs/46196140323)：pull_request、success。
- [Validate DQI analysis tools](https://github.com/corcondor/gvqcc/actions/runs/46196140354)：pull_request、success。
- [.github/workflows/dqi316k-joint-crt.yml](https://github.com/corcondor/gvqcc/actions/runs/46196125842)：push、failure。
- [.github/workflows/dqi-kickmix-runtime.yml](https://github.com/corcondor/gvqcc/actions/runs/46196124883)：push、failure。

今回の元ソースの局所再検査:

- `research/dqi_d16_orbit_cubic/PhaseObserver.lean`：成功。[ログ](logs/lean-pr365-PhaseObserver.log)。元ソースの表示対象は4宣言です。

### #366: DQI: reachable-guard CCZ pooling (-36 static) and GF(8) gauge experiment

位相制御の到達可能性が前提です。CI失敗は標準公理まで拒否する検査によるものです。

原典: [PR #366](https://github.com/corcondor/gvqcc/pull/366)、[固定SHAのソース](https://github.com/corcondor/gvqcc/tree/9f094994c3fac924b8eb64ce39d94a4490a818c3)。差分の起点は `8581a0b4f42478b92ad9cd9582aba7762b375277`、終点は `9f094994c3fac924b8eb64ce39d94a4490a818c3` です。

取得した差分は3ファイルです。 [原差分](evidence/pr366/diff.patch.gz)、[変更後ソース](evidence/pr366/changed_sources.zip)、[CI・コメント・レビューの原データ](evidence/pr366/github.json.gz) に保存しました。

- [.github/workflows/dqi-reachable-guard-pooling.yml](https://github.com/corcondor/gvqcc/blob/9f094994c3fac924b8eb64ce39d94a4490a818c3/.github/workflows/dqi-reachable-guard-pooling.yml) — SHA-256 `07987ba0ce35061116a95dc19b0fecc5d5ab92e80eb659a7ebdcbdf92a36ea98`。
- [research/dqi_reachable_guard_pooling/README.md](https://github.com/corcondor/gvqcc/blob/9f094994c3fac924b8eb64ce39d94a4490a818c3/research/dqi_reachable_guard_pooling/README.md) — SHA-256 `6d998fb6297ae44a6fe503e2f7a1ad3de42f24b02b5fd06979c3505edb22edd7`。
- [research/dqi_reachable_guard_pooling/ReachableGuardPooling.lean](https://github.com/corcondor/gvqcc/blob/9f094994c3fac924b8eb64ce39d94a4490a818c3/research/dqi_reachable_guard_pooling/ReachableGuardPooling.lean) — SHA-256 `0b6422bb1aceea9e3be66d544fb48b24dc3ff2337188180249650794be2f1e57`。

PR用CIの実行結果:

- [DQI reachable guard pooling](https://github.com/corcondor/gvqcc/actions/runs/46196482965)：pull_request、failure。
- [Validate DQI analysis tools](https://github.com/corcondor/gvqcc/actions/runs/46196482972)：pull_request、success。

今回の元ソースの局所再検査:

- `research/dqi_reachable_guard_pooling/ReachableGuardPooling.lean`：成功。[ログ](logs/lean-pr366-ReachableGuardPooling.log)。元ソースの表示対象は8宣言です。

### #367: Pre-loss24: grouped HMR repayment and physical joint phase contraction (research)

入口の特異chartを全入力に拡張したとはいえません。Lean定義の等値判定不足でCIが失敗しています。

原典: [PR #367](https://github.com/corcondor/gvqcc/pull/367)、[固定SHAのソース](https://github.com/corcondor/gvqcc/tree/fb0207d8e98a6542fcffef29e6ce5ab683d4b7ec)。差分の起点は `584c779140543b34951c176b3d51c21f6f0feba9`、終点は `fb0207d8e98a6542fcffef29e6ce5ab683d4b7ec` です。

取得した差分は3ファイルです。 [原差分](evidence/pr367/diff.patch.gz)、[変更後ソース](evidence/pr367/changed_sources.zip)、[CI・コメント・レビューの原データ](evidence/pr367/github.json.gz) に保存しました。

- [.github/workflows/preloss24.yml](https://github.com/corcondor/gvqcc/blob/fb0207d8e98a6542fcffef29e6ce5ab683d4b7ec/.github/workflows/preloss24.yml) — SHA-256 `f725abb9911bac91cd1bfa9009bbb1fa9c22a758431474538a64ab202121c11b`。
- [research/dqi_cutoff18_strict/PreLoss24.lean](https://github.com/corcondor/gvqcc/blob/fb0207d8e98a6542fcffef29e6ce5ab683d4b7ec/research/dqi_cutoff18_strict/PreLoss24.lean) — SHA-256 `87745762ad491db331f3f27dabfec37b6cc52503a0098b8d89e29a18ac7d7e8c`。
- [research/preloss24_grouped/RESULTS.md](https://github.com/corcondor/gvqcc/blob/fb0207d8e98a6542fcffef29e6ce5ab683d4b7ec/research/preloss24_grouped/RESULTS.md) — SHA-256 `9014f85c00302cd1b2c6afdb828b626fde3b8096653c29649c07f541c52c8a78`。

PR用CIの実行結果:

- [.github/workflows/dqi-kickmix-runtime.yml](https://github.com/corcondor/gvqcc/actions/runs/46199923581)：push、failure。
- [.github/workflows/dqi316k-joint-crt.yml](https://github.com/corcondor/gvqcc/actions/runs/46199922782)：push、failure。
- [.github/workflows/dqi316k-joint-crt.yml](https://github.com/corcondor/gvqcc/actions/runs/46198751534)：push、failure。
- [.github/workflows/dqi-kickmix-runtime.yml](https://github.com/corcondor/gvqcc/actions/runs/46198752370)：push、failure。
- [Adaptive half-GCD unified strict Lean audit](https://github.com/corcondor/gvqcc/actions/runs/46196560599)：pull_request、success。
- [Validate DQI analysis tools](https://github.com/corcondor/gvqcc/actions/runs/46196560609)：pull_request、success。
- [DQI 316k affine padding strict repair algebra](https://github.com/corcondor/gvqcc/actions/runs/46196560584)：pull_request、success。
- [Pre-loss chart and grouped HMR repayment](https://github.com/corcondor/gvqcc/actions/runs/46196560605)：pull_request、failure。
- [.github/workflows/dqi-kickmix-runtime.yml](https://github.com/corcondor/gvqcc/actions/runs/46196555933)：push、failure。
- [.github/workflows/dqi316k-joint-crt.yml](https://github.com/corcondor/gvqcc/actions/runs/46196554940)：push、failure。

今回の元ソースの局所再検査:

- `research/dqi_cutoff18_strict/PreLoss24.lean`：MathlibがこのPCにないため実行不可。[ログ](logs/lean-pr367-PreLoss24.log)。元ソースの表示対象は10宣言です。

### #368: Exact ghost Toeplitz width loan: 900→896 local, zero added paid, inverse ANF transport

896Qは構成した局所区間だけです。実際の全回路の幅ピークを896Qにした証拠ではありません。

原典: [PR #368](https://github.com/corcondor/gvqcc/pull/368)、[固定SHAのソース](https://github.com/corcondor/gvqcc/tree/0caf222f0120f4c44bf9c173dbc75bd1f9ed969b)。差分の起点は `7e4c8d8987e236d70f61e237baea5e59cd252368`、終点は `0caf222f0120f4c44bf9c173dbc75bd1f9ed969b` です。

取得した差分は4ファイルです。 [原差分](evidence/pr368/diff.patch.gz)、[変更後ソース](evidence/pr368/changed_sources.zip)、[CI・コメント・レビューの原データ](evidence/pr368/github.json.gz) に保存しました。

- [.github/workflows/ghost-toeplitz-width-loan.yml](https://github.com/corcondor/gvqcc/blob/0caf222f0120f4c44bf9c173dbc75bd1f9ed969b/.github/workflows/ghost-toeplitz-width-loan.yml) — SHA-256 `604c1fa49bfcbfde0ce29b1513fb4ae5eb5b2ec9a2f3efea22339ed831f42426`。
- [research/ghost_toeplitz_width_loan/Loan.lean](https://github.com/corcondor/gvqcc/blob/0caf222f0120f4c44bf9c173dbc75bd1f9ed969b/research/ghost_toeplitz_width_loan/Loan.lean) — SHA-256 `173c7d704f669ac1902f7a2da5f397780d84cc46e9e7a677d97134f5e979acd6`。
- [research/ghost_toeplitz_width_loan/RESULTS.md](https://github.com/corcondor/gvqcc/blob/0caf222f0120f4c44bf9c173dbc75bd1f9ed969b/research/ghost_toeplitz_width_loan/RESULTS.md) — SHA-256 `15c54253b14777bc856d151e1941c64634c2b210fcdfc56fabeeefb70c3cb2ea`。
- [research/ghost_toeplitz_width_loan/loan.py](https://github.com/corcondor/gvqcc/blob/0caf222f0120f4c44bf9c173dbc75bd1f9ed969b/research/ghost_toeplitz_width_loan/loan.py) — SHA-256 `8a5055ed0f12b792272cee5c1083c7f762d9cd0983ca71e5d54640345e673f12`。

PR用CIの実行結果:

- [Validate DQI analysis tools](https://github.com/corcondor/gvqcc/actions/runs/46196857283)：pull_request、success。
- [Ghost Toeplitz width loan strict and native](https://github.com/corcondor/gvqcc/actions/runs/46196857442)：pull_request、success。

今回の元ソースの局所再検査:

- `research/ghost_toeplitz_width_loan/Loan.lean`：成功。[ログ](logs/lean-pr368-Loan.log)。元ソースの表示対象は9宣言です。

### #369: Generalized discrete transport CRT48: repeated-root ghost chart and degree-five residual oracle

48ビット等の混合上界は条件付きです。#361より弱い確率保証と別の残差核の費用を分けます。

原典: [PR #369](https://github.com/corcondor/gvqcc/pull/369)、[固定SHAのソース](https://github.com/corcondor/gvqcc/tree/7f87ae6cc10511a1c653a346d0c6d63d6c964477)。差分の起点は `8f855e263e0566d1ce765f1e20fa164696cba195`、終点は `7f87ae6cc10511a1c653a346d0c6d63d6c964477` です。

取得した差分は3ファイルです。 [原差分](evidence/pr369/diff.patch.gz)、[変更後ソース](evidence/pr369/changed_sources.zip)、[CI・コメント・レビューの原データ](evidence/pr369/github.json.gz) に保存しました。

- [.github/workflows/dqi-transport-crt.yml](https://github.com/corcondor/gvqcc/blob/7f87ae6cc10511a1c653a346d0c6d63d6c964477/.github/workflows/dqi-transport-crt.yml) — SHA-256 `4f09b049890fba66556f8b3df7f98a2655a94f51de1f47e3a6fc80842fb03ad2`。
- [research/dqi_cutoff18_strict/TransportCRT.lean](https://github.com/corcondor/gvqcc/blob/7f87ae6cc10511a1c653a346d0c6d63d6c964477/research/dqi_cutoff18_strict/TransportCRT.lean) — SHA-256 `6454e0d338410977d4d16e79e827e234521543fbf961478beb948af46f9e66db`。
- [research/dqi_transport_crt/RESULTS.md](https://github.com/corcondor/gvqcc/blob/7f87ae6cc10511a1c653a346d0c6d63d6c964477/research/dqi_transport_crt/RESULTS.md) — SHA-256 `3f42be0bb276b9709fbaa10315b09add08c360a6690466723ad8d46c35236f2d`。

PR用CIの実行結果:

- [.github/workflows/dqi316k-joint-crt.yml](https://github.com/corcondor/gvqcc/actions/runs/46200645707)：push、failure。
- [.github/workflows/dqi-kickmix-runtime.yml](https://github.com/corcondor/gvqcc/actions/runs/46200644896)：push、failure。
- [DQI transport CRT strict Lean](https://github.com/corcondor/gvqcc/actions/runs/46197537982)：pull_request、success。
- [Adaptive half-GCD unified strict Lean audit](https://github.com/corcondor/gvqcc/actions/runs/46197537926)：pull_request、success。
- [Validate DQI analysis tools](https://github.com/corcondor/gvqcc/actions/runs/46197537954)：pull_request、success。
- [DQI 316k affine padding strict repair algebra](https://github.com/corcondor/gvqcc/actions/runs/46197537970)：pull_request、success。
- [.github/workflows/dqi316k-joint-crt.yml](https://github.com/corcondor/gvqcc/actions/runs/46197493831)：push、failure。
- [.github/workflows/dqi-kickmix-runtime.yml](https://github.com/corcondor/gvqcc/actions/runs/46197493033)：push、failure。

今回の元ソースの局所再検査:

- `research/dqi_cutoff18_strict/TransportCRT.lean`：MathlibがこのPCにないため実行不可。[ログ](logs/lean-pr369-TransportCRT.log)。元ソースの表示対象は10宣言です。

### #370: Gray128 joint phase-frame and orbit support: -198 paired executed paid, native SDK -44

局所費用の単調性はあります。故障状態を含む全域の位相保存までは証明されていません。

原典: [PR #370](https://github.com/corcondor/gvqcc/pull/370)、[固定SHAのソース](https://github.com/corcondor/gvqcc/tree/f219001fe1d75fd901c672806c2d680907e73371)。差分の起点は `cfc31d847fa197062521736904455a7a7aca8d7b`、終点は `f219001fe1d75fd901c672806c2d680907e73371` です。

取得した差分は3ファイルです。 [原差分](evidence/pr370/diff.patch.gz)、[変更後ソース](evidence/pr370/changed_sources.zip)、[CI・コメント・レビューの原データ](evidence/pr370/github.json.gz) に保存しました。

- [.github/workflows/dqi-joint-orbit-support.yml](https://github.com/corcondor/gvqcc/blob/f219001fe1d75fd901c672806c2d680907e73371/.github/workflows/dqi-joint-orbit-support.yml) — SHA-256 `88aef8f7631badcb785d5b629b651a196d08c08744f5c6dde72dee2a422b5d80`。
- [research/dqi_joint_orbit_support/JointOrbit.lean](https://github.com/corcondor/gvqcc/blob/f219001fe1d75fd901c672806c2d680907e73371/research/dqi_joint_orbit_support/JointOrbit.lean) — SHA-256 `beeecc8bd1992374d63c116b0e69867d5dd150e3d6b2f3f247deb0472cfff9a9`。
- [research/dqi_joint_orbit_support/RESULTS.md](https://github.com/corcondor/gvqcc/blob/f219001fe1d75fd901c672806c2d680907e73371/research/dqi_joint_orbit_support/RESULTS.md) — SHA-256 `9dee702ab3f9eb45be984a81908da4a11bf8deb8a64fce8cb130dee6b512af21`。

PR用CIの実行結果:

- [DQI joint orbit and exact support admission](https://github.com/corcondor/gvqcc/actions/runs/46197759357)：pull_request、success。
- [Validate DQI analysis tools](https://github.com/corcondor/gvqcc/actions/runs/46197759317)：pull_request、success。
- [.github/workflows/dqi316k-joint-crt.yml](https://github.com/corcondor/gvqcc/actions/runs/46197746286)：push、failure。
- [.github/workflows/dqi-kickmix-runtime.yml](https://github.com/corcondor/gvqcc/actions/runs/46197745364)：push、failure。

今回の元ソースの局所再検査:

- `research/dqi_joint_orbit_support/JointOrbit.lean`：成功。[ログ](logs/lean-pr370-JointOrbit.log)。元ソースの表示対象は5宣言です。

### #371: DQI: 317992-paid complete fusion, sparse cubic ghost transport and reachable pooling

二次24ビットとは異なる厳密部分空間です。物理shadowを再生成しても密入力68件は残る報告です。

原典: [PR #371](https://github.com/corcondor/gvqcc/pull/371)、[固定SHAのソース](https://github.com/corcondor/gvqcc/tree/847892b289d4e54feee9a474342342c8100489e9)。差分の起点は `9f094994c3fac924b8eb64ce39d94a4490a818c3`、終点は `847892b289d4e54feee9a474342342c8100489e9` です。

取得した差分は6ファイルです。 [原差分](evidence/pr371/diff.patch.gz)、[変更後ソース](evidence/pr371/changed_sources.zip)、[CI・コメント・レビューの原データ](evidence/pr371/github.json.gz) に保存しました。

- [.github/workflows/dqi-cubic-transport-pooling36.yml](https://github.com/corcondor/gvqcc/blob/847892b289d4e54feee9a474342342c8100489e9/.github/workflows/dqi-cubic-transport-pooling36.yml) — SHA-256 `4c61f58e447a059a934095ce74720a06f82b42967890124d9b8bed3f7cd92a9d`。
- [research/dqi_cubic_transport_pooling36/RESULTS.md](https://github.com/corcondor/gvqcc/blob/847892b289d4e54feee9a474342342c8100489e9/research/dqi_cubic_transport_pooling36/RESULTS.md) — SHA-256 `f716574e8f425f791ebbff2857c24ab2cde670f792fc03eabeea551bd736c8f5`。
- [research/dqi_cubic_transport_pooling36/Transport.lean](https://github.com/corcondor/gvqcc/blob/847892b289d4e54feee9a474342342c8100489e9/research/dqi_cubic_transport_pooling36/Transport.lean) — SHA-256 `ff2eab66f8896f12ad20803db81d730611542d26d28ac8f516e90951b38fa81f`。
- [research/dqi_cubic_transport_pooling36/lakefile.toml](https://github.com/corcondor/gvqcc/blob/847892b289d4e54feee9a474342342c8100489e9/research/dqi_cubic_transport_pooling36/lakefile.toml) — SHA-256 `9d82f28e0d62ad8235559198d79a76499b463c3e3e44bd8195d7aa019f395be2`。
- [research/dqi_cubic_transport_pooling36/lean-toolchain](https://github.com/corcondor/gvqcc/blob/847892b289d4e54feee9a474342342c8100489e9/research/dqi_cubic_transport_pooling36/lean-toolchain) — SHA-256 `ca5f1f601d34c49079e38d7e7041eb0f2a9c227fbc1df0f404820069a052330c`。
- [research/dqi_cubic_transport_pooling36/verify_chart.py](https://github.com/corcondor/gvqcc/blob/847892b289d4e54feee9a474342342c8100489e9/research/dqi_cubic_transport_pooling36/verify_chart.py) — SHA-256 `b388f2932b372ec8ca787825b88a30d5613720fb0c98fd9db40373ff0465be13`。

PR用CIの実行結果:

- [Validate DQI analysis tools](https://github.com/corcondor/gvqcc/actions/runs/46198032553)：pull_request、success。
- [DQI cubic transport pooling 36](https://github.com/corcondor/gvqcc/actions/runs/46198032656)：pull_request、success。

今回の元ソースの局所再検査:

- `research/dqi_cubic_transport_pooling36/Transport.lean`：MathlibがこのPCにないため実行不可。[ログ](logs/lean-pr371-Transport.log)。元ソースの表示対象は8宣言です。

### #372: Phase-observer adjoint and transported joint tensor; 317988 static DQI with Toeplitz32

4個の観測区間と6個のmuxを含む実装の報告です。各観測の座標と測定履歴を一致させる必要があります。

原典: [PR #372](https://github.com/corcondor/gvqcc/pull/372)、[固定SHAのソース](https://github.com/corcondor/gvqcc/tree/864555b642ae1879869067d9100a8738c7af721d)。差分の起点は `fb0207d8e98a6542fcffef29e6ce5ab683d4b7ec`、終点は `864555b642ae1879869067d9100a8738c7af721d` です。

取得した差分は3ファイルです。 [原差分](evidence/pr372/diff.patch.gz)、[変更後ソース](evidence/pr372/changed_sources.zip)、[CI・コメント・レビューの原データ](evidence/pr372/github.json.gz) に保存しました。

- [.github/workflows/dqi-phase-observer.yml](https://github.com/corcondor/gvqcc/blob/864555b642ae1879869067d9100a8738c7af721d/.github/workflows/dqi-phase-observer.yml) — SHA-256 `47bb618b19049da338c7b4e0698afe156c4296f8855aaa0bf90080be05fd6a95`。
- [research/dqi_phase_observer/PhaseObserver.lean](https://github.com/corcondor/gvqcc/blob/864555b642ae1879869067d9100a8738c7af721d/research/dqi_phase_observer/PhaseObserver.lean) — SHA-256 `0f0b25060929d3a77b6fb57e1fbab9937c1b1987d9ad2711548ad73b3b86217d`。
- [research/dqi_phase_observer/RESULTS.md](https://github.com/corcondor/gvqcc/blob/864555b642ae1879869067d9100a8738c7af721d/research/dqi_phase_observer/RESULTS.md) — SHA-256 `840814013259e4a67261491374e9c9008038cee432f48c398ec2d68ec11aba23`。

PR用CIの実行結果:

- [.github/workflows/dqi-kickmix-runtime.yml](https://github.com/corcondor/gvqcc/actions/runs/46200712920)：push、failure。
- [.github/workflows/dqi316k-joint-crt.yml](https://github.com/corcondor/gvqcc/actions/runs/46200713717)：push、failure。
- [.github/workflows/dqi316k-joint-crt.yml](https://github.com/corcondor/gvqcc/actions/runs/46200614897)：push、failure。
- [.github/workflows/dqi-kickmix-runtime.yml](https://github.com/corcondor/gvqcc/actions/runs/46200614044)：push、failure。
- [Phase observer tensor strict proof](https://github.com/corcondor/gvqcc/actions/runs/46199059041)：pull_request、success。
- [Validate DQI analysis tools](https://github.com/corcondor/gvqcc/actions/runs/46199058984)：pull_request、success。
- [.github/workflows/dqi-kickmix-runtime.yml](https://github.com/corcondor/gvqcc/actions/runs/46199054108)：push、failure。
- [.github/workflows/dqi316k-joint-crt.yml](https://github.com/corcondor/gvqcc/actions/runs/46199053206)：push、failure。

今回の元ソースの局所再検査:

- `research/dqi_phase_observer/PhaseObserver.lean`：成功。[ログ](logs/lean-pr372-PhaseObserver.log)。元ソースの表示対象は10宣言です。

### #373: Phase-field Ext3: rank99 residual 668 paid, strict coefficients and observer obstruction

668-paidの局所結果です。最初と最後の観測器の三次位相負債が残り、全回路への置換は未実施です。

原典: [PR #373](https://github.com/corcondor/gvqcc/pull/373)、[固定SHAのソース](https://github.com/corcondor/gvqcc/tree/a2f4b44081a5b6ab1ca2860b4d3813e11fce882d)。差分の起点は `4f02df1a837d313f7e80301078def315d10d91bb`、終点は `a2f4b44081a5b6ab1ca2860b4d3813e11fce882d` です。

取得した差分は3ファイルです。 [原差分](evidence/pr373/diff.patch.gz)、[変更後ソース](evidence/pr373/changed_sources.zip)、[CI・コメント・レビューの原データ](evidence/pr373/github.json.gz) に保存しました。

- [.github/workflows/phase-field-ext3.yml](https://github.com/corcondor/gvqcc/blob/a2f4b44081a5b6ab1ca2860b4d3813e11fce882d/.github/workflows/phase-field-ext3.yml) — SHA-256 `7a0f099a8681cb447180a5dae6b79e3919b0389e6aaa7464d25c439439b6c50d`。
- [research/phase_field_ext3/RESULTS.md](https://github.com/corcondor/gvqcc/blob/a2f4b44081a5b6ab1ca2860b4d3813e11fce882d/research/phase_field_ext3/RESULTS.md) — SHA-256 `df001c06977c2f976ca29df38f16af91ad5f52064be1c3ee78fd0421bee784d5`。
- [research/phase_field_ext3/Rank99.lean](https://github.com/corcondor/gvqcc/blob/a2f4b44081a5b6ab1ca2860b4d3813e11fce882d/research/phase_field_ext3/Rank99.lean) — SHA-256 `fb1446d6b03048a8ed199805e0707d093e9dec1f9096b300304e5743687d29b1`。

PR用CIの実行結果:

- [Phase-field extension rank99 strict proof](https://github.com/corcondor/gvqcc/actions/runs/46199909433)：pull_request、success。
- [Validate DQI analysis tools](https://github.com/corcondor/gvqcc/actions/runs/46199909330)：pull_request、success。
- [.github/workflows/dqi316k-joint-crt.yml](https://github.com/corcondor/gvqcc/actions/runs/46199904405)：push、failure。
- [.github/workflows/dqi-kickmix-runtime.yml](https://github.com/corcondor/gvqcc/actions/runs/46199903636)：push、failure。

今回の元ソースの局所再検査:

- `research/phase_field_ext3/Rank99.lean`：成功。[ログ](logs/lean-pr373-Rank99.log)。元ソースの表示対象は29宣言です。

### #374: DQI: joint invariant orbit / 9-to-3 ternary pooling and cubic zero-shadow repair

#363と#371を単純に足さず、生成したテープについて報告しています。密入力68件は残ります。

原典: [PR #374](https://github.com/corcondor/gvqcc/pull/374)、[固定SHAのソース](https://github.com/corcondor/gvqcc/tree/74eeaf0a0563006a2eedf8b600c775bcaecbfb7a)。差分の起点は `253c37cfb428ad05b06249dd50097234dd322a50`、終点は `74eeaf0a0563006a2eedf8b600c775bcaecbfb7a` です。

取得した差分は5ファイルです。 [原差分](evidence/pr374/diff.patch.gz)、[変更後ソース](evidence/pr374/changed_sources.zip)、[CI・コメント・レビューの原データ](evidence/pr374/github.json.gz) に保存しました。

- [.github/workflows/dqi-orbit-ternary-shadow.yml](https://github.com/corcondor/gvqcc/blob/74eeaf0a0563006a2eedf8b600c775bcaecbfb7a/.github/workflows/dqi-orbit-ternary-shadow.yml) — SHA-256 `296bb6e5b5d1b75342def84118adf7ac9dd8c543cbdd69f09ca6f04f78f024fe`。
- [research/dqi_orbit_ternary_shadow/OrbitTernaryShadow.lean](https://github.com/corcondor/gvqcc/blob/74eeaf0a0563006a2eedf8b600c775bcaecbfb7a/research/dqi_orbit_ternary_shadow/OrbitTernaryShadow.lean) — SHA-256 `7f7b7df3fe1e8d6eea6716335a28f950e8e04d83605d01238f9ac0822e948fb9`。
- [research/dqi_orbit_ternary_shadow/RESULTS.md](https://github.com/corcondor/gvqcc/blob/74eeaf0a0563006a2eedf8b600c775bcaecbfb7a/research/dqi_orbit_ternary_shadow/RESULTS.md) — SHA-256 `d6a047118de65c451fbb746f39f9a046a24f9b01d38a105db723a320ece92f60`。
- [research/dqi_orbit_ternary_shadow/physical_blocks.b64](https://github.com/corcondor/gvqcc/blob/74eeaf0a0563006a2eedf8b600c775bcaecbfb7a/research/dqi_orbit_ternary_shadow/physical_blocks.b64) — SHA-256 `67a34b9fd3a3cc263b80d37b406355d7d6400e8c6fbaab1c5bc8cbaaaabb4377`。
- [research/dqi_orbit_ternary_shadow/verify_native.py](https://github.com/corcondor/gvqcc/blob/74eeaf0a0563006a2eedf8b600c775bcaecbfb7a/research/dqi_orbit_ternary_shadow/verify_native.py) — SHA-256 `d850a927049812943a39a8c8c0670e95740ef811755f9896f5d207be043373d1`。

PR用CIの実行結果:

- [Joint orbit ternary shadow local verification](https://github.com/corcondor/gvqcc/actions/runs/46200362662)：pull_request、success。
- [Validate DQI analysis tools](https://github.com/corcondor/gvqcc/actions/runs/46200362706)：pull_request、success。
- [.github/workflows/dqi-kickmix-runtime.yml](https://github.com/corcondor/gvqcc/actions/runs/46200357561)：push、failure。
- [.github/workflows/dqi316k-joint-crt.yml](https://github.com/corcondor/gvqcc/actions/runs/46200358414)：push、failure。

今回の元ソースの局所再検査:

- `research/dqi_orbit_ternary_shadow/OrbitTernaryShadow.lean`：成功。[ログ](logs/lean-pr374-OrbitTernaryShadow.log)。元ソースの表示対象は9宣言です。

### #375: D16: exact 4026-guard selector and compact pre-loss phase (research)

2実験を1個の削減として扱えません。局所の正規化モデルと実回路の成功範囲を区別します。

原典: [PR #375](https://github.com/corcondor/gvqcc/pull/375)、[固定SHAのソース](https://github.com/corcondor/gvqcc/tree/6f77ae92d13dea3613039d202f098c8b969ed6f1)。差分の起点は `fb0207d8e98a6542fcffef29e6ce5ab683d4b7ec`、終点は `6f77ae92d13dea3613039d202f098c8b969ed6f1` です。

取得した差分は4ファイルです。 [原差分](evidence/pr375/diff.patch.gz)、[変更後ソース](evidence/pr375/changed_sources.zip)、[CI・コメント・レビューの原データ](evidence/pr375/github.json.gz) に保存しました。

- [.github/workflows/dqi-d16-exact4026.yml](https://github.com/corcondor/gvqcc/blob/6f77ae92d13dea3613039d202f098c8b969ed6f1/.github/workflows/dqi-d16-exact4026.yml) — SHA-256 `3b97b8c3bfa1e7a536e456e7b3530e2780cdd331108f2316d2b83dd964fa36bc`。
- [research/dqi_d16_exact4026/ExactGuard.lean](https://github.com/corcondor/gvqcc/blob/6f77ae92d13dea3613039d202f098c8b969ed6f1/research/dqi_d16_exact4026/ExactGuard.lean) — SHA-256 `77b61e73d0fef0b6b21b1115b7684e0be55e43d041b2f86bda4eafe2d471c1e6`。
- [research/dqi_d16_exact4026/README.md](https://github.com/corcondor/gvqcc/blob/6f77ae92d13dea3613039d202f098c8b969ed6f1/research/dqi_d16_exact4026/README.md) — SHA-256 `ed2bcfc0a950e6bc0d4e1f90f10a12298c1eb2abca247aaa89320983acb526d5`。
- [research/dqi_d16_exact4026/native_model.py](https://github.com/corcondor/gvqcc/blob/6f77ae92d13dea3613039d202f098c8b969ed6f1/research/dqi_d16_exact4026/native_model.py) — SHA-256 `72ab784ca6c14a0656d6b8123401ad8637f8bcf52b8ae074520396cc8bb49066`。

PR用CIの実行結果:

- [D16 exact guard and phase model](https://github.com/corcondor/gvqcc/actions/runs/46200071611)：pull_request、success。
- [Validate DQI analysis tools](https://github.com/corcondor/gvqcc/actions/runs/46200071514)：pull_request、success。
- [.github/workflows/dqi-kickmix-runtime.yml](https://github.com/corcondor/gvqcc/actions/runs/46200059826)：push、failure。
- [.github/workflows/dqi316k-joint-crt.yml](https://github.com/corcondor/gvqcc/actions/runs/46200059165)：push、failure。

今回の元ソースの局所再検査:

- `research/dqi_d16_exact4026/ExactGuard.lean`：成功。[ログ](logs/lean-pr375-ExactGuard.log)。元ソースの表示対象は6宣言です。

### #376: Gray128: joint exact orbit search and sparse Ghost32/36 full-circuit fusion

先行#372/#371との比較です。採用版との優越は示されず、位相差と命令数増大も残ります。

原典: [PR #376](https://github.com/corcondor/gvqcc/pull/376)、[固定SHAのソース](https://github.com/corcondor/gvqcc/tree/ef3b85119995e44420b1ece1b1cc36417a096b0c)。差分の起点は `7e4c8d8987e236d70f61e237baea5e59cd252368`、終点は `ef3b85119995e44420b1ece1b1cc36417a096b0c` です。

取得した差分は5ファイルです。 [原差分](evidence/pr376/diff.patch.gz)、[変更後ソース](evidence/pr376/changed_sources.zip)、[CI・コメント・レビューの原データ](evidence/pr376/github.json.gz) に保存しました。

- [.github/workflows/gray128-joint-orbit-ghost.yml](https://github.com/corcondor/gvqcc/blob/ef3b85119995e44420b1ece1b1cc36417a096b0c/.github/workflows/gray128-joint-orbit-ghost.yml) — SHA-256 `da5df207217d5f368c7af1353da8d15c7f5891e6338c15ce698b152df80fe540`。
- [research/gray128_joint_orbit_ghost/Proof.lean](https://github.com/corcondor/gvqcc/blob/ef3b85119995e44420b1ece1b1cc36417a096b0c/research/gray128_joint_orbit_ghost/Proof.lean) — SHA-256 `0aa18df7ad08d14965208d4eef0a2fbfa4901d65ea44a9cf79e26a89b9ae4c85`。
- [research/gray128_joint_orbit_ghost/RESULTS.md](https://github.com/corcondor/gvqcc/blob/ef3b85119995e44420b1ece1b1cc36417a096b0c/research/gray128_joint_orbit_ghost/RESULTS.md) — SHA-256 `00d80b247a3fb539d6c82f23297a386ec7210055ccb8fbb99143bd9d49f35578`。
- [research/gray128_joint_orbit_ghost/native_chart.py](https://github.com/corcondor/gvqcc/blob/ef3b85119995e44420b1ece1b1cc36417a096b0c/research/gray128_joint_orbit_ghost/native_chart.py) — SHA-256 `01452b6f4ff46f900628e3260b4d5b609a348e4f38e92ca4fbbba8331ac6401a`。
- [research/gray128_joint_orbit_ghost/verify_sparse_chart.py](https://github.com/corcondor/gvqcc/blob/ef3b85119995e44420b1ece1b1cc36417a096b0c/research/gray128_joint_orbit_ghost/verify_sparse_chart.py) — SHA-256 `1d0475634f7326fac7cc7032fe3a11eb9ef07096284308615d09d29b9cd264ff`。

PR用CIの実行結果:

- [Gray128 joint orbit ghost transport strict and native](https://github.com/corcondor/gvqcc/actions/runs/46200152748)：pull_request、success。
- [Validate DQI analysis tools](https://github.com/corcondor/gvqcc/actions/runs/46200152734)：pull_request、success。

今回の元ソースの局所再検査:

- `research/gray128_joint_orbit_ghost/Proof.lean`：成功。[ログ](logs/lean-pr376-Proof.log)。元ソースの表示対象は10宣言です。

### #377: D10/D11: Hybrid12 exact gauge + cubic differential Toeplitz36 fusion

採用版より通常平均1.9765625少ない未修復版と、零位相を直した高費用版を区別します。

原典: [PR #377](https://github.com/corcondor/gvqcc/pull/377)、[固定SHAのソース](https://github.com/corcondor/gvqcc/tree/99adc18b1241d69e581d05402e9889ca4510e11c)。差分の起点は `1d0710b59cb89697615619061346331d1e293fff`、終点は `99adc18b1241d69e581d05402e9889ca4510e11c` です。

取得した差分は4ファイルです。 [原差分](evidence/pr377/diff.patch.gz)、[変更後ソース](evidence/pr377/changed_sources.zip)、[CI・コメント・レビューの原データ](evidence/pr377/github.json.gz) に保存しました。

- [.github/workflows/dqi-d10d11-hybrid.yml](https://github.com/corcondor/gvqcc/blob/99adc18b1241d69e581d05402e9889ca4510e11c/.github/workflows/dqi-d10d11-hybrid.yml) — SHA-256 `6bea6c97ece72e1a0c237b83ccbf93d5367d0d0764c09c8cb5fe9e51e08bedd0`。
- [research/dqi_d10d11_hybrid/Proof.lean](https://github.com/corcondor/gvqcc/blob/99adc18b1241d69e581d05402e9889ca4510e11c/research/dqi_d10d11_hybrid/Proof.lean) — SHA-256 `4ed79851014889a25b414a56cbb3d7d1fb1be977d6e4a459dcdfe3ecf79296eb`。
- [research/dqi_d10d11_hybrid/RESULTS.md](https://github.com/corcondor/gvqcc/blob/99adc18b1241d69e581d05402e9889ca4510e11c/research/dqi_d10d11_hybrid/RESULTS.md) — SHA-256 `6a447d44ddb8b975b18f61847338948f79ab13d710ae0a5be84184c77384d6b3`。
- [research/dqi_d10d11_hybrid/native_ghost36.py](https://github.com/corcondor/gvqcc/blob/99adc18b1241d69e581d05402e9889ca4510e11c/research/dqi_d10d11_hybrid/native_ghost36.py) — SHA-256 `c6402e4c4143c41ff7838c26f87dfdf0cd0a7c35f295d5c4794d5c9497476610`。

PR用CIの実行結果:

- [.github/workflows/dqi-kickmix-runtime.yml](https://github.com/corcondor/gvqcc/actions/runs/46202392846)：push、failure。
- [.github/workflows/dqi316k-joint-crt.yml](https://github.com/corcondor/gvqcc/actions/runs/46202392141)：push、failure。
- [Validate DQI analysis tools](https://github.com/corcondor/gvqcc/actions/runs/46201651803)：pull_request、success。
- [D10D11 Hybrid strict Lean and native guard](https://github.com/corcondor/gvqcc/actions/runs/46201651804)：pull_request、success。
- [.github/workflows/dqi316k-joint-crt.yml](https://github.com/corcondor/gvqcc/actions/runs/46201646422)：push、failure。
- [.github/workflows/dqi-kickmix-runtime.yml](https://github.com/corcondor/gvqcc/actions/runs/46201645692)：push、failure。

今回の元ソースの局所再検査:

- `research/dqi_d10d11_hybrid/Proof.lean`：成功。[ログ](logs/lean-pr377-Proof.log)。元ソースの表示対象は9宣言です。

### #378: DQI joint GF8/GF16 exact support and compact selector: -2255 executed paid vs #371

#371に対する2255減です。通常平均は採用版より14.115多い報告です。carry局所回路は独立に再検査しました。

原典: [PR #378](https://github.com/corcondor/gvqcc/pull/378)、[固定SHAのソース](https://github.com/corcondor/gvqcc/tree/a5e57d77f764b788baa0ad5544e59364d060bf9d)。差分の起点は `847892b289d4e54feee9a474342342c8100489e9`、終点は `a5e57d77f764b788baa0ad5544e59364d060bf9d` です。

取得した差分は4ファイルです。 [原差分](evidence/pr378/diff.patch.gz)、[変更後ソース](evidence/pr378/changed_sources.zip)、[CI・コメント・レビューの原データ](evidence/pr378/github.json.gz) に保存しました。

- [.github/workflows/dqi-joint-subfield22.yml](https://github.com/corcondor/gvqcc/blob/a5e57d77f764b788baa0ad5544e59364d060bf9d/.github/workflows/dqi-joint-subfield22.yml) — SHA-256 `976ed986d4d33a3a849171317d3d4332836b7a519327eb37c28ffb90bb96f94d`。
- [research/dqi_joint_subfield22/Proof.lean](https://github.com/corcondor/gvqcc/blob/a5e57d77f764b788baa0ad5544e59364d060bf9d/research/dqi_joint_subfield22/Proof.lean) — SHA-256 `33bbbf1874a9e59c73096cb0ecf1ced6257957f14a45db5d454ee12428888af6`。
- [research/dqi_joint_subfield22/RESULTS.md](https://github.com/corcondor/gvqcc/blob/a5e57d77f764b788baa0ad5544e59364d060bf9d/research/dqi_joint_subfield22/RESULTS.md) — SHA-256 `10fc7a4247d2727efd09b3c0f42d57eca1df8260d7d4836b6d428dcfaa56c848`。
- [research/dqi_joint_subfield22/check_native_carry.py](https://github.com/corcondor/gvqcc/blob/a5e57d77f764b788baa0ad5544e59364d060bf9d/research/dqi_joint_subfield22/check_native_carry.py) — SHA-256 `1c23ee538d4d32b13c7c0f7186ccc19c0b22dbe40af1b57341b81c9918094e96`。

PR用CIの実行結果:

- [Validate DQI analysis tools](https://github.com/corcondor/gvqcc/actions/runs/46200379995)：pull_request、success。
- [DQI joint subfield22 certificates](https://github.com/corcondor/gvqcc/actions/runs/46200380100)：pull_request、success。

今回の元ソースの局所再検査:

- `research/dqi_joint_subfield22/Proof.lean`：成功。[ログ](logs/lean-pr378-Proof.log)。元ソースの表示対象は8宣言です。

### #379: Gray128 #360 + #372: physical full-tape integration, -1848 executed paid

318k帯の別親との差ではなく実テープの比較です。それでも通常平均は採用版より13.8359375多い報告です。

原典: [PR #379](https://github.com/corcondor/gvqcc/pull/379)、[固定SHAのソース](https://github.com/corcondor/gvqcc/tree/cd2aef4eac7f426963cc9fe1a5c9368d38853db2)。差分の起点は `864555b642ae1879869067d9100a8738c7af721d`、終点は `cd2aef4eac7f426963cc9fe1a5c9368d38853db2` です。

取得した差分は1ファイルです。 [原差分](evidence/pr379/diff.patch.gz)、[変更後ソース](evidence/pr379/changed_sources.zip)、[CI・コメント・レビューの原データ](evidence/pr379/github.json.gz) に保存しました。

- [research/dqi_phase_observer/EXACT8_INTEGRATION.md](https://github.com/corcondor/gvqcc/blob/cd2aef4eac7f426963cc9fe1a5c9368d38853db2/research/dqi_phase_observer/EXACT8_INTEGRATION.md) — SHA-256 `906391b1cb3db7517d8cd717ef05eb779785d2aa2d72734cf4ae8ab6f4ef3e26`。

PR用CIの実行結果:

- [.github/workflows/dqi316k-joint-crt.yml](https://github.com/corcondor/gvqcc/actions/runs/46202517761)：push、failure。
- [.github/workflows/dqi-kickmix-runtime.yml](https://github.com/corcondor/gvqcc/actions/runs/46202516917)：push、failure。
- [Validate DQI analysis tools](https://github.com/corcondor/gvqcc/actions/runs/46200622503)：pull_request、success。
- [.github/workflows/dqi316k-joint-crt.yml](https://github.com/corcondor/gvqcc/actions/runs/46200617679)：push、failure。
- [.github/workflows/dqi-kickmix-runtime.yml](https://github.com/corcondor/gvqcc/actions/runs/46200616976)：push、failure。

このPR差分には新しいLeanファイルがありません。

### #380: DQI CRT48 fusion: reachable pooling, guard-reserve admission, dense factor audit

通常平均は採用版より22.408多い報告です。固定因子GやX+1だけでは68件全体を説明できません。

原典: [PR #380](https://github.com/corcondor/gvqcc/pull/380)、[固定SHAのソース](https://github.com/corcondor/gvqcc/tree/6aa0468eb836c7ac0acd6e7e18f4d0911b45bbc9)。差分の起点は `7f87ae6cc10511a1c653a346d0c6d63d6c964477`、終点は `6aa0468eb836c7ac0acd6e7e18f4d0911b45bbc9` です。

取得した差分は3ファイルです。 [原差分](evidence/pr380/diff.patch.gz)、[変更後ソース](evidence/pr380/changed_sources.zip)、[CI・コメント・レビューの原データ](evidence/pr380/github.json.gz) に保存しました。

- [.github/workflows/dqi-crt48-guard-reserve.yml](https://github.com/corcondor/gvqcc/blob/6aa0468eb836c7ac0acd6e7e18f4d0911b45bbc9/.github/workflows/dqi-crt48-guard-reserve.yml) — SHA-256 `3173ef6e7cee37e31bca7d53990b7354bd1fda6d9075cf54fcfc8708f412b8a8`。
- [research/dqi_crt48_guard_reserve/Proof.lean](https://github.com/corcondor/gvqcc/blob/6aa0468eb836c7ac0acd6e7e18f4d0911b45bbc9/research/dqi_crt48_guard_reserve/Proof.lean) — SHA-256 `e18ece4e4ceba2193bd5e1ec03fd3bb620137fad10961a18f31f2bed315e55f2`。
- [research/dqi_crt48_guard_reserve/RESULTS.md](https://github.com/corcondor/gvqcc/blob/6aa0468eb836c7ac0acd6e7e18f4d0911b45bbc9/research/dqi_crt48_guard_reserve/RESULTS.md) — SHA-256 `d8df4516a1bab18574d11790e88b128dc64fc6b83c018d02b3ea1b56d48da1b6`。

PR用CIの実行結果:

- [DQI CRT48 guard reserve proofs](https://github.com/corcondor/gvqcc/actions/runs/46200826771)：pull_request、failure。
- [Validate DQI analysis tools](https://github.com/corcondor/gvqcc/actions/runs/46200826683)：pull_request、success。
- [.github/workflows/dqi-kickmix-runtime.yml](https://github.com/corcondor/gvqcc/actions/runs/46200821715)：push、failure。
- [.github/workflows/dqi316k-joint-crt.yml](https://github.com/corcondor/gvqcc/actions/runs/46200822456)：push、failure。

今回の元ソースの局所再検査:

- `research/dqi_crt48_guard_reserve/Proof.lean`：失敗。[ログ](logs/lean-pr380-Proof.log)。元ソースの表示対象は6宣言です。

### #381: Exact guard admission and sparse GF(4096) recurrence: joint full-circuit repair audit

32ビット版でありe8bd03の24ビット版とは別ハッシュです。全生成ソースはPR内にありません。

原典: [PR #381](https://github.com/corcondor/gvqcc/pull/381)、[固定SHAのソース](https://github.com/corcondor/gvqcc/tree/a92adb9800f44415b2198afc10fc4037ed33361e)。差分の起点は `864555b642ae1879869067d9100a8738c7af721d`、終点は `a92adb9800f44415b2198afc10fc4037ed33361e` です。

取得した差分は3ファイルです。 [原差分](evidence/pr381/diff.patch.gz)、[変更後ソース](evidence/pr381/changed_sources.zip)、[CI・コメント・レビューの原データ](evidence/pr381/github.json.gz) に保存しました。

- [.github/workflows/dqi-safe-orbit-sparse32.yml](https://github.com/corcondor/gvqcc/blob/a92adb9800f44415b2198afc10fc4037ed33361e/.github/workflows/dqi-safe-orbit-sparse32.yml) — SHA-256 `d4d8b0564855932417fd43efae3aa3ba31757f15bd512ee1af6812673d253bcd`。
- [research/dqi_safe_orbit_sparse32/RESULTS.md](https://github.com/corcondor/gvqcc/blob/a92adb9800f44415b2198afc10fc4037ed33361e/research/dqi_safe_orbit_sparse32/RESULTS.md) — SHA-256 `b836467b04faf0f279b7814f3f64d545f1c8f6234b3fc9c14b8c891306eb7f5f`。
- [research/dqi_safe_orbit_sparse32/SafeOrbit.lean](https://github.com/corcondor/gvqcc/blob/a92adb9800f44415b2198afc10fc4037ed33361e/research/dqi_safe_orbit_sparse32/SafeOrbit.lean) — SHA-256 `df38aa4792ba9d273dd11ed515e3889c130e7c88377a818527d66bfcfdf81333`。

PR用CIの実行結果:

- [Safe orbit sparse recurrence strict proof](https://github.com/corcondor/gvqcc/actions/runs/46200856418)：pull_request、success。
- [Validate DQI analysis tools](https://github.com/corcondor/gvqcc/actions/runs/46200856378)：pull_request、success。
- [.github/workflows/dqi-kickmix-runtime.yml](https://github.com/corcondor/gvqcc/actions/runs/46200836359)：push、failure。
- [.github/workflows/dqi316k-joint-crt.yml](https://github.com/corcondor/gvqcc/actions/runs/46200835381)：push、failure。

今回の元ソースの局所再検査:

- `research/dqi_safe_orbit_sparse32/SafeOrbit.lean`：成功。[ログ](logs/lean-pr381-SafeOrbit.log)。元ソースの表示対象は6宣言です。

### #382: Ghost32: exact shadow liveness, -502554 instructions, dense phase causal audit

502554減は命令数です。paid減ではありません。#376のビット範囲を#381へそのまま移してはいけません。

原典: [PR #382](https://github.com/corcondor/gvqcc/pull/382)、[固定SHAのソース](https://github.com/corcondor/gvqcc/tree/e530229b68deb81988e1c21dd6640035e835f3af)。差分の起点は `7e4c8d8987e236d70f61e237baea5e59cd252368`、終点は `e530229b68deb81988e1c21dd6640035e835f3af` です。

取得した差分は5ファイルです。 [原差分](evidence/pr382/diff.patch.gz)、[変更後ソース](evidence/pr382/changed_sources.zip)、[CI・コメント・レビューの原データ](evidence/pr382/github.json.gz) に保存しました。

- [.github/workflows/ghost32-shadow-liveness.yml](https://github.com/corcondor/gvqcc/blob/e530229b68deb81988e1c21dd6640035e835f3af/.github/workflows/ghost32-shadow-liveness.yml) — SHA-256 `cd641f9054339f86ed65c71321064e02a7dead94d948c441a0359d0be74dc5ae`。
- [research/ghost32_shadow_liveness/Liveness.lean](https://github.com/corcondor/gvqcc/blob/e530229b68deb81988e1c21dd6640035e835f3af/research/ghost32_shadow_liveness/Liveness.lean) — SHA-256 `746617e7acd160dade22c1120379692c7a8fa13801356099af1c8c772a392473`。
- [research/ghost32_shadow_liveness/RESULTS.md](https://github.com/corcondor/gvqcc/blob/e530229b68deb81988e1c21dd6640035e835f3af/research/ghost32_shadow_liveness/RESULTS.md) — SHA-256 `7554bc709109b2dbb5f4128b01bd24f1e011f1096fa129bbed1a4b012fb79886`。
- [research/ghost32_shadow_liveness/native.hpp](https://github.com/corcondor/gvqcc/blob/e530229b68deb81988e1c21dd6640035e835f3af/research/ghost32_shadow_liveness/native.hpp) — SHA-256 `bc37cc4962af1cca76c4e7812fe6546e4901d3694f66baf6403fd58268aa9a18`。
- [research/ghost32_shadow_liveness/shadow_dce.cpp](https://github.com/corcondor/gvqcc/blob/e530229b68deb81988e1c21dd6640035e835f3af/research/ghost32_shadow_liveness/shadow_dce.cpp) — SHA-256 `915ae62984976afe34d303dd6844654bd59d31f84790ca5a662f4230f008ecd0`。

PR用CIの実行結果:

- [Ghost32 shadow liveness strict](https://github.com/corcondor/gvqcc/actions/runs/46201824942)：pull_request、success。
- [Validate DQI analysis tools](https://github.com/corcondor/gvqcc/actions/runs/46201824856)：pull_request、success。

今回の元ソースの局所再検査:

- `research/ghost32_shadow_liveness/Liveness.lean`：成功。[ログ](logs/lean-pr382-Liveness.log)。元ソースの表示対象は7宣言です。

### #383: q548 global-zero counterexamples; sparse Toeplitz28 full diagnostic

q548は局所12ビットの零判定です。1815合法入力の33反例により大域的零判定への置換が棄却されています。

原典: [PR #383](https://github.com/corcondor/gvqcc/pull/383)、[固定SHAのソース](https://github.com/corcondor/gvqcc/tree/6059d5095afc04fbff2ca8378856044d3c22c564)。差分の起点は `cd2aef4eac7f426963cc9fe1a5c9368d38853db2`、終点は `6059d5095afc04fbff2ca8378856044d3c22c564` です。

取得した差分は3ファイルです。 [原差分](evidence/pr383/diff.patch.gz)、[変更後ソース](evidence/pr383/changed_sources.zip)、[CI・コメント・レビューの原データ](evidence/pr383/github.json.gz) に保存しました。

- [.github/workflows/dqi-q548-sparse.yml](https://github.com/corcondor/gvqcc/blob/6059d5095afc04fbff2ca8378856044d3c22c564/.github/workflows/dqi-q548-sparse.yml) — SHA-256 `49a2dd4e971d65055e3ee8d005f6ee6b88ac90d4c103e023b0ee841afb97ffff`。
- [research/dqi_q548_sparse_guard/RESULTS.md](https://github.com/corcondor/gvqcc/blob/6059d5095afc04fbff2ca8378856044d3c22c564/research/dqi_q548_sparse_guard/RESULTS.md) — SHA-256 `0ac63fdce77b64da9548907c28f25e7723e60d99573183e4c857129ee60b6d6e`。
- [research/dqi_q548_sparse_guard/SparseGuard.lean](https://github.com/corcondor/gvqcc/blob/6059d5095afc04fbff2ca8378856044d3c22c564/research/dqi_q548_sparse_guard/SparseGuard.lean) — SHA-256 `909bd1ce2f9df5853f38c587df2c6080c0f325830612f818e5fee3156b803a34`。

PR用CIの実行結果:

- [q548 sparse guard strict proof](https://github.com/corcondor/gvqcc/actions/runs/46202597882)：pull_request、success。
- [Validate DQI analysis tools](https://github.com/corcondor/gvqcc/actions/runs/46202597807)：pull_request、success。
- [.github/workflows/dqi316k-joint-crt.yml](https://github.com/corcondor/gvqcc/actions/runs/46202593838)：push、failure。
- [.github/workflows/dqi-kickmix-runtime.yml](https://github.com/corcondor/gvqcc/actions/runs/46202593249)：push、failure。

今回の元ソースの局所再検査:

- `research/dqi_q548_sparse_guard/SparseGuard.lean`：成功。[ログ](logs/lean-pr383-SparseGuard.log)。元ソースの表示対象は9宣言です。

### #384: Mixed-degree Frobenius PIT: 668→640 paid; sampled exact-support full-tape audit

640-paidは局所残差核です。別の全回路での154実行paid減と加算できず、通常平均は採用版より高い報告です。

原典: [PR #384](https://github.com/corcondor/gvqcc/pull/384)、[固定SHAのソース](https://github.com/corcondor/gvqcc/tree/e5eb314f71cc92f3134ade3f5b0e132e3627c290)。差分の起点は `99adc18b1241d69e581d05402e9889ca4510e11c`、終点は `e5eb314f71cc92f3134ade3f5b0e132e3627c290` です。

取得した差分は4ファイルです。 [原差分](evidence/pr384/diff.patch.gz)、[変更後ソース](evidence/pr384/changed_sources.zip)、[CI・コメント・レビューの原データ](evidence/pr384/github.json.gz) に保存しました。

- [.github/workflows/dqi-mixed-degree-pit.yml](https://github.com/corcondor/gvqcc/blob/e5eb314f71cc92f3134ade3f5b0e132e3627c290/.github/workflows/dqi-mixed-degree-pit.yml) — SHA-256 `c54690e83ac927109edb890b08399232819c53e9552358967de059410b32e5e4`。
- [research/dqi_mixed_degree_pit/Proof.lean](https://github.com/corcondor/gvqcc/blob/e5eb314f71cc92f3134ade3f5b0e132e3627c290/research/dqi_mixed_degree_pit/Proof.lean) — SHA-256 `8d42ddd83acc108953af9007258a8abc96fcf3c3cfff64d65b2d6307499885df`。
- [research/dqi_mixed_degree_pit/RESULTS.md](https://github.com/corcondor/gvqcc/blob/e5eb314f71cc92f3134ade3f5b0e132e3627c290/research/dqi_mixed_degree_pit/RESULTS.md) — SHA-256 `bd6cc1ef66cc00046264b09393a0d7f5fe3771195483e7eaed9ab7404e8edb50`。
- [research/dqi_mixed_degree_pit/ci_sources.tar.gz.b64](https://github.com/corcondor/gvqcc/blob/e5eb314f71cc92f3134ade3f5b0e132e3627c290/research/dqi_mixed_degree_pit/ci_sources.tar.gz.b64) — SHA-256 `d25a4b5410117e5fb4817e2799d71e70b79b81931d4a7329ec4f732b0196f1f5`。

PR用CIの実行結果:

- [DQI mixed-degree PIT strict Lean and native guard](https://github.com/corcondor/gvqcc/actions/runs/46202897787)：pull_request、success。
- [Validate DQI analysis tools](https://github.com/corcondor/gvqcc/actions/runs/46202897793)：pull_request、success。
- [.github/workflows/dqi316k-joint-crt.yml](https://github.com/corcondor/gvqcc/actions/runs/46202883451)：push、failure。
- [.github/workflows/dqi-kickmix-runtime.yml](https://github.com/corcondor/gvqcc/actions/runs/46202882275)：push、failure。

今回の元ソースの局所再検査:

- `research/dqi_mixed_degree_pit/Proof.lean`：成功。[ログ](logs/lean-pr384-Proof.log)。元ソースの表示対象は8宣言です。

### #385: Sparse24: joint exact30 gauge reserve and shadow DCE

e8bd03の同じ2048件で平均316098.515625から316097.6884765625という報告です。密入力の復元68件と採用版に対する通常平均の劣化は残ります。全生成アーカイブの実物を照合する必要があります。

原典: [PR #385](https://github.com/corcondor/gvqcc/pull/385)、[固定SHAのソース](https://github.com/corcondor/gvqcc/tree/459c9901380610b318d05a24971e3e16a78f0d26)。差分の起点は `e8bd03bfe1a10ecccb313aa3aa94f0380ead8b43`、終点は `459c9901380610b318d05a24971e3e16a78f0d26` です。

取得した差分は3ファイルです。 [原差分](evidence/pr385/diff.patch.gz)、[変更後ソース](evidence/pr385/changed_sources.zip)、[CI・コメント・レビューの原データ](evidence/pr385/github.json.gz) に保存しました。

- [.github/workflows/dqi-sparse24-global30.yml](https://github.com/corcondor/gvqcc/blob/459c9901380610b318d05a24971e3e16a78f0d26/.github/workflows/dqi-sparse24-global30.yml) — SHA-256 `6ec045d575fdb55b46e298fef9da703eb53799a2780780490fa86bcdb67c7ded`。
- [research/dqi_sparse24_global30/GlobalReserve.lean](https://github.com/corcondor/gvqcc/blob/459c9901380610b318d05a24971e3e16a78f0d26/research/dqi_sparse24_global30/GlobalReserve.lean) — SHA-256 `dd66813c47e287b350486e1db67344be374e077dc8d436374dffff310ad9a058`。
- [research/dqi_sparse24_global30/RESULTS.md](https://github.com/corcondor/gvqcc/blob/459c9901380610b318d05a24971e3e16a78f0d26/research/dqi_sparse24_global30/RESULTS.md) — SHA-256 `cc48b5e861e0b2ceaab51d891e0d2196e2270074dcdbb1f18f04750aee90139d`。

PR用CIの実行結果:

- [Sparse24 global reserve strict proof](https://github.com/corcondor/gvqcc/actions/runs/46203963360)：pull_request、success。
- [Validate DQI analysis tools](https://github.com/corcondor/gvqcc/actions/runs/46203963312)：pull_request、success。

今回の元ソースの局所再検査:

- `research/dqi_sparse24_global30/GlobalReserve.lean`：成功。[ログ](logs/lean-pr385-GlobalReserve.log)。元ソースの表示対象は7宣言です。

### #386: Sparse24: scope-aware affine / classical-liveness compactor, exact parent pin

修正後の1158267命令減は別系列の静的走査です。取得ソースには零RESETの削除経路が残ります。今回のRESET保持修正とnative原票はINTEGRATION_RESULTS.mdへ分離し、全回路比較と区別します。

原典: [PR #386](https://github.com/corcondor/gvqcc/pull/386)、[固定SHAのソース](https://github.com/corcondor/gvqcc/tree/a4f039a12c63b38f70697745826a5671ce706446)。差分の起点は `e8bd03bfe1a10ecccb313aa3aa94f0380ead8b43`、終点は `a4f039a12c63b38f70697745826a5671ce706446` です。

取得した差分は9ファイルです。 [原差分](evidence/pr386/diff.patch.gz)、[変更後ソース](evidence/pr386/changed_sources.zip)、[CI・コメント・レビューの原データ](evidence/pr386/github.json.gz) に保存しました。

- [.github/workflows/dqi-sparse24-affine.yml](https://github.com/corcondor/gvqcc/blob/a4f039a12c63b38f70697745826a5671ce706446/.github/workflows/dqi-sparse24-affine.yml) — SHA-256 `273b29bc9407174c38faed1be381d546a990ce637c2d509c0ef118f877cc9a7e`。
- [research/dqi_sparse24_scope_affine/Proof.lean](https://github.com/corcondor/gvqcc/blob/a4f039a12c63b38f70697745826a5671ce706446/research/dqi_sparse24_scope_affine/Proof.lean) — SHA-256 `9e41012eab2547f85134a42a7bf8cdb201c56bda253e0f5931d31c51fa32dd1e`。
- [research/dqi_sparse24_scope_affine/RESULTS.md](https://github.com/corcondor/gvqcc/blob/a4f039a12c63b38f70697745826a5671ce706446/research/dqi_sparse24_scope_affine/RESULTS.md) — SHA-256 `47bf7a700584fb73c641c654cc43c49bc5397e6fffe8edeb519b40c841b0655b`。
- [research/dqi_sparse24_scope_affine/abstract.hpp](https://github.com/corcondor/gvqcc/blob/a4f039a12c63b38f70697745826a5671ce706446/research/dqi_sparse24_scope_affine/abstract.hpp) — SHA-256 `d321bfb46eb6d61795754ee65c52f09423ef2edd51982e76998f50f21aacd562`。
- [research/dqi_sparse24_scope_affine/affine.hpp](https://github.com/corcondor/gvqcc/blob/a4f039a12c63b38f70697745826a5671ce706446/research/dqi_sparse24_scope_affine/affine.hpp) — SHA-256 `6256fc5bb849004c064ec449a3d81aff4a1e7c2d9ba4a8b2af135766b84dcce3`。
- [research/dqi_sparse24_scope_affine/check.py](https://github.com/corcondor/gvqcc/blob/a4f039a12c63b38f70697745826a5671ce706446/research/dqi_sparse24_scope_affine/check.py) — SHA-256 `ed9f030d63b2cf38097e9d481888a7633a0cd967d3672c2a67a9a13ef5f12308`。
- [research/dqi_sparse24_scope_affine/compact.cpp](https://github.com/corcondor/gvqcc/blob/a4f039a12c63b38f70697745826a5671ce706446/research/dqi_sparse24_scope_affine/compact.cpp) — SHA-256 `62281c7c87f6358af50d756c734a58a83018caa0f323ebddd81579c72c92eb02`。
- [research/dqi_sparse24_scope_affine/native.hpp](https://github.com/corcondor/gvqcc/blob/a4f039a12c63b38f70697745826a5671ce706446/research/dqi_sparse24_scope_affine/native.hpp) — SHA-256 `aaaf3d643089462633be710c593d61cee22db60a281dbfeb8695e1d9c4d6c811`。
- [research/dqi_sparse24_scope_affine/run_target.sh](https://github.com/corcondor/gvqcc/blob/a4f039a12c63b38f70697745826a5671ce706446/research/dqi_sparse24_scope_affine/run_target.sh) — SHA-256 `fd6bc3645745eae6780f1b972774b71a64a1a0e009418c1e6cd05086b9a731ea`。

PR用CIの実行結果:

- [Validate DQI analysis tools](https://github.com/corcondor/gvqcc/actions/runs/46204796779)：pull_request、success。
- [Sparse24 scope affine compactor](https://github.com/corcondor/gvqcc/actions/runs/46204796838)：pull_request、success。

今回の元ソースの局所再検査:

- `research/dqi_sparse24_scope_affine/Proof.lean`：成功。[ログ](logs/lean-pr386-Proof.log)。元ソースの表示対象は10宣言です。

### #388: Exact30: canonical product witnesses in scope-aware physical KMB compactor

5→2 paidは局所検証の結果です。取得ソースの零RESET削除でnative比較が失敗し、元RESETと条件を保持する修正後は通りました。実パッチ10区間と今回のToeplitz部品では新しいpaid減なし。全回路適用は未確認です。

原典: [PR #388](https://github.com/corcondor/gvqcc/pull/388)、[固定SHAのソース](https://github.com/corcondor/gvqcc/tree/b7fe865b2a42b38362ed334dc702ca32f6f5944d)。差分の起点は `459c9901380610b318d05a24971e3e16a78f0d26`、終点は `b7fe865b2a42b38362ed334dc702ca32f6f5944d` です。

取得した差分は10ファイルです。 [原差分](evidence/pr388/diff.patch.gz)、[変更後ソース](evidence/pr388/changed_sources.zip)、[CI・コメント・レビューの原データ](evidence/pr388/github.json.gz) に保存しました。

- [.github/workflows/dqi-exact30-product-reuse.yml](https://github.com/corcondor/gvqcc/blob/b7fe865b2a42b38362ed334dc702ca32f6f5944d/.github/workflows/dqi-exact30-product-reuse.yml) — SHA-256 `c5e64a2024711ecff49130840162028d7b227c54a3941aceff8fe25eefe895f0`。
- [research/dqi_exact30_product_reuse/Proof.lean](https://github.com/corcondor/gvqcc/blob/b7fe865b2a42b38362ed334dc702ca32f6f5944d/research/dqi_exact30_product_reuse/Proof.lean) — SHA-256 `88afb0da8826c132af698e97b7c90e12178cb643f920962a38a287d59d3bc3ff`。
- [research/dqi_exact30_product_reuse/RESULTS.md](https://github.com/corcondor/gvqcc/blob/b7fe865b2a42b38362ed334dc702ca32f6f5944d/research/dqi_exact30_product_reuse/RESULTS.md) — SHA-256 `b1f5ee6ec4b6c549c5357b1c3803d8e15d88f9fb006be37d7a37463a119dd77c`。
- [research/dqi_exact30_product_reuse/abstract.hpp](https://github.com/corcondor/gvqcc/blob/b7fe865b2a42b38362ed334dc702ca32f6f5944d/research/dqi_exact30_product_reuse/abstract.hpp) — SHA-256 `dc0c836e4e7585104be1e1058eb21dab226b9422b86b1a046798b7440e9a1d6e`。
- [research/dqi_exact30_product_reuse/affine.hpp](https://github.com/corcondor/gvqcc/blob/b7fe865b2a42b38362ed334dc702ca32f6f5944d/research/dqi_exact30_product_reuse/affine.hpp) — SHA-256 `6ec7178cdb7795a225b528ab4b97c72401fd5c0b61c7de9ef0ae3985d2171b10`。
- [research/dqi_exact30_product_reuse/check.py](https://github.com/corcondor/gvqcc/blob/b7fe865b2a42b38362ed334dc702ca32f6f5944d/research/dqi_exact30_product_reuse/check.py) — SHA-256 `1e0cb6494fbabb2f459bb71b9d700c1d5cdd7e7ccc0199c61d9f8785069e546f`。
- [research/dqi_exact30_product_reuse/compact.cpp](https://github.com/corcondor/gvqcc/blob/b7fe865b2a42b38362ed334dc702ca32f6f5944d/research/dqi_exact30_product_reuse/compact.cpp) — SHA-256 `8bacbf375dd16b3c44eabbd12aa57855e493e9a91f038e2ad8c81db2854af117`。
- [research/dqi_exact30_product_reuse/native.hpp](https://github.com/corcondor/gvqcc/blob/b7fe865b2a42b38362ed334dc702ca32f6f5944d/research/dqi_exact30_product_reuse/native.hpp) — SHA-256 `aaaf3d643089462633be710c593d61cee22db60a281dbfeb8695e1d9c4d6c811`。
- [research/dqi_exact30_product_reuse/product_atoms.hpp](https://github.com/corcondor/gvqcc/blob/b7fe865b2a42b38362ed334dc702ca32f6f5944d/research/dqi_exact30_product_reuse/product_atoms.hpp) — SHA-256 `c8d51c8a7dbe71f20f9afa713b55ef391eff5ca56415e9bde18361f19617fcff`。
- [research/dqi_exact30_product_reuse/run_target.sh](https://github.com/corcondor/gvqcc/blob/b7fe865b2a42b38362ed334dc702ca32f6f5944d/research/dqi_exact30_product_reuse/run_target.sh) — SHA-256 `0b625faab80b864757c3dd50d1a620bbf85e401d78e2b8392d51d7d14f11e0e0`。

PR用CIの実行結果:

- [Exact30 product witness compactor](https://github.com/corcondor/gvqcc/actions/runs/46204894738)：pull_request、failure。
- [Validate DQI analysis tools](https://github.com/corcondor/gvqcc/actions/runs/46204894621)：pull_request、success。

今回の元ソースの局所再検査:

- `research/dqi_exact30_product_reuse/Proof.lean`：成功。[ログ](logs/lean-pr388-Proof.log)。元ソースの表示対象は14宣言です。

### #389: Exact38: byte-exact #385 recovery and measured full-circuit paid reduction

e8bd03と#385をraw SHAまで再生成した報告です。#385との差627 paidは同じ1312件でのC++比較であり、別のfresh512件の198 paidとは合計しません。追加12基点案の位相悪化は棄却されています。

原典: [PR #389](https://github.com/corcondor/gvqcc/pull/389)、[固定SHAのソース](https://github.com/corcondor/gvqcc/tree/faf1408b92412da579b99f3dee4c83f57be32478)。差分の起点は `459c9901380610b318d05a24971e3e16a78f0d26`、終点は `faf1408b92412da579b99f3dee4c83f57be32478` です。

取得した差分は4ファイルです。 [原差分](evidence/pr389/diff.patch.gz)、[変更後ソース](evidence/pr389/changed_sources.zip)、[CI・コメント・レビューの原データ](evidence/pr389/github.json.gz) に保存しました。

- [.github/workflows/dqi-exact38-recovered.yml](https://github.com/corcondor/gvqcc/blob/faf1408b92412da579b99f3dee4c83f57be32478/.github/workflows/dqi-exact38-recovered.yml) — SHA-256 `0334abb0b84368e9a5e5d1fb79b7b77f6b58cc95e2d4a745e6b35f02e4ae3222`。
- [research/dqi_sparse24_exact38_recovered/Guard.lean](https://github.com/corcondor/gvqcc/blob/faf1408b92412da579b99f3dee4c83f57be32478/research/dqi_sparse24_exact38_recovered/Guard.lean) — SHA-256 `bc6d9bf4b5493d29a74bb31fa722590e7031c33425c1202006de37a18cd94b31`。
- [research/dqi_sparse24_exact38_recovered/RESULTS.md](https://github.com/corcondor/gvqcc/blob/faf1408b92412da579b99f3dee4c83f57be32478/research/dqi_sparse24_exact38_recovered/RESULTS.md) — SHA-256 `9ce6ebef0ccd20d189ab77958ed581620bb774a9abe5c2ac467c8160a93a436e`。
- [research/dqi_sparse24_exact38_recovered/comparison_final.json](https://github.com/corcondor/gvqcc/blob/faf1408b92412da579b99f3dee4c83f57be32478/research/dqi_sparse24_exact38_recovered/comparison_final.json) — SHA-256 `880152d41f0d0cc4dc4470f38cbe73bcd3f51e33f881560b42949c0923b344e8`。

PR用CIの実行結果:

- [Exact38 guard extension proof](https://github.com/corcondor/gvqcc/actions/runs/46206736709)：pull_request、success。
- [Validate DQI analysis tools](https://github.com/corcondor/gvqcc/actions/runs/46206736663)：pull_request、success。

今回の元ソースの局所再検査:

- `research/dqi_sparse24_exact38_recovered/Guard.lean`：成功。[ログ](logs/lean-pr389-Guard.log)。元ソースの表示対象は2宣言です。

### #390: Exact38: compact all anchors and global scoped DCE (-9,649,848 ops)

9649848命令減ですが969863157命令で499Mを超えます。paidは不変です。

原典: [PR #390](https://github.com/corcondor/gvqcc/pull/390)、[固定SHAのソース](https://github.com/corcondor/gvqcc/tree/fab0ac0d01be0aad2ae2e8e572ed1b9659c49055)。差分の起点は `faf1408b92412da579b99f3dee4c83f57be32478`、終点は `fab0ac0d01be0aad2ae2e8e572ed1b9659c49055` です。

取得した差分は4ファイルです。 [原差分](evidence/pr390/diff.patch.gz)、[変更後ソース](evidence/pr390/changed_sources.zip)、[CI・コメント・レビューの原データ](evidence/pr390/github.json.gz) に保存しました。

- [.github/workflows/dqi-exact38-compact-proof.yml](https://github.com/corcondor/gvqcc/blob/fab0ac0d01be0aad2ae2e8e572ed1b9659c49055/.github/workflows/dqi-exact38-compact-proof.yml) — SHA-256 `da715791fc8b05bad868cd4325908eeb90ca9c7da97b4f2374e56018e2f1fc7b`。
- [research/dqi_exact38_compact_global_dce/CompactProof.lean](https://github.com/corcondor/gvqcc/blob/fab0ac0d01be0aad2ae2e8e572ed1b9659c49055/research/dqi_exact38_compact_global_dce/CompactProof.lean) — SHA-256 `6c720e68576aecbca91cf92502683c0a4556eb4376aef93016719ce49d7ee225`。
- [research/dqi_exact38_compact_global_dce/RESULTS.md](https://github.com/corcondor/gvqcc/blob/fab0ac0d01be0aad2ae2e8e572ed1b9659c49055/research/dqi_exact38_compact_global_dce/RESULTS.md) — SHA-256 `03b5039ed0b56c720376582dcf61fd3c2a6ad88446dc638b61f6e8f6064a7a25`。
- [research/dqi_exact38_compact_global_dce/receipt.json](https://github.com/corcondor/gvqcc/blob/fab0ac0d01be0aad2ae2e8e572ed1b9659c49055/research/dqi_exact38_compact_global_dce/receipt.json) — SHA-256 `6c53fb7ad631c4087ccb486be7edbad9b110ee0611a5ea7a9c5fdef910431b80`。

PR用CIの実行結果:

- [Exact38 compact local proofs](https://github.com/corcondor/gvqcc/actions/runs/46236298324)：pull_request、success。
- [Validate DQI analysis tools](https://github.com/corcondor/gvqcc/actions/runs/46236298307)：pull_request、success。

今回の元ソースの局所再検査:

- `research/dqi_exact38_compact_global_dce/CompactProof.lean`：成功。[ログ](logs/lean-pr390-CompactProof.log)。元ソースの表示対象は7宣言です。

### #391: Compact38: exact Toeplitz transport and full native 2048 comparison

945684974命令で499Mを超えます。同じ2048件で平均316097.253418の報告を、別パネルの値と混ぜません。

原典: [PR #391](https://github.com/corcondor/gvqcc/pull/391)、[固定SHAのソース](https://github.com/corcondor/gvqcc/tree/b70d0f656afd741a7c3fe4820870eb63863072db)。差分の起点は `faf1408b92412da579b99f3dee4c83f57be32478`、終点は `b70d0f656afd741a7c3fe4820870eb63863072db` です。

取得した差分は3ファイルです。 [原差分](evidence/pr391/diff.patch.gz)、[変更後ソース](evidence/pr391/changed_sources.zip)、[CI・コメント・レビューの原データ](evidence/pr391/github.json.gz) に保存しました。

- [.github/workflows/dqi-compact38-toeplitz.yml](https://github.com/corcondor/gvqcc/blob/b70d0f656afd741a7c3fe4820870eb63863072db/.github/workflows/dqi-compact38-toeplitz.yml) — SHA-256 `354cb16c431bae8a0158007c1923c8efd7ab7cc7f2a21a0f8bad8692593cdcbd`。
- [research/dqi_compact38_toeplitz/Proof.lean](https://github.com/corcondor/gvqcc/blob/b70d0f656afd741a7c3fe4820870eb63863072db/research/dqi_compact38_toeplitz/Proof.lean) — SHA-256 `92ece6febaa090f9dc2ba93a959d603c3533b2c85d2eb9638123e562a226dd1f`。
- [research/dqi_compact38_toeplitz/RESULTS.md](https://github.com/corcondor/gvqcc/blob/b70d0f656afd741a7c3fe4820870eb63863072db/research/dqi_compact38_toeplitz/RESULTS.md) — SHA-256 `53b4fbe6f088a9178f6f9ae9c3bd26b9125b2e7391cf154ec01381901136250f`。

PR用CIの実行結果:

- [Compact38 strict local algebra](https://github.com/corcondor/gvqcc/actions/runs/46237684364)：pull_request、success。
- [Validate DQI analysis tools](https://github.com/corcondor/gvqcc/actions/runs/46237684037)：pull_request、success。

今回の元ソースの局所再検査:

- `research/dqi_compact38_toeplitz/Proof.lean`：成功。[ログ](logs/lean-pr391-Proof.log)。元ソースの表示対象は10宣言です。

### #392: Gray128 Hybrid12 Compact: 495.79M ops, 317958 paid, paired nonincrease

495793857命令ですが、通常512件は316088.8828125で#377の316087.185546875を維持しません。1312入力×2乱数のC++比較で位相と値を保存した報告です。nativeと公式102400は未完了。

原典: [PR #392](https://github.com/corcondor/gvqcc/pull/392)、[固定SHAのソース](https://github.com/corcondor/gvqcc/tree/0a893be7d57dac7f155852efc87916828a9d5373)。差分の起点は `7e4c8d8987e236d70f61e237baea5e59cd252368`、終点は `0a893be7d57dac7f155852efc87916828a9d5373` です。

取得した差分は4ファイルです。 [原差分](evidence/pr392/diff.patch.gz)、[変更後ソース](evidence/pr392/changed_sources.zip)、[CI・コメント・レビューの原データ](evidence/pr392/github.json.gz) に保存しました。

- [.github/workflows/gray128-hybrid12-compact495m.yml](https://github.com/corcondor/gvqcc/blob/0a893be7d57dac7f155852efc87916828a9d5373/.github/workflows/gray128-hybrid12-compact495m.yml) — SHA-256 `4db3805acaec69ae545907d88a2ef233d08593773bd8defd88cfd48a8f056dc9`。
- [research/gray128_hybrid12_compact495m/Proof.lean](https://github.com/corcondor/gvqcc/blob/0a893be7d57dac7f155852efc87916828a9d5373/research/gray128_hybrid12_compact495m/Proof.lean) — SHA-256 `ad323d83c1d7f69541d47c4c6788a06f1d7acecbcec3973dc0e610c941722524`。
- [research/gray128_hybrid12_compact495m/RESULTS.md](https://github.com/corcondor/gvqcc/blob/0a893be7d57dac7f155852efc87916828a9d5373/research/gray128_hybrid12_compact495m/RESULTS.md) — SHA-256 `33b62d811d72ba42b75c3f5da4639e95c7b9e5017f82bbde04567e2fa2401172`。
- [research/gray128_hybrid12_compact495m/make_hybrid12_compact.py](https://github.com/corcondor/gvqcc/blob/0a893be7d57dac7f155852efc87916828a9d5373/research/gray128_hybrid12_compact495m/make_hybrid12_compact.py) — SHA-256 `217054e65b54b8909f40f5896f419907a732d71c7528ecbd49f6ce4bbf55868e`。

PR用CIの実行結果:

- [Hybrid12 Compact strict local laws](https://github.com/corcondor/gvqcc/actions/runs/46274019647)：pull_request、success。
- [Validate DQI analysis tools](https://github.com/corcondor/gvqcc/actions/runs/46274019483)：pull_request、success。

今回の元ソースの局所再検査:

- `research/gray128_hybrid12_compact495m/Proof.lean`：成功。[ログ](logs/lean-pr392-Proof.log)。元ソースの表示対象は5宣言です。
