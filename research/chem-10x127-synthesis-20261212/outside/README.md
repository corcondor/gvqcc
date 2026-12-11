# 他参加者の実験記録と再計算

2026年12月12日（日本時間）に確認した公開資料。GitHub のリンクは閲覧時点のコミットに固定した。今回は公開データの集計、公式定数からの限界値計算、漸化式の検算を行った。外部の各競技回路の公式検証は元の著者による。

## Chemistry

**形状を費用から決める発想には先例がある。** maxoubvd の [CHEM-B23](https://github.com/maxoubvd/google-quantum-ai/blob/8b8630ceebbac8320b0df98533b4af6aa700782d/Analysis/IDEAS.md) は、RB を一定にして R、B、C、角度精度、バッチ幅を走査する方針を提案している。[その背景](https://github.com/maxoubvd/google-quantum-ai/blob/8b8630ceebbac8320b0df98533b4af6aa700782d/Analysis/research/public_frontier_2026-11-21.md) には、以前の幅の見積もりが B≧129 を暗に仮定しており、B≦128 で幅が下がることを見落としていたとある。この資料は (12,95,34) の精度達成を報告していない。

forgottenl5 が公開した [FeMoCo の集計元 CSV](https://github.com/forgottenl5/vqcc-notes/blob/59c6316831e96e6824d7bba6575139495886c0d3/results/femoco_map.csv) について、行数、精度の通過フラグ、形状を再集計した。412 行のうち 409 行が通過し、(R,B,C,角度精度) の組は 31 種類だった。

| 形状 | 7 bit の件数 | 7 bit 通過 | 備考 |
|---|---:|---:|---|
| (9,127,45) | 14 | 14 | 表中の最小 λ_eff は約 46.86153 |
| (9,127,46) | 87 | 87 | 同一形状で複数の重みがある |
| (12,95,34)、(12,95,32)、(9,111,45)、(10,127,38) | 各 0 | 各 0 | どの角度精度にも該当例なし |

ここでの通過は CSV 上の因子分解の判定を指す。CSV のローダー費用は推定である。非公開の解や、この時点のデータに未収録の解は比較できない。

### λ_eff を下げるだけでどこまで改善するか

Lynn Langit の [Kaggle 討論 753633](https://www.kaggle.com/competitions/google-verifiable-quantum-circuit-compilation/discussion/753633) の [公開保存版](https://github.com/maxoubvd/google-quantum-ai/blob/8b8630ceebbac8320b0df98533b4af6aa700782d/Instructions/discussion/753633-dfthcsos-why-eff-can-t-go-much-below-46-8.md) にある不等式を今回の公式入力で検算した。次の定数は固定シフトを読み込んだ公式評価器から得た。

$$
K=e_{\rm core}-\eta\beta_1-E_{\rm upper}
=-21021.2140122-113\times4.955104996915907+22140.27335
=559.1324731485038.
$$

一体行列の正固有値の和を $P$、負固有値の絶対値和を $N$、各列の定数項を $W$ とする。三角不等式から各列で $\sum_b|w_b|+|W+\sum_b w_b|\ge|W|$ である。これを公式の定義に代入すると

$$
g=E_{\rm gap}=-K+2N+\tfrac12\|W\|_2^2,\qquad
\Lambda\ge P+N+\tfrac14\|W\|_2^2=P+\tfrac12(g+K).
$$

よって、全ての合格解で $g>3.914898$ なので

$$
\lambda_{\rm eff}^2=g(2\Lambda-g)\ge gK>3.914898\,K.
$$

すなわち $\lambda_{\rm eff}>46.78617959$。基準 3,185 版の 46.86152787 からの削減率は **0.16079% 未満** である。各形状について総幅 405Q、角度以外の費用 $H$ を固定し、$405(H+2A)\lambda_{\rm eff}<242778329.13144565$ のために必要な整数の上限を計算した。

| (R,B,C) | H | λ が基準と同一のときの最大 A | λ 下界でまだ排除できない最大 A |
|---|---:|---:|---:|
| (10,127,38) | 6,200 | 3,295 | 3,306 |
| (9,111,45) | 5,985 | 3,403 | 3,413 |
| (12,95,34) | 5,567 | 3,612 | 3,622 |
| (12,95,32) | 5,403 | 3,694 | 3,704 |

例えば (12,95,34) で 3,623 paid/pass 以上を要する設計は、総幅と H がこのままなら基準を上回れない。右端の値は必要条件であり、下界そのものが達成できることや誤差条件を満たすことを保証しない。

### 学習の初期値と量子化

- [forgottenl5 の実験 5・6](https://github.com/forgottenl5/vqcc-notes/blob/59c6316831e96e6824d7bba6575139495886c0d3/README.md) では、7 bit の C45 から各群の絶対重み和が小さい 3 本を落とすと、二体誤差が 20 から 140 mHa に増えた。重みのみを再調整しても約 113 mHa だった。7 本を落とし、連続角で 2,500 ステップ学習した例は 190 mHa。6 bit への単純な変更と STE による学習でも 770–810 mHa だった。これは [単純な削除](https://github.com/forgottenl5/vqcc-notes/blob/59c6316831e96e6824d7bba6575139495886c0d3/tools/prune.py) からの復元の難しさを示す。群を増やして基底を組み替える案を直接検証した結果ではない。
- ThemBones 系の [公開されている生成コードのコピー](https://github.com/M4-on-Github/Quantum_Circuits/blob/38768f3a0d490e34248d1dee9bef8bc113b8ffbf/src/chem_v154_ours/upstream/chemistry_source/repo/.cache/public_thembones_31679_2026-11-20/gen/chem/tools/chem_own_round7a.py) は、量子化の前から、未固定角に同じ乱数を正負逆に加えた二つの誤差の平均を評価する。少しずつ角を固定し、その都度ほかの変数を再最適化できる。次の試験では、同じ連続解から出発し、この手順と一括丸めを比較する価値がある。ソースにあるオプションの存在と、特定の入賞候補でそのオプションが採用されたことは別に確認する必要がある。
- James Barlow の [price_words.py](https://github.com/manwithacat/vqcc-tools/blob/cd4b30f6806b13096ab0d30946f38c8c9548dfa7/tools/dfthc-refit/price_words.py) は、角度語を変えたときの費用を制約の感度から予測し、候補を絞った上で重みを再最適化する。比較に際して元の語にも同じ計算予算を与える。[gauge_options.py](https://github.com/manwithacat/vqcc-tools/blob/cd4b30f6806b13096ab0d30946f38c8c9548dfa7/tools/dfthc-refit/gauge_options.py) は、同じベクトルを表す符号の変更を、幅に影響するものやローダーを変えるものに分ける。これらは可換な回転の順序を並べ替える探索とは対象が異なる。

## DQI

[Acceleratorer の D-004](https://github.com/Acceleratorer/quantum-circuit-compilation-clean/blob/945ff56bff0d44172a3cbe2b25aef4b5e40f6481/knowledge/directions/D-004-public-392k-dqi.md) には、Tang–Han 法の積数を見積もった 2026 年 11 月 19 日の記録がある。資料のモデルでは長さ n を a+b に分割し、未処理の入力なら右側の更新に 2b 積、更新済みなら 4b 積を数える。左側は親の入力区分を引き継ぎ、右側は更新済みとなる。行列の結合に 7(n+1) 積を加え、長さ 1 の費用を 0 と置く。全分割を動的計画法で再計算した。

| モデル | 最上位の分割 | 片道の有限体乗算回数 | 1 積 42 paid での片道 | 単純往復 |
|---|---|---:|---:|---:|
| FDMA | 逐次 | 14,664 | 615,888 | 1,231,776 |
| FMA | 64 + 6 | 4,455 | 187,110 | 374,220 |
| FMA の分割を最適化 | 38 + 32 | 4,166 | 174,972 | 349,944 |

分割を最適化して、逆計算を仮に無料と置いても、位相段階に別途 190,871 paid を足す想定では合計 365,843 paid。目標 315,000 paid を 50,843 上回る。これはこの計数モデルの結果で、別の行列積や位相との演算共有には適用できない。D-004 の 45,045 paid は根の走査だけであり、位相に必要な剰余への変換を含むかどうかで比較結果が変わる。

特に重要なのは左側の状態の復元である。D-004 の重み 31・35 の標本では、38+32 分割は復元だけで 3,877 積、4+66 分割は 71 積だった。これは標本での計数であり、全入力の上限ではない。

- [exp-052](https://github.com/Acceleratorer/quantum-circuit-compilation-clean/blob/945ff56bff0d44172a3cbe2b25aef4b5e40f6481/experiments/exp-052/README.md) と [exp-053](https://github.com/Acceleratorer/quantum-circuit-compilation-clean/blob/945ff56bff0d44172a3cbe2b25aef4b5e40f6481/experiments/exp-053/README.md) は 2×2 行列の可逆性を調べ、正規化したピボット比で 1 回の変数積と制御交換に落とした。
- [exp-080 の実測記録](https://github.com/Acceleratorer/quantum-circuit-compilation-clean/blob/945ff56bff0d44172a3cbe2b25aef4b5e40f6481/evals/2026-11-26-exp080-full-fma-resource-gate.json) は、逐次正規化の 70 点から比と履歴を得る部分だけをコンパイルし、958Q・静的 632,090 Toffoli 相当だった。32 例で補助線を解放し位相誤り 0。全体の公式検証はしていない。上表の再帰的な積数モデルとは別の回路である。
- [exp-057 の診断](https://github.com/Acceleratorer/quantum-circuit-compilation-clean/blob/945ff56bff0d44172a3cbe2b25aef4b5e40f6481/evals/2026-11-25-exp057-native-phase-derivative.json) では、誤り位置と標本点が衝突しない 64 例のうち 30 例で、未補正の分子を使うと位相が異なった。根でロケータの導関数を除くと古典計算では 0 例になった。[必要な変換式](https://github.com/Acceleratorer/quantum-circuit-compilation-clean/blob/945ff56bff0d44172a3cbe2b25aef4b5e40f6481/literature/papers/lit-fma-dqi-residue.md) によれば、位相回路の固定多項式と補間の固定多項式が違うときは、その比も必要になる。

## InvSqrt と公開スコアの読み方

maxoubvd の [F4(a)](https://github.com/maxoubvd/google-quantum-ai/blob/8b8630ceebbac8320b0df98533b4af6aa700782d/Analysis/research/invsqrt_families_2026-11-19.md) は、スケールした残差 2^j(1−ny²) と積 ny を桁ごとに更新する案を明記している。74Q 以上という記載は、その資料のレジスタ設計を前提とした概算である。別の符号化に対する数学的下界は示されていない。

[forgottenl5 の salt ごとの記録](https://github.com/forgottenl5/vqcc-notes/blob/59c6316831e96e6824d7bba6575139495886c0d3/results/salt_sweep_public_3362.jsonl) を再集計した。InvSqrt の SHA-256 が 19ac00a3 で始まる 36Q 版では 8 回とも最大誤差入力は x=484 で、最大許容比は 0.99882341。900Q の DQI は 9 回のうち値誤り 0 件が 4 回、1 件が 4 回、2 件が 1 回で、位相誤りは全回 0 件だった。費用の最大値は最小値より約 0.85% 高かった。この DQI のハッシュは当該記録にない。

[Acceleratorer の 12 月 10 日の exp-163](https://github.com/Acceleratorer/quantum-circuit-compilation-clean/blob/945ff56bff0d44172a3cbe2b25aef4b5e40f6481/evals/2026-12-10-exp163-hybrid-chemistry.json) では、上記と同じ InvSqrt に、DQI 0af13d33 と化学 29874860 を組み合わせた公開スコア 33.63197 が記録されている。DQI は 900Q・平均 316,115.8734・102,400 ショットで値と位相の誤りがともに 0 件。化学は 405Q・総 12,862・費用 244,111,283.61。著者は公開回路の組み合わせであることを明記している。先の 9 回の試験と DQI が同一かどうかは確定できない。

## 再現

Python 3 の標準ライブラリのみを使う。公開データの SHA-256 は audit.py と audit.json に収録した。今回の実行では取得した原本を作業用ディレクトリに置き、--source-dir を指定して集計した。

- `python audit.py --counts-only` で D-004 の積数と化学の λ 下界をオフラインで再計算する。
- `python audit.py` でコミットを固定した公開 CSV、JSONL、JSON を読み、集計結果を標準出力へ出す。ネットワーク接続を要する。
- `python audit.py --source-dir INPUT` では、上記 3 ファイルを元のファイル名で INPUT に直接置く。改行を含めて同一のバイト列が必要になる。

