# V2の抽出断面を検証するオフライン回帰

対象は [packed V2の原票](https://github.com/corcondor/gvqcc/blob/479045b1305a7d078c02d87d922925f3a2bc8a03/research/dqi889-packed-dual-v2-20261211/RESULT.md) の生症候→ロケータ・評価多項式。回路に判定器を追加しない。

```sh
node seam.mjs
node seam.mjs --fixture > pair.json
node seam.mjs --check boundary.json
```

入力 `boundary.json` は `{"S":[...],"C":[...],"N":[...]}`。SはS₁〜S₇₀、CとNは低次数から、Cは逆根ロケータ。GF(4096) の二進既約式は 0x1053。共通の射影スケールは許す。他の体基底・変数の反転・異なる分母規約は先に変換する。

- 69症候が同じ正当な重み35ペアを再現。S₇₀だけが2737と2736で異なり、同一の明示したトレース双対マスクで位相は1と0。
- このペアはS₆₉までで組む35×35 Hankel行列Hも一致する。基準のモニック順根ロケータPについて、末尾症候の単位差に対する係数差は **H⁻¹e₃₄**（添字0始まり）。行列を独立に解いて、**35個すべて**の非モニック係数が違うと確認。従ってこのペアでは最後の症候を捨てたり、ロケータの一係数にしか影響しないと仮定したりできない。
- `--check` は次数、C(0)≠0、C·S−N mod z⁷⁰、既約分数かどうか、CがX⁴⁰⁹⁶−Xを割り切るかを検査する。両ペアの解を入れ替えると70語目の方程式で失敗する。二つの有効な候補の交差積は次数が70未満で、合同ならゼロ。分母が単純な非零根を持つ既約分数に限れば、抽出とその先の位相経路を切り分けられる。
- このテストはV2の当該失敗入力そのものではない。V2の実KMB・失敗時断面は再取得しておらず、この回帰をV2に走らせたとは主張しない。全幅・paid・Native・公式検証も未実施。

## 既存の局所Leanファイルの独立照合

元の[固定版 PackedDual.lean](https://github.com/corcondor/gvqcc/blob/479045b1305a7d078c02d87d922925f3a2bc8a03/research/dqi889-packed-dual-v2-20261211/PackedDual.lean)を取得し、Lean 4.33.1 で `lean -DwarningAsError=true PackedDual.lean` を実行。9宣言すべて終了コード0。ソース SHA-256 `d66122d9c766632cd70be07171c5cc1c15ffa7643dc77104c2403dffac701deb`。以下は原出力。既存ファイルの局所補題であり、上のGF回帰や全KMBの正当性をLeanで証明したものではない。

```
Lean (version 4.33.1, x86_64-unknown-linux-gnu, commit 819816b2e0a3bf405af45ae5c7af2491d8f5bee6, Release)
'PackedDual.residual_order' depends on axioms: [propext, Quot.sound]
'PackedDual.quotient_order' depends on axioms: [propext, Quot.sound]
'PackedDual.common_denominator' does not depend on any axioms
'PackedDual.rank_three_return' does not depend on any axioms
'PackedDual.measured_and_debt' does not depend on any axioms
'PackedDual.triangular_unique' depends on axioms: [propext, Classical.choice, Quot.sound]
'PackedDual.live_width' does not depend on any axioms
'PackedDual.paid_total' does not depend on any axioms
'PackedDual.phase_saved' does not depend on any axioms
```
