# 900Q DQIの長距離CNOT・平方根留数・カラツバ統合

`b4841daf` の **150,467組**を保存しました。最長間隔は **2,454,270命令**です。同じ算術を備えた圧縮前の回路から、長距離変換で295,397命令、カラツバ内部で5,916命令、合計 **301,313命令**を両構成で削減しました。

## Native KickMixの同一条件比較

両構成を同じ入力と初期測定seedの1,024件で検証しました。`b4841daf` と `a88fc6e2` の同条件原票に対し、復元・作業線・公開マスク・位相は全件一致しました。CNOT実行数は、融合を外した通常256件の圧縮前後の差を示します。

| 全KMB | 命令数 | 同一1,024件の平均paid | 256件の平均実行CNOT削減数 |
| --- | ---: | ---: | ---: |
| `b4841daf` | 250,494,158 | 315,757.26367 | — |
| `450f1500` 低paidの位相判定 | 252,065,856 | 315,757.26367 | 283,528.39 |
| `34036643` 修正済みの位相判定 | 252,066,060 | 315,770.99414 | 283,528.39 |

低paid構成は `b4841daf` と同じ平均paidです。平方根留数とカラツバを含むので、静的な総命令数は `b4841daf` より1,571,698多くなりました。同じ256件で、`b4841daf` より平均実行CNOTも503,790.59回増えています。修正済みの位相判定では、`b4841daf` の旧公式位相誤り2件のうち2件を同じ入力と測定seedで解消し、新規誤りは0件でした。 [低paid構成の原票](receipts/integrated-b484/low/) · [修正済み構成の原票](receipts/integrated-b484/exact/)

## 公式両salt

各回路自身のSHAから入力と測定seedを生成し、各saltで102,400件を実行しました。

| 全KMB | salt | 平均paid | 復元誤り | 位相誤り | 採点器の表示 |
| --- | --- | ---: | ---: | ---: | --- |
| `450f1500` | 既定 | 315,817.66835 | 0 | 1 | PASS |
| `450f1500` | notebook-verification | 315,815.65223 | 0 | 1 | PASS |
| `34036643` | 既定 | 315,832.12082 | 2 | 0 | PASS |
| `34036643` | notebook-verification | 315,832.70265 | 0 | 1 | PASS |

SHAが異なると公式の入力集合も変わります。同一条件のpaid比較には上の1,024件を使います。

[低paid構成 `450f1500` の全KMB復元差分](deltas/GVQCC_900Q_450f1500_integrated_delta.zip) · [修正済み構成 `34036643` の全KMB復元差分](deltas/GVQCC_900Q_34036643_integrated_delta.zip)

## 接続した処理

`b4841daf` の長距離CNOT変換を、平方根留数の位相処理4,026箇所と、半次数Bézoutを使う復号区間のカラツバ乗算13箇所に接続しました。基準は展開後SHA-256を照合した `7c92559a` の全900Qです。`b4841daf` が使う低paidの位相判定を含む構成と、`a88fc6e2` が使う修正済みの位相判定を含む構成を生成しました。 [CNOT変換の実装と原票](LONG_RANGE_PRODUCTS.md) · [平方根留数の接続](WRONSKIAN_FULL_RESIDUE.md) · [カラツバの接続](HALF_BEZOUT_KARATSUBA.md)

CNOTの始点と終点がカラツバ区間の外側にあり、途中をすべてまたぐ場合は、二つの置換を合成できます。区間全体の入力から出力への写像が同じなので、古い算術を \(F\)、新しい算術を \(F'\) とすれば、前後の命令列を任意の \(A,B\) として \(B\circ F\circ A=B\circ F'\circ A\) です。測定のない13区間で、CNOT・SWAPが作る線形写像とCCXが加える二次係数をすべて展開し、この条件を確認しました。カラツバ区間の内部でCNOTを相殺した後も、同じ条件を改めて照合しました。 [合成の局所証明](source/work/wronskian_phase/IntegratedCommutation.lean) · [実際のKMBゲート列を検査するコード](source/work/wronskian_phase/integrate_long_range.py)

カラツバの接続範囲は実回路で検証済みの13乗算です。35係数×34係数の多項式積を一括して計算する構成は未接続です。 [多項式積の理論と幅の条件](PHASE_REDUCTION_STUDY.md)

## 再現

差分ZIP内の `apply_delta.py` に、`7c92559a` の圧縮KMB、統合版の差分ZIP、出力先の順で渡します。親と出力の展開後SHA-256を照合します。 [親KMBの再現手順](REPRODUCE.md)

生成器を実行する場合は、この文書と同じディレクトリで既存のNative KickMix検証環境を用意します。`$parent` は `7c92559a` の圧縮KMBのパスです。`--profile low` は低paidの位相判定、`--profile exact` は後続の位相判定修正を含みます。

```powershell
python -B source/work/wronskian_phase/integrate_long_range.py source/base rerun `
  --profile low --parent $parent --layout receipts/compact659-selected/two.log `
  --cheap-delta deltas/GVQCC_900Q_phase_loan_17_delta.zip `
  --signed-delta deltas/GVQCC_900Q_4795d053_signed_delta.zip `
  --karatsuba-delta deltas/GVQCC_900Q_a88fc6e2_half_bezout_karatsuba_delta.zip `
  --low-run receipts/long-range-products-b4841daf --exact-run receipts/half-bezout-karatsuba `
  --historic-plan receipts/integrated-b484/selected-plan.zip
```
