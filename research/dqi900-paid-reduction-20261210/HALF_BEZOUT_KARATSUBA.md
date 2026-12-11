# 900Q DQIへの半次数Bézoutとカラツバの接続

900Qの全回路 `a88fc6e2` を生成しました。元の `cb13a9ca` にある半次数Bézoutを使い、位相付与前に行うGF(4096)の乗算13箇所をカラツバを使う回路に置き換えました。同一入力・初期測定seedによる1,024件のNative KickMixでは、両回路の平均は315,770.99414 paidでした。公式条件では既定saltに復元誤り1件、`notebook-verification` に位相誤り1件がありました。 [全回路の対比較](receipts/half-bezout-karatsuba/paired.json) · [公式採点原票](receipts/half-bezout-karatsuba/official.json)

## 回路で変更した演算

ロケータを \(D(X)=A(X)^2+XB(X)^2\) と分けると、\(D'=B^2\) です。\(UA+VB=1\) が成り立つとき、単根 \(a\) では \(A(a)=\sqrt a\, B(a)\) なので、\((V(a)+\sqrt a\,U(a))B(a)=1\) です。元の回路はこの半次数への分解とBézout行列による解法をすでに使っています。今回の差分は有限体乗算の実装です。前の理論ノートにある35係数×34係数の多項式積を直接作る構成は未接続です。 [半次数への分解と回路化の候補](PHASE_REDUCTION_STUDY.md) · [Khattar et al.の可逆Euclid](https://arxiv.org/html/2510.10967v2#S3.SS2.SSS3)

GF(4096)の元はGF(4)上の6係数で表し、次数10以下の積を4個の有限点、無限遠点、既約二次式3個の剰余から補間します。各二次剰余では低位積、高位積、係数和の積というカラツバの3積で計算します。GF(4)の乗算にも同じ3積を用いるため、各GF(4096)乗算は \(5\cdot3+3\cdot3\cdot3=42\) CCXです。親の物理乗算も42 CCXでした。置換後は基底変換によって全体の命令数が16,556増えました。 [カラツバと補間の実装](source/work/wronskian_phase/karatsuba_tensor.py) · [可逆カラツバの先行研究](https://arxiv.org/html/1910.02849v2#S4.SS3)

13箇所で置換前後の全線形写像と全二次係数を物理ゲート列から展開して比較しました。測定を含まない区間の置換で、各区間の入出力写像は一致しています。Leanでは半次数Bézoutの根での恒等式とカラツバの中間係数を検査しました。公式で誤った2件を含むバッチを、元と同じ入力・初期測定seedで親 `cb13a9ca` に通すと、誤ったレーン・復元出力・生の位相は一致しました。 [命令位置とゲート数](receipts/half-bezout-karatsuba/normalizer-products.json) · [Leanの局所証明](source/work/wronskian_phase/HalfBezoutKaratsuba.lean) · [公式誤りの再生原票](receipts/half-bezout-karatsuba/official-failures-paired.json)

## 全回路の実測

2回路の同一条件1,024件で、復元・作業線・公開マスク・位相の誤りは各0件でした。両回路の1ショット当たりの平均はCCX 309,059.68750、CCZ 6,603.30664、CSWAP 108.00000でした。

| 候補自身のSHAから生成したsalt | 件数 | 平均paid | 復元誤り | 位相誤り |
| --- | ---: | ---: | ---: | ---: |
| 既定 | 102,400 | 315,833.59092 | 1 | 0 |
| `notebook-verification` | 102,400 | 315,832.97855 | 0 | 1 |

公式検証器の表示は両方ともPASSでした。依頼の誤りゼロと平均paidの削減には届いていません。公式の入力と測定seedは回路のSHAから生成するため、親の公式平均との引き算には入力集合の差が含まれます。 [既定saltの原票](receipts/half-bezout-karatsuba/default.jsonl) · [ノートブックsaltの原票](receipts/half-bezout-karatsuba/notebook.jsonl)

## 再現

900Q、252,367,373命令、非圧縮SHA-256は `a88fc6e22a4822d79b0d6401e2f356b042896821bf95d15175bdf153112a112f` です。圧縮後は59,731,684バイト、圧縮SHA-256は `2d3da4bb6601f04fab998ceaa6859b8438a189d3ccc5a8bcef967e9550b9f5ad` です。差分を適用した結果と、配布する圧縮KMBを展開した結果をそれぞれ照合しました。 [SHAの照合原票](receipts/half-bezout-karatsuba/verified-kmb.json) · [全KMBの再構築差分](deltas/GVQCC_900Q_a88fc6e2_half_bezout_karatsuba_delta.zip)

差分ZIPの `apply_delta.py` に、`7c92559a` のKMB、差分ZIP、復元先を順に渡します。生成器を使う場合は既存のNative検証環境と `7c92559a` に加え、`cb13a9ca` の差分と対比較原票を使います。 [半次数部の生成器](source/work/wronskian_phase/half_bezout_karatsuba.py) · [親の再現方法](WRONSKIAN_FULL_RESIDUE.md)

```powershell
python apply_delta.py GVQCC_900Q_7c92559a.kmb.zst GVQCC_900Q_a88fc6e2_half_bezout_karatsuba_delta.zip GVQCC_900Q_a88fc6e2_half_bezout_karatsuba.kmb.zst
```

生成器と公式検証を再実行する場合は、この文書のディレクトリで次を実行します。`$parent` は `7c92559a` の圧縮KMBのパスです。

```powershell
python -B source/work/wronskian_phase/half_bezout_karatsuba.py source/base rerun --parent $parent --delta deltas/GVQCC_900Q_cb13a9ca_wronskian_residue_delta.zip --layout receipts/compact659-selected/two.log --paired-data receipts/wronskian-full/paired.json --official
```
