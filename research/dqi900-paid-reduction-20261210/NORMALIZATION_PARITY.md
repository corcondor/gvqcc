# 900Qで右34係数を生成した規格化

`450f1500` の振幅規格化を追跡し、量子状態から右側の34係数を生成する処理と、規格化の9区間を再生成した全KMB `91384cf8` を接続しました。右側は有限体の17係数を持つ多項式2本で、408本の量子線を使います。入口で0を確認した作業線は60本です。右係数の生成はX、CNOT、SWAPによる線形変換で、paidは0です。 [実KMBの係数生成部分の照合](receipts/parity-normalization/right-coefficients-certificate.json) · [係数生成器](source/work/wronskian_phase/emit_normalization_right.py)

同じ入力と測定seedの1,024件で、親と全量子線・公開マスク・位相が一致しました。平均paidは親315,757.26367、候補315,757.26367です。規格化の9区間は合計2,337 CCXです。 [Native原票](receipts/parity-normalization/paired.json)

## 公式両salt

各SHA-256から入力と測定seedを生成し、各saltで102,400件を検証しました。位相誤りは、復元に成功した入力で集計しています。

| 全KMB | salt | 平均paid | 復元誤り | 位相誤り | 判定 |
| --- | --- | ---: | ---: | ---: | --- |
| `450f1500` | 既定 | 315,817.66835 | 0 | 1 | PASS |
| `450f1500` | notebook-verification | 315,815.65223 | 0 | 1 | PASS |
| `ffe189bb` | 既定 | 315,818.66857 | 1 | 1 | PASS |
| `ffe189bb` | notebook-verification | 315,816.89440 | 0 | 1 | PASS |
| `91384cf8` | 既定 | 315,817.85042 | 1 | 1 | PASS |
| `91384cf8` | notebook-verification | 315,816.94273 | 1 | 2 | PASS |

平均paidの削減は未達です。公式両saltの全誤りゼロは未達です。 候補の公式原票を保存しました。 [候補の公式集計](receipts/parity-normalization/official.json) · [先行する9区間再生成版の原票](receipts/parity-normalization/whole-circuit-rebuild/official.json)

候補の公式誤りを含む5バッチを親に同じ入力・測定seedで渡すと、すべて同じ誤りが出ました。親の公式位相誤りを含む2バッチも、候補で同じ結果になりました。 [候補の誤りを親で再現した原票](receipts/parity-normalization/official-error-pairs.json) · [親の誤りを候補で再現した原票](receipts/parity-normalization/parent-official-error-pairs.json)

同じ7バッチを、零判定の制御を完全な形にした `34036643` に渡すと、位相誤り5件は解消しました。復元誤り2件は再現しました。この切り替えで各バッチの平均paidは13.68〜14.76増えました。 [正確な零判定での再現原票](receipts/parity-normalization/exact-predicate-error-pairs.json)

## 偶奇分解とカラツバ

$U=X^2$ とし、ロケータ $D$ と右オペランド $R$ をそれぞれ偶数次と奇数次に分けます。 $D(X)=D_e(U)+XD_o(U)$、$R(X)=R_e(U)+XR_o(U)$ です。 $D$ は35次のモニック多項式で、可変な係数は35個です。 $R_e,R_o$ の可変な係数は各17個です。 7つの二次剰余、$U=0$ の定数項、無限遠での上位2係数が各17係数を決めます。 [物理線からの同定](receipts/parity-normalization/parity-karatsuba-coordinates.json)

$P_0=D_eR_e$、$P_2=D_oR_o$、$P_s=(D_e+D_o)(R_e+R_o)$ と置きます。 カラツバの交差項は $P_s+P_0+P_2$ です。 既存回路の振幅を再現するには、通常の積へまとめる前の3成分を、各剰余に対応する線形変換へ渡します。 9区間で171,360組の基底を照合しました。最高次の固定係数から出る差は線形補正に含めました。 [係数ごとの検査](source/work/wronskian_phase/normalization_parity_karatsuba.py) · [van Hoofの可逆カラツバ §4.3](https://arxiv.org/html/1910.02849v2#S4.SS3)

左に通常のロケータ係数を使い、右と出力を固定線形変換する普通の係数積では、 $X^iX^{j+1}=X^{i+1}X^j$ に対応する右側の関係が396次元必要です。 既存回路の係数行列では24次元でした。2係数のずらしでは408次元の関係が成立します。 [次元の原票](receipts/parity-normalization/normalization-product-model.json) · [隣接係数のLean局所証明](source/work/wronskian_phase/ConvolutionBoundary.lean)

既存の回路に繰り返し現れる6×6ビット、出力9ビットの積を再合成しました。対称な17積以下の候補では、左右の独立な二つの線形形式を固定し、62,029個の候補部分空間を検査しました。18積を下回る対称分解は得られませんでした。非対称分解については探索した範囲の結果です。 [対称分解の検査](source/work/wronskian_phase/search_symmetric_short.cpp) · [ChenとKauersの多項式積のフリップグラフ](https://arxiv.org/abs/2502.06264)

## 再現

親の非圧縮SHA-256は `450f1500218049101c46a842715ce7131f2b0439083adb68e9922dc3b6499dce` です。 [差分ZIP](deltas/GVQCC_900Q_91384cf8_normalization_product_delta.zip) の `apply_delta.py` で、候補の非圧縮SHA-256 `91384cf8ce442d6933f65c87810270ce119b01bec9d643200c1e3620e7387e86` を照合できます。生成器では `--right-polynomials` を指定します。係数の検査データは `work/wronskian_phase/locator-weight-full/` に置きます。元の回路作成者はSyed Asad Aliです。Apache-2.0のNOTICEを同梱します。
