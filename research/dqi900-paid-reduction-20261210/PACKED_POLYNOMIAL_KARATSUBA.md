# 900Qのカラツバ積と位相への縮約

`450f1500` から900Qの全KMB `abf395b0` を生成した。同じ入力と測定seedの1,024件で
全量子線、公開マスク、位相が一致した。平均paidは **315,757.26367 → 315,847.26367**（+90.00）。paid削減と公式両saltの誤りゼロは未達。
全回路は252,066,888命令。 [同一条件のNative原票](receipts/packed-polynomial-karatsuba/paired.json)

Nativeの融合を外した256件では、1ショット平均の実行CCXが309,050.81から309,140.81に増えた。CCZは6,598.82、HMRは79,841.01、CSWAPは108で一致した。 [融合を外したNative原票](receipts/packed-polynomial-karatsuba/unfused.json)

## 公式両salt

それぞれのKMB自身のSHA-256から公式入力と測定seedを生成し、各saltで102,400件を実行した。

| 全KMB | salt | 平均paid | 復元誤り | 位相誤り | 判定 |
| --- | --- | ---: | ---: | ---: | --- |
| `450f1500` | 既定 | 315,817.66835 | 0 | 1 | PASS |
| `450f1500` | notebook-verification | 315,815.65223 | 0 | 1 | PASS |
| `abf395b0` | 既定 | 315,907.29847 | 2 | 1 | PASS |
| `abf395b0` | notebook-verification | 315,906.96904 | 1 | 0 | PASS |

候補自身の公式で誤りが出た4バッチを、同じ入力と測定seedで親に戻して再生すると、同じ量子線の値と位相を得た。親自身の公式に残っていた2件の位相誤りも候補で再現した。 SHAが変わると公式の入力集合も変わるため、paid差には上の同一条件対照を用いた。 [候補の誤りの対照原票](receipts/packed-polynomial-karatsuba/candidate-errors.json) · [親の誤りの対照原票](receipts/packed-polynomial-karatsuba/parent-errors.json)

[全KMB復元用のSHA照合済み差分](deltas/GVQCC_900Q_abf395b0_packed-karatsuba_delta.zip) · [公式原票](receipts/packed-polynomial-karatsuba/official.json)

## 450f1500の回路内で置き換えた積

位相走査の前に置かれた6個の48ビット×48ビットの積を再生成した。各入力は12ビット係数4個で、二次拡大体 \(E=\mathbb F_{2^{12}}[\theta]/(\theta^2+\theta+\delta)\) の2係数である。この区間の基底体の法は \(\mathtt{0x10eb}\) で、\(\delta\) は評価点ごとに異なる。2項ずつのテイラー積の定数項と一次項、および二次項の12ビット線形射影を出力する。線形射影と物理線の割り当ては、親KMBのCNOTとCCXを追跡して確定した。 [物理命令列の抽出](source/work/wronskian_phase/polynomial_karatsuba.py)

\[
P_0=a_0b_0,\qquad
P_2=a_1b_1,\qquad
P_1=(a_0+a_1)(b_0+b_1)+P_0+P_2 .
\]

3つの二次拡大体積は、それぞれ \(\mathbb F_{16}\) 上の6係数を11点で評価する。各点は2段のバイナリ・カラツバで9 CCXを使う。新しい区間は各297 CCX、元の区間は各282 CCXだった。各区間で48×48の全2,304基底対と既存の線形変換を照合した。元の回路のHMRは保持した。 [合成コード](source/work/wronskian_phase/jet_product_karatsuba.py) · [in-placeカラツバ、van Hoof `4.3](https://arxiv.org/html/1910.02849v2#S4.SS3)

## 35係数×34係数から位相を直接求める実KMB

35係数の分子 \(C\) と34係数の補因子 \(R\) を偶数・奇数に分ける。\(Z=Y^2\)、\(P_0=C_{\rm e}R_{\rm e}\)、\(P_2=C_{\rm o}R_{\rm o}\)、\(P_s=(C_{\rm e}+C_{\rm o})(R_{\rm e}+R_{\rm o})\) とすると、

\[
CR=P_0(Z)+ZP_2(Z)+Y\big(P_s(Z)+P_0(Z)+P_2(Z)\big).
\]

公開重み \(m_j\) を使い \(\operatorname{Tr}\sum_{j=0}^{67}m_j[CR]_j\) を付与する。3つの枝の係数重みはそれぞれ \(m_{2i}+m_{2i+1}\)、\(m_{2i+1}+m_{2i+2}\)、\(m_{2i+1}\) となる。評価・補間を転置すると係数配列の代わりに3個の12ビット作業語で済む。各点のトレース内積は、公開重みで制御したCNOTとCZで付与する。 [生成器](source/work/wronskian_phase/rectangular_karatsuba_phase.py)

900Qの部品KMBは1,022,201命令、paid 0。Native 1,024件で位相、入力、作業線、公開重みの不一致は各0件だった。これは公開重みが与えられる場合の物理測定である。`450f1500` では未知のロケータに依存する位相重みを元の判定回路が生成する。そこへ公開重みを入力とするこの部品を接続するためには、その依存関係を処理する回路が必要になる。全回路で置換した範囲は前節の6区間である。 [部品のNative原票](receipts/packed-polynomial-karatsuba/rectangular-native.json) · [DQIの位相とBézout、Khattar et al. `III.2–III.4](https://arxiv.org/html/2510.10967v2#S3)

## 再現

既存のKickMix 1.0.0環境で、先に [450f1500の統合記録](INTEGRATED_LONG_RANGE_DQI.md) と同じNativeハーネスを用意する。`--parent` は `450f1500` の全KMB圧縮ファイル、`--delta` は同回路の統合差分、`--decoder` はSHA-256 `a7aa01c6ec22b118ea73612180eb0bfb271d39fe9e0463e8f64d13738e66c571` の復号器命令列、`--project` は既存ハーネスを置いた作業ディレクトリである。

```powershell
python work/wronskian_phase/rectangular_karatsuba_phase.py rectangular-product
python work/wronskian_phase/integrate_polynomial_karatsuba.py packed-product --artifact --delta-artifact --stock --official --parent PATH_TO_450F_ZST --delta PATH_TO_450F_DELTA --decoder PATH_TO_A7AA_KMB --project PATH_TO_NATIVE_HARNESS
```

差分ZIPに入れた `apply_delta.py` でも親の圧縮KMBから候補全体を復元できる。親と候補のSHA-256は展開後のKMBバイト列に対する値である。
