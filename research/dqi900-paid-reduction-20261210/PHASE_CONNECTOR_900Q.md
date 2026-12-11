# 900Q DQIの位相器を差し替えるための実測

両saltの保存原票で復元・位相の誤りが0件だった全回路 `56db8889` を対照とした。幅は900Q、命令数は250,789,555。元の70症候から始まるKMBを再構築し、非圧縮SHA-256 `56db88890d55bfd41f303a8e9e6c1911374fa308c4cec6508ee7daa40af2234b` を照合した。33.71001456のスコアを算出したDQIの315,833.61 paidは既報の別基準である。

| 保存済みの公式結果 | ショット数 | 平均実行paid | 復元誤り | 位相誤り |
| --- | ---: | ---: | ---: | ---: |
| 既定salt | 102,400 | 315,838.64150 | 0 | 0 |
| `notebook-verification` | 102,400 | 315,838.48985 | 0 | 0 |

[公式集計](receipts/phase-connector-56db8889/official.json)

## 全回路を315,000 paidにするための接続費用

公式原票の先頭256件を各saltから取り、元の入力と測定seedを使ってNative KickMixで実行した。各バッチの全回路paid・復元・位相は原票と一致した。以下の接続費用は、置換区間外の実行paidを維持し、各ドナーが既報の費用で動く場合の上限である。因子生成、作業線の準備、出口への配線換え、アンコンピュートを含む。

| 1ショット平均 | 既定salt | `notebook-verification` |
| --- | ---: | ---: |
| 全回路 | 315,867.89 | 315,860.15 |
| 既存の位相走査 | 44,190.91 | 44,192.11 |
| 走査を #448 の32,332 paidで置き換える場合の接続上限 | 10,991.02 | 10,999.96 |
| 走査を #438 の35,109 paidで置き換える場合の接続上限 | 8,214.02 | 8,222.96 |

規格化は2,337 paid。規格化を含む領域の出力状態まで維持して置換できる場合、接続上限は #448 で13,328.02／13,336.96、#438 で10,551.02／10,559.96まで広がる。#448 の既報3,996,599命令と0 paidの出口処理をそのまま足す場合、268,435,456命令までの残りは13,733,848命令となる。接続済み全回路の実測は未達。 [区間別のNative原票](receipts/phase-connector-56db8889/connector.json) · [#448の回路と入口仕様](https://github.com/corcondor/gvqcc/blob/2185c079811fe82d898a1a9b0a8d688758321ce1/research/dqi_streamed_dirty_dictionary/README.md) · [#438の回路と入口仕様](https://github.com/corcondor/gvqcc/blob/84d778e57b3d9213cf32cf5e91d0ffc491a4f838/research/dqi_weighted_dirty_quotient/README.md)

## 位相走査の出口処理を0 paidで分離

走査から位相命令と一時的な積を作る40,260個のCCXを外した。走査にあるHMR、リセット、古典制御、値の移動を保持した。一時積が残る線を後続のCNOTやSWAPが読む前に消去することを全命令列で確認した。この区間は4,715,036命令・0 paidである。

同じ512件で、走査出口と全回路終了時の900量子線・317,479古典線はすべて一致した。外した位相成分は既定の138件、Notebookの126件で現れ、全回路の位相差はその成分と全件で一致した。差し替える位相作用を接続し、その回路の測定結果と位相補償を検証する必要がある。 [出口と全回路の対照原票](receipts/phase-connector-56db8889/scan-exit.json) · [検査コード](source/base/work/fixed315/phase_exit_probe.py)

## #448の因子を供給する条件

規格化直後の量子線からロケータを読み、非零根を数値順で組んだ。根が35個に満たない場合は、未使用の値から振幅0にできる位置を補った。17組について $b=x+y$ と、$x/b$、$1+x/b$ のうち最下位ビットが0の方を $z$ として求め、#448が要求する入力のうち $b,z$ と単独根を得た。根の列挙と組み合わせは、実KMBの入口条件を調べるための回路外の診断である。

通常入力1,024件および公開マスクを固定した同数の入力で、定数列を含む入力行列の階数は891だった。各試験で入力側の133件の線形従属関係が、出力側ではすべて崩れた。この組み方は固定のX・CNOT・SWAPでは生成できない。独立な一定値線は固定の可逆アフィン変換で最大10本であり、#448の配置で必要な17個の零座標と外部作業線10本を、ここで同時に用意できない。別の組み方や非線形の因子生成は未検証である。 [通常入力の原票](receipts/phase-connector-56db8889/factor-readout.json) · [マスク固定の原票](receipts/phase-connector-56db8889/factor-fixed-mask.json) · [検査コード](source/base/work/fixed315/phase_factor_readout.py)

既存Chien走査の零判定はCCXだけで平均40,173.55／40,174.65 paidを消費する。同じ零判定を因子生成に再利用する構成は、根のインデックス格納や因子への変換を始める前に上記の接続上限を超える。

## KMBと原票

[復元差分](deltas/GVQCC_900Q_56db8889_exact_order_delta.zip)には、親と出力のSHA-256を検証する `apply_delta.py` が入っている。[親 `7c92559a` の再現手順](REPRODUCE.md)で用意したKMBを渡す。

```powershell
python apply_delta.py GVQCC_900Q_7c92559a.kmb.zst GVQCC_900Q_56db8889_exact_order_delta.zip GVQCC_900Q_56db8889.kmb.zst
```

[対照のバッチ原票とロケータの読み出しデータ](receipts/phase-connector-56db8889/replay-inputs.zip)は `outputs/GVQCC_900Q_56db8889_exact_order/` と先行研究の `work/wronskian_phase/locator-weight-full/` に展開する形式で収録した。今回の3本の検査コードは `source/base/work/fixed315/`、Nativeランタイムは900Qの先行検証環境を使う。診断では新規候補の公式検証と合成スコアの計測は未実施。 [費用の検査コード](source/base/work/fixed315/phase_connector_audit.py)
