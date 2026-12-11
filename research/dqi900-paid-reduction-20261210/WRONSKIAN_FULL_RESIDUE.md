# ロンスキアンの平方根留数を接続した900Q全回路

`cb13a9ca` に、元の70症候と公開マスクから位相付与と症候復元までを行う全DQIを実装しました。
900Q、252,350,817命令です。4,026か所の位相処理を平方根留数で実行します。
既存の復号器が回路内で求めた振幅を再利用します。公開マスク側の双対変換もKMB内で計算します。
[生成器](source/work/wronskian_phase/full_residue_phase.py) · [回路の原票](receipts/wronskian-full/build.json)

## ロンスキアンと位相の対応

有限体を \(K=\mathrm{GF}(4096)\) とします。ロケータ \(D\) と、規格化された振幅 \(e_a\) に対応する分子 \(N\) を使います。\(a\) が有効な単根であれば、\(e_a=N(a)/D'(a)\) です。\(W=\sqrt{(DN)'}\) なので、根では \(W(a)^2=D'(a)N(a)\) です。標数2の平方写像が単射であることから次が成り立ちます。

\[ \frac{W(a)}{D'(a)}=\sqrt{\frac{N(a)}{D'(a)}}=\sqrt{e_a}. \]

既存復号器が評価点ごとに生成する量子ビット列を \(v=B_a e_a\) とします。\(B_a\) は物理線が使う12ビットの座標変換です。\(M_a=\sqrt{\;\cdot\;}\circ B_a^{-1}\) を量子線に適用すると、その量子線に \(\sqrt{e_a}\) が現れます。元の位相ビットが \(m_a^\mathsf{T}v\) なら、公開側のビットを \(M_a^{-\mathsf{T}}m_a\) へ変換すると同じ位相になります。量子側と公開側の変換は制御NOTと交換で生成しました。位相付与後に量子線を元の座標へ戻します。既存のロケータの零判定とその測定回数を維持します。

係数多項式としてのロンスキアンは展開しません。既存の規格化処理が法多項式上の振幅を求めるため、各点で平方根留数を直接利用できます。規格化そのものとロケータの零判定が引き続き有料です。従って、公開係数を外から渡す旧部品の0 paidを全回路には適用できません。 [局所恒等式のLean証明](source/work/wronskian_phase/WronskianPhase.lean) · [旧部品の検証範囲](WRONSKIAN_PHASE.md) · [可逆復号の先行研究、Khattar et al.](https://arxiv.org/abs/2510.10967v2)

## 基底の同定と全回路の実測

通常分布の8,192件で各物理区間の12次元の基底を同定しました。別の通常入力4,096件では、124,981件の有効な根を実際の回路から読み出しました。4,026か所すべてを含み、振幅の不一致は0件でした。基底はゲート列を作るための定数です。回路の実行時には未知の誤り位置・振幅も測定seedも外部から与えません。 [基底を確認するコード](source/work/wronskian_phase/calibrate_residue_basis.py) · [独立入力の原票](receipts/wronskian-full/residue-basis-holdout.json)

`4795d053` と同じ通常1,024件で、全量子線・公開マスク・生の位相の不一致は0件でした。以前の公式復元誤りを含む768件も同じ条件で再生し、両回路の出力が一致しました。通常1,024件の平均paidは両方とも315,770.99414でした。
最初の256件を実行融合なしのNativeで比較し、CCX、CCZ、CSWAP、HMRがすべて一致しました。平均HMRは79,850.21875回です。 [通常回帰](receipts/wronskian-full/paired.json) · [実行融合を外した照合](receipts/wronskian-full/unfused-paired.json)

## 候補自身のSHAでの採点

各saltの件数は102,400です。位相誤りは復元に成功した入力で数えます。採点費用は小さいほどスコアが高くなります。最後の列は化学と逆平方根の費用を `v2 fusion` の実測値に固定した合成値です。 [採点原票](receipts/wronskian-full/official.json)

| salt | 平均paid | 復元誤り | 位相誤り | DQIの採点費用 | 合成スコアの再計算 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 既定 | 315,833.07759 | 3 | 0 | 308,418,359,904.95 | 33.57597765 |
| notebook-verification | 315,833.30223 | 0 | 0 | 304,754,178,394.85 | 33.71000854 |

固定入力でのpaidの削減は0です。回路のSHAが変わると公式の入力と初期測定seedも変わるため、公式表の差には入力集合の違いが入ります。

候補の公式実行で出た復元誤り3件を同じ入力と初期測定seedで親回路に与え、全件で同一の不一致を再現しました。 [公式誤りの対照原票](receipts/wronskian-full/official-failures-paired.json)

## 同じ全KMBの再構築

非圧縮SHA-256は `cb13a9caba60bd178b172f94bd326c375cdd31f4afd5bf8a7b7928c4f13896a0` です。圧縮SHA-256は `0e7b1b3797346e4fe7b6fec0045e2aa5fcaa74bb87743b2aca39acae2421b042`、圧縮後のサイズは59,800,304バイトです。 [展開照合の原票](receipts/wronskian-full/verified-kmb.json)

差分ZIPの `apply_delta.py` に、親 `7c92559a` のKMB、差分ZIP、復元先の順で渡すと、親と結果のSHA-256を照合します。

```powershell
python apply_delta.py GVQCC_900Q_7c92559a.kmb.zst GVQCC_900Q_cb13a9ca_wronskian_residue_delta.zip GVQCC_900Q_wronskian_residue_full.kmb.zst
```

生成器から再構築する場合は `source/` に移動します。`$parent` は `7c92559a` の圧縮KMB、`base` は検証器を含む作業ディレクトリです。

```powershell
python work/wronskian_phase/full_residue_phase.py base ../deltas/GVQCC_900Q_4795d053_signed_delta.zip rerun --parent $parent --encoded-bases ../receipts/wronskian-full/residue-bases.json --reference-receipts ../receipts/score-exact --official
```

[全KMBの差分](deltas/GVQCC_900Q_cb13a9ca_wronskian_residue_delta.zip) · [親回路と環境の再現手順](REPRODUCE.md)
