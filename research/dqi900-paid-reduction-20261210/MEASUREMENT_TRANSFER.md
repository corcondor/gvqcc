# #663の測定対象移送で残すCNOT

測定後の書き戻しを復帰させた `ecc4edfd` の公式検証では、復元誤りは既定saltで0件、Notebookで1件でした。位相誤りは両saltで0件でした。 [復元修正と公式原票](RESTORATION.md)

#663のC++には、測定対象の移送と同時に二つのCNOTの片方を消す箇所がある。公開の条件式と境界チェックに合わせるには、後段の座標 $z$ を制御とするCNOTを残す。移送先の直前値を $x$、元の測定対象を $y$、後段で更新された座標を $z'$ とする。対象分岐では $x=(1\oplus f)z$ と $fy=fz$ を用いる。

\[
 x\oplus z=fz=fy,\qquad
 r(x\oplus z)\oplus rfz'=rf(y\oplus z').
\]

右辺が元の測定と位相補償に相当する。公開の変更コードのように $y$ からのCNOTを残すと、測定対象は $x\oplus y$ になる。例えば $f=0,\ y=1,\ z=0,\ r=1$ は公開の条件を満たすが、この局所置換では位相が異なる。この組の全回路内での到達可能性は検査していない。局所恒等式と反例はLean 4.35.0で確認済み。 [元の変更コード](https://github.com/corcondor/gvqcc/blob/0d50dda246/research/dqi_hmr_transfer24/hmr_swap.cpp) · [元の独立境界チェック](https://github.com/corcondor/gvqcc/blob/0d50dda246/research/dqi_hmr_transfer24/boundary_check.py) · [Lean](source/work/public-maoxin-chem/CorrectedTransfer.lean)

正規化済みの復号本体 a7aa01c6 では、二つの12-CCX列の間で対象12線に触れる操作は条件付きCZ12個だけだった。旗の反転を物理命令から照合した。後段の646命令は $Y$ と補助列の線形座標を保ち、42個のCCXは $Z$ のみを標的にする。編成済みの900Qの古典ビット割当で測定結果を保持した候補 6c58e9ba は、250,789,471命令、317,479古典ビット。生成時に親KMBと復号本体のSHAを照合した。

## 全KMBのNative KickMix回帰

両版とも7c92559aの位相判定幅を保持し、45箇所の条件付き測定消去を共通に使う。測定移送だけを変えた比較親は56db8889。同じ1,024入力・初期測定seedで、平均実行paidは **315,777.12 → 315,753.12**。値・位相誤り0。実行CCXは各ショット24減、同じ判定条件でCCZとCSWAPは一致。a067cf51の同じ標本の平均315,762.90から9.78125 paid減った。

強制ストレス512件では親子で全量子出力・位相の差が0件。両方に復元誤り128件、復元成功例の位相誤り35件がある。通常の最初の256件は加速なしのNativeでも全出力とpaidが一致した。親KMBと差分を使って非圧縮バイト列を再生成し、計測時と同じSHA-256を照合した。 [Native原票](receipts/measurement-transfer-6c58e9ba/paired.json) · [生成器](source/work/public-maoxin-chem/measurement_transfer.py) · [全KMBの復元差分](deltas/GVQCC_900Q_exact_transport_delta.zip)

## 公式検証の結果

各salt 102,400件を候補自身のSHA-256で生成し、KickMix 1.0.0と固定版の公式検証器で実行した。位相誤りは復元成功例の中で数えた。

| salt | 平均実行paid | 復元誤り | 位相誤り | 判定 |
| --- | ---: | ---: | ---: | --- |
| 既定 | 315,811.22 | 33 | 0 | PASS |
| notebook-verification | 315,816.69 | 17 | 0 | PASS |

比較基準a067cf51は各回路自身の公式入力で既定315,805.63 paid（復元1・位相122）、notebook315,803.88 paid（復元3・位相148）。 [候補の公式原票](receipts/measurement-transfer-6c58e9ba/) · [基準の公式原票への入口](PHASE_PROJECTION.md)


## 公式で発生した復元誤りの再現

6c58e9baで失敗が出た両saltの48バッチ（12,288件）を、三つの回路で同じ入力と初期測定seedで再実行した。復元誤りは元の7c92559aが1件、45箇所の測定消去だけを入れた56db8889が1件、測定対象移送も入れた6c58e9baが50件。測定対象移送による新規復元誤りは49件、修正は0件。生の位相ビットには28件の差があった。公式の位相誤りは復元成功例で集計している。 [再現原票](receipts/measurement-transfer-6c58e9ba/official-error-pairs.json)

採用判定は保留。失敗原票のビットマップをバイト0から展開し、新規49件の実際のレーンを取り直した。49件すべてで旗 $f=1$。後段のCCX直後に元の $X_{\rm old}$ と $Z$ が異なり、$fY=fZ$ も成立しなかった。元の回路はHMR後のYに $Y\oplus X_{\rm old}\oplus Z$ を戻す。移送版が保持する $Y$ との差は $X_{\rm old}\oplus Z$ なので、これを省ける領域は別に証明が必要である。公式両saltの平均paidはa067cf51を上回る。

計測用に複製した中間ビットは900Q候補には含めない。初回の境界原票はバイト順が逆だったため、ここで正しい49レーンの原票に差し替えた。新規誤りの件数は両原票のビット差分から求めている。 [訂正済み境界原票](receipts/measurement-transfer-6c58e9ba/boundary-audit.json) · [再現コード](source/work/fda-paid/diagnose_transfer_boundary.py)
