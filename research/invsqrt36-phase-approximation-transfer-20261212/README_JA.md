# InvSqrt 36Q・33回転：位相・近似手法の移植を検証

対象は既存競技版 f5d4cad34d4d5fa93f8950db8916ee9bc532087689bb0e210f58eef0a6c012e4。比較した36Qのデータ出力を変更せず、回転数33のまま費用が下がるかを調べた。元のKMBや非採用KMBは配布せず、ソース改変条件と原票を公開した。

## 位相・未使用補助計算

- 34Qで効いた「HMRされるまで他の出力に使われない補助計算＋その位相補正の固定点除去」を36Qの条件分岐に合わせて試した。この安全な範囲では削除対象の有料区間は0。
- 親の行11499（0始まり、`CCX q28 q19 q18`）は実行されても初期入力 x=1,3 以外で作用しない。初期9測定のデータ操作は位相ゲートを挟む逆操作の対で打ち消し、行11499に至る両制御の測定結果への依存性は0。全域整数再生で作用入力を列挙した。
- 単純削除ではその2入力の位相が外れる。位相符号修復を1 CZで追加した後も、両入力には約1/128周の位相差が残る。全ての古典ガード外切断点について、既存の線のアフィン式で同じ回転制御、または x=1,3 判定を取り出せるか調べた。10,283入力の反例集合（x=1,3を含む）で候補0。

## 近似

- 1 CZの符号修復後、33角を同時にミニマックス再調整した。既存制御のままでは最小位相余裕のLP上界が負（約 −0.003125周、巻き数を変えない連続再調整モデル）。新しい基数や多項式回路に置き換えた結果ではない。
- 1,432.25 paid版は親と同じ33角・同じ位相を生成する。安いのはpaid単体で、Toffoli合成込み評価ではT増により約13.74高い。ミニマックスで余裕を広げても改善しなかった。
- 1,431.25 paidの局所補正版は元回路を全域各1ショットで検査してPASSしたが、36回転に増え、合成込み約60,882。33回転の親の約60,110より高い。追加3回転の部分集合を外した場合の再調整原票も保存。

元の正しさを保つ36Q・33回転・親より低い費用の候補は今回得られなかった。いずれもKaggle提出・main統合していない。実測は公開公式Verifier、5桁以下の数値丸め以外はJSONを参照。公式saltごとの3,133,452ショットは全入力各1であり、各64ではない。

## 再現

KickMix 1.0.0、NumPyとSciPy。trace_kmb.py と select_predicate.py は固定研究ブランチの `research/invsqrt-early-carry-phase-20261212`、elide.py は `research/invsqrt-live-affine-elision-20261212` から取得。elide.py の補助パスはローカル配置に合わせる。
```sh
python phase_dead.py parent.kmb --out dead
python cancel_prefix_taint.py parent.kmb --out taint_cancelled.json
python phase_compare.py parent.kmb donor1.kmb donor2.kmb --out fit
```
符号修復試験用KMBは、親の行11499のCCXを削除し、元の行34279の直前へ `CZ q20 q24 if b520` を挿入する。親は [固定の復元手順](https://github.com/corcondor/gvqcc/blob/16377997077c5947b983e9dd41b97df044b674f8/research/invsqrt32-measured-parity-20261212/recover.py)。固定公式Verifier SHA `ddef520dec6b68d1cf0a6f328ddd36d79eb84570b9192cf3f7acaf073f06733a`、batch 2044。
