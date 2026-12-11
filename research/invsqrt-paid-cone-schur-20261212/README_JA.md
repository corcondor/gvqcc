# InvSqrt: 位相の依存先から補助計算をまとめて消す

親は34Q・724回転・3,409 paidの固定KMB、SHA-256 `c6a4eddc47ad363082e4414dd9038136a27590180ce5d7389dcf0421b896e522`。研究用のみ、main/Kaggle未変更。

## 既存手法の確認と、今回の違い

- [PR #685の固定コミット](https://github.com/corcondor/gvqcc/tree/3c874a299446a3bed79d7338679f75be9adc8717/research/invsqrt-streamed-phase-20261212/narrow/mixed/refit) は角度LP、制御列の同値、アフィン置換、反復DCEを実装済み。
- [724回転の前研究](https://github.com/corcondor/gvqcc/tree/8d62d88894afd5be5d9013f478bf2a3ab812bce0/research/invsqrt-scaled-joint-refit-20261212) は角度の大きさと位相余裕を目安に一括削除し、事後にDCEを一度かけた。
- 今回は、HMRまでの補助線の利用関係を逆向きにたどり、paidの塊を消すために必要な回転集合を先に列挙する。さらに、Schur補行列で「他の角で埋められるか」をまとめて順位付けし、実際の費用と全入力での精度は個別に確認する。
- 先行研究の[量子プログラムのdead gate除去](https://doi.org/10.1016/j.jocs.2026.102789)や[MBUndo](https://arxiv.org/abs/2611.02345)に関連する。DCE自体の新規性は主張しない。逆平方根の数値誤差を許して位相の利用側を選び直し、物理的に消えるpaidと同時に探索する点が今回の違い。

## 先に得られた新しい実測

1. 回転・角度を一切変更せず、反復DCEの実行回ごとにpaidが **3,409 → 3,394 → 3,386 → 3,382**。最終KMB SHA-256 `312e25a474a32684c92b8d473c8309882f07d13b1f646f0160c6d38b60f51b1c`。公式の両saltは全3,133,452入力×各1ショットでPASS、費用 **299,556.7872956951**。
2. すべての量子線をビット列、HMRの結果を独立した記号として全入力で処理した。新回路の1,670測定結果それぞれについて、対応する符号係数が全域ゼロ。親との整数位相差0、入力復元と補助線初期化も全域で成立。これは少数乱数seedの試験とは別。
3. 1,731の線区間から、固定点に達した後にも追加でpaidを消せる回転集合を708組列挙。最大は12回転を削れば16 paidを追加で消せる候補（位相精度を無視した構造上の値）。単に同じ角の再探索ではなく、消える補助計算の費用を先に可視化した。
4. 正確な位相を保つ別案として、724回転について前後の配線を調べ、13,432候補から全域一致するアフィン制御18個を確認。18個は同じ回転の付け替えであり、単独でpaidを追加削減できなかった。

## 選択の数学

サンプル上の制御列を P、重み付き正則化Gram行列を G とする。消す角集合 S に対し、制約 `delta_S=-theta_S` で二次損失を最小化した値は
`theta_S^T ((G^-1)_{SS})^-1 theta_S`。
一度の分解で多数の重複する集合を順位付けできる。これは近似選別にすぎず、次に全角LP、整数位相の全域照合、公式検証を実行する。LPの余裕上界は、その列・角度調整範囲・候補集合に限定した比較材料。

## 再現

KickMix 1.0.0、SciPy、NumPy。PR #685から capture.py と polish.py、724回転の資料から apply.cpp を取得。
```
python capture.py parent724.kmb
g++ -O3 -shared -fPIC apply.cpp -o apply.so
python cones.py parent724.kmb --out cones.json
python schur_fit.py parent724.kmb --out schur --iterations 9
python symbol_replay.py iterated.kmb --compare parent724.kmb --out iterated_exact.json
```
公式Verifierは既存固定版、batch 2044。両saltのショット数を各JSON原票で確認する。gzipファイルは `gzip -dc` で展開。

## 新しい選別で出た698回転の実回路

固定点DCEのベースラインを引いてから、角度削除で追加で消えるpaidを数えた。小角で paid のある39候補に限定し、Schur補行列の予測を使って重なりのある依存集合を組み合わせた。選択した26回転を消し、残る角を一括で再調整した。これにより固定点ベースラインからさらに38 paidが消え、724回転版と比べると合計65 paid減。

- 34Q、698回転、3,344 paid、費用295,269.04751585994。固定点のみの299,556.7872956951より4,287.74低い。
- 実KMB SHA-256 `4dfd56669d84ad204693c570cc2dcbb975a7673b111ea704bb4598b0d4969515`。
- 独立整数リプレイは全3,133,452入力で違反0、最小絶対位相余裕102,608,639 ticks。記号化した測定結果1,637個すべての符号係数がゼロ。入力復元と補助線初期化も全域で成立。
- 公式Verifierのdefault・notebookは全入力1ショットでPASS。各64ショットとは分けて扱う。同一幅の競技用36Q baselineは約60,110であり、更改していない。

再現するには `python schur_small.py parent724.kmb --out small --limit 32 --case 1 --iterations 10`。snapshotの angle_delta.json は最良の全域余裕を採用した第6反復を再現する。比較用の16回転削除案と不採用の12・40回転案も原票に残す。
