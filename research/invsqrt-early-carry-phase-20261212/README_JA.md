# InvSqrt：キャリー境界への位相移設
親は36Qの f5d4cad34d4d5fa93f8950db8916ee9bc532087689bb0e210f58eef0a6c012e4（原作者 Syed Asad Ali）。親バイナリは再配布せず、固定SHAからの再生成器を掲載。研究用、未採用・未提出。

## 実回路
最小2精密回転を同じキャリー境界へ移設。q25は41命令、q31は585命令を越えて前に移した。対象線の値を変えない区間内で、対角の X/Z_POW/X をブロックとして移動。36Q、34,975命令、33精密回転を維持。出力SHAは `93b3e3d1b88188ad5731c25249a148477a0161ee78b563628d75d9c0723d3d7a`。

独立リプレイで全3,133,452入力×2測定seedの親子位相差0、復元と補助線初期化の誤り0、paid差0。公開公式Verifierの空salt・notebook saltは各入力1ショットでPASS（公式本番64ショット/xとは区別）。これは**同値移設**であり、スコア改善や32回転化ではない。

## キャリーを共有する実配線
10936直前の q25,q31 を A,B、q0,q1 を x,y、q32 を p とする（レジスタ宣言を含むKickMixテキスト0始まり）。共通キャリー c=p(x XOR y) により、キャリー直後は
```
q25 = A XOR x XOR c
q31 = B XOR y XOR c
q25 XOR q31 = A XOR B XOR x XOR y
```
旧位相回転の制御はそれぞれの反転。上の式と元制御を全3,133,452入力で照合し、不一致0。

## 32回転へ向けた新しい位置の探索
- 11,274切断点の実回路で単一線の変化9,759件。縮約LPでは旧q31だけ通り、全域では92件超過。今回の角度による差で、前回の91件とは別。
- 後半3,297切断点で2線のXOR・積の各極性。389,025件から双対支持サンプルで選別した230候補の最良下界は許容の118.30%。全候補への不可能性主張ではない。
- q31に1個の積を加える候補も、キャリー境界付近5点で試した。縮約LPを通った候補は追試を実施。原票に区別。
- キャリー前後4境界で、31角固定・新角任意の場合、現存36本上の2次以下のブール多項式では二値の選択を実装できない。32 ticks余裕を加えても各境界に226入力のXOR反証。角度を同時に変更する全ての物理判定や他の境界までは排除しない。

次は回転だけの置換ではなく、キャリーで生成した2本を下流でどう使うかまでまとめて再設計する。

## 再現
KickMix 1.0.0、NumPy、SciPy。親SHAから生成される実KMBが上記SHAと一致することを確認する。
```sh
python retime.py parent_f5d4.kmb --out relocated
python seam.py parent_f5d4.kmb --out seam_receipt.json
OPENBLAS_NUM_THREADS=1 python early.py parent_f5d4.kmb --out direct
OPENBLAS_NUM_THREADS=1 python early_pair.py parent_f5d4.kmb --out pair
OPENBLAS_NUM_THREADS=1 python early_carry.py parent_f5d4.kmb --out carry
```
原票の gzip は `gzip -dc`。探索は全HMR測定結果0の系列を使い、候補の全域チェックと同値KMBの比較は追加の測定系列も使う。
