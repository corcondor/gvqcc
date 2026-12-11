# InvSqrt 36Q・32回転：補正4組の共通条件を一度だけ使う

[比較元とその生成コード](https://github.com/corcondor/gvqcc/tree/16377997077c5947b983e9dd41b97df044b674f8/research/invsqrt32-measured-parity-20261212) のKMB SHA-256 は `38532eefea5d8f8b74a7418c7b0d2b09bbe605efc49db848721152c8de67521b`。元の33回転親、角度、公式の採点条件は変更していない。既存の33回転競技候補（約60,110）は依然として安い。

## 実回路

4つのアフィン部分空間の方程式の張る空間を、定数項も含めてGF(2)上で交差させると、共通する非零方程式は q25=q31 の1本だけだった。各節からこの式を商で除き、節の長さを 12/11/13/10 → 11/10/12/9 とした。q25 と q31 は節の消去のピボットに使わないので、位相付与点まで元の値を保てる。

短縮した4節のXORを C と置く。等しい場合は q31 XOR C、異なる場合は q31 で回転すれば元の選択と同じになる。1個の回転を残すため、q25に不一致を一時的に置いて、そのときだけ q18（q31 XOR C）と q31 を交換し、位相後に逆交換する。追加の2 CSWAPを含めても、補正の期待追加paidは 89.5 → 80.5。位相角、量子幅36、精密回転32を維持した。

- 新KMB SHA-256: `1b828fa40e429b57856dccc25d84a40c40bf14d7e753e6b0bc34781abf0d07b6`
- 公開公式Verifier、全入力各1ショット：default PASS 63,626.5983、notebook PASS 63,626.5400。比較元の各1ショットは 63,951.0020。
- 64ショットの結果は、同じKMB SHAとshot数が揃った原票とは区別する。
- mainへのマージ、Kaggle提出なし。

## キャリー位置と角度の同時探索

14切断点で、既存キャリー線から作る1～2積を等値条件と組み合わせた。52,528候補のうち、異なる署名18,749、LPに通した上位と層別枠が758。残り31角も同時に再調整した。上位6案の全域検査はどれも不合格（最良位相余裕 −2.1135×10⁻¹² 周）。安価な判定全般の下限ではない。実回路の9 paid削減はこの数値探索とは別で、共通条件の厳密な因数分解によるもの。

## 再現

KickMix 1.0.0、NumPy、SciPy。元研究ディレクトリで recover.py を使って33回転親を復元する。shared_equality.py を同じディレクトリ（triples.py、upstream/emit.py と同じ場所）に置く。
```sh
python recover.py cache/parent.kmb
python shared_equality.py cache/parent.kmb runs/plan.json cache/equality.kmb
gzip -dc equality.kmb.gz > equality.kmb
cmp cache/equality.kmb equality.kmb
```
数値探索と比較は以前の [trace_kmb.py・select_predicate.py](https://github.com/corcondor/gvqcc/tree/4bdbe6a410ccbe806e1fda53881217d5e8503754/research/invsqrt-early-carry-phase-20261212) を同じディレクトリに置いて実行する。公式Verifierは [固定ソース](https://github.com/Inzainos/quantum-circuit-compilation/blob/4277c767440df9efb8a90860ae2ce47028e46ba9/verifiers/invsqrt/verify_submission_invsqrt.py)（`--batch-size 2044`）。
