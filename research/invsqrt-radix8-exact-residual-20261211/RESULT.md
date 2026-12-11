# InvSqrt: 厳密剰余による radix-8 桁逐次位相回路（未採用）

**実KMBの新規生成とNative検証を実施。37点の改善には使えない。** Radix-8を同一アルゴリズムで最適化し、265Q・149,878 Toffoliから211Q・56,826 Toffoliに減らしたが、既存36Q版より大幅に重く、同じ実装のradix-2制御にも負けた。

## 同一条件の狭域公式検証器実行

公式 Python 検証器で x=1…8,192、各4測定、計32,768ショット。default。最良radix-8は notebook-verification も別に実行し同じ結果。幅以外に任意回転合成費用を含む公式式の計算。**大会既定200,540,928ショットの完走・提出ではない。**

| 実回路 | Q | 実行Toffoli | 合成込みToffoli相当 | Q×費用 | 判定 |
|---|---:|---:|---:|---:|---|
| 33.71の厳密v2比較親 | 36 | 1,432.3159 | 1,669.2810 | 60,094.1146 | PASS |
| radix-2 in-place比較 | 212 | 36,406 | 36,600.5680 | 7,759,320.4169 | PASS |
| radix-8 基本 | 265 | 149,878 | 150,072.5680 | 39,769,230.5211 | PASS |
| radix-8 in-place | 211 | 140,206 | 140,400.5680 | 29,624,519.8489 | PASS |
| radix-8 in-place＋共有更新＋差分走査 | 211 | 56,826 | 57,020.5680 | 12,031,339.8489 | PASS |

v2比較親は既存原本から非圧縮SHA256 b0be5e29e509ef3fdca1c406c3a96380d100991e428f612f15c35718abb9f6d1 の実物を照合した。過去の全域費用60,091.7630と今回の狭域費用は別の値。比較親そのものは再配布しない。最良radix-8 SHA256 8e46b92f85fefba860fe8629d52e274f2d61220751fea873fdabda2c2b8ddb6e。Native独立検査は全域に散らした4,188入力×各新規回路。全位相と全量子線復元不一致0、max error/tolerance 0.847064。公式最悪値0.043463は狭域のみ。Pythonの別検証では3,133,452入力で整数丸め証明書を検査（回路リプレイではない）。

## 演算表現

`y_k=min(2^k−1,floor(2^k/sqrt(x)))`, `z_k=x y_k`, `r_k=2^(2k)−x y_k^2` とする。B=8（最後2ビットはB=4）、dは `C_d=2 B d z_k+d^2 x <= B^2 r_k` を満たす最大の0…B−1。従って `z'=Bz+dx`, `r'=B²r−C_d`。位相は各桁の確定時に入力に作用させ、逆順に全補助線を消去する。x=1は最大桁へ飽和し、位相周期込みで1 ULP差。2^-35の誤差上界から規定相対誤差2^-24に対する比は最多 `sqrt(3,133,452)/2048 < 0.865`。回路はこの整数演算を構成し、結果表を合成しない。

高速版の位相桁は各トライアル符号から `d xor (d−1)` に対応するシフトをXORする。全テストで保持する剰余は同じで、`C_d−C_(d−1)=2Bz+(2d−1)x` の差分を順に減算し、最後に一括復元する。更新では3つの桁ビットを使って `d*z` と `d*x` を共有。d²を3入力ANFから作り、定数シフトの条件だけに使う。これが単なる大きな回路の再利用と異なる点。 
   
幅が最大障害。第33段の全入力で、z最大15,205,520,780,184（44ビット）、r最大30,385,142,934,272（45ビット）を実測。xを保持しつつこの二語を**別々の生整数レジスタで同時に持つ設計**は22+44+45=111Qを最低限必要とする。これは別の符号化・再計算・余剰表現すべてへの下界ではない。34–36Qを狙うなら、短い残差近似の正しさを保証したprescale付き冗長表現、または別方式が必要。今回はButtsらのprescaled signed digit-by-roundingそのものを実装したとは主張しない。厳密なradix-8桁判定はその比較対照。本体なしの費用推定や仮想34Qを成果に数えない。

## 出典・再現

* [Google公式説明 III.1](https://arxiv.org/html/2610.23832v2#S3.SS1)、[Kaggle競技](https://www.kaggle.com/competitions/google-verifiable-quantum-circuit-compilation/)。
* [Butts, Tang, Dror, Shaw (2011)](https://www.acsel-lab.com/arithmetic/arith20/papers/ARITH20_Butts.pdf) の高基数逐次法・平方桁積の構造が出発点。著者のハードウェア速度を量子回路の費用改善に流用していない。
* [#451](https://github.com/corcondor/gvqcc/pull/451) の公開Kaggleノート実物36Q比較、[#471](https://github.com/corcondor/gvqcc/pull/471) の既存rank-metric法、[#477](https://github.com/corcondor/gvqcc/pull/477) の既存HMR位相統合とは別系統。
* Python 3.12 / KickMix 1.0.0。生成とNative検証: `python radix.py --inplace --fused-update --sweep --out sweep8`。制御は `python radix.py --inplace --radix-bits 1 --out inplace2`。原始版は `python radix.py --out radix8`。全域整数検査: `python domain.py`。
* 公式評価コードSHA256 ddef520dec6b68d1cf0a6f328ddd36d79eb84570b9192cf3f7acaf073f06733a。 `python verify_submission_invsqrt.py sweep8/invsqrt.kmb --max-x 8192 --shots-per-x 4 --max-workers 1 --batch-size 4096`、第二saltは `--salt notebook-verification` を加える。
* 同梱ZIPは全6研究用KMB本体。各raw SHAは対応する `receipts/<mode>/receipt.json` と `binary_manifest.json` に記録。**採用・mainマージ・Kaggle提出なし。**
