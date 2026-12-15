# Chemistry 3177｜Bank 1・11 の全置換、両 salt と再生成照合

日付：2026-12-15（日本時間）。[前段の選択と不等式](https://github.com/corcondor/gvqcc/blob/13b9eb2f978052ee816dc940c065f04927441dc3/research/chemistry-3179r-notes/2026-12-15-adaptive-heads-01-ja.md)の続き。[固定した親 3179R](https://github.com/corcondor/gvqcc/tree/0ff839e056202daefc83f684b2f5e503ac655a67/research/chemistry-3179r-backup) のうち 2 本だけを置換し、公開検証器に KMB 15 本と NPZ をまとめて入力した。Kaggle 提出ではない。

**結果：実行 paid/pass 3,179 → 3,177。全体費用 242,550,582.105994 → 242,474,666.43084347。** 公式 default と notebook-verification はそれぞれ 78,016 ショット PASS。角度ロード 128Q、全体 405Q、反応深度 1,584 → 1,542。さらに 3 paid/pass 必要で、3,175 未満は未達。

## 実装で何が効いたか

1. 低側 x=(bit4,5,6)、高側 y=残りの 8 bit。完全 144 列と部分 16 列。新しい高側関係を 1 本ずつ増やし、各バンクで必要な高側空間を定数込み 146 → 145 に落とした。Bank 1 は y=144,146、Bank 11 は 144,145 の組。係数選択は前ノートに記載。
2. 制御 2 本を出力と別に作る高側計算に対して、低側 4 CCX、混合 95 CCX は維持。高側 132 → 131 CCX の内訳は 26＋52 の前段と、混合積が初めて読む直前に生成する 53 本。既存の入口を固定した単一削除ではない。常に高側情報を 145 本同時に持つわけではない。
3. q11–45 の 5 語の各 bit5 を bit6 に XOR して q17,24,31,38,45 を 5 タグとし、最終消去後に戻す。低側は q46 = q4·q5、q47 = q4·q6、q48 = q5·q6、q49 = q4·q48。q48 は最後まで保持。q46,47,49 は必要な XOR を他の生存線に移したのち HMR して、後で必要になる高側制御に順次再利用する。
4. 位相の補償は消去時点に求める。既に残っている高側の積と低側の 4 本から符号を Z/CZ（必要なら定数 NEG）で補い、測定ビット b0 の再利用より先に完了させる。最後の q48 は HMR の直後に CZ q5 q6 if b0。二次閉包は両バンクで 15→17→34→92。閉包は AND 個数の下限ではなく、消去順に対する位相補正の可否の検査。
5. 入口から末尾までの全置換。支配する切断面は定数込み 99 次元、汚れた語の自由度 30 を足して 99−1＋30＝128Q。最初の 29 混合積以降に必要な 5 本の従属位置は Bank 1 が 40,44,49,52,54、Bank 11 が 40,46,50,53,55。4 本のアンカーを必要とする最終位置は 38,42,47,50 と 38,44,48,51。

## 命令位置

以下は新 KMB の PC（0 始まり）。数は線番号。括弧は CCX (制御,制御,標的)。

|箇所|Bank 1|Bank 11|
|---|---|---|
|置換前命令数→後|52,878→53,808|53,780→55,072|
|タグ変換／低側 4 CCX|0–4 ／ 5–8|0–4 ／ 5–8|
|前段最初の CCX|335 (9,0,50)|353 (2,0,50)|
|前段最後の CCX|9024 (2,7,127)|9231 (7,0,127)|
|最初の混合 CCX|9229 (7,0,11)|9451 (1,0,11)|
|29 個目の混合 CCX|15374 (0,8,11)|15726 (2,0,11)|
|最初の HMR、q46|15512|15887|
|q46 の最初の再利用 CCX|15718 (2,0,46)|16168 (0,1,46)|
|最後の混合 CCX|43930 (3,0,11)|45162 (6,0,11)|
|最後の HMR、q48|53801|55065|
|HMR 数|136→135|136→135|
|実行 CCX|231→230|231→230|

無料 CX 等も含む命令数はむしろ増えた。評価対象である有料演算は全バンク無条件。新しいバンク順 paid は 236, 230, 205, 200, 205, 230, 205, 230, 205, 199, 199, 230, 205, 199, 199。従ってサンプルに依存せず 3,177。往復 6,354、他資源 6,422、総 Toffoli 12,776。λ_eff = 46.86152787070732 で費用は 405 × 12,776 × λ_eff。error₁ = 0.019999999979997036、error₂ = 0.019999999977151114。数値余裕が非常に小さいため NPZ は量子化し直さずそのままにした。

## 生成と検証の記録

Python 3.12.16、g++ 14.2.0、BLAS・OMP 各 1 スレッド、KickMix 配布 1.0.0。前段の 52 積は C++ 2 スレッド、RADD=8。探索 128.762 / 204.282 秒、命令生成 3.101 / 3.202 秒。2 スレッドの探索は到着順で変わり得るため seed だけを再現根拠にはせず、78 個ずつの積の両因子マスクを保存。下記は実験者が使った実行手順（ローカル補助実装の名前を含む。新 KMB と補助実装自体はこの公開ノートには含めない）。

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -B pair_lift.py 1 6121514 p1a
python -B pair_lift.py 11 6121520 p11a
./checkpoint 6121516 900 p1a.prog 2 8 <p1a.in >p1a.out 2>p1a.solve
./checkpoint 6121522 900 p11a.prog 2 8 <p11a.in >p11a.out 2>p11a.solve
python -B emit.py 1 6121514 p1a actual
python -B emit.py 11 6121520 p11a actual
export PYTHONPATH=.:native:official:head
python -B audit3177.py
python -B official/dfthcsos/verify.py candidate3177 --shots-per-address 64
python -B official/dfthcsos/verify.py candidate3177 --shots-per-address 64 --salt notebook-verification
```

- 自己 SHA による公開検証器の実行時間 15.363 / 15.653 秒。上記とは別の独立 seed 0x202612153177 でも 78,016 ショット、往復平均 6,354.0、誤語 0。
- 15×1,219×2＝36,570 遷移。全 HMR 結果を個別変数とする 3,659,438 個の位相係数、定数位相、アドレス、出力語、作業線復元に不一致なし。データ演算が測定結果に依存せず、位相だけが各結果に対し一次であることを使用。
- 変更した Bank 1・11 と既存の Bank 5・7 では、実際の正逆遷移で固定される 5 タグの下で任意の 30 bit の差が恒等に伝わり、非線形制御や測定位相に入り込まないことを GF(2) で検査。Bank 0 の 35 bit の差も恒等。**各バンクに到達しないタグまで含めた任意の 35 bit に関する証明とは区別する。**
- 探索結果の記録を別保存先から取得し、空の別フォルダで係数から改めて生成。15 本と NPZ の 16/16 および原票 3/3 がバイト一致。再生成で同じ公式検証を重複実行していない。

## 識別子（SHA-256）

- Bank 1: `b397300e6890f7d57bdede207157bceebe3f402cb78dbe43e90857f266f61d40`
- Bank 11: `98f4e19ede269ba981883ed697a5a71a4fe36f2ac9d41b4862ee938159e3a567`
- 全体: `e0825ff3abb16f6857ae2e794c3030b63df90515afd6942f9f4247cad6ab95d9`
- 検証器: `0775be7a528922367caebe9e4d051d6199811f1aefeaa4b793eaaa4621b8ec9d`
- 両 salt 各結果: `1b9972a8fa6183fa06e8d5c1322d92e2130a2f0844c1dd061e454f224a62db4e`
- 独自検査: `f6be566f85ef5f2065674bee4496403e1896a2a399cc925bdf736acb81791082`

## 出典と残課題

[Low et al. Table IX・Appendix B.7.b](https://arxiv.org/pdf/2502.15882v1#page=27) と [Khattar et al. Eq. (72)・§§6–7](https://arxiv.org/pdf/2610.23832v2#page=19) はロード・逆ロードと ANGLE 列の背景。[MBUndo Theorem 4.1](https://arxiv.org/pdf/2611.02345#page=12) と [Jeon et al. §II.A](https://arxiv.org/pdf/2609.31605#page=3) は測定符号を検査する背景。実値は配布検証器の resource_costs と recover_words_from_circuits、合成は [bank5.py](https://github.com/corcondor/gvqcc/blob/0ff839e056202daefc83f684b2f5e503ac655a67/research/chemistry-3179r-backup/bank5.py)・[compiler3180.py](https://github.com/corcondor/gvqcc/blob/0ff839e056202daefc83f684b2f5e503ac655a67/research/chemistry-3179r-backup/compiler3180.py)・[C45 の phase1bs5.cpp と chemistry_exact.py](https://github.com/corcondor/gvqcc/blob/86c0abc609312096758b111f88ef4341ef098e4c/research/c45_3215_to_3200/head_search_source.zip) の該当箇所を参照。各論文全ページや全ブランチの読了、数学的最適性は主張しない。

次は 95 個の混合積の低側平面と出力方向自体を固定せずに検討する。高側の 144 完全列の差分は既に階数 143。定数を含めた 145→144 の余地があっても、3 個の 5 点部分列の非線形補正を同時に満たさなければその 1 本は消えない。