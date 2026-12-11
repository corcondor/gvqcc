# InvSqrt：36Q競技親の33→32精密回転を検査

研究用。スコア更新・採用・マージ・Kaggle提出はしていない。

## 競技親からの新規実験

- 回収した入力は回路SHA-256 `f5d4cad34d4d5fa93f8950db8916ee9bc532087689bb0e210f58eef0a6c012e4` と `96fe0589dee363634dbe86be5ba2e7d7be2cdb6052b2f368ccff5c84d5507601`。36Q・33精密回転。Original builder: Syed Asad Ali (Kaggle syed3000); see [upstream attribution and parent scope](https://github.com/corcondor/gvqcc/pull/679). 親KMBは本記録に再配布しない。
- 独立ビットパック再生は各3,133,452入力。両親とも入力復元・補助線・位相誤差は0。最小位相余裕は 58,803,290 × 2^-64 ターン。これは公式Verifierの再実行ではない。
- 最小の2角を合算角と0の選択で置換する場合、`f5d4cad3` では 0必須343,001件、1必須321,626件、自由2,468,825件、選択不能0件。ただし旧2制御だけでは同じビット組に両方のラベルが必要。例えば制御 (1,0) では x=224760 と x=3267、制御 (0,1) では x=1048802 と x=11651 が反対のラベルを要求。
- **回転角も自由にして、どちらかの旧回転位置の全36本を使っても、2次以下のGF(2)多項式では選択できない。** 角が取り得る範囲を1必須入力の区間の共通部分から求め、全ての角で同じラベルを要求する入力だけを抽出。丸め保護として許容誤差を32 ticks広げても、各cutで226行をXORすると左辺0、右辺1。線形だけ、またはアフィン式の積1個＋アフィン式も不可。別位置・高次数・31個の残存回転角を同時に変更するモデルまで排除していない。
- **33回転から選べる528組**について、他の31角を固定し、旧2制御から作る16種類の真理値表を全て許し、新角も区間交差で求めた。全域の親を再生したうえで選んだ22,199入力（規則格子と位相の上下余裕が小さい入力）の時点で全組が不成立。32 ticksの余裕を追加しても同じ。
- 別のアブレーションとして最小回転を削除し、残存32角を同時調整した。全3,133,452入力で91件超過、最大誤差は許容の104.5771%。これは先行報告の91件を別の係数で再現したもので、106.27%の版と同一の角度ではない。残存32角を動かす単独削除も全33通りで合格なし（削除ごとの原票あり）。合格KMBは生成していない。

## 追加確認：残る31角を固定しない場合

- 最小2角について、旧2制御の16真理値表ごとに、**新角と残る31角すべてを同時**にミニマックス調整。全入力で評価し、どの表も不合格。最良の比は104.5771%。これは「31角を固定した528組」と別の試験であり、他527組の同時再調整はしていない。
- 回転数33を保って**最小の絶対位相余裕**を最大化する対照も実施。全入力で既存と同じ 58,803,290 ticks（標本LPの数値上界58,803,292 ticks。厳密な双対証明としては扱わない）。角度調整だけのスコア改善も確認できなかった。

## 再現

KickMix 1.0.0、NumPy、SciPy。親KMBを用意し、SHA-256が上記と一致することを確認する。スクリプトは比較の親を改変しない。

```sh
python trace_kmb.py parent_f5d4.kmb --out run_a
python quadratic_certificate.py run_a
python trace_kmb.py parent_96fe.kmb --seed 17 --out run_b
python quadratic_certificate.py run_b
python all_pairs.py parent_f5d4.kmb --seed 23 --out all_pairs.json
OPENBLAS_NUM_THREADS=1 python joint_refit.py parent_f5d4.kmb --out refit
OPENBLAS_NUM_THREADS=1 python joint_pair.py parent_f5d4.kmb --out joint_pair_receipt.json
OPENBLAS_NUM_THREADS=1 python retune_margin.py parent_f5d4.kmb --out margin
```

`trace_kmb.py` の seed=-1 は全測定結果0の対照。seed>=0は独立の固定測定系列であり、公式の乱数系列ではない。証明の否定例には1つの有効な測定系列で十分。かっこ内の絶対位相予算は単一の全域オラクルに対するもの。角は (2^{-64}) ターン単位。制御の配列は検査時に生成し、旧回路や旧同梱物は公開しない。圧縮証明の中身は `gzip -dc certificates.json.gz` で読める。

## 既存の実回路を別枠で索引

- [PR #685の34Q全域KMB、生成コード、原票](https://github.com/corcondor/gvqcc/tree/1a06e4adf1c79ccb8c8328e3d1fad5f5867bde99/research/invsqrt-streamed-phase-20261212/narrow)。34Q、809精密回転、3,485 paid、333,747.51。両salt各200,540,928 PASS。KMB SHA-256 `3cfc8aa775f7d42501d851d8b02b7da5b41073b05ae793623ece5ec8150707da`。36Q競技親の代替ではない。
- [22Qの固定3・6区間のKMB、最適化コード、原票](https://github.com/corcondor/gvqcc/tree/1a06e4adf1c79ccb8c8328e3d1fad5f5867bde99/research/invsqrt-streamed-phase-20261212/narrow/charts/six)。全域公式とは分離。
- 混合基数版と係数ロードの局所削減は [チェビシェフ係数回路と原票](https://github.com/corcondor/gvqcc/blob/457190c0559bca9f977408b8c06954f89c549201/research/dqi900-paid-reduction-20261210/PHASE_PROJECTION_CHEBYSHEV.md) も参照。

次の設計単位は、**残す位相角と新しい制御を同時に選び、局所的な制御を固定したまま2角だけ置換する前提を外すこと**。同じ2制御／同じ切断位置でのXOR・1積探索を繰り返さない。
