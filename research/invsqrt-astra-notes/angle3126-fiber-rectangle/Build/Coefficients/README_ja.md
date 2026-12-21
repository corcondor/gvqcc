# 角度表を固定した物理係数の最適化

3,127 paid 版の親は W と H2_I 以外をそのまま引き継ぐ。U、木、全 1,219 × 75 角度語、H1_I、Hsym_lower は不変。W は 9 × 127 × 45、H2_I は 9 × 45 の実数配列である。外側の添字 r ごとに、角度から復元した単位ベクトルを uᵣᵦ とし、uᵣᵦuᵣᵦᵀ を一列に並べた行列を Aᵣ とする。下の式では入力ファイルの Wᵣ を wᵣ、H2_I の各行を hᵣ と書く。

    qᵣ = hᵣ − 1ᵀ wᵣ
    Xᵣ = Aᵣ wᵣ
    G = Σᵣ Xᵣ Xᵣᵀ
    H′ = H_base − reshape(Σᵣ Xᵣ qᵣᵀ)

検証器の対称シフトと定数は固定である。G の目標を G*、親の G を G₀ とする。巨大な四階テンソルの更新は、Kᵣₛ = Aᵣᵀ Aₛ と Δₛ = wₛwₛᵀ − w₀ₛw₀ₛᵀ を使う縮約

    Tᵣ = Aᵣᵀ(G₀ − G*)Aᵣ
    Aᵣᵀ(G − G*)Aᵣ = Tᵣ + Σₛ Kᵣₛ Δₛ Kᵣₛᵀ

で計算した。親の残差ノルムの二乗に Σᵣ ⟨Δᵣ, 2Tᵣ + Σₛ Kᵣₛ Δₛ Kᵣₛᵀ⟩ を加えると、二体誤差の二乗が得られる。この式は展開した恒等式だが、実装には浮動小数点の丸めがある。採用時には配布の evaluate_words で非圧縮の計算も行う。

一体誤差の二乗、エネルギー差、H′ の零付近の固有値（昇順の第62個）、二体誤差の二乗の4量を親に保つ。零付近の固有値に絶対値の特異点があるため、探索時にはこれを固定し、他の固有値に関する滑らかな式を使う。目的関数は LCU 規格化定数 Λ。エネルギー差が一定なら λ_eff は Λ に関して単調増加である。親の絶対値が 10⁻⁸ 以下の成分を凍結し、4条件の接空間へ射影した Newton 方程式を共役勾配法で近似的に解く。前処理は各45成分のブロックごとの逆行列を使う。負曲率が出た時はその時点で打ち切る。各ステップで符号を保つように移動量を制限し、4条件への非線形なずれを補正してから Λ が下がった候補を取る。線形化が妥当な範囲を探索した結果で、最適性の証明はない。

## ビット単位の再生

NumPy 2.3.5 で実行。出力パスには新規ファイルを指定する。binary64.npz は変更した係数のビット列の排他的論理和を保持する。入力が採用版なら親の NPZ、入力が親なら採用版を生成する。coefficients.json で入力、差分、生成物の SHA-256 を照合する。

```bash
python -B apply.py /path/to/adopted/submission.npz base3127.npz
python -B apply.py base3127.npz check.npz
cmp check.npz /path/to/adopted/submission.npz
```

## 物理計算と探索の再現

空の作業ディレクトリで Python 3.12、NumPy 2.3.5、SciPy 1.17.0、KickMix 1.0.0、競技の公式検証器と FeMoCo76o113e データを使う。CODE はこのフォルダの絶対パス、PARENT は親の NPZ とする。KMB の回路費用と両 salt は統合試験で独立に検査する。measure.py の費用は全行を親の 3,127 paid に揃えた場合の比較値である。

```bash
export PYTHONPATH=/path/to/official_verifiers:${PYTHONPATH:-}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -B "$CODE/cache.py" "$PARENT"
python -B "$CODE/fit.py" "$PARENT" 10
python -B "$CODE/measure.py" "$PARENT" pr?.npz
```

CPU やライブラリの違いにより探索の軌跡は変化しうる。物理誤差は親と同じく 0.02 までの余裕が約 2×10⁻¹¹、E_gap の下限までの余裕は約 5×10⁻¹¹。公式試験後に係数を丸め直さないこと。別環境での合否までは保証できない。

direct.json は親と各反復の非圧縮の公式物理計算。計測時の作業ファイル名 z0.npz ～ z9.npz は fit.py が出力する pr0.npz ～ pr9.npz にそれぞれ対応する。contractions.json はそれらに対する縮約式の数値差。照合には同じ順番で親と10回分の係数を指定する。

```bash
python -B "$CODE/contractions.py" "$PARENT" "$CODE/direct.json" pr?.npz
```

derivative_test.py は親の非零係数の面に限定し、独立に発生させた3方向で目的関数・4条件の勾配とラグランジアンのヘッセ行列の作用を中央差分と比較する。derivative_test.json にあるヘッセ行列作用の相対差の最大は 9.89×10⁻⁹ 未満。全方向を検査した証明ではない。

```bash
python -B "$CODE/derivative_test.py" "$PARENT"
```
