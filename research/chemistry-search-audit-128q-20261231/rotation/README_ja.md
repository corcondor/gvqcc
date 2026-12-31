# 44列のまま一体行列を変えずに費用を下げる

[入力](../../chemistry-patterns-128q-20261230/Chemistry_C44_4020_128Q.zip) は4,020 paid・128Qの全語対応版。15本の KMB、角度表、回転木とシフトを維持した。A9G3 とこの入力は全91,425語のうち52,470語が異なる。係数や費用の差を両者の間で移すことはできない。

## 第1段　列の直交回転

各群について、NPZ の `W` を $w$、`H2_I` を行ベクトル $h$ として $T=[w;h]$ と縦に並べる。$a=h-\mathbf 1^\top w$ が公式検証器に渡る定数成分。検証器の二体の規格化定数に対する寄与は

$$
\lambda_2(T)=\tfrac14\sum_c\left(\sum_i|T_{ic}|\right)^2
\ \ge\ \tfrac14\sum_{i,j}|(TT^\top)_{ij}|.
$$

差は、行対 $i,j$ の積 $T_{ic}T_{jc}$ が列 $c$ によって符号を変えて打ち消すことで生じる。異なる符号を与える列の対は、行と列からなる二部グラフの負の4閉路に対応する。重みの大きさも効く。$TQ$ への置換で $Q$ が直交なら $ww^\top,\ wa^\top,\ \|a\|^2$ がいずれも保たれ、二体の復元と一体行列、ギャップは変わらない。

9群の寄与を合計すると、A9G3 のこの下界との差は約0.000337。44列の全語対応版では3.708545ある。[rotate.py](rotate.py) は反対称行列 $K$ を用いた $Q=2(I-K)^{-1}-I$ で列を回転する。絶対値を $\sqrt{x^2+\epsilon^2}$ で平滑化し、段階的に $\epsilon$ を下げた。採用判定には元の絶対値を使う。第1段では $\lambda_2$ が273.352824から272.511269に減り、費用は274,527,151.75になった。[経過](optimization.json) と公式検証器の[標準](rot_empty.json)・[notebook](rot_notebook.json)の結果を記録した。

## 第2段　縮約を保つ係数変更

第1段の各 $T$ で $b=(-1,\ldots,-1,1)^\top$ と置き、任意の変化 $V$ を

$$
\Delta T=\left(I-\frac{bb^\top}{128}\right)V
\left(I-\frac{a^\top a}{aa^\top}\right)
$$

へ射影する。$b^\top\Delta T=0$ と $\Delta T a^\top=0$ により、$a$ と一体行列を決める $wa^\top$ が変わらない。従って固有値割当てもギャップも動かさず、各群で $127\times43$ 次元、合計49,149次元を動かせる。ここでは $ww^\top$ が変わり、二体誤差を再計算する必要がある。

[refine.py](refine.py) では $\lambda_2$ の平滑化と二体の二乗誤差の重み付き和を最小化した。[対称行列の座標](../project/README_ja.md) で $X=\sum_g D_g w_g w_g^\top D_g^\top$、$Z_g=D_g^\top(X-F)D_g$ とすれば、二乗誤差の $w_g$ 微分は $4Z_g w_g$ になる。二点間の二乗誤差の変化は

$$
\sum_g\left\langle Z_g+Z_g^{(0)},\ w_g w_g^\top-w_g^{(0)}(w_g^{(0)})^\top\right\rangle.
$$

二体条件を超えた試行では、許容点との線分も調べた。最終候補は元の行列を使い直接残差を取り直した。[各重みの候補と採否](refinement.json) を残した。これは局所探索で、大域最小の主張はしない。第1段の下界は第2段の制約下で共通ではない。

## 再現

Linux、Python 3.12.16、NumPy 2.3.5、SciPy 1.17.0、参照データ付き公式 `dfthcsos` の親を `PYTHONPATH` に設定して、このディレクトリで実行する。`BASE` は入力ZIPを展開したディレクトリ、`WORK` は作業先。結果は BLAS と最適化ライブラリに依存し得る。[公開した実回路からの検証](../README.md) はこの数値探索を必要としない。

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p "$WORK/orthogonal" "$WORK/coefficients" "$WORK/run"
python rotate.py "$BASE/submission.npz" "$WORK/orthogonal"
python refine.py "$BASE/submission.npz" "$WORK/orthogonal/submission.npz" "$WORK/coefficients"
cp "$BASE"/*.kmb "$WORK/coefficients/submission.npz" "$WORK/run/"
```
