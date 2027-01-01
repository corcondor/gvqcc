# 7 ビット角度表を固定した C44 係数探索

二体誤差の上限は 20 mHa。表の合否は公式の `evaluate_words` と `passes_accuracy` による物理条件の判定。角度回路の動作、幅、paid、総費用は KMB を含めて別途検証する。

|親の角度表|再現時のファイル|一体 mHa|二体 mHa|gap|λ_eff|物理条件|
|---|---|---:|---:|---:|---:|---|
|A|`parent/submission.npz`|17.220611|19.866744|4.308704|49.685654|合格|
|A|`r0news2.npz`|19.736368|19.999998|4.008964|47.737858|合格|
|B|`parent/submission.npz`|19.687127|19.999995|4.214877|48.975045|合格|
|B|`alte2.npz`|19.921217|19.999998|4.171888|48.714105|合格|
|A9G3|`floor0.npz`|20.000000|21.350388|3.914898|46.864423|二体超過|
|A9G3|`path3.npz`|20.000000|21.094490|3.914898|46.907537|二体超過|
|A9G3|`path6.npz`|20.000000|20.880163|3.914898|47.091944|二体超過|

A9G3 の 3 点は、元の 3,013 paid 回路を使って C45 を C44 にしたときの診断用。405 × 12,367 × λ_eff で単純換算すると順に 234,726,789、234,942,732、235,866,357 だが、いずれも二体誤差が上限を超え、公式の有限スコアは得られない。この3点で二体誤差が最も小さい `path6.npz` でも 0.880163 mHa 超過。親の C45 自体は物理条件に合格している。A、B は A9G3 と別の角度表で、回路費用も異なる。

## 再現

公式の FeMoCo 検証環境で `dfthcsos` と `kickmix` を import できるようにする。計算時は Linux x86-64、Python 3.12.16、NumPy 2.3.5、SciPy 1.17.0、BLAS 1 スレッド。各入力の SHA-256 は JSON の先頭と `run.sh` に記録した。以下の第 1 引数には親の NPZ を指定し、第 2 引数には未作成の出力先を指定する。

```bash
bash run.sh /path/to/candidate.npz out-A
bash run.sh /path/to/4554.npz out-B
bash run.sh /path/to/Chemistry_3013_A9G3_128Q/submission.npz out-A9G3
```

`cache.py` が公式参照と親の離散角から二体残差、Gram 行列、一体補正項を準備する。最適化を行い、`inspect_fit.py` が各 NPZ の `W` と `H2_I` 以外を親と照合し、公式計算で物理量を再評価する。末尾で JSON をバイト比較する。BLAS、CPU やパッケージの違いで反復経路が変わる場合は、生成した JSON の数値と合否を個別に確認する。途中の不合格点も記録している。

## 係数の分解

角度から復元、規格化した各ベクトル $u_{rb}$ に対し、$D_r$ の行を $\mathrm{vec}(u_{rb}u_{rb}^{\mathsf T})$ とする。$r=1,\ldots,9$、$b=1,\ldots,127$。ブロックごとに NPZ の `W` を $w_r$、`H2_I` からその行方向の和を引いたベクトルを $a_r$ と書く。

- 二体テンソルは $\sum_r D_r^{\mathsf T} B_r D_r$、$B_r=w_r w_r^{\mathsf T}$ から再構成できる。
- 一体行列は $H=H_0-\mathrm{reshape}(\sum_r D_r^{\mathsf T}d_r)$、$d_r=w_r a_r$。一体行列の固有値を $e$ とすると、gap は固定項 $o$ を用いて $g=o+\|e\|_1-\sum_i e_i+\frac12\sum_r\|a_r\|^2$。
- $d_r$ の拘束を保つには仮の $w_r$ に $(d_r-w_r a_r)a_r^{\mathsf T}/\|a_r\|^2$ を加える。$a_r$ 全体のノルムを固定すれば、$d_r$ 固定時は gap も不変。

一つの列に限って添字を省き、$h=a+\sum_b w_b$、$\sigma=\mathrm{sign}(a)$ とおく。$a\ne0$ で $p=\sum_b(\sigma w_b)_++(-\sigma h)_+$ とすると、

$$
\frac14\left(\sum_b |w_b|+|h|\right)^2
=\frac{a^2}{4}+|a|p+p^2.
$$

`fit.py` の `level` は $p$ に入る正部分を原点付近で二次関数に置き換え、符号に起因する増分を下げる。最終判定は絶対値を含む公式式を使う。

### A9G3 の C45 から C44 への変更

`reduced.py` は各ブロックを $D_r D_r^{\mathsf T}$ で白色化し、$a_r$ 方向に 1 列を残して直交部分を半正定値・階数 43 以下に射影する。Anderson 加速を併用。`a9g3.py` で直交 Procrustes と Cayley 変換を使って向きを選び、一体補正と gap を維持しながら二体誤差と符号の増分を L-BFGS で調整した。

`floor.py` は列の符号を揃え、$a\ge0$、$w=-z$、$z\ge0$ として $za=-d$ を満たすように各行を規格化する。`floor0.npz` ではすべての列で $a-\sum_b z_b\ge0$ を満たし、$p=0$。この点が達するのは一体補正と gap を固定して二体の合否を除いた場合の係数ノルム下限であり、合格解の存在や全探索での最良値を示すものではない。

### A と B の C44 からの再最適化

`variable.py` と `alt.py` は $d$ も変える。$D$ を全行の連結、$LL^{\mathsf T}=DD^{\mathsf T}$ とし、$d=d_{\rm parent}+L^{-\mathsf T}v$ とパラメータ化する。基準 gap で $\|a\|=s_0$ としたとき、$d$ を変えずに $a$ 全体を $s/s_0$ 倍し、$w$ を再射影すると

$$
B'_r=B_r+t\,\frac{d_r d_r^{\mathsf T}}{\|a_r\|^2},
\qquad t=\frac{s_0^2}{s^2}-1.
$$

したがって二体残差は $t$ の一次式、二体誤差の二乗は二次式になる。基準 gap で上限を超える場合は、19.999998 mHa を与える実根の大きい方を試し、判別式が小さすぎる点を棄却する。陰関数微分で係数に対する勾配を求めて $\sqrt{g(2\Lambda-g)}$ を下げる。一体誤差には目標超過の二乗ペナルティを加えた。固有値の割当は最適化中の局所近似と、最終的な公式判定を分けている。B は一度更新した後に行 7、55、39、23 の割当を入れ替えた。公式判定では各出力ごとに改めて割当を解く。

探索中の停止条件にも注意する。A の gap 4.017 を仮定する準備段階では、実数のノルムを取れない試行点があり、平方根の警告と L-BFGS-B の `ABNORMAL` が出る。再現環境でこの段階の最終反復は 234。最後に得た有限の係数を次の段階の初期値に使い、gap を動かして実行を続けた。`r0base.npz` は一体超過であり、その後の `r0news0.npz` から `r0news2.npz` までの 3 点で物理条件に合格した。反復回数で打ち切っており、大域最適性や局所収束を主張しない。

## 2.34億台を狙った境界の検証

上の `out-A9G3` に移動し、展開した親回路のフォルダを `parent_kmb` に指定する。作業用の `parent` には係数しかないので、区別すること。

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
parent_kmb=/path/to/Chemistry_3013_A9G3_128Q
python frontier.py
python inspect_fit.py near235.npz near236.npz > frontier_check.json
for i in near235 near236; do
    python diagnose.py "$parent_kmb" "$i.npz" '' > "$i"_default.json
    python diagnose.py "$parent_kmb" "$i.npz" notebook-verification > "$i"_notebook-verification.json
done
```

[frontier.py](frontier.py) は2点を結ぶ線分上で縮約とオフセットのノルムを再射影し、36回の二分法で指定額より1だけ小さい点を探した。2.35億では `path3` と `path6`、2.36億では `path6` と追加した240反復の結果が両端。点の選択はこの曲線上の探索に限る。[係数による再評価](frontier_check.json) の後、[diagnose.py](diagnose.py) が `dfthcsos.verify.evaluate_circuits` で15本の実回路を動かし、NPZ 内の角度語に一致することを検査する。両 salt とも `score` が無限大のため JSON では `null` とし、物理判定を外した換算値だけを `diagnostic_cost_only` に保存した。

### 一体項を動かしたときの割当て

一体の縮約固定も外した。[refine.py](refine.py) は親の割当てで3段階、[switch.py](switch.py) は実測した割当てで2段階の更新を行う。割当てを固定した近似目的と、固有ベクトルを改めて照合する公式判定には差がある。[4本の最終点](switch_check.json) は一体・二体の両方で超過した。

```bash
for i in 0 1 3 5; do
    python refine.py "$i"
    python switch.py "$i"
done
python inspect_fit.py switch0_1.npz switch1_1.npz switch3_1.npz switch5_1.npz > switch_check.json
```

### 2.35億直下での再調整

[tight.py](tight.py) は `path3` と `path4` のほかに、後者から380回と追加280回更新した点を使う。予算を挟んだ[3組](tight.json)をそれぞれ再射影し、二体誤差が最小になる点を選んだ。二体誤差は21.055340 mHaで、初回の21.073306 mHaから下がった。公式の精度には届かない。

```bash
python tight.py
python diagnose.py "$parent_kmb" tight235.npz '' > tight235_default.json
python diagnose.py "$parent_kmb" tight235.npz notebook-verification > tight235_notebook-verification.json
```
