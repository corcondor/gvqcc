# Chemistry 128Q　費用最小の基準

**指定正逆の費用最小は [A9R2](Chemistry_3013_A9R2_128Q.zip) の 236,264,358.06**。片道3,012 paid 以下では [W15R](Chemistry_3012_W15R_128Q.zip) の 236,996,297.07 が最安だった。ANGLE 幅はどちらも128Q、全体は405Q。同じ検証範囲で費用を先に比較し、費用が同じ場合に paid が少ない方を選ぶ。[比較用の JSON](baseline.json) に両方の基準を記録した。

**任意入力 XOR の仕様は4版とも未達**。各住所の指定された正逆遷移と公式の両 salt を通過した研究用回路である。任意の初期35ビットでの合格を求める場合、ここに採用可能な版はない。Kaggle には提出していない。

## 実測値

|版|片道 paid|総 Toffoli|実効ノルム|公式検証器の費用|親からの削減|
|---|---:|---:|---:|---:|---:|
|[A9R2](records/A9R2_summary.json)|3,013|12,448|46.864458976|236,264,358.06|2.37|
|[A9](records/A9_summary.json)|3,013|12,448|46.864459446|236,264,360.43|原本|
|[W15R](records/W15R_summary.json)|3,012|12,446|47.017197666|236,996,297.07|13.08|
|[W15](records/W15_summary.json)|3,012|12,446|47.017200261|236,996,310.15|原本|

元の保存版は128Qの実物 ZIP 107件を対象に検証記録を照合した。両 salt で同額の100件のうち、全体の最安が [A9](Chemistry_3013_A9_128Q.zip)、3,012 paid 以下の最安が [W15](Chemistry_3012_W15_128Q.zip) だった。残る7件は salt で測定額が異なるが、いずれの値も2億4,200万を超えた。独立に再実行したのは上表の4版である。全回路に対する理論的最小値は主張しない。

[前の S9R](../chem-s9-3011-128q-20261230/README.md) は片道3,011 paid、費用238,580,915.12。A9R2 への切り替えで2,316,557.06下がる。この差の大部分は親の選び直しによる。今回の係数調整による A9 からの改善は2.37である。

## 1 paid 増えても費用が下がる理由

費用は $405\,(6422+2p)\,\lambda_{\mathrm{eff}}$。片道の paid を $p$ とする。W15R の実効ノルムを保って3,012から3,013へ変えると38,083.93増える。続いて実効ノルムを A9R2 の値に変えると770,022.94下がる。差し引き **731,939.01** の削減になる。

両親で KMB の内容が異なるのは Bank 14 のみ。角度表が異なるのは54住所、計116語である。各親からの変更は W と H2_I のみで、角度表、回転木、15本の KMB は個別に親と一致する。[係数調整の数式と手順](fit/README_ja.md) を参照。

## 検証範囲

各版につき1,219住所 × 15 Bank × 正逆2方向の全36,570遷移で、全測定履歴の出力、作業線の復帰と位相を検査した。公式 dfthcsos は各住所64ショット、各 salt 78,016ショット、合計156,032ショットで検証した。

|版|指定正逆の全履歴|default|notebook-verification|任意初期語|
|---|---|---|---|---|
|A9R2|[PASS](records/A9R2_exact.json)|[PASS](records/A9R2_default.json)|[PASS](records/A9R2_notebook.json)|[FAIL](records/A9R2_domains.json)|
|A9|[PASS](records/A9_exact.json)|[PASS](records/A9_default.json)|[PASS](records/A9_notebook.json)|[FAIL](records/A9_domains.json)|
|W15R|[PASS](records/W15R_exact.json)|[PASS](records/W15R_default.json)|[PASS](records/W15R_notebook.json)|[FAIL](records/W15R_domains.json)|
|W15|[PASS](records/W15_exact.json)|[PASS](records/W15_default.json)|[PASS](records/W15_notebook.json)|[FAIL](records/W15_domains.json)|

Bank 1、住所0で初期語を `[64,0,0,0,0]` にすると、XOR の期待値は `[94,119,14,102,104]`、出力は `[40,6,110,114,10]`。各版で独立に KickMix を実行し64/64回の不一致を確認した。表の PASS を任意初期語に拡張できない理由である。

両改善版とも一体・二体誤差の上限0.02までの余裕は約 $1.5\times10^{-12}$。A9R2 のエネルギー差の下限3.914898までの余裕は約 $2.82\times10^{-11}$。環境差に敏感なため、再生成時は数値を再検査する。

## 再現

Linux x86-64、CPython 3.12.16、NumPy 2.3.5、SciPy 1.17.0、配布版 KickMix 1.0.0 を用いた。配布版の公式 dfthcsos と FeMoCo 参照データは別途必要。公式モジュールを絶対パスで PYTHONPATH に加え、このディレクトリから実行する。作業先には未作成のパスを使う。

~~~sh
bash replay.sh work-audit
REFIT=1 bash replay.sh work-refit
~~~

1行目は4 ZIP と [チェックサム](SHA256SUMS) を照合し、[検証](verify/README_ja.md) と費用順位の再計算を行う。2行目はさらに両親から係数を再生成し、パッケージをバイト単位で比較する。同じ環境で両親から再生成した ZIP は両方とも掲載版にバイト単位で一致した。再生成過程の圧縮 NPZ、掲載 ZIP 内の非圧縮 NPZ、ZIP 全体、公式の提出ダイジェストはそれぞれ別のハッシュになる。
