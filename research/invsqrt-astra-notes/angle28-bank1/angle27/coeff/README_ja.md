# ANGLE 3142 と同じ回転に対する係数更新

対象は [PR #690](https://github.com/corcondor/gvqcc/pull/690) で使った固定角度評価関数。初期アーカイブの SHA-256 は b11431443065a3a608113e94442a731925f050961093f4385183a678243c97b0。元の回転表を維持し、更新した配列を W と H2_I の二つに限定した。量子回路の paid への寄与はゼロ。化学計算全体の費用には乗数 λeff の改善で寄与する。候補と親の比較は 405×12706 を共通の係数に取る。ANGLE の片道 paid が k なら、他の規模が同じ場合の乗数は 405×(6422+2k)。

## 最適化

PR #690 の小さな接ベクトルに沿った反復を拡張した。パラメーター x は w と Wnative を結合したもの。角度ベクトルを固定し、二つの誤差、ギャップ、絶対値の折れ目に近い固有値、ゼロの H2_I 四成分をまとめて c(x) とする。8行のヤコビ行列を J と置く。符号の切替えが起きやすい係数は最初の対象から外す。

基準点近傍で右逆行列 P を固定し、自由座標 y の候補を x(y)=x0+y+Pz(y) と書く。c(x)=c* を満たすようにニュートン法で z を調整する。各段で JP が正則な領域では、目的関数勾配 g の引き戻しは

    g − Jᵀ (JP)⁻ᵀ Pᵀg

になる。これを L-BFGS の探索方向に用いる。旧法よりも多くの勾配情報を使う。探索のたびに軌道の対応が変わらないことを確認する。誤差の目標は両方 0.01999999998、ギャップは 3.91489800005。最適性の証明は主張しない。

一次条件の確認では、初期の絶対値 1e−11 以下の係数で測った劣勾配条件の超過は1個、最大約 1.90e−6。自由方向の勾配ノルムは約0.00132。最小特異値が0.0617以上ある9個の行列に単純な列従属はなかった。

## 復元と検査

NumPy 2.3.5、SciPy 1.17.0、Python 3.12.16、zlib 1.4 を使用した。apply.py は二つの配列のバイト差分で同じファイルを再構成し、SHA-256 を確認する。ZIP圧縮系の違いによりファイルのハッシュが変わる場合もある。pin.py は親と子の配列名と形、全有限値、指定外5配列および元の全角度の一致を確認し、非公式の履歴検証器を別ディレクトリにコピーして親のNPZハッシュを新ハッシュに固定する。公式検証器はそのまま使う。

```bash
python apply.py /path/to/parent/submission.npz /path/to/child/submission.npz
python pin.py /path/to/parent/submission.npz /path/to/child/submission.npz /path/to/parent/verify ./audit
bash audit/validate.sh /path/to/child ./verification /path/to/official_verifiers/dfthcsos/verify.py
```

回路が同じなら、全測定履歴の検査で使う角度表も同じである。係数の違いによる費用差は、同じ検証器、同じ salt を選んで比較する。旧検査器に含まれる 3150 を基準とした差分は、この実験の親との差を示すものではない。

## 数値探索の再実行

公式配布の official_verifiers ディレクトリを PYTHONPATH に追加し、1スレッドで実行する。model27.py は PR #690 版からスレッド数だけを調整している。探索結果はライブラリによる数値差が出る場合があるため、同一候補の再現には同梱の差分を優先する。

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONPATH=/path/to/official_verifiers
python newton.py 260 /path/to/parent/submission.npz
python freeze.py /path/to/parent/submission.npz best.npy new-coefficients
```

## 係数の符号を保つ追加更新

最初の反復では絶対値の折れ目付近で線探索が停滞し、終了時のメッセージは ABNORMAL だった。停止前の最良の制約充足点を初期値として、2段階目では係数ごとに許容される符号を固定し、微小係数の符号がニュートン補正で反転しないようにした。具体的には |w| > 10⁻⁸ を探索対象とし、|w| ≤ 10⁻⁴ の選択された座標に箱制約を置き、右逆行列 P の該当する行をゼロにした。P の残りの行だけで制約補正できることを毎回の連立方程式で確認する。両条件を最初の最良点から同時に解く。二体誤差の勾配で必要なグラム行列の9個の対角ブロックだけを batched GEMM で計算した。採点は一切変更していない。

以下は上記 newton.py の実行で best.npy が得られたところからの追加手順。再現時は圧縮差分の適用を優先する。

```bash
python bound.py /path/to/parent/submission.npz --start best.npy --steps 460
python freeze.py /path/to/parent/submission.npz bound.npy final-coefficients
```

追加の反復でも最後の線探索で終了メッセージが ABNORMAL となった。 最良の制約充足点のみを独立評価している。判定結果は coefficient.json にある。
