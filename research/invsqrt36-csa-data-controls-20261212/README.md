# InvSqrt 36Q　CSA5と交換・消去回路の統合

原回路の制作者は **Syed Asad Ali**。帰属は [NOTICE](NOTICE)、ライセンスは [LICENSE.txt](LICENSE.txt)。corcondor/gvqcc の研究派生。main へのマージ、Kaggle への提出は行っていない。

基準は [CSA5 統合版 3f13cfd](https://github.com/corcondor/gvqcc/tree/3f13cfdcf6302e00a8bbf96069c747cbcdfede7f/research/invsqrt36-csa5-merged-20261212)。追加した3回路はすべて36Q、33一般角、期待5.5 T。期待 paid は各測定を独立な公平ビットとして、実際の条件実行を二分決定図で計算した CCX、CCZ、CSWAP の和。各回路の公開検証器は各 salt で 3,133,452×64 ショット。親の2原票は当該コミットからの再掲である。

| 回路 | 期待 paid | CSWAP | 命令数 | 反応深さ | default 64 | notebook 64 |
|---|---:|---:|---:|---:|---:|---:|
| [CSA5](base/csa5_merged36.kmb) | 1425.5625 | 54 | 19780 | 1374 | [59860.05219](base/default64.json) | [59860.00640](base/notebook64.json) |
| [CSA5＋double36](base/csa_double36.kmb) | 1424.9375 | 54 | 20179 | 1377 | [59837.53987](base/combo_default64.json) | [59837.48976](base/combo_notebook64.json) |
| [交換中のデータ利用](signals/dynamic36.kmb) | 1424.9375 | 52 | 20322 | 1376 | [59837.54937](signals/dynamic_default64.json) | [59837.50825](signals/dynamic_notebook64.json) |
| [compact36](compact/compact36.kmb) | 1424.9375 | 52 | 20122 | 1376 | [59837.51778](compact/compact_default64.json) | [59837.52555](compact/compact_notebook64.json) |

研究の次の親に compact36 を選ぶ。同じ期待費用の3本で命令数が最小であり、交換前の制御積を2つまで減らした。CSA5 と比べると命令数は342増え、反応深さは2増えている。全3本の合成込み期待費用は59,837.518456、純減22.5。最悪誤差比0.9985689384124458、入力716、合成用の1回転当たりの誤差予算は 3.034714522048628e-13。実測の僅差には KMB の SHA と salt による乱数の違いが入る。[全費用](scores.json)

## 寄与の分離と過去の探索

[従来の selector-syndromes](https://github.com/corcondor/gvqcc/tree/c5b65f5e5a9fac0d9e6eca3bb19951215cfd1312/research/invsqrt36-selector-syndromes-20261212) に含まれる flex36 と double36 を比較に使用。従来の expanded-windows には別の CSA と flex の組合せもある。ここでは指定の CSA5 の命令を保持した。[merge.py](base/merge.py) は先頭の宣言23行を除いた0始まりの18957から、double36 の18961以後を接続する。差分は末尾3行に由来する0.25、交換と消去の0.375の合計0.625 paidで、期待 CCZ が24.875から24.25になる。[全域照合](base/merge.log)。以後の新規探索で期待値の上積みは得られなかった。

1. [交換中にデータから制御を作る](signals/README.md)。各クラスの差分を使い、必要な更新を生存データの線形式と条件の積に分解した。共通制御を除き4積を先に作る方式を、2積で開始する方式に変更した。交換2つを他列のデータを使う CCX に置き換え、後から制御2積を補った。単純な CSWAP 展開ではない。測定位相を複数箇所の Z、CZ による連立方程式で直した。[生成と全域比較](signals/gen.log)、[交換後の1積共有の恒等式](signals/one.log)、[200命令の削除と検証](compact/README.md)。
2. [末尾3行と交換の合成写像](jointwindow/README.md)。内部の出口一致を外し、全域と768語への制限の次元差を使った。最初の6交換までは各切断位置で現行のデータ積数が下限。第7・第8は無条件で22積、指定した外部射影に関する追加仮定の下で23・24積。位相を含む有料命令の全体最適性は主張しない。対象は統合直後の csa_double36 の切断面で、compact36 の途中制御の値を固定する議論ではない。
3. [測定後にどの信号を残すか](adaptive/README.md)。374空間から費用で選んだ43候補をすべて検査。中間の交換を外す [B の3積探索](signals/lift.log) でも1候補。最後の C を各段が交換である7積に制限すると両列で行き詰まった。別途、[14段の保持空間の動的計画](debt/README.md)、[三次関係の検査](debt/D3.md)、[420窓の上書き探索](debt/INPLACE.md) を実施した。参考の [37Q 回路](debt/extra37.kmb) は CSA5 と全域等価。10.5 paid 削減、期待費用61,134.30となり不採用。公開検証器はこの参考回路には実行していない。

## 次の具体的な方程式

残った制御空間は $W=\langle 7,25,33,64,139,267,512\rangle$ （11クラスの真理値を整数で表した）。B と同様に C の中間配置を自由化し、

$$
 F_0=\langle C_{in}\rangle,\qquad
 F_{t+1}=F_t+\langle h_t v_t\rangle,\qquad
 h_t\in W,\quad v_t\in F_t,\quad C_{out}\subset F_7
$$

をまずクラス定数を法として解く余地がある。7回すべて交換にする条件は外す。この条件だけでは幅・復元・測定位相は保証できない。計画費用10.0625のため、実装時に余分に払えるのは **0.0625 paid 未満**。より大きな改善の余地は、q7 または q9 の退避と復帰を安くすること。反復の全14段に使える場合の上限が10.5であり、線によっては途中で復帰させる必要がある。全入力上の一意性は低費用な復元を保証しない。

## 再現と参照文献

Python 3.12.16、NumPy 2.3.5、KickMix 1.0.0、g++ C++17 を使用。各サブディレクトリの README に追加検査を記載。全入力検査は回転、データ、条件付き HMR、古典ビットの生存を含み、コンパクト化は形式変数による恒等性を前段の等価性に合成した。旧10積除外の証明とログは [TEN.md](base/TEN.md) と [ten_final.log](base/ten_final.log) に継承した。

~~~bash
python -m pip install -r requirements.txt
sha256sum -c SHA256SUMS
(cd base && python merge.py)
(cd signals && python gen.py && python one.py)
(cd compact && python reduce.py)
python score.py | diff - scores.json
bash verify.sh
~~~

- [Soeken, Determining the Multiplicative Complexity of Boolean Functions using SAT](https://arxiv.org/abs/2005.01778) の XOR・AND 表現を参考にした。今回の局所探索は部分空間の列挙と GF(2) 消去を使用した。
- [Khattar & Gidney, Rise of conditionally clean ancillae for efficient quantum circuit constructions](https://arxiv.org/abs/2407.17966) を参考に、条件が有効なクラスでの一致を課した。測定後の復元と符号は全域で検証した。
- [Jeon, Huang & Cai, Measurement-Based Uncomputation from an Error Correction Perspective](https://arxiv.org/abs/2609.31605) の測定位相を誤りとして扱う見方を参考にした。ここでは全測定結果で決定的に補正する。上記の探索結果や下限をこれらの論文に帰属させない。
