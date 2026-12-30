# Chemistry ANGLE　測定位相の共有と有料積の置換検査

2026年12月30日。比較対象は [#707](https://github.com/corcondor/gvqcc/pull/707) と同じ15本の KMB に R34 の係数を合わせた [R34](inputs/Chemistry_3052_128Q_R34.zip)。これは R34 から分けた研究用の枝で、3,011 paid 版の検証・更新は含まない。Kaggle 未提出。

**[検証済みの16ファイル](Chemistry_R34_phase_128Q.zip)** ｜ [全測定履歴](records/new_exact.json) ｜ [公式 default](records/new_default.json) ｜ [公式 notebook-verification](records/new_notebook.json) ｜ [Bank ごとの比較](records/selection.json)

|指標|R34|本実験|
|---|---:|---:|
|実行 paid / pass、全分岐|3,052|3,052|
|公式費用|237,749,931.14651716|237,749,930.9604503|
|ANGLE 幅 / 全体幅|128 / 405|128 / 405|
|命令数|368,538|326,033|
|反応深度 / HMR|862 / 1,386|862 / 1,386|
|1 Bank の最大古典ビット数|78|78|
|W の非零係数|39,920|39,915|

- 位相補正の共有で331,375命令まで減らし、さらに X と CX の再合成で5,342命令を省いた。合計42,505件、11.53%の削減。すべての Bank で古典ビットを78本使用する。R34 で1本だった Bank は増えるが、最大数は変わらない。実行速度の向上は測定していない。
- 約0.18607の費用差は [W と H2_I の更新](solver/README_ja.md) による。角度表、回転木、paid、総 Toffoli 12,526 は維持した。error_1 は 0.01999999999899987、error_2 は 0.019999999998999974、E_gap は 3.91489800002455。誤差上限までの余裕は約 1.0e-12 のため、数値環境が変われば再検証が必要。
- 1,219住所 × 15 Bank × 正逆の36,570遷移について、HMR の結果を独立な形式変数とし、全測定履歴で出力、作業線、遷移後の位相を照合。両 salt とも住所当たり64ショット、各78,016ショットで PASS。検査した入力語は各住所の順逆の遷移で使う2通り。任意の初期35ビットに関する主張はしない。
- 提出識別子は `a248ea1fb2d1085ee0a4cf309155e66c3eca0fdad57b84a8726f954c03c989ba`。ZIP の SHA-256 は `d84f454851846225cf664996acc99138e2a9ea8c264fb885bf2eddfdea55beb5`。

## 位相をどこで共有できるか

[batch.py](batch.py) は HMR ごとに古典条件付きの Z、CZ、NEG を測定直後の量子線に引き戻す。挟まれた X と CX の正味の作用が恒等で、既に補正に使った量子線を同時に測定しない区間をまとめる。リセット後の線はゼロとして扱う。

測定結果を $b_i$、位相単項式を $m_j$ とすると、符号の指数は二元体上で

$$
\sum_i b_i\sum_j A_{ij}m_j
=\sum_j\left(\sum_i A_{ij} b_i\right)m_j .
$$

[guards.py](guards.py) は右辺の同じ古典パリティを共有する。必要なマスクをハミング距離の小さい順に訪ね、変化したビットを条件付き BIT_INVERT で積算する。差分に4回以上一緒に現れるビット対を出現回数の多い順にまとめ、再利用する。古典ビットの総数が78本に達したら新たな対を作らない。各群の測定結果は b0 から順に上書きする。前の群で使った補助ビットは必要な時に自分自身を条件に反転して消す。補正区間の命令数が減る場合だけ採用する。最新の HMR の結果を位相補正にだけ使う形式が対象。

## X と CX の再合成

[affine.py](affine.py) は非線形ゲートや測定の順序を保ち、無条件の X と CX を、依存関係を越えない範囲で前後に移す。互いに可換な層を作り、同じ命令が2回現れれば取り除く。各層で制御の集合 S と標的の集合 T の直積に当たる CX を見つける。例えば、2制御から同じ10標的へ加える20命令は、片方の制御で XOR を作り10標的に加えて元に戻す12命令にできる。一般に制御側の和を作るか標的側の基底を変えるかを選び、命令数を 2 min(|S|, |T|) + max(|S|, |T|) − 2 にする。X は定数1を制御とし、書き換えない。

書き換えた各ブロックで定数と全入力量子線を形式変数にしてアフィン変換を照合する。さらに [path_equivalence.py](tests/path_equivalence.py) では各 CCX が加える値を独立な変数とし、元の回路と改良版で後続の全 CCX の制御式と最後の全量子線の式が一致することを確認した。[各 Bank のビット数と命令の内訳](records/path.log) も記録した。

## paid の検査結果

[証明と適用範囲](AUDIT_ja.md) に記した固定配線モデルで、15 Bank 内の任意の2積309,409組すべてに2積が必要。連続8積の全2,947区間のうち2,934区間でも8積が必要。残る13区間は通常列上で制御が高位関数と低位関数の和になる場合に限り、長方形差分によって7積以下を排除した。配線や生成空間を広く変える合成は別の問題である。

|部分構成|到達点|未解決の条件|
|---|---|---|
|[Bank 0](bank0/PREFIX71_ja.md)|高位69 → 71 / 88、全住所の条件付き出力が一致|この補間では72本目が作れない。5タグ保持・出力別置きの切断で130Q以上|
|[Bank 8](bank8/MIXED8_ja.md)|例外列を3積目で動かす。全積の和を許した閉包は217次元|[単独の積の検査](bank8/SINGLE8_ja.md)で44次元から出られない。未生成29本|

両案とも実行 paid に算入していない。Bank 8 は二次式の線形包が目標を覆っても、各積を1本ずつ生成できない具体例である。

## 再実行

Linux、Python 3.12.16、NumPy 2.3.5、SciPy 1.17.0、KickMix 1.0.0 を使用。実行前に公式 dfthcsos と KickMix を import できるようにする。公式配布データ・検証器・ネイティブライブラリは含まない。Python の最適化オプションを無効にする。コマンドはこのディレクトリから、未作成の出力先を指定する。

~~~sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
sha256sum -c SHA256SUMS
unzip -q Chemistry_R34_phase_128Q.zip -d accepted
python check.py accepted records/new
python exact.py accepted > exact_replay.json
python -m dfthcsos.verify accepted --shots-per-address 64 > default_replay.json
python -m dfthcsos.verify accepted --salt notebook-verification --shots-per-address 64 > notebook_replay.json
cmp exact_replay.json records/new_exact.json
cmp default_replay.json records/new_default.json
cmp notebook_replay.json records/new_notebook.json
~~~

R34から全15 Bank を再生成し、採用した係数を組み合わせるには次を実行する。係数自体も再計算する場合は [solver](solver/README_ja.md) の出力を `--refit` に渡す。手元では15 KMB と NPZ を全てバイト照合した。係数の再計算は公式データから作ったキャッシュを再利用し、スペクトル曲率、主反復1,000回と補正300回を再実行した。

~~~sh
python rebuild.py inputs/Chemistry_3052_128Q_R34.zip reproduced --refit accepted/submission.npz
diff -qr accepted reproduced/candidate
unzip -q inputs/Chemistry_3052_128Q_R34.zip -d original
python tests/path_equivalence.py original accepted > path_replay.log
cmp path_replay.log records/path.log
~~~

別の回路との比較には親の ZIP または展開先を第1引数にする。[rebuild.py](rebuild.py) は各 Bank について全履歴の検査を通した候補を実行 paid、反応深度、命令数の順で比較し、既定では親の係数を維持する。出力先の candidate に16ファイル、直上に選択記録と検証原票を出す。入力を上書きしない。対応する形式は1,219行、75語、7ビット、15 KMB と angle_words を含む submission.npz。ZIP は直下の16ファイルとする。異なる角度表からの Bank 混合や未対応命令は拒否する。条件付き paid がある場合、採否には再実行した両 salt の費用も比較する。

~~~sh
python rebuild.py parent.zip comparison --donor Chemistry_R34_phase_128Q.zip
~~~

`--donor` は省略または複数指定可。`--exact-only` は公式検査を省く開発用であり、費用の採用判定には使わない。

~~~sh
python bank0/check71.py bank0/u71.json
python bank8/check_mixed8.py accepted/submission.npz --pure bank8/chain8.json
python bank8/single8.py accepted/submission.npz
~~~
