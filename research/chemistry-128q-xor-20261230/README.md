# Chemistry ANGLE 128Q　順逆の検査と任意の35ビット語への XOR

**3,052 paid 版には任意入力で反例がある。** 下の3,479 paid 版は、全1,219住所で初期語を自由にしたときも正しいことを検査した。どちらも研究用。3,011 paid 版は入手できておらず、本記録ではその更新も3,000未満の達成も主張しない。Kaggle 未提出。

親は [#708 の 8efaec1](https://github.com/corcondor/gvqcc/blob/8efaec1fa58f27400a072bb17f1867dd85a69436/research/chemistry-128q-phase-20261230/Chemistry_R34_phase_128Q.zip)。各 ZIP 直下に KMB 15本と submission.npz がある。費用はローカルで公式 dfthcsos.verify を実行して得た score。paid は ANGLE の片道合計で、これらの回路では全分岐で一定。ANGLE 幅は128Q、全体は405Q。

|回路|paid|費用|反応深度|命令数|HMR|任意35ビット|
|---|---:|---:|---:|---:|---:|---|
|[#708](records/parent_default.json)|3,052|237,749,930.9604503|862|326,033|1,386|不一致|
|[係数再調整・反例検証用](Chemistry_3052_reachable_128Q.zip)|3,052|237,749,930.880534|862|326,033|1,386|不一致|
|[全入力対応](Chemistry_3479_strict_128Q.zip)|3,479|253,959,290.68988863|755|480,188|1,308|全て一致|

同じ角度表と回転木で [W と H2_I を再調整](solver/README_ja.md) し、#708 の回路を固定した比較では費用を約0.079916削減した。paid は変わらない。誤差上限までの余裕は約 $10^{-12}$ と小さく、数値環境を変えるときは再検証が必要。全入力対応版にも同じ係数を使った。こちらは #708 より427 paid 増え、費用も増加した。

## なぜ公式 PASS と反例が両立するか

配布された dfthcsos/scoreinfra/circuits.py 冒頭の XOR 写像を、許容住所 $a$ ごとに任意の35ビット初期語 $z$ について

$$
(a,z,0)\longmapsto(a,z\oplus T_{k-1}(a)\oplus T_k(a),0)
$$

と読む。$T_k$ は5個の7ビット語、$T_{-1}=0$。実際の順逆実行で各 Bank の入口に現れるのは $T_{k-1}(a)$ と $T_k(a)$ の2種類。この2種類について全ての測定結果を検査しても、ほかの初期語での正しさは決まらない。

**Bank 1、住所0、初期語 [64, 0, 0, 0, 0]** では、期待値は [94, 119, 14, 102, 104]。#708 と同一の KMB では [51, 21, 114, 9, 119] となり64回全て不一致。全入力対応版では64回全て一致した。[独立な KickMix 実験](witness.py) と [実測ログ](records/witness.log) を参照。ログの最初の2行が3,052版、後半2行が3,479版。

[domains.py](domains.py) は7ビット語の上位2ビットの XOR をタグとして、前のバッチからのタグ差5ビット全32通りと1,219住所を同時に保持する。下位6ビット×5語は独立な30変数。タグと下位6ビットから最上位ビットが一意に定まるので、全 $2^{35}$ 語を覆う。各 HMR にも新しい変数を割り当て、二元体上の多重線形多項式で量子線と位相を追跡する。全係数が0なら、当該住所とタグ差に対し全初期語・全測定履歴で差が0になる。住所、出力語、作業線、位相を照合する。定義域外の住所1,219〜2,047は調べていない。

- 3,052版の Bank 1〜14 では、各 Bank で $31\times1,219=37,789$ 個の住所とタグ差の組に出力の反例がある。Bank 0 はデータが合っても位相に反例がある。Bank 0・1・5・7・11 はタグ差0に限定しても、各住所である初期語と測定履歴に位相の不一致がある。これは全初期語が失敗するという意味ではない。
- 3,479版では15本全てで32通り全てのタグ差について1,219住所が合格。出力・作業線・位相の不一致は0。構成は [5本で1,375 paid](HEAVY_ja.md) と [10本で2,104 paid](LIGHT_ja.md) に分かれる。

## 検証原票

[exact.py](exact.py) の全履歴は各住所で指定された順逆2遷移についての結果。各版で1,219住所 × 15 Bank × 2方向の36,570遷移を検査した。公式検証は default と notebook-verification で各住所64ショット、1回78,016ショット、各版合計156,032ショット。2版とも両方 PASS。任意初期語の検査結果は右端の列に分けた。

|回路|正逆・全履歴|公式 default|公式 notebook-verification|任意初期語・全履歴|
|---|---|---|---|---|
|3,052|[PASS](records/new_exact.json)|[PASS](records/new_default.json)|[PASS](records/new_notebook.json)|[反例あり](records/new_domains.json)|
|3,479|[PASS](records/strict_exact.json)|[PASS](records/strict_default.json)|[PASS](records/strict_notebook.json)|[PASS](records/strict_domains.json)|

提出識別子は各原票の submission_sha256。配布 ZIP 自体のハッシュは [SHA256SUMS](SHA256SUMS)。[check.py](check.py) が識別子、KMB と NPZ のハッシュ、paid、幅、命令数、深度、両 salt の費用を照合する。

## 再現方法

このディレクトリで実行する。Python 3.12.16、NumPy 2.3.5、KickMix 1.0.0、Bash、unzip、GNU coreutils を使用。Python の最適化オプションは使わない。source708 は上記の親 ZIP 展開先。公式検証を再実行するときは配布版 dfthcsos も絶対パスで PYTHONPATH に含める。

~~~sh
sha256sum -c SHA256SUMS --quiet
bash replay.sh /path/to/source708
OFFICIAL=1 bash replay.sh /path/to/source708
~~~

[replay.sh](replay.sh) は親から全入力対応回路を再生成し、15本のバイト列、両 ZIP の内容と検証原票、反例を検査する。通常は同梱の公式原票との照合まで。OFFICIAL=1 で公式両 salt も再実行する。係数の再生成は別途 [solver の手順](solver/README_ja.md) を使う。

## paid 削減の探索範囲

- [同じ住所分割で非零の混合積を8本まで置換する場合](flat/README_ja.md) は、軽量10 Bank の通常列における制御の分離条件の下で、1本も減らせない。9本以上が必要で、十分性は未確認。
- [正逆2遷移で入力語を制御に使う場合](WORDS_ja.md) は、3ビット以内または同一の6ビット語に収まる337,260個のマスク空間を検査。既存の線形包に収まる新たな非線形積は見つからなかった。
- [保存済み回路の再集計](records/inventory.json) では、重複を除いた13 ZIP と展開済みファイルから、同じ角度表を使う完全な17組を照合。各 Bank の最小値を混ぜても3,052 paid。今回の2版を追加する前の集計で、未取得の回路や異なる表に対する下界ではない。

[recover.py](recover.py) は指定したプロジェクト内の ZIP、KMB、NPZ を読み取り、回路の実行 paid から候補を探す。出力には未作成のディレクトリを指定する。次の例は3,011以下の既存セットと、同じ表からの Bank 別最小値の組合せを抽出する。元のファイルを変更しない。

~~~sh
python recover.py /path/to/project --out recovered --target 3011
~~~

対象は所定のレジスタ配置、15本の angle_k_*.kmb、1,219行75列の7ビット angle_words を持つ submission.npz、および exact.py が扱える命令に限る。出力の scan.json にローカルパスと検査不能なファイルも残る。見つかった候補には別途、信頼できる角度表を指定した exact.py の --reference、domains.py の --require-all、公式両 salt による検証が必要である。
