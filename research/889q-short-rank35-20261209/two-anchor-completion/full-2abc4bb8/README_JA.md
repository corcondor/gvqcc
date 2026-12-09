# f8108a0e に34点からの補完を接続した全回路

この版は、SHA-256 を固定した `f8108a0e` の889量子ビット回路に、最初の34点を共有する入力の補完を組み込みます。回路 `GVQCC_889Q_f8108a0e_rank34_completion.kmb.zst` は、展開すると公式検証器が受け取る完全な KMB になります。

## 補完が有効な入力

既知点の集合は、系統射影が使う先頭70点のうち、0始まりの位置0～33です。この34点の外に誤り位置が高々1つある入力に対して、射影の位相を補正できます。全回路は既存の完全復号経路も持ちます。一般の短縮経路で未知の34点を求める処理は未実装です。

既知の34点の消去多項式を $P(X)$ とし、70症候にその係数を畳み込んで36語の残差 $R$ を作ります。外側の誤りが1点なら $r=R_1/R_0$ がその位置で、$R_0/P(r)$ は振幅に $r$ を掛けた値です。残る34語の漸化式を量子回路で検査します。誤りが高々35点の入力に対し、候補の1点との差は高々36点です。異なる非零点に対する36語のヴァンデルモンド線形系は一意なので、検査を通れば元の外側の成分と候補が一致します。

旧回路の系統射影は既知34点の位相を保存します。この版は、外側1点の真の位相と、その1点に対する系統射影の位相を加えて、旧射影の寄与だけを打ち消します。検査で0と分かった残差の量子線を作業領域として再利用します。検査が不成立の入力では位相を加えず、同じゲートを逆順に実行して元の量子線を復元します。補完経路に測定を追加していません。

もう一つの変更として、公開マスクのあらかじめ固定した6ビットがすべて0の場合に、短縮経路から既存の完全復号へ送ります。回路生成には、評価器のシードや正解を使いません。

## 再生成

展開したソース ZIP と、元の `GVQCC_889Q_f8108a0e_rebuild_and_tests.zip` を使います。C++20、Python 3.12、NumPy、zstandard を利用します。実測時は Zig 0.15.2、NumPy 2.5.5、KickMix 1.0.0 を使用しました。

```powershell
$base = "GVQCC_889Q_f8108a0e_rebuild_and_tests.zip"
zig c++ -O3 -std=c++20 -Isupport rank34_tail.cpp -o rank34_tail.exe
.\rank34_tail.exe rank34_tail.kmb
python -B full_tape.py $base rank34_tail.kmb candidate.kmb.zst build-receipt.json --rescue
lean -j 1 Rank34Completion.lean
```

`full_tape.py` は元の KMB の SHA-256、短縮分岐の条件を置く古典ビット、最後の補助ビットの消去を照合します。KMB の命令列と引数列を順に読み、該当箇所を置換して圧縮 KMB を出力します。生の巨大な KMB をディスクに展開する必要はありません。

## 全回路の検証

以下は Windows 用の再実行です。付属の実行ライブラリは、KickMix 1.0.0 の公開 C++ シミュレーターと同一の乱数初期化を使います。公式検証器の入力生成と判定は付属の `verify_submission_dqi.py` を使います。大きな KMB の入出力にはローカルの名前付きパイプを利用します。

```powershell
$base = "GVQCC_889Q_f8108a0e_rebuild_and_tests.zip"
$pin = (Get-Content -Raw build-receipt.json | ConvertFrom-Json).sha256
python -B measure.py paired base-run --tape $base --member circuit/DQI_889Q_f8108a0e.kmb.zst --sha256 f8108a0ef6f740587aa88ce6686424d97cf28399a8fa4a74080d778c697579f6
python -B measure.py stock candidate-run --tape candidate.kmb.zst --sha256 $pin
python -B measure.py candidate candidate-run --tape candidate.kmb.zst --sha256 $pin --baseline base-run
```

`stock` は標準 KickMix で KMB を読み直し、再シリアライズした SHA-256 を照合します。各 salt の先頭2バッチを採取し、`candidate` で実行した対応する4バッチと照合します。`--stock-full` を指定すると、全バッチに標準の Python バインディングを使えます。Lean の局所定理、検査ログ、全バッチの入力・測定シードとゲート数の記録を同梱しました。
