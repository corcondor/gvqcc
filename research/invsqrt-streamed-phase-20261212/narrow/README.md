# 34量子ビットの全域版

[実回路](invsqrt.kmb) は生の22ビット入力を正規化し、128通りの係数アドレスを回路内で選び、最終積を保持せず位相を加え、入力と作業線を復元する。[直前の全域版](../carry/README.md)から任意角回転は926→914、paidは3,707→3,518、費用は396,368.28→362,333.08。全3,133,452入力を各1ショットで検査した[公開Verifier原票](receipts/one.json)と[全入力の独立検査](receipts/audit.json)を収録した。競技用の既存回路の費用には届かない。Kaggle未提出。

- 正規化後の残差を D、指数シフトを s とすると 2^(2s) が D を割り切る。u=floor(s/2) が正のとき、D の下位4ビットはゼロになる。読み出し時にこの領域を使い、指数上位の2線を一時的にゼロにできる。二次項の D<<u では下位5uビットがゼロとなる。計算する項と重ならない退避先を選んでまとめて処理する。
- 一次項の4桁シフトは添字を4で割った余りごとに処理し、最上位に伸びる桁には1線だけ使う。定数項は偶奇に分け、同時に1にならない積をXORでまとめる。二次項では到達可能な指数に応じて低位の項を追加で打ち切り、これを含む算術に対して全128行の係数を再探索した。
- 係数表では3変数側の基底を作り、もう一方の単項式を木の帰り順に処理する。まだ生きている祖先の積との線形従属をGF(2)上で解き、複数の出力が同じ積を共有する。実際の命令数は13,404→14,009に増える。[区間別の費用](receipts/cost.json)を参照。

このディレクトリで親フォルダを PYTHONPATH に追加し、親の requirements.txt を導入して再生成できる。

```bash
export PYTHONPATH="..:${PYTHONPATH:-}"
g++ -O3 -std=c++17 p.cpp -o /tmp/fit34
/tmp/fit34 30 18 10 38 40 40 2 3 3 3 >/tmp/tab34.json
cmp coefficients.json /tmp/tab34.json
python narrow.py 30 18 10 38 40 40 coefficients.json /tmp/replica.kmb
cmp invsqrt.kmb /tmp/replica.kmb
python ../audit.py /tmp/replica.kmb
python profile_narrow.py
```
