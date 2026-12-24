## Bank 1 の最初の切断に対する追加探索

Linux x86-64、BMI2、GCC、Python 3、NumPy を使う。前段と同様に `ANGLE_PARENT` を設定し、このディレクトリで実行する。

```sh
gcc -std=c99 -O3 -march=native tight_joint.c -o tight_joint
g++ -std=c++17 -O3 -march=native selmany.cpp -o selmany
g++ -std=c++17 -O3 -march=native singlewide.cpp -o singlewide
python extend.py 37 4178 2
```

引数は順に、消化済み混合ゲート数、乱数種、試行ラウンド数。先頭付近の切断に限定した探索である。既存の証拠を検査して読み込み、残る候補の中から積を一つ探す。出力の `hit` 行の末尾 2 数が制御の真理値表で、233 行の整数ビット列として表した。入力ファイルは変更しない。時間内に見つからない結果は不可能性を示さない。後段の切断では以前の切断で必要な全方向が得られたと仮定する。

`selmany.cpp` は短い行を 34 群にまとめたときの制御の差分から、積の差分に関する線形条件を解く。`extend.py` が実際の基点値への条件を組み立てる。`tight_joint.c` は以前の Chemistry の積探索に、群の基点で制御と積が等しい条件、両制御が相補的である条件を組み込んだもの。最終的な採否は Python 上で 233 行全部の積と高位空間への所属を再検査して決める。

既定の `singlewide.cpp` では左制御の群内差を $p_2$ と最初の混合積の XOR にそろえる。新しい 2 群だけでこの差が立つ。群ごとの基点値 $A_0$ を選ぶと

$$
\Delta C=(\Delta A\oplus A_0)\Delta B \oplus B_0\Delta A
$$

は $\Delta B, \Delta C$ と該当 2 群の $B_0$ について線形になり、連立方程式で候補を求められる。異なる差を試すときは第 4 引数に `selmany` を渡す。こちらは対象の差分次元と必要な増分の合計が 34 以下の切断で使う。
