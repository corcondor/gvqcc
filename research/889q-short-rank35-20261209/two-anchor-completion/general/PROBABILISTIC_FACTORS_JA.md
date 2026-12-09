# 70→68射影後のトレース分割

調査対象は、両saltで平均285,000 paid以下を実測した `2abc4bb8` の短縮経路です。今回の連分数方式は、実測費用が短縮経路の予算を超えたため、全回路への接続前に棄却しました。条件を満たす全KMBと公式採点結果は得られていません。

## 有限体の確率的因数分解

位置多項式を全4,095点で評価する代わりに、$mathrm{Tr}_{4096/2}(cX)$ と位置多項式の最大公約数で二分します。乱数で順序を選んだ12本の基底を使うと、異なる二つの根が最初の $k$ 本で同じ側に入る確率は $(2^{12-k}-1)/(2^{12}-1)$ です。12本で衝突はなくなります。各分割の厳密な割り算、根の個数、元の位置多項式と症候との一致を検査しました。[Shoupによる有限体上のトレース分割](https://shoup.net/ntb/ntb-v2_2.pdf#page=549)

| 同じ25,600入力のCPU位相計算 | 全点走査 | トレース分割 |
| --- | ---: | ---: |
| 1入力あたりの有限体乗算 | 136,046.68 | 25,011.31 |
| 1入力あたりの逆元計算 | 65.05 | 138.97 |
| 位相誤り | 0 | 0 |

`2abc4bb8` の既定と `notebook-verification` から各102,400入力を再生成し、因数分解を使ったCPU実装で位置多項式と位相の不一致は各0件でした。重み0〜35とアンカー重複を含む560入力でも各0件でした。

二次因子の係数を受け取り未知の2根を得る回路は、889Qのレジスタ配置で片道522 paidです。2通りのスケールで作った4,096入力をNativeで計算し、値、作業線、往復の復元の不一致は各0件でした。Lean 4.35.0で、正規化した二次方程式から元の根を得る局所恒等式を検査しました。

## 70→68射影と補完係数のNative実測

70症候から二点のアンカーを使って68症候を作り、連分数の34組の係数を量子線上で生成しました。二つの端点値を同次座標で運び、通常の階数35の場合に最後の一次分数を定める3係数まで進めました。入力は元の症候だけです。

固定比較、既定、notebookの入力をそれぞれ最初の256件ずつ、計768件再生しました。中間値、作業線、往復の復元は各0件の不一致でした。このうち9件に先頭係数が零で残りの症候が非零の段があり、正しい復号には一般のパデ近似へ進む処理が必要です。値の照合には零での代替規則も含みます。位置多項式の復元と位相付与は接続していません。

回路は889Q、片道996,500 paid、往復1,993,000 paidです。同じ25,600入力で短縮経路に入った3,881件だけで往復すると、ほかの処理を一切計上する前に全体平均302,141.91 paidになります。この費用は実測した往復と既存の分岐率から計算しました。

## 再現

下記はこのディレクトリを起点とするコマンドです。Windows x64、Python 3.12、KickMix 1.0.0、Zig 0.15.2を使用しました。

```powershell
zig c++ -O3 -std=c++20 -Icompletion/support general889/projected_continued_fraction.cpp -o projected_cf.exe
.projected_cf.exe projected-cf-lift.kmb 127 3125 34 --continue
python -B general889/replay_projected_cf.py projected-cf-lift.kmb projected-cf-lift-inverse.kmb projected-cf-native.json --continuation

zig c++ -O3 -std=c++20 -Icompletion/support general889/trace_quadratic.cpp -o trace_quadratic.exe
.	race_quadratic.exe trace-quadratic.kmb
python -B general889/replay_trace_quadratic.py trace-quadratic.kmb trace-quadratic-inverse.kmb trace-quadratic-native.json

zig c++ -O3 -std=c++20 general889/complete.cpp -o complete_factored.exe
# 以下の引数は README_JA.md と同じ生成先と測定ファイルを使う
python -B general889/replay_completion.py --cpu complete_factored.exe --chart chart.exe --kmb rebuilt --scratch factor-replay --scored evidence/baseline --out factor-replay/summary.json --factored-phase
```
