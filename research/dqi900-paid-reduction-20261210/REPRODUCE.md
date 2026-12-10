# 900Q全回路の再生成と検証

`source/` を作業ディレクトリにする。Python 3.12、NumPy、zstandard、KickMix 1.0.0、AVX2を使う。採点版の `submission.zip` を `base/outputs/submission.zip` に置く。ZIP内の `dqi.kmb` の非圧縮SHA-256は `1a854030307cec0b0df744ad4be285ca61dac6a7fb8ad0bdea4a8466d4f760c5`。生成器はそこから `fda70a92` を再構成し、全命令のSHA-256を照合する。入力KMBと中間KMBは物理回路のバイト列であり、検証側が事前計算した復号結果を供給することはない。

## Windowsでビルドする

`$kickmixSource` を KickMix 1.0.0 の C++ `src`、`$zig` を Zig 実行ファイルの絶対パスに設定する。Microsoft C++ Build Tools が利用可能なら `build_projector.cmd` でも `project_mask.dll` を生成できる。

```powershell
& $zig c++ -O3 -std=c++20 -target x86_64-windows-gnu -shared work/fda-paid/project_mask.cpp -o work/fda-paid/project_mask.dll
python work/fda-paid/build_native.py $kickmixSource $zig work/fda-paid/native_multichart_gray.dll
```

`stock` は標準のカウンターでビルドした Native アダプタ。旧成果物の `work/dqi-315072/native_gray.dll` か、以下の手順で元のAVX測定順に固定した全カウンター版を用意する。

```powershell
python work/fda-paid/build_native.py $kickmixSource $zig work/dqi-315072/native_gray.dll --all-counters
```

回路の実行前に両エンジンで2,097,664ビットの測定乱数を照合する。最適化した古典区間と本体の量子操作を同じNative状態で実行し、区間の切れ目で測定器やキックバック位相を初期化しない。

## 315,792 paid比較、`2f09ae73`と三座標の再現

```powershell
$reference = '../receipts/7c819f9f-paired.jsonl'
python work/fda-paid/paired_projection.py base native-compare --mode frobenius --witnesses fixtures/official-error-pairs.json --engine work/fda-paid/native_multichart_gray.dll --compare-reference $reference
python work/fda-paid/paired_projection.py base native-2f09 --mode frobenius --witnesses fixtures/official-error-pairs.json --engine work/fda-paid/native_multichart_gray.dll --official --output dqi-2f09ae73.kmb.zst
python work/fda-paid/alternate_coordinates.py base native-three --witnesses fixtures/official-error-pairs.json --reference $reference
```

`2f09ae73` の非圧縮SHA-256は `2f09ae73e50ab5418bb9febdd6e87da249af620837f37bd75c9064b8abfb748b`。圧縮版のSHA-256は `87db59a4c8de8a86280574d07017167c84ec2cf99e53d96a15e7e91a9a4b9a18`。`fda70a92` は `fda70a921ab68e0fab06348d504b0e2c4d0ed922a83bce7b894356644811ef8c` 。上の比較は `7c819f9f` 自身の既存原票を対照とし、`2f09ae73` を同じ入力・測定seedで実行する。

## 315,792 paid版の復号本体から作った900Q全回路

`$chartSource` はPR #659の再構築資料を展開した `chart_seam` の絶対パス。生成前に `seam_exact.kmb` の非圧縮SHA-256 `a2975df1f7f53303ed4001f97cc1119ec803ac61f736acf714061ee3961f8abe` と `reuse_build/parent_ledger_alias.kmb` の `a7aa01c6ec22b118ea73612180eb0bfb271d39fe9e0463e8f64d13738e66c571` を照合する。`sorts.tsv` から整列の境界を読み取り、グループ内の接続を保ってGray比較交換へ置き換える。二座標は恒等と逆数写像で、それぞれ九つの整列を使う。

```powershell
& $zig c++ -O3 -std=c++20 -target x86_64-windows-gnu work/dqi-315072/compile_chart_kmb.cpp -o work/dqi-315072/compile_chart_kmb.exe
python work/fda-paid/compact659.py base $chartSource native-659 $reference `
  --select two --witnesses fixtures/official-error-pairs.json --official
python work/fda-paid/compact659.py base $chartSource native-659 $reference `
  --select two --pack --output dqi-7c92559a.kmb.zst
```

`7c92559a` の全KMBの非圧縮SHA-256は `7c92559ac62607158deeb4c92766d4eaf6bb28001fa8a74f1c5bda6abdc986bd`。生成器のバイト列をハッシュし、同じ列をNative実行で使う。シミュレータの加速を外した512件で全量子出力・位相・paidを比較する。 [入力ファイルの出典](https://github.com/corcondor/gvqcc/pull/659)

配布する `GVQCC_900Q_7c92559a.kmb.zst` は52,937,885バイト。圧縮SHA-256は `f6e1b0b44179709ebfb8204fc9f66917395a1a7b12f7b072c9861a8104db514d`。圧縮版を再展開し、検証した全KMBの非圧縮SHA-256と一致することを照合した。 [成果物のSHA原票](receipts/compact659-selected/artifact.json)

## 315,763.57 paid版とのNative比較

`$nineEvidence` に元の `GVQCC_900Q_315778_chart_extension_source.zip` を指定する。4バッチのシードとCCX・CCZ・CSWAP・HMRの実行原票を読み、`7c92559a` を加速なしのNativeで再実行する。

```powershell
python work/fda-paid/compare_nine.py base dqi-7c92559a.kmb.zst `
  ../receipts/compact659-selected/two.log $nineEvidence nine-chart-comparison.json
```

追加の座標と条件付き費用の試作は、WindowsのC++コンパイラで `work/fda-paid/build_sampled.cmd` を起動する。`compact659.py` で `--compiler work/fda-paid/compile_chart_sampled.exe` を指定し、`--policy two --mask-paid`、`--policy two --paid-traces 2`、`--policy sample-three --sample-b 2`、`--policy sample-four --sample-a 2 --sample-b 4` をそれぞれ別の出力ディレクトリに実行する。 [試作の測定結果と導出](THEORY.md#実行費用の予測を広げた実験)

64乗Frobeniusと逆数を使った試作 `bc1a3013` は次のコマンドで再生成する。通常のコンパイラと整列を標本化できる版は、この構成で同じバイト列を生成するように既定値をそろえている。

```powershell
python work/fda-paid/compact659.py base $chartSource native-bc1a $reference `
  --select two-frobenius --historical-nine $nineEvidence --witnesses fixtures/official-error-pairs.json --official
```

## Lean 4.35.0

```powershell
lean -DwarningAsError=true work/fda-paid/Shift.lean
lean -DwarningAsError=true work/paid315778/ChartPhase.lean
lean -DwarningAsError=true work/fda-paid/NestedCarry.lean
```

元の回路の作成者は Syed Asad Ali。Apache-2.0 の [LICENSE](source/work/dqi-315072/LICENSE.txt) と [NOTICE](source/work/dqi-315072/NOTICE) を同梱する。親の復元手順はPR #659を参照する。 [原典の再現情報](https://github.com/corcondor/gvqcc/pull/659)
