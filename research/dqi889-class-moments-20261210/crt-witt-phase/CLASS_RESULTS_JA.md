# 889Q短縮経路の類別モーメント

親 `2abc4bb8` の短縮分岐 `b217934` に、70症候から類別モーメントを作る6ビット方式を接続した。生成した全回路は `8e5ffeec3277fffa39c74816a3e3b21927cefa91e342074248cd9434e01e09c3`、889量子ビット、429,704,882命令。分岐内の命令を差し替え、前後の命令とオペランド1,532,104,034バイトの一致を照合した。[親KMBの公開リリース](https://github.com/corcondor/gvqcc/releases/tag/dqi889-rank-completion-20261209)

## 全回路の同一入力比較

Native KickMix 1.0.0で25,600件の入力ハッシュ、入力seed、初期測定seedを照合した。

| 回路 | 平均paid | 位相誤り | 復元誤り |
|---|---:|---:|---:|
| `2abc4bb8` | 284,749.87015625 | 1,943 | 0 |
| `8e5ffeec` | 1,782,284.19515625 | 0 | 0 |

**1,497,534.325 paid増加、525.91220645%増。** 補助線と公開マスクの誤りは両回路とも0件。原票は `class-native/comparison.json` と両回路の `paired.jsonl` にある。

## 公式評価器の実行結果

`8e5ffeec` のSHAから生成した各102,400件をNative KickMixで実行した。KickMix標準の再直列化で得たSHA-256は非圧縮KMBと一致した。各saltの先頭2バッチで、KickMix標準版とNative実行のゲート統計と誤り件数が一致した。

| salt | 件数 | 平均paid | 位相誤り | 復元誤り |
|---|---:|---:|---:|---:|
| 既定 | 102,400 | 1,807,376.66921875 | 0 | 1 |
| `notebook-verification` | 102,400 | 1,798,888.73823242 | 0 | 0 |

補助線と公開マスクの誤りは両saltで0件。既定saltの復元失敗は、0始まりのショット61,932で通常経路に入った重み27。両saltで平均285,000 paid以下という条件と、既定saltの復元誤り0件という条件が未達。全800バッチの原票は `class-native/default.jsonl` と `class-native/notebook.jsonl` にある。

短縮経路を通る重み0〜35と先頭ゼロ長の631組、および類内の根の個数0〜7を含む256件では位相・復元とも0件。保存済みの重み33の反例は位相・復元が一致した。保存済みの通常経路の重み32の2件は、それぞれ元の初期測定seedで復元と生の位相が不一致だった。原票は `class-native/weights-and-witnesses.json` にある。

## 類別モーメントの回路

連分数で症候を (N(z)/D(z)) に変換する。GF(4096) の非零要素を7点ずつ585類に分け、各類で (N,D,D') を評価する。(D(r)=0) の点に対して (a=N(r)/D'(r)) を使い、(M_k=\sum_r a r^k) を (k=0,1,2) について作る。根が4点以上の類は補集合のモーメントを作り、類全体の位相と補集合の位相のXORを取る。根の集合を6ビットに符号化し、3本のモーメントで公開マスク位相を求めてから、症候と補助線を逆計算する。

短縮分岐の静的内訳は、分数変換と逆変換6,012,024、振幅の正規化と逆計算3,759,210、根判定と消去85,995、モーメント生成と消去49,140、類別位相41,535。全4,095点の振幅正規化と分数変換が費用を占める。内訳は静的な命令数であり、1ショットあたりの平均は比較表の実測による。

`ClassMoments.lean` は6ビットで3点以下を区別できること、補集合でも6ビットの値が一致すること、4点以上を検出する多数決回路を全128通りで検査する。

## 重み32の通常経路

保存した重み32の2入力を既存の通常経路で追跡した。HMRを0に固定した診断では、位相走査の前に消去した12ビット語と、走査後の位相補正式に最初の不一致が見つかった。通常経路の診断KMB `fcd90b54` での0始まりの消去命令範囲は69,404,654–69,404,665。対照とした別の重み32入力では、直接追跡した測定補正式に不一致はなかった。

逆計算側の命令100,416,453–100,416,464で消す別の12ビット語にも不一致がある。保存済みの重み32の2件と、今回の既定saltで新たに観測した重み27の1件で、いずれも最後の消去命令までに元の入力と誤った出力が同じ内部状態に合流した。診断は測定を固定した計算基底トレースで、公式実測とは独立している。

最後の測定消去を対応する積のXORに置き換える診断では、内部状態の合流は0件。重み32の2件で症候が432ビットと421ビット誤った。診断原票は `ordinary-native/trace-xor.jsonl` にある。

## 再現

Windows x64、Python 3.12、Zig、KickMix 1.0.0、NumPy、SciPy、zstandardを使う。公開リリースの `GVQCC_889Q_2abc4bb8.kmb.zst` と展開したソースを同じディレクトリに置く。 [公開リリース](https://github.com/corcondor/gvqcc/releases/tag/dqi889-rank-completion-20261209)

```powershell
zig c++ -O3 -std=c++20 -I source/support crt-witt-phase/class_moments.cpp -o class_moments.exe
$parent = '.\GVQCC_889Q_2abc4bb8.kmb.zst'
$candidate = '.\class_moments.kmb.zst'
$logs = '.\class-run'
python -B crt-witt-phase/full_hmr.py prepare $parent .\class_moments.exe $logs --raw-out $candidate
python -B crt-witt-phase/audit_splice.py $parent $candidate $logs
python -B crt-witt-phase/full_hmr.py candidate $parent .\class_moments.exe $logs --image $candidate --workers 8
$pin = (Get-Content "$logs/build.json" | ConvertFrom-Json).sha256
python -B crt-witt-phase/class_replay.py $candidate $pin $parent "$logs/weights-and-witnesses.json" rank-two-native/singular-and-pr678.json crt-witt-phase/class-native/weight32-cases.json
python -B compare_runs.py parent-native $logs "$logs/comparison.json"
lean +leanprover/lean4:v4.35.0 crt-witt-phase/ClassMoments.lean
```

途中の公式検証を再開する場合は、同じ候補とログディレクトリを指定し、`candidate` に `--resume-official` を追加する。

重み32の古い反例の初期測定seedは `notebook-failure-seeds.json` に保存されている。同じ入力seedを照合し、再生用の `weight32-cases.json` に記録した。

通常経路の診断は `fcd90b54` の展開済みKMBを用いて再生できる。

```powershell
zig c++ -O3 -std=c++20 -I . source/trace_restore_collapse.cpp -o restore_trace.exe
.\restore_trace.exe .\fcd90b54.kmb --audit-debts crt-witt-phase/ordinary-native/witness-203.bin crt-witt-phase/ordinary-native/witness-28.bin crt-witt-phase/ordinary-native/control.bin
```
