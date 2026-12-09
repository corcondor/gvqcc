# 889Q全回路で中間計算を共有した結果

`2abc4bb8` の短縮経路に70→68射影、未知位置の復号、34→35補完を接続した。新しい全KMB `ece5e549` では、短縮経路の有限体演算をまとめ、短縮経路の外にある相殺可能な命令も削除した。標準KickMixの再出力で展開後のSHA-256を照合した。

| 短縮経路で1回実行する処理 | `059ca0a4` の有料ゲート数 | `ece5e549` の有料ゲート数 |
| --- | ---: | ---: |
| 未知位置の多項式生成と逆計算 | 3,510,764 | 2,855,358 |
| 根の判定と位相 | 2,613,495 | 1,544,382 |
| 合計 | 6,124,259 | 4,399,740 |

多項式の積は転置Karatsuba法を使い、一つの有限体乗算の結果を複数の係数に加える。先頭係数で割る際には、ゼロを単位元に置き換える処理をまとめた。両アンカーの更新は同じ逆数を使う。係数合成では同じ条件付き係数を最初に作り、全係数で共有する。位相は6ビットのノルムの逆数と、分子に分母の共役と公開マスクを掛けた値を使って求める。

短縮経路の外では、同じ条件のもとで相殺できる10,596命令を削除した。この削除による有料ゲートの削減は0である。短縮経路で積を共有するための無償演算が増え、全KMBの命令数は318,538,936から335,864,479に増えた。同一入力25,600件で平均した実行命令数も、約7,212万から約7,421万に増えた。

## 同一入力・同一測定seedでのNative KickMix回帰

| 全KMB | 復元誤り | 位相誤り | 平均実行paid |
| --- | ---: | ---: | ---: |
| `2abc4bb8` | 0 | 1,943 | 284,749.87 |
| `059ca0a4` | 0 | 10 | 1,211,924.56 |
| `ece5e549` | 0 | 10 | 950,484.79 |

各25,600件。前版 `059ca0a4` と照合した位相ビットの不一致は0件、復元の不一致は0件。平均実行paidは21.57%減った。公開マスクの不一致は0件。強制パネル2,048件の復元誤りは0件、位相誤りは0件。

## 公式の両salt

| salt | 実行件数 | 復元誤り | 位相誤り | 平均実行paid | 公式判定 |
| --- | ---: | ---: | ---: | ---: | --- |
| 既定 | 102,400 | 0 | 52 | 972,718.74 | PASS |
| `notebook-verification` | 102,400 | 0 | 60 | 962,197.14 | PASS |

## 残る条件

試作は回路内で未知の根を判定する。連分数の途中で先頭係数がゼロになる場合の更新は未実装。平均285,000 paidと位相誤りゼロには届いていない。Leanで確認した範囲は、共有した制御積とスカラー正規化の局所恒等式である。

## 再生成

親回路 `2abc4bb8.kmb` のSHA-256は `2abc4bb871ce5c1ddf97d0ea63971e613e138728b83a52e0671f196ea409384e`。配布済みの `GVQCC_889Q_f8108a0e_rank34_completion.kmb.zst` を展開して得られる。WindowsのC++20、Python 3.12、NumPy、zstandard、KickMix 1.0.0を使用した。

```powershell
New-Item -ItemType Directory -Force parts | Out-Null
zig c++ -O3 -std=c++20 general889/commute_gate_pairs.cpp -o commute_pairs.exe
.\commute_pairs.exe 2abc4bb8.kmb parent.edits
zig c++ -O3 -std=c++20 -Icompletion/support general889/projected_phase_trial.cpp -o projected_opt.exe
.\projected_opt.exe decode parts/decode.kmb parts/undo-decode.kmb --reuse-intermediates
for ($i = 0; $i -lt 4095; $i += 128) {
    $path = 'parts/mark-{0:0000}.kmb' -f $i
    .\projected_opt.exe mark $path $i ([Math]::Min($i+128,4095)) --trace-norm
    if ($LASTEXITCODE) { throw 'trace marker generation failed' }
}
python -B general889/splice_projected_trial.py 2abc4bb8.kmb parts full.kmb.zst full-build.json --parent-edits parent.edits
$sha = (Get-Content -Raw -LiteralPath full-build.json | ConvertFrom-Json).sha256
python -B general889/audit_projected_splice.py 2abc4bb8.kmb full.kmb.zst $sha splice-audit.json --parent-edits parent.edits
python -B general889/run_projected_trial.py stock observed --tape full.kmb.zst --sha256 $sha
python -B full889/measure.py candidate observed --tape full.kmb.zst --sha256 $sha
python -B general889/run_projected_trial.py compare observed --reference evidence/baseline
```

作業容量を削減する場合は、中間KMBに `general889/pack_projected_fragment.py` を使う。オペランド列を個別に圧縮し、展開後のSHA-256を元の列と照合する。生成器は同名の `.pack` も読み込める。

生成時にもトレース係数と体の座標変換を使い回す。新しい生成コードで位相部品32個を再生成し、測定に使った部品と命令・オペランド列288本の一致を確認した。この変更で測定したKMBのSHA-256は変わらない。

```powershell
$env:LEAN_PATH = (Resolve-Path 'general889').Path
lean -j 1 -o general889/Completion.olean general889/Completion.lean
lean -j 1 -o general889/EndpointTransport.olean general889/EndpointTransport.lean
lean -j 1 -o general889/ProjectedPhase.olean general889/ProjectedPhase.lean
lean -j 1 general889/ProjectedShared.lean
```
