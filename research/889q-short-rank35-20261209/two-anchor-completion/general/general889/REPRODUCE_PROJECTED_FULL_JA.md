# 889Q全KMBの再生成と検証

この実験では `2abc4bb8` の短縮経路だけを置換する。共通の入口で70症候をアンカー127、3125を使って68症候へ射影し、可逆連分数で未知支持の分子・分母を求める。2端点の条件で次数35まで補完し、公開マスクの位相を付けて、逆計算で症候と作業線を戻す。

`8866aae9` は根候補の直接評価を使う。後続版は、公開のトレースビットで定まる部分集合ごとに、分母を消滅多項式の3乗、分子を2乗で割った剰余を回路内で運ぶ。葉で未知の根とその振幅を得る。分割後の計算領域は上位係数を保持して可逆に更新する。空の部分木も通るため、演算量は実際の根の個数には比例しない。CPU版の多項式GCDを用いる分割とは回路構成が異なる。

正規形の途中で先頭係数がゼロかつ非ゼロの残りがある場合に必要なパデ近似の更新は未実装。Leanの定理は端点輸送、根でのHasse係数、留数、位相用補助線の局所恒等式を対象とする。

## 親KMBを用意する

展開後の親KMBの SHA-256 は `2abc4bb871ce5c1ddf97d0ea63971e613e138728b83a52e0671f196ea409384e`。生成器はこの値、短縮経路の条件ビット、経路の開始位置・終了位置を照合する。保管済みの `GVQCC_889Q_f8108a0e_rank34_completion.kmb.zst` は展開後にこのSHAと一致する。圧縮ファイルを `2abc4bb8.kmb.zst` として作業場所に置き、以下のように展開する。

```powershell
python -c "import shutil,zstandard as z; a=open('2abc4bb8.kmb.zst','rb'); b=open('2abc4bb8.kmb','xb'); shutil.copyfileobj(z.ZstdDecompressor().stream_reader(a),b)"
(Get-FileHash -Algorithm SHA256 -LiteralPath '2abc4bb8.kmb').Hash
```

## Windowsで全回路を生成する

C++20、Python 3.12、NumPy、zstandard、KickMix 1.0.0を使用する。作業場所には数GBの空きが必要。

```powershell
zig c++ -O3 -std=c++20 -Icompletion/support general889/projected_phase_trial.cpp -o projected_phase_trial.exe

$parts = 'trace-remainder-parts'
New-Item -ItemType Directory -Force -Path $parts | Out-Null
.\projected_phase_trial.exe decode "$parts/decode.kmb" "$parts/undo-decode.kmb" --tower-scale
if ($LASTEXITCODE) { throw 'decode generation failed' }
for ($i = 0; $i -lt 4095; $i += 128) {
    $end = [Math]::Min($i + 128, 4095)
    $marker = Join-Path $parts ('mark-{0:0000}.kmb' -f $i)
    .\projected_phase_trial.exe mark $marker $i $end --trace-remainders
    if ($LASTEXITCODE) { throw 'marker generation failed' }
}
python -B general889/splice_projected_trial.py 2abc4bb8.kmb $parts complete.kmb.zst full-build.json
```

`8866aae9` を再生成する場合は、別の空の部品ディレクトリを使い、`decode` の `--tower-scale` と `mark` の `--trace-remainders` を外す。

## 同一入力と公式両salt

`measure.py` は全KMBをNative KickMix C++シミュレーターで実行する。回帰パネルは既存の共通入力 `f8108a0e` のseed列を使い、同じ各バッチの症候、公開マスク、サンプルseed、初期測定seedを `2abc4bb8` と全回路試作で照合する。公式入力は試作KMB自身のSHA-256を使う。公式採点スクリプトの入力生成、位相判定、有料ゲート計数を使用し、両saltについて標準Pythonバインディングで採った先頭2バッチとも照合する。

```powershell
$sha = (Get-Content -Raw -LiteralPath 'full-build.json' | ConvertFrom-Json).sha256
$parent = '2abc4bb871ce5c1ddf97d0ea63971e613e138728b83a52e0671f196ea409384e'
python -B general889/audit_projected_splice.py 2abc4bb8.kmb complete.kmb.zst $sha splice-audit.json
python -B full889/measure.py paired baseline --tape 2abc4bb8.kmb --sha256 $parent
python -B general889/run_projected_trial.py stock observed --tape complete.kmb.zst --sha256 $sha
python -B full889/measure.py candidate observed --tape complete.kmb.zst --sha256 $sha
python -B general889/run_projected_trial.py compare observed --reference baseline
```

`stock.json` は、標準KickMixが受け取った生KMBのSHAと、再シリアライズの成否を記録する。ホストで巨大KMBを再書き出せない場合は読み込み時に照合したSHAを渡し、その制約を記録する。

```powershell
$env:LEAN_PATH = (Resolve-Path 'general889').Path
lean -j 1 -o general889/Completion.olean general889/Completion.lean
lean -j 1 -o general889/EndpointTransport.olean general889/EndpointTransport.lean
lean -j 1 general889/ProjectedPhase.lean
```
