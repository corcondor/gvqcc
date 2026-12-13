# 再現手順と成果物

## InvSqrt

[ZIP](artifacts/InvSqrt36_1419_9375_research.zip) には親KMB、生成器、新KMB、公開Verifierを含みます。WindowsではPython 3.12とKickMix、NumPyを使いました。`bridge/build_threshold.py` は同じ古典分岐の確率と命令集合から同じKMBを生成します。以下はZIPを展開したディレクトリで実行します。

~~~powershell
$env:PYTHONPATH=(Resolve-Path ./base).Path
python ./bridge/build_threshold.py ./base/InvSqrt36_paid.kmb ./rebuilt.kmb
Get-FileHash ./rebuilt.kmb -Algorithm SHA256
python ./base/verify_submission_invsqrt.py ./rebuilt.kmb --shots-per-x 1 --max-workers 1
python ./base/verify_submission_invsqrt.py ./rebuilt.kmb --shots-per-x 1 --max-workers 1 --salt notebook
~~~

KMBの期待SHA-256は `30ef11ff868771c6f6e6c64f2165872b24e577c4286e427c56f2d3cb182b85d8` です。生成器のJSONにあるVerifierのパスは元の作業ディレクトリに依存します。展開先でVerifierのハッシュが空になる場合は、`Get-FileHash ./base/verify_submission_invsqrt.py` で直接照合できます。固定したVerifierのSHA-256は `ddef520dec6b68d1cf0a6f328ddd36d79eb84570b9192cf3f7acaf073f06733a` です。

公開した1回検査では [Windows用アダプター](evidence/invsqrt/support/verify_cached.py) を使用しました。基準位相と許容値の整数配列を一度だけ作り、各プロセスでメモリマップします。入力集合、シードの生成、誤差判定、スコア計算は固定したVerifierを使います。アダプターには`cloudpickle`が必要です。PowerShellのプロセスを増やしてメモリ不足になった初回の実行は、判定原票に含めていません。

~~~powershell
$env:INVSQRT_REFERENCE_CACHE=Join-Path (Get-Location) 'reference-cache'
python ./verify_cached.py --prepare-cache
python ./verify_cached.py ./rebuilt.kmb --shots-per-x 1 --batch-size 5376 --max-workers 3
python ./verify_cached.py ./rebuilt.kmb --shots-per-x 1 --batch-size 5376 --max-workers 3 --salt notebook
~~~

アダプターのコマンド例では `verify_cached.py` をZIPを展開したディレクトリにコピーしています。各64回を測るときは `--shots-per-x 64` を使い、出力のSHAと`verified_shots=200540928`を照合します。

[InvSqrtの算術・位相探索コードと原票](evidence/invsqrt) を公開しています。追加の失敗探索を再現するときは、`evidence/invsqrt/support` も `PYTHONPATH` に追加してください。32角の移植テストは、[固定コミットのdonor32](https://github.com/corcondor/gvqcc/tree/16377997077c5947b983e9dd41b97df044b674f8/research/invsqrt32-measured-parity-20261212) の整数証明と比較しています。サンプル探索は候補生成として扱い、原票にある厳密検査や適用範囲を併せて確認してください。

## Chemistry

[実KMBと横断合成のZIP](artifacts/GVQCC_Chemistry_3185_cross_layer.zip) には、親から第2バンクだけを交換した `dfthcsos/`、追加の各KMB、生成器、親SHA、公式原票があります。各バンクには合法1,219アドレスの正逆2,438遷移の検査を行いました。公式の統合検証では各アドレス64ショットです。

~~~powershell
$env:PYTHONPATH='work/chemistry13;work/chemistry-3185;work/chemistry-3185-absorb;work/chemistry-3185-wide'
python work/chemistry-3185-wide/cache_to_exit.py --pairs 5
python work/chemistry-3185-wide/resynthesize.py 4778
python work/chemistry-3185-wide/resynthesize.py 4778 4859 4945 5032 5110
python work/chemistry-3185-wide/cohort.py
~~~

公開Verifierのディレクトリにある `verify.py` とFCIDUMPを使い、必要なときに `python verify.py dfthcsos --shots-per-address 64` と `python verify.py dfthcsos --shots-per-address 64 --salt notebook-verification` を実行します。角度テーブルの親はアーカイブ内の `parent-pin.json` で固定しました。

[最新の複数層合成のZIP](artifacts/GVQCC_Chemistry_nested_cut.zip) には、キャッシュを省いた事例の再現入力、SATのコード、原票があります。Python-SATのCaDiCaLと、積の線形検査に使用するGCCが必要です。最新の支持検査と探索上限の原票は [複数層合成の追加資料](evidence/chemistry/nested) にも保存しました。[詳細な再現コマンド](evidence/chemistry/nested/README.md)

## 原票の読み方

`PASS` は原票に示されたKMB、入力集合、salt、ショット数に対する判定です。`None` や候補0はそのモデルまたはサンプル結果です。`UNSAT` は明記した変数・制約の範囲で解が存在しないことを示します。`conflict-budget` や `timeout` は途中終了です。全部の再設計が不可能だったという意味には使いません。

公開時に保存した全ファイルのSHA-256は [SHA256SUMS](SHA256SUMS) にあります。圧縮ファイルのハッシュと、中のKMBのハッシュを別々に照合してください。
