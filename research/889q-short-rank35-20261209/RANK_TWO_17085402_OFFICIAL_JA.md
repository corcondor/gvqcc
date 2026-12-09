# 889Q DQI短縮デコーダー差し替えの公式検証

親 `2abc4bb8` の短縮分岐で、先頭33点の消去後に残った未知位置を最大2点まで可逆に求め、振幅・位相・逆計算を接続しました。候補の幅は889Qで、全181,885,845命令です。重み0〜35の未知支持に対する採用条件は未達です。

非圧縮SHA-256は `1708540260c05931d0a35edf911507cc100b1f99bec0b0a24788ccee3efde100`、圧縮配布物のSHA-256は `e6479748925c87393ca3fb1ac061b231e63d12b42aba226ce24d323eeab6677a`。デコーダー外の1,532,104,034バイトを親と照合し、`b217934` の分岐と命令列の一致を確認しました。 [上流の開発方針](https://github.com/corcondor/gvqcc/blob/94e9d91993dcbb7a19f0746d51850dcb4ae87a7a/AGENTS.md) · [親回路と既存の実測](https://github.com/corcondor/gvqcc/pull/678)

## 同一入力・初期測定seedの比較

Native KickMixの同一25,600件で、平均paidは284,749.87015625から284,724.40109375になりました。差は25.46906250 paid（0.00894436%減）です。位相誤りは親・候補とも1,943件、復元・補助線・公開マスクの誤りは両方で各0件です。

## 公式検証

| salt | ショット | 平均paid | 症候・補助線の復元誤り | 位相誤り | 補助線誤り | 公開マスク誤り |
|---|---:|---:|---:|---:|---:|---:|
| default | 102,400 | 284,091.02417969 | 0 | 7,903 | 0 | 0 |
| notebook-verification | 102,400 | 283,565.85488281 | 0 | 7,961 | 0 | 0 |

PR #678の既定salt・重み33の反例（レーン42）を元の入力とseedで再生した結果、復元誤りは0件、位相誤りは1件です。以前のnotebook反例（重み32、ショット59,420）の復元誤りは1件です。
重み0〜35の一般入力512件では位相誤りが28件ありました。33点を消去した後の未知位置を最大2点とした独立の512件は位相・復元とも各0件でした。

## 実装の到達範囲

33点を消去した37個の残差から、先頭4個のHankel行列式を使って根の和と積を求めます。残差の漸化式を2本の独立した一様な射影で検査します。全漸化式が偽なら受理率は最大 $4096^{-2}$ です。候補の根と振幅を求め、公開マスクの位相を付与し、演算を逆に戻します。X基底で消去した値の位相は、対応する線形項・積項で補償します。Artin–Schreier方程式は2位置用のロケータを正確に解くために使います。

未知位置が3点以上の残差には一般ロケータが必要です。同じ25,600件の位相誤りの減少は0件です。この範囲での追加の確率的整数分類と、一般の復元反例の解消が残っています。背景とする可逆EEAとChien探索は論文のII.2、II.4節を参照しました。 [Verifiable Quantum Advantage via Optimized DQI Circuits](https://arxiv.org/html/2510.10967v1#S2)

## 再現

Windows x64のVisual Studio C++20環境、Python 3.12、NumPy、SciPy、zstandard、KickMix 1.0.0を使います。再現ZIPには使用したNativeアダプター、公式評価器、親・候補の原票とLeanの記録が入っています。以下の `$parent` は公開配布の `GVQCC_889Q_2abc4bb8.kmb.zst` です。 [親KMB](https://github.com/corcondor/gvqcc/releases/download/dqi889-rank-completion-20261209/GVQCC_889Q_2abc4bb8.kmb.zst)

```powershell
$parent = 'GVQCC_889Q_2abc4bb8.kmb.zst'
$pin = '1708540260c05931d0a35edf911507cc100b1f99bec0b0a24788ccee3efde100'
$source = 'work/restart/source'
$out = 'replay'
cl /nologo /O2 /std:c++20 /EHsc "/I$source/support" "/Fe:rank-two.exe" "$source/rank_two_short.cpp"
.\rank-two.exe rank-two-short.kmb
python -B "$source/splice_2abc.py" $parent rank-two-short.kmb rank-two-full.kmb.zst --decoder-only --expected-sha256 $pin
python -B "$source/runtime/measure.py" stock $out --tape rank-two-full.kmb.zst --sha256 $pin
python -B "$source/runtime/measure.py" candidate $out --tape rank-two-full.kmb.zst --sha256 $pin --workers 4
python -B work/compare_runs.py work/restart/parent-native $out "$out/paid-comparison.json"
python -B "$source/crt_weight_replay.py" rank-two-full.kmb.zst $pin $out --rank-two --witness work/restart/notebook-failure-seeds.json
elan run leanprover/lean4:v4.35.0 lean "$source/RankTwoShort.lean"
```

公式両saltの原票、生成器、Lean 4.35.0 の出力を再現ZIPに保存しました。配布物のSHA-256をGitHubの値と照合しました。 [研究用KMB](https://github.com/corcondor/gvqcc/releases/download/dqi889-rank-completion-20261209/GVQCC_889Q_17085402_RESEARCH_ONLY.kmb.zst) · [生成器と検証原票](https://github.com/corcondor/gvqcc/releases/download/dqi889-rank-completion-20261209/GVQCC_889Q_17085402_reproduction.zip) · [SHA-256](https://github.com/corcondor/gvqcc/releases/download/dqi889-rank-completion-20261209/GVQCC_889Q_17085402_SHA256SUMS.txt)
