# 固定次数留数とノルム射影を再生する

Windows x64、C++20、Python 3.12、Native KickMix 1.0.0、Lean 4.35.0で検証した。KMBのシリアライズはリトルエンディアン。`upstream/` には照合した公式振幅・位相検証器と、既存のGF(4096)乗算テンソルおよびKickMix命令を出力するコードを収録した。上流の Apache-2.0 LICENSE・NOTICE を維持する。

`receipts/historical_receipts.zip` は親 `61c7713015369f36f30b464253113cb68a5405c0d5a75efe8926db049ac82f85` の既存Native原票800バッチ。これを使って公式seedを照合し、生70症候・公開マスク・正解位相を再生成する。`--include-saved-phase-failures` を指定すると、各saltの先頭1,024件に加え、過去の公式位相誤り全14,101件を検算対象に含める。

```powershell
python -m pip install kickmix==1.0.0 numpy zstandard
python -m zipfile -e receipts/historical_receipts.zip historical
python -B prepare_panel.py upstream/verify_submission_dqi.py historical replay --include-saved-phase-failures
g++ -std=c++20 -O3 residue.cpp -o residue.exe

foreach ($salt in @('default', 'notebook')) {
    .\residue.exe rank "replay/$salt-moments.bin"
    .\residue.exe phase "replay/$salt-phase.bin" "replay/$salt-cuts.bin"
}
.\residue.exe phase replay/all-weights-phase.bin

python -B native_division.py upstream/streamed_cyclic_phase.py native replay/default-cuts.bin replay/notebook-cuts.bin
lean +leanprover/lean4:v4.35.0 -j 1 -DwarningAsError=true NormProjector.lean
```

CPUの比較は全症候からロケータ・分子を得て、公開マスクの位相を計算する。物理KMBの回帰はCPUで作った因子と射影を入力とする。配布済みKMBと再生成KMBの非圧縮SHA-256は `receipts/native-division.json` で確認できる。Native実行では入力を揃え、各回路をそれぞれ2回測定した。近似回路とChemistryの数値は [結果本文](RESULT_JA.md) にある。
