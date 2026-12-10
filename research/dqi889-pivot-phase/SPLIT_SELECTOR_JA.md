# 889QのEuclid次数落ち補正

次数7で除数を変数倍した後、次数3で再び先頭係数がゼロになる入力があり、補正箇所を一つだけ保持する版では位相を間違えた。次数5以上と次数2〜4で別々に補正箇所を保持するよう変更した。各範囲で一回ずつ補正できる。次数1は定数除数にも対応する既存の末尾処理を使う。

| 回路 | 入力 | 位相誤り 516件 | 位相誤り 466件 | HMRに対する実行paid期待値 | 静的paid |
| --- | --- | ---: | ---: | ---: | ---: |
| 前版 `78c12b36` | 繰り返しパディング済みのロケータ・分子 | 174 | 158 | 284,919.5 | 288,054 |
| 次数5追加 `d74d72ab` | 前版と同じ | 160 | — | 284,896 | 286,995 |
| 次数2〜9 `f5f8f043` | 平方因子を除いたパディング済みロケータ・分子 | 116 | 108 | 283,222.5 | 283,623 |
| 次数2〜16 `14f3129a` | 平方因子を除いたパディング済みロケータ・分子 | 0 | 0 | 312,391.5 | 313,117 |

比較対象は各131,072件の支持標本で、次数列から外れた516件と466件をすべてKickMix 1.0.0で再生した。各対比較で支持、振幅、公開マスクをそろえた。正規化済み入力は前版のパディング置換直後の値に相当する。表の新規位相誤りと復元不一致は全比較で0件。通常の次数列は別の固定入力で確認し、131,072件全体の再生は行っていない。次数5追加版は別の65,536件の標本から得た次数列外242件でも85件から73件に減り、固定512件と全重み・アンカー71件では位相・復元不一致0件だった。固定512件の平均実行paidは284,893.84。

## 費用を下げた箇所

- パディングを戻すための指数ビットを、各因子全体の剰余の代わりに、その因子だけに含まれる既知の既約因子で検出する。真の支持は有限体の非零点にあり、検出に使う二次因子は有限体上で根を持たない。パディング往復の実行paid期待値は11,615.5から10,172.5に減った。既定の36パディング指数に対する6ビットの判定216件が一致した。
- 補正時に法多項式の各係数を個別にマスクする処理を減らし、2行の先頭係数をマスクして使い回す。GF(64)ノルムの複数ビットを復元するときは積を共有する。ゼロフラグを消す位相補償のANDは、その位相が必要なHMR結果でだけ作る。
- 正規化済みの全次数対応版は、一箇所だけ補正する先行版と同じ入力形式で314,022から312,391.5 paidに低下した。各期待値は実KMBの条件を検査し、独立なHMRビットの条件が付くpaid命令の実行確率を合計した。

## 検証範囲

量子幅は全版889Q。新しい二つの正規化済みKMBは、アサーションを有効にした独立C++で各64件の分子合同式、位相、全状態復元を確認した。KickMixでは各64入力を二つの測定seedで再生し、両版とも128ショットで位相・復元・補助線・マスクの不一致は0件だった。Lean 4.35.0では補正箇所を保持する4ビットのゲート座標、反転後の復元、他の補正箇所を保持する性質の3定理を確認した。

補正には除数の一つ下の係数と法多項式の定数項が非零であることが必要。同じ範囲で続けて次数が落ちる場合や、一度に二段以上落ちる場合への一般化は残る。生の70症候の入力は未接続で、公式レジスタ検査では `S0`〜`S69` の条件で停止する。公式の両saltは0ショット。全次数対応版は位相計算部品だけで285,000 paidを超える。

## 再生成

既存の `GVQCC_889Q_ScatterPivot_b7a77fa7.zip` のKMBと固定入力を比較に用いる。生成時はWindows、Python、KickMix 1.0.0、NumPy、SciPy、zstandard、Zig C++を使う。

```powershell
python -B measured_repad.py --scatter --probe-membership
python -B stream_replay.py --emit-driver --compact-scan
zig c++ -std=c++17 -O3 -g0 -I./support -Wno-unqualified-std-cast-call stream_fast.cpp -o stream_fast.exe
python -B latest_rebuild.py --tail-pivot --measured-tail --in-memory-joined --scatter-repad --probe-membership --shift-pivots 7 5 4 3 2 --mask-leading --compact-inverse --compact-scan
python -B latest_rebuild.py --tail-pivot --measured-tail --in-memory-joined --normalized-only --single-defect --local-selector --split-selector --mask-leading --compact-inverse --compact-scan --shift-pivots 9 8 7 6 5 4 3 2
python -B latest_rebuild.py --tail-pivot --measured-tail --in-memory-joined --normalized-only --single-defect --local-selector --split-selector --mask-leading --compact-inverse --compact-scan --shift-pivots 16 15 14 13 12 11 10 9 8 7 6 5 4 3 2
python -B repad_replay.py --stem shift7_5_4_3_2_lead_inv_mt_fast_probe_scatter_repad --adapter-prefix probe_scatter_ --panel paired512.bin --diagnosis phase-diagnosis.json --output probe_five_fixed.json
python -B tail_profile_audit.py --verifier support/verify_submission_dqi.py --prior shift7_4_3_2_mt_fast_scatter_repad --trial shift9_8_7_6_5_4_3_2_select_local_split_lead_inv_mt_fast_linked --trial-normalized --seed 202612111302 --samples 131072 --output split_eight_fresh.json
python -B tail_profile_audit.py --verifier support/verify_submission_dqi.py --prior shift7_4_3_2_mt_fast_scatter_repad --trial shift16_15_14_13_12_11_10_9_8_7_6_5_4_3_2_select_local_split_lead_inv_mt_fast_linked --trial-normalized --seed 202612111302 --samples 131072 --output split_all_fresh.json
lean -j 1 -DwarningAsError=true PivotSelector.lean
```

先に確認した516件を再現する場合の支持標本seedは `202612110776`。比較元の有限体と回路はSyed Asad Aliおよび上流の貢献者によるもので、同梱のLICENSEとNOTICEを参照。
