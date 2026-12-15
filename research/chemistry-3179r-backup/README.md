# Chemistry 3179R: 回路再現用の独立バックアップ

3,179.0 paid/pass・期待費用 242,550,582.105994・ANGLE 128Q／全体405Q。
このフォルダは **再生成版 3179R** の確定済み合成データと生成器です。親は [公開済み 3185](https://github.com/corcondor/gvqcc/tree/c2f97e8d4b47271f4842e6f47b794f33c96a4b26/research/chem_3185_verified)。回路ビルドで置き換えるのは Bank 0・5・7 だけです。公式両saltは各 78,016 ショット PASS。Kaggle未提出。

- 3179R 提出物SHA-256: `c6d29d81e140e4a308d9c89a20dbd808ada494fc97a930220bff0cf802fb9962`。
- 旧3179のSHA `e39b718d81bb3254bd3ffb1f188bd554cdb24c197e7b42ca35666a17538b85bf` とは別物です。旧版のバイナリは未回収。反応深さは旧版 1,577、3179R 1,584。
- データ復元・位相の独立照合は、全36,570正逆遷移・3,664,314位相係数で不一致なし。確定済み係数と生成コードからの独立再生成では、15 KMB と NPZ の **16/16 バイト一致**を確認。
- 3185版から6 paid/pass・費用227,747.03減。公開検証器の費用指標を使用しており、順位や提出スコアではありません。

## 再現

このフォルダの18個の生成データ・ソースが必要です。ランダム合成を再実行する必要はありません。

1. 固定親 [`dfthcsos_3185_verified.zip`](https://github.com/corcondor/gvqcc/blob/c2f97e8d4b47271f4842e6f47b794f33c96a4b26/research/chem_3185_verified/dfthcsos_3185_verified.zip) の ANGLE 15本と `submission.npz` を `parent/` に展開。親アーカイブのSHAは `749475aa2bdffc399fc3401f1b13fb290efa29215655e4769b6c32a1f7d024c9`。
2. 固定した [上流の補助コード](https://github.com/corcondor/gvqcc/blob/86c0abc609312096758b111f88ef4341ef098e4c/research/c45_3215_to_3200/head_search_source.zip) を `head/` に配置。ライセンスと帰属は [上流NOTICE](https://github.com/corcondor/gvqcc/blob/86c0abc609312096758b111f88ef4341ef098e4c/research/c45_3215_to_3200/NOTICE_v4.txt) と親の記載に従ってください。Python 3.12、NumPy、KickMix 1.0.0、`native_kmb.py` と公開 Chemistry verifier が必要です。
3. `PYTHONPATH=deps:verifiers:. OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B build_recovered3179_27.py` を空の出力先で実行。出力は `recovered3179/`、照合結果は `independent_checks_recovered3179.json`。元の3179ファミリーを作るスクリプトはここでは使いません。

## 実回路のZIP

[`Chemistry_3179R_dfthcsos.zip`](Chemistry_3179R_dfthcsos.zip) に **ANGLEの全15 KMBと `submission.npz`** を収録。新規解探索や検証器の再実行をせず、確定マスクから回路を再生成し、ファミリーSHAを上記の認定値に照合しました。

- 今回保存したZIP SHA-256: `aaf5aad0522fbbb35ba6fb3a701abaa141bf7a094ba58838d865f839269833f2`（1,596,125 bytes）。ZIPコンテナのハッシュは以前の保全用パッケージと異なります。
- [16ファイルのSHA-256](CIRCUIT_SHA256SUMS.txt)。ZIP展開先で `sha256sum -c CIRCUIT_SHA256SUMS.txt` で確認できます。

