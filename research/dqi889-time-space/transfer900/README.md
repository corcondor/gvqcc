# 900Q DQI 測定対象移送の再現

保存済みの復元修正版 `ecc4edfd`（900Q、248,226,140命令）に、指定された測定移送を適用しました。変換位置は実KMBの2組の12 CCXで同定し、命令番号（0起算）は231,329,303と231,508,793です。公開済みの移送版 `db322b23` と非圧縮SHA-256が一致しました。移送で84命令が減り、静的paidの内訳はCCXが24減、CCZとCSWAPの差は0、幅の差は0です。 [指定された実装と実測](https://github.com/corcondor/gvqcc/blob/488d756ec782ba5074c08a4d24abee34edb92b9b/research/dqi900-paid-reduction-20261210/MEASUREMENT_TRANSFER.md)

## 同一入力でのNative再生

移送版の公式原票から、復元誤りが最初に出た256ショットのバッチをsaltごとに1つ選びました。両回路に同じ症候・公開マスク・初期測定seedを渡しました。バッチ内のショット番号は0起算です。

| salt | バッチ開始 | 復元修正版の総paid | 移送版の総paid | 復元誤りの件数 | 移送版での誤り位置 |
|---|---:|---:|---:|---:|---:|
| default | 256 | 80,857,990 | 80,851,846 | 0 → 1 | 140 |
| notebook-verification | 768 | 80,845,361 | 80,839,217 | 0 → 1 | 198 |

両バッチとも実行CCXが6,144減り、CCZとCSWAPは一致しました。差は正確に24 paid/shotです。移送版では復元に失敗した同じ2ショットで生の位相も違いました。公式集計の位相は復元成功ショットだけが対象です。補助線と公開マスクは両回路とも全ショットで一致しました。 [復元修正版の原票](receipts/restored-paired.json) · [移送版の原票](receipts/removed-writeback-paired.json)

各回路固有のSHAで入力を生成した既存の公式集計では、移送版の平均は315,795.67／315,799.53、復元誤りは21／22件、位相誤りは0／1件でした。復元修正版の平均は315,821.71／315,823.19、復元誤りは0／1件、位相誤りは両saltで0件です。各102,400ショットです。この再生で新たに測定したのは上表の512ショットずつです。いずれの回路も第一段階の889Q・各salt平均315,000未満・全誤り0を満たしません。 [各回路の公式原票](https://github.com/corcondor/gvqcc/blob/873208c99682c2981a180d2baed5120bfbc898b0/research/dqi900-paid-reduction-20261210/RESTORATION.md)

## 書き戻しとHMR補正

復元版は \(Y\) に \(Y\oplus X_{\mathrm{old}}\oplus Z\) を書き戻します。省略時に値が一致する条件は \(X_{\mathrm{old}}=Z\) です。入射フラグを \(f\)、HMR乱数を \(r\) とすると、測定対象の差による位相指数差は \(r f(Y\oplus Z)\) で、任意の \(r\) で消える条件は \(fY=fZ\) です。2条件のビットごとの恒等式をLeanで検査しました。 [Lean](Transfer.lean) · [境界での検証](https://github.com/corcondor/gvqcc/blob/873208c99682c2981a180d2baed5120bfbc898b0/research/dqi900-paid-reduction-20261210/MEASUREMENT_TRANSFER.md)

実回路では2つのCCX列の間で \(Y\) に1,245回書き込みがあり、測定境界の同じ値を共有できるかは配線ごとに検査が必要です。番号889〜899の11線はすべて使用され、q899は登録済み症候線です。単に高番の線を消す方法では幅を削れません。 [実KMBの監査原票](receipts/ecc4edfd-audit.json)

## 全KMBと再現

| 回路 | 非圧縮SHA-256 | 公開アーカイブのSHA-256 |
|---|---|---|
| ecc4edfd | `ecc4edfdc6e93298b182f330f333353a0947f9e9313ea9f51340134c7fa23cc0` | `5a851d6d785536978f4209563f9e1c87b5fd65763a1f2b35d57adfdc0e82e515` |
| db322b23 | `db322b23f47c4f4fd10dbfbd3366166e64df4407da7a1c0d55a7d860e9f265a6` | `d6828433ae2c6cb5e9acbb16e8a83a6a223900d2464ed11184f0b61fd4ef8f3d` |

[復元修正版 ecc4edfd](https://github.com/corcondor/gvqcc/releases/tag/dqi900-restoration-ecc4edfd) · [移送版 db322b23](https://github.com/corcondor/gvqcc/releases/tag/dqi900-transfer-db322b23-replay-20261211) · [再ビルドの原票](receipts/transfer-replay.kmb.json)

Python 3.12.10、NumPy 2.5.5、KickMix 1.0.0、zstandard 0.25.0で実行しました。生KMBは各約2.16 GBです。ecc4edfdの展開には512 MiBのZstandardウィンドウを許可します。以下はリポジトリ直下で実行します。

```bash
python -m pip install numpy==2.5.5 kickmix==1.0.0 zstandard==0.25.0
git fetch origin 488d756ec782ba5074c08a4d24abee34edb92b9b 873208c99682c2981a180d2baed5120bfbc898b0
R=research/dqi889-time-space/transfer900
OUT="$(mktemp -d)"
UP="873208c99682c2981a180d2baed5120bfbc898b0:research/dqi900-paid-reduction-20261210"
git show "$UP/source/base/work/guarded-uncompute/prior/verify_submission_dqi.py" > "$OUT/verifier.py"
git show "$UP/receipts/restoration/receipts.zip" > "$OUT/official.zip"
gh release download dqi900-restoration-ecc4edfd --repo corcondor/gvqcc \
    --pattern GVQCC_900Q_ecc4edfd.kmb.zst --dir "$OUT"
zstd --decompress --long=29 "$OUT/GVQCC_900Q_ecc4edfd.kmb.zst" -o "$OUT/ecc4edfd.kmb"
python "$R/audit_transfer.py" "$OUT/ecc4edfd.kmb" "$OUT/audit.json"
python "$R/rebuild_published.py" "$OUT/ecc4edfd.kmb" "$OUT/audit.json" "$OUT/db322b23.kmb.zst"
zstd --decompress "$OUT/db322b23.kmb.zst" -o "$OUT/db322b23.kmb"
sha256sum "$OUT/"*.kmb "$OUT/verifier.py"
python "$R/replay_witness.py" "$OUT/ecc4edfd.kmb" "$OUT/verifier.py" "$OUT/official.zip" "$OUT/restored.json"
python "$R/replay_witness.py" "$OUT/db322b23.kmb" "$OUT/verifier.py" "$OUT/official.zip" "$OUT/transferred.json"
lean +leanprover/lean4:v4.35.0 -DwarningAsError=true "$R/Transfer.lean"
```

検証器のSHA-256は `f14274bc0943fb9769ddb01131be6063191a15009fe1caf1d4bdd9fd25194e65` です。
