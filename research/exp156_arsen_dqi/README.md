# exp-156 の Arsen DQI 回路

Arsen Zakaryan の公開済み900量子ビット回路を、EigenOS Quantum の公開データセットから取得した。このブランチには公開時の XZ バイト列、SHA-256 の検査コード、比較の原票が入っている。Arsen 本人の Apache-2.0 配布物から、親KMB `6f78ecdd…` に対してこのバイト列を生成する修正コードも取得した。 [exp-156](https://github.com/Acceleratorer/quantum-circuit-compilation-clean/blob/dd623ca08335c85a757d6db22a605ae172adaa76/experiments/exp-156/README.md) · [配布元](https://www.kaggle.com/datasets/nicks037/eigenos-quantum-vqcc-our-own-build) · [別配布](https://www.kaggle.com/datasets/nicks037/eigenos-quantum-vqcc-our-own-build-variant)

| ファイル | バイト数 | SHA-256 |
| --- | ---: | --- |
| `dqi.kmb.xz` | 43,176,692 | `0cc8e2f7185ad762ee7b03f968979910c0f8af120272e39ad3d573bac0362dc4` |
| 展開後 `dqi.kmb` | 617,641,532 | `6faebf1cc1f0920ca413b59d484f61d7ef281cde4e4cc135765663842e9d177d` |

`python verify_artifact.py` で両方のハッシュを検証できる。検証中の展開はメモリ上を通過し、KMB を取り出す場合は `xz -dk dqi.kmb.xz` を実行する。配布元が記載する Apache-2.0 の条件、著作権表示、原作者のクレジットは `LICENSE`、`UPSTREAM-LICENSE.txt`、`UPSTREAM-PROVENANCE.txt` を参照。

Native KickMix 1.0.0 の同一2,048入力・同一測定シードの比較で、平均 **316,106.334473 paid/shot**、値・採点位相ともエラー0。現行900Qは同条件で315,850.384277 paid/shot。回路の命令数は69,782,187、静的 paid は318,961。強制256入力では値エラー102件、採点位相エラー5件。現行では同じパネルでそれぞれ85件、2件だった。実測原票は `matched-native.json`。

上流 exp-156 の公式検証記録では費用 **305,032,539,778.14545**、値・位相エラー0。現行の保存済み `notebook-verification` の費用は304,766,231,840.9175。ここにある実行原票の2,048入力は、公式102,400ショットの再実行とは別の検査。 [exp-156 公式検証原票](https://github.com/Acceleratorer/quantum-circuit-compilation-clean/blob/dd623ca08335c85a757d6db22a605ae172adaa76/evals/2026-12-05-exp156-arsen-dqi-replacement.json)

## Arsen 本人の回路変換コード

`python upstream/dqi_zero16_repaired_s21.py parent.kmb rebuilt.kmb` で元と同じ変換を実行できる。入力の親KMBは `6f78ecdd636051d4d2dd8f24aaece1d454eb220aaf0df2c1d64c3d96fe22081d`、出力は `6faebf1c…`。位置16で CCX を CX に変え、コピーした補助線の測定位相補償を8か所 CZ から Z に直す。これは既成の親KMBを入力に取る変換で、親の生シンドローム復号器を生成する工程は別にある。 [Arsen のソース配布](https://www.kaggle.com/datasets/arsen123/qcc-hash-pinned-verification-harness) · [親回路の公表元](https://www.kaggle.com/code/goodpjw2008/qcc-dqi-zero-test-cuts-lb-33-17067)

Arsen の同一入力409,600ショットでは、親に対して1 paid/shot削減し、両回路共通の4件の誤りが残った。位相補償の8通りの真理値検査は付属の `mbuc_certificate_s21.py` で再現できる。
