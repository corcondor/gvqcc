# 889Q全回路 `44a3afe9` の分岐変更

基準は889Qの `2abc4bb8`。短縮経路の入口で公開マスクの固定8ビットを検査し、すべて零なら同じ回路にある完全復号経路に進む。独立一様な8ビットに対する確率は1/256で、実際の昇格率には短縮経路が選ばれる条件が掛かる。生成した回路は889量子ビット、220,481古典ビット、179,493,568命令。

展開後SHA-256は `44a3afe99773274e49f91705580f0f969d02e11d95738f0fc946c16ec77d4079`。基準のSHA-256は `2abc4bb871ce5c1ddf97d0ea63971e613e138728b83a52e0671f196ea409384e`。[基準KMB](https://github.com/corcondor/gvqcc/releases/download/dqi889-rank-completion-20261209/GVQCC_889Q_2abc4bb8.kmb.zst)

```powershell
python general889/route_285k.py GVQCC_889Q_2abc4bb8.kmb.zst GVQCC_889Q_44a3afe9.kmb.zst
```

同一入力と初期測定seedのNative KickMix回帰25,600件では、位相誤りは1,943件から1,939件になった。修正4件、新規誤り0件。復元・作業線・公開マスクの誤りは両回路とも0件。候補の平均実行paidは284,889.84。強制例2,048件では位相誤り26件が残った。

修正した4件の重みは27、30、32、33。独立の有限体復号で70症候を再構成し、真の位置がすべて先頭34位置の外にあることと、変更後の位相が正解に一致することを確認した。記録は `receipts/fixed-independent.json` にある。

Python 3.12、NumPy、zstandard、Windows x64のKickMix 1.0.0を使用した。`candidate` は固定回帰と公式両saltを実行する。`baseline/` に同じ入力と測定seedを `2abc4bb8` で実行した原票を収録した。

```powershell
$pin = '44a3afe99773274e49f91705580f0f969d02e11d95738f0fc946c16ec77d4079'
$tape = 'GVQCC_889Q_44a3afe9.kmb.zst'
python full889/measure.py stock replay --tape $tape --sha256 $pin
python full889/measure.py candidate replay --tape $tape --sha256 $pin
python general889/compare_route.py baseline replay replay/comparison.json
```

## 公式検証器の両salt

| salt | 件数 | 復元誤り | 位相誤り | 平均実行paid | 判定 |
| --- | ---: | ---: | ---: | ---: | --- |
| 既定 | 102,400 | 0 | 7,871 | 284,069.14 | FAIL |
| notebook-verification | 102,400 | 1 | 7,776 | 284,740.52 | FAIL |

各saltについて先頭2バッチを標準KickMixで実行し、全件を実行したNative C++アダプタとシード、誤り、ゲート統計を照合した。再構築スクリプトを別途実行し、展開後の完全SHA-256が一致した。Lean 4.35.0で分岐の4定理を検査した。

配布用圧縮KMBのSHA-256は `654b6cef7cc96d46edd128e80f0be9fb0cbd4791743dcdca9dab2903544ba868`。

## 残る復元反例

notebook-verification のshot 59,288は重み28。元の入力と測定seedで256件のバッチを再実行すると、基準の2abc4bb8と候補の44a3afe9は、同じレーンで症候復元に失敗した。報告書の階数34→35 CPU実装に同じ70症候と公開マスクを与えた検査では、ロケータの不一致と位相誤りは0件。独立した根・振幅の走査でも元の70症候を再構成できた。[反例の再生記録](44a3afe9-notebook-value-witness.json)

[実KMB](https://github.com/corcondor/gvqcc/releases/download/dqi889-rank-completion-20261209/GVQCC_889Q_44a3afe9.kmb.zst) · [再構築コード・Lean・全800バッチの原票](https://github.com/corcondor/gvqcc/releases/download/dqi889-rank-completion-20261209/GVQCC_889Q_44a3afe9_rebuild_and_receipts.zip)
