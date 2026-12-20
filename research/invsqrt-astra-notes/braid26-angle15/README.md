# Braid26 と ANGLE 15バンク：生成・検算コード

原回路の作成者は **Syed Asad Ali**。後続の改変・分析は corcondor/gvqcc 研究。Apache-2.0 に基づき、継承した `LICENSE.txt` と `NOTICE` を収録しています。

| 対象 | 比較 | 結果 | 採否 |
|---|---|---|---|
| Braid26（36Q） | Trade1380 | 1,380 → 1,379.994140625 paid、費用 58,603.107901 → 58,573.112664 | R22の58,487.729394に未達。研究候補 |
| 化学 ANGLE（128Q） | 旧3,142 | 640,711 → 359,573命令、深度1,788 → 1,782 | 3,142 paid・費用241,146,142.12は同額 |

Braid26は、12段のうち10か所で成り立つ $b_i\oplus c_i\oplus c_{i+1}=b_{i+2}$ を利用し、二つのパリティの位相を持ち越して重複をClifford操作へ落とします。化学は10バンクの制御パリティの保持と、残り5バンクの可逆線形変換の再合成を組み合わせています。[パリティの証明と命令対照](docs/parity_ja.md)・[角度制約](docs/angles_ja.md)・[先行研究](docs/sources_ja.md)。

## 再現

Python 3.12 と KickMix 1.0.0 を用意してください（`requirements.txt`）。親のKMB・NPZ等は手元の検証済み版を使います。このディレクトリには**コードのみ**を掲載し、非公開KMB、NPZ、積分データ、原票、全検証ログは添付していません。

### 逆平方根

`archive/dac_final/R22.kmb` に比較親を配置します。R22のSHA-256は
`71926f8cd741d8d6003c2d9598e6d8c1f826bc5c8ea3a2c23383f260390962d7`。

```sh
node docs/check_html.cjs
(cd inv26 && python braid26.py && sha256sum Braid26.kmb)
(cd inv26 && python link.py)
```

Braid26の期待SHA-256は `b0f64f1519e40b1b6350f9316a623e5ee0a2e027857b3ed49fb8ba09d7990318`。補正の局所証明は `inv26/certificate.py`。R22の全域検証と補正の局所証明を走らせるには、対応版の公式逆平方根検証器を手元から指定してください。公式検証器自体は転載していません。

### 化学

```sh
python chem/rebuild.py /path/to/original-3142/dfthcsos rebuilt
```

元の3,142版の15回路＋NPZを `chem/core/manifest26.json` と照合し、まず10バンク、次に残り5バンクを再生成します。最後に全16ファイルを `chem/final-sha256.json` と照合します。元ZIPの出力回路との比較をハッシュ比較へ変更したので、**子KMBは事前に不要**です。別途、`chem/verify/exact.py` の記号検証には手元の `reference.u8` を `chem/verify/` に置いてください。

公開前に、対話表の131,072枝、Braid26の実バイトSHA、化学15バンク＋NPZ全16ファイルの再生成SHAを独立に確認しました。公式両saltは保存済み原票と回路のSHA照合であり、今回の公開作業では再採点していません。
