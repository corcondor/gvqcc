# InvSqrt 1,421.9375 paid 提出版からの再現・最適化引き継ぎ

このDraft PRはMythosに渡す技術資料。新しい採点結果や改善回路の提出ではない。**入口は `parent.kmb`、SHA-256 `b1bf192354e906b5f4dde5d3efb1f5baa58fedd314f9613e65c832739cefe183`。** #59769108 / 33.77725、費用の比較基準は約59,729.52。

## このPRのファイル

| ファイル | 内容 |
|---|---|
| [MYTHOS_PROMPT_JA.md](MYTHOS_PROMPT_JA.md) | そのまま渡す依頼文と採用条件 |
| [EVIDENCE_JA.md](EVIDENCE_JA.md) | 別セッションの実験・反例・試していない範囲・公知のファイル位置 |
| [rebuild_parent.sh](rebuild_parent.sh) | 固定コミットから親を復元し、SHAが違えば停止 |
| `research_evidence.zip.b64` | 査読用の研究ソースと検証原票を収めたBase64 ZIP。Kaggle提出ZIPではない |

親KMBはもともと以下の上流で差分保存されている。GitHubのリポジトリに既存の `parent.kmb` があるという意味ではない。手元で上流のGitHubファイルから実際に再構成し、提出用と同じSHAに一致することを確認済み。

```bash
bash rebuild_parent.sh ./invsqrt-verified-work
base64 -d research_evidence.zip.b64 > research_evidence.zip
printf '%s  %s\n' '362c78b1be516bd78d1883c5e3bc2bc1ef59812b096732698d276c8083cf4380' research_evidence.zip | sha256sum -c -
unzip -q research_evidence.zip -d evidence
# 親の実体: ./invsqrt-verified-work/parent.kmb
# 公式検証器: ./invsqrt-verified-work/verify_submission_invsqrt.py
# 原票: ./evidence/baseline/results/ ではなく ./evidence/baseline/paid_{default,notebook}.json
# 5積コード: ./evidence/joint5/
# 末尾15入力のコード: ./evidence/suffix15/
```

復元には Python 3.12近傍とNumPy、検証にはKickMix 1.0.0を使用。既に固定コミットをローカルに展開していれば `GVQCC_SOURCE_DIR=/path/to/tree bash rebuild_parent.sh ./invsqrt-verified-work` でネットワークなしに復元できる。CLI経由のファイル取得が必要な場合はGitHubの `gh`（当該repoへの正規アクセス）を使う。ライセンスと帰属は復元先および原票ZIPのbaselineに同梱。

## 上流の場所（すべて同じ固定コミット）

- [親の復元関数](https://github.com/corcondor/gvqcc/blob/6c870e02012b6e41e44fdfa7d2b4cdb974cd7194/research/invsqrt-multires-phase-20261213/coarse.py)
- [親の差分データ](https://github.com/corcondor/gvqcc/blob/6c870e02012b6e41e44fdfa7d2b4cdb974cd7194/research/invsqrt-multires-phase-20261213/parent_delta.b64)
- [復元元 early36.kmb](https://github.com/corcondor/gvqcc/blob/6c870e02012b6e41e44fdfa7d2b4cdb974cd7194/research/invsqrt36-encoded-regions-20261213/next/early36.kmb)
- [ネイティブKMBパーサ](https://github.com/corcondor/gvqcc/blob/6c870e02012b6e41e44fdfa7d2b4cdb974cd7194/research/invsqrt36-encoded-regions-20261213/next/base/native_kmb.py)
- [古典ガード評価](https://github.com/corcondor/gvqcc/blob/6c870e02012b6e41e44fdfa7d2b4cdb974cd7194/research/invsqrt36-encoded-regions-20261213/next/base/inv_guard.py)
- [公式配布のInvSqrt検証器の保存コピー](https://github.com/corcondor/gvqcc/blob/6c870e02012b6e41e44fdfa7d2b4cdb974cd7194/research/invsqrt36-encoded-regions-20261213/next/base/verify_submission_invsqrt.py)
- [NOTICE](https://github.com/corcondor/gvqcc/blob/6c870e02012b6e41e44fdfa7d2b4cdb974cd7194/research/invsqrt36-q9-recovery-20261212/NOTICE)
- [Apache-2.0 LICENSE](https://github.com/corcondor/gvqcc/blob/6c870e02012b6e41e44fdfa7d2b4cdb974cd7194/research/invsqrt36-q9-recovery-20261212/LICENSE.txt)
- [34Qアンカー生成器（全体回路ではない）](https://github.com/corcondor/gvqcc/blob/6c870e02012b6e41e44fdfa7d2b4cdb974cd7194/research/invsqrt-multires-phase-20261213/direct_anchor.py)

### 実行時の番号

Native `k.ops` は宣言を除く0始まり。親を `str(kickmix.Circuit.from_file(...))` で KMX にすると、宣言23行を含む1始まりの行番号は `native_index + 24`。パッチ後や他の親にはこの対応をそのまま流用しない。SHAと近傍の命令列で再アンカーする。
