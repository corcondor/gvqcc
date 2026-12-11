# 生の70症候から右剰余類へ接続した889Q回路

2026-12-11 JST。生の70症候を受け、先頭35症候、右剰余類の35係数、6ビットで表した次数を返す回路を生成しました。幅は889Q、片道は**2,854,616 paid**です。全DQIにも接続しましたが、315,000 paid未満は未達です。回路バイナリの名称を KMB、実行した Toffoli 相当ゲート数を paid と表記します。

## 実回路

| 対象 | 幅 | 命令数 | 片道 paid |
|---|---:|---:|---:|
| 比較元の可変次数の連分数復号器 | 889Q | 45,342,920 | 3,006,012 |
| 最初の非零係数の走査を変更 | 889Q | 45,249,320 | 2,964,312 |
| 逆数級数の下位帯をまとめて更新 | 889Q | 46,528,685 | 2,844,300 |
| 右剰余類の係数と次数を出力 | 889Q | 48,578,348 | 2,854,616 |

比較元3段は実際に生成したゲート列の計数です。最終行は Native KickMix 1.0.0 の288件すべてで同じ実行 paid でした。位相・補助線・先頭35症候・右剰余類係数・次数の誤りは各0件です。重み0〜35を各8件とし、先頭が零になる入力、剰余類との支持点の重複、#661 の反例を含めました。 別の C++ 再生器も同じ288入力の全ビットと paid を一致させました。 [Native 原票](evidence/prefix.json) · [独立再生の原票](evidence/independent_prefix.csv)

入力は通常の `S0..S69` で、各語が多項式基底の GF(2¹²) の12ビットです。出力は `q0..419` が保持する症候、`q420..839` が右側の35係数、`q840..845` が `35−w`（真の次数 `w` と一対一）、`q846..888` が零です。右側の係数は、B 上でのロケータの値を公開定数 `α+β` で割ったものです。ピボット、次数、作業線の回収はすべて回路内で処理します。公開マスクや検証用の真の支持点に依存した分岐はありません。

全KMBは889Q、131,171,293命令です。同じ右出力を位相部へ渡し、競技用の49,140ビットの任意公開マスクで位相を作用させてから、元の症候と補助線を逆計算します。入力とは別に用意した各重み4件、計144件で誤り各0件です。Native KickMixで再直列化し、全KMBのSHA-256が一致しました。 [全重みの原票](evidence/full_all_weights.json) · [KMB のSHA-256](evidence/archive_manifest.json)

## 変更した演算と費用の制約

既知の可変次数の連分数復号器を一度だけ再利用しました。上流の `000523bf` のソースを公開リリースから取得し、アーカイブのハッシュを固定しています。前回の V2 の固定次数スケジュールを実行時には使用しません。回路は症候から非零先頭を探して処理し、領域をその場で上書きします。

従来は、非零先頭の各候補に対して、それ以前の零係数を個別に検査していました。今回は借りた症候線に零係数の累積論理積を順に作ります。最初の論理積を入れた場合と外した場合を重ねると、借りた線のもとの値が打ち消されます。連続する整数の排他的論理和で符号化すれば、出力は最初の非零係数の位置になります。さらに、どの有効な次数でも存在する下位帯を分離し、Frobenius 乗算による級数更新を転置補間でまとめました。除外される可能性がある上位帯には、元の量子制御を適用します。Lean 4.35.0 で、走査の恒等式と各帯の添字条件の9定理を検査しました。ローカルの公理監査は標準公理の範囲に収まっています。 [Lean ソース](RawExtract.lean) · [公理監査](evidence/lean-strict-local.log) · [Lean CI](https://github.com/corcondor/gvqcc/actions/runs/48759624780) · [CIの公理監査](evidence/lean-strict-ci.log)

採用費用を妨げているのは位相だけではありません。現行の抽出の往復だけで **5,709,232 paid** かかり、公開マスクの値でこの費用は変わりません。片道の2,844,300 paidのうち、連分数への縮約が2,006,744、組み立てが837,556です。さらに、各行で係数を規格化する現行の構造は、35回を通じて延べ1,820語に2積ずつを適用します。42 paidの積を維持した場合、他の演算と位相を取り除いた計算でも、右剰余類への出力を含む往復費用は326,392 paidになります。これは現在の規格化スケジュールについての費用です。

## 候補自身のSHAによる公式入力

全KMBの非圧縮SHA-256 `d30cc4855735c65e7d929a1172705bd7ed67111baeef05885d4b83b08c6f47da` から、公式の入力と初期測定シードを両saltそれぞれ400バッチ分生成しました。GitHub Actions上の Native KickMix 1.0.0 で全件を実行し、各saltのバッチ原票から種と件数を再照合しました。静的な paid ゲート数は7,056,644です。 [公式入力の実行](https://github.com/corcondor/gvqcc/actions/runs/48758145062) · [原票の再集計](evidence/official/summary.json)

| salt | ショット | 復元誤り | 位相誤り | 補助線誤り | 公開マスク誤り | 合計 paid | 平均 paid |
|---|---:|---:|---:|---:|---:|---:|---:|
| `default` | 102,400 | 0 | 0 | 0 | 0 | 716,310,481,494 | 6,995,219.54583984375 |
| `notebook-verification` | 102,400 | 0 | 0 | 0 | 0 | 716,310,388,446 | 6,995,218.63716796875 |

889Qと誤りゼロを確認しました。平均315,000 paid未満は両saltとも未達です。 [defaultの400バッチ](evidence/official/raw-right-salt-default/default.jsonl) · [notebook-verificationの400バッチ](evidence/official/raw-right-salt-notebook-verification/notebook-verification.jsonl)

## 再現と保存

実バイナリは [片道抽出KMB](evidence/raw_to_right.kmb.zst) と [全KMB](evidence/full_right_roundtrip.kmb.zst) にあります。[保存版と非圧縮版のSHA-256](evidence/archive_manifest.json) を照合してください。[上流ソース](https://github.com/corcondor/gvqcc/releases/download/dqi889-rank-completion-20261209/GVQCC_889Q_000523bf_reproduction.zip) の [Apache-2.0ライセンス](UPSTREAM_LICENSE) と [NOTICE](UPSTREAM_NOTICE) を添えています。原作者 Syed Asad Ali/Konrad らの帰属を維持します。

~~~sh
cd research/dqi889-loewner-chart-20261211/raw_extract
mkdir -p run receipts
curl -fsSLo run/donor.zip https://github.com/corcondor/gvqcc/releases/download/dqi889-rank-completion-20261209/GVQCC_889Q_000523bf_reproduction.zip
python prepare_donor.py run/donor.zip run/donor
unzip -p run/donor.zip work/restart/source/runtime/verify_submission_dqi.py > run/verifier.py
g++ -std=c++20 -O2 -I run/donor -I run/donor/support extractor.cpp -o run/extractor
run/extractor rational run/rational.kmb
run/extractor phase run/phase.kmb
python -m pip install kickmix==1.0.0 numpy==2.4.1
python assemble.py run
python verify_native.py prefix run/raw_to_right.kmb receipts
python verify_native.py full run/full_right_roundtrip.kmb receipts --verifier run/verifier.py --batches 400 --canonical
python evidence/audit_official.py evidence/official evidence/archive_manifest.json receipts/official_verified.json
~~~

`main` へのマージと競技提出は行っていません。
