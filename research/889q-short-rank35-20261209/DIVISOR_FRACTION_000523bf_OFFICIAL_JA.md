# 889Q DQI短縮デコーダーの可逆連分数と約数分割

親 `2abc4bb8` の短縮分岐に、70症候から重み0〜35のロケータと振幅を求める可逆デコーダーを接続しました。候補は **889Q・298,517,672命令**です。採用条件は未達です。

候補の非圧縮SHA-256は `000523bf3224339b70d6464d8cba9da498f12dfe981de99434b89154c677614f`、圧縮KMBのSHA-256は `27bf9c827365a603699ffa87061b6d41cc90a0f4fa2605a99d3e2368e40b3b4c` です。親の `b217934` の開始命令と終了命令の間だけを差し替え、範囲外の 1,532,104,034 バイトを照合しました。新しい古典ビットは親の後ろに1ビット追加しました。 [上流AGENTS.md](https://github.com/corcondor/gvqcc/blob/94e9d91993dcbb7a19f0746d51850dcb4ae87a7a/AGENTS.md)

## Native KickMixの同一入力・初期測定seedの回帰

25,600件で親の平均は 284,749.87015625 paid、候補の平均は 1,386,739.46398437 paid でした。差は 1,101,989.59382812 paid（387.00266772%増）です。位相誤りは 1,943 件から 0 件、復元誤りは 0 件から 0 件でした。

可逆連分数の最初の版 `c95dbb21` と比較すると、同じ回帰で平均 1,710,912.71613281 paid から 1,386,739.46398437 paid になりました。差は 324,173.25214844 paid（18.94738692%減）です。

## 候補自身のSHAでの公式両salt

| salt | ショット | 平均paid | 位相誤り | 復元誤り | 補助線誤り | 公開マスク誤り |
|---|---:|---:|---:|---:|---:|---:|
| default | 102,400 | 1,401,182.19700195 | 0 | 0 | 0 | 0 |
| notebook-verification | 102,400 | 1,397,520.16958008 | 0 | 0 | 0 | 0 |

公式評価器の `PASS` は、その評価器の誤り率判定を表します。この研究の採用には両saltの平均285,000 paid以下と各誤り0件が必要です。

短縮分岐の公開マスクを親の分岐命令で選び、重み0〜35と各重みで取り得る先頭のゼロ係数の長さを組み合わせた 631 件を全回路で再生しました。位相誤りは 0 件、復元誤りは 0 件でした。PR #678の重み33反例では位相の不一致 0 件、復元誤り 0 件でした。過去の重み32反例では、通常経路で復元誤り 1 件を再現しました。

## 復号と費用

各残差列を分数 $F=N/D$ とみなし、最初の非零係数を $a z^{\ell-1}$ とします。$a z^{\ell-1}/F$ の次数 $\ell$ までを $H$ とします。次段の残差は $(a z^{\ell-1}/F-H)/z^{\ell+1}$ です。消費するのは $2\ell$ 語です。先頭ゼロ語を段の境界として利用し、逆順に分子と分母を組み直します。

位相計算では乗法群の位数 $4095=13\cdot7\cdot5\cdot3^2$ の約数で根候補を剰余類に分けます。各類の消滅多項式で分子を縮約します。分母はその二乗で縮約し、根での値と微分を保存します。位置 $x$ の振幅は、分母の根 $x^{-1}$ における分子と微分の比です。振幅と公開マスクとの内積を位相として付与し、症候と作業線を逆計算で復元します。

短縮経路では候補ごとの並べ替えを、同じインデックスのビットを使った回転にまとめました。微分の逆元は二次拡大のノルムを使って GF(64) 上で計算します。

有償費用は、可変長の可逆連分数と、その逆計算、および全4,095候補での留数評価に残ります。今の回路では、12ビットの根判定を計算して取り消すだけでも、短縮経路を1回通るごとに42×4,095 = 171,990有償ゲートを実行します。

Lean 4.35.0で、並べ替えの全域性、転送位置、剰余類の被覆、微分の指数の偶奇とノルムの指数恒等式を検査しました。実回路の検査結果はNative原票にあります。

## 再現

Windows x64で Visual C++ 2022、Python 3.12、NumPy、SciPy、zstandard、KickMix 1.0.0を使用しました。再現ZIPにNativeアダプター、元の25,600件の原票、公式評価器、各saltの400バッチの原票、Leanソースを収録しました。 [親の圧縮KMB](https://github.com/corcondor/gvqcc/releases/download/dqi889-rank-completion-20261209/GVQCC_889Q_2abc4bb8.kmb.zst)

```powershell
$s = 'work/restart/source'
$parent = 'GVQCC_889Q_2abc4bb8.kmb.zst'
$pin = '000523bf3224339b70d6464d8cba9da498f12dfe981de99434b89154c677614f'
cl /nologo /O2 /std:c++20 /EHsc "/I$s/support" "/Fe:divisor-fraction.exe" "$s/divisor_fraction.cpp"
.\divisor-fraction.exe short.kmb --shared
python -B "$s/splice_2abc.py" $parent short.kmb candidate.kmb.zst --decoder-only --expected-sha256 $pin
python -B "$s/runtime/measure.py" stock replay --tape candidate.kmb.zst --sha256 $pin
python -B "$s/runtime/measure.py" candidate replay --tape candidate.kmb.zst --sha256 $pin --workers 4 --baseline work/restart/parent-native
elan run leanprover/lean4:v4.35.0 lean "$s/DivisorFraction.lean"
```

短縮分岐を指定した再生では、親から古典振り分け命令を抽出して既存のSHAと照合します。 [古典振り分けの抽出コード](https://github.com/corcondor/gvqcc/blob/58e4e46996cfe1ca4dc5060c2bec58241923b5d3/research/889q-short-rank35-20261209/two-anchor-completion/general/general889/audit_short_budget.py)

```powershell
python -B "$s/divisor_fraction_replay.py" candidate.kmb.zst $pin $parent replay/pivot-replay.json work/restart/rank-two-native/singular-and-pr678.json work/restart/notebook-failure-seeds.json
```

[実測KMB](https://github.com/corcondor/gvqcc/releases/download/dqi889-rank-completion-20261209/GVQCC_889Q_000523bf_RESEARCH_ONLY.kmb.zst) · [生成器・Lean・両saltの検証原票](https://github.com/corcondor/gvqcc/releases/download/dqi889-rank-completion-20261209/GVQCC_889Q_000523bf_reproduction.zip) · [SHA-256](https://github.com/corcondor/gvqcc/releases/download/dqi889-rank-completion-20261209/GVQCC_889Q_000523bf_SHA256SUMS.txt) · [最初の全重み対応版の原票](https://github.com/corcondor/gvqcc/blob/845586c5bbcc136d454ef009ae795a562cb2e08d/research/889q-short-rank35-20261209/DIVISOR_FRACTION_c95dbb21_OFFICIAL_JA.md)
