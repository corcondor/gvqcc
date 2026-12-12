# 36Q 逆平方根の中間積と測定位相の同時合成

原回路の制作者は **Syed Asad Ali**。帰属と変更履歴は [NOTICE](NOTICE)、条件は [LICENSE.txt](LICENSE.txt) に記載。2026年12月12日。GitHub 上の研究用の派生版。main へのマージや Kaggle 提出は行っていない。

**推奨ファイルは [small.kmb](small.kmb)**。36Q、一般角33、期待 paid 1,431.00、平均 T 5.50、21,919命令。全3,133,452入力を各64ショット、標準と notebook の両 salt で検査した。試験原票は [標準](reproduce/receipts/small64_default.json) と [notebook](reproduce/receipts/small64_notebook.json)。SHA-256 は `117850570fe31942abee7f8f2287952ee188ab1f0b837caae00d2782a9865613`。

## 比較

| 36Q 回路 | 期待 paid | 命令 | 反応深さ | 標準費用 | notebook 費用 |
|---|---:|---:|---:|---:|---:|
| [親 8f175a39](start.kmb) | 1431.50 | 34879 | 1599 | 60073.744521 | 60073.725849 |
| [前回の圧縮版](compact.kmb) | 1431.50 | 21925 | 1518 | 60073.776765 | 60073.788081 |
| [位相を前後のCZで直した版](invsqrt.kmb) | 1431.00 | 34864 | 1601 | 60055.743003 | 60055.772381 |
| [補正6個版](minimal.kmb) | 1431.00 | 34863 | 1601 | 60055.788829 | 60055.787903 |
| [今回の圧縮版](small.kmb) | 1431.00 | 21919 | 1520 | 60055.771924 | 60055.768504 |

全行、全域64ショット。親と前回版は既存の同一SHAの検証原票を使用した。公式検証スクリプトのローカル実行。1 salt ごとに 200,540,928 ショット。回転合成誤差の許容値は 3.034714522048628×10⁻¹³、最悪の誤差比は x=716 で 0.9985689384124458。誤差余裕は広がっていない。期待値は HMR を独立な公平ビットとし、古典ガードを二分決定図で数えた。[内訳](reproduce/receipts/expected.json) と実行の標本平均を区別する。回路のハッシュで試行列が変わるため、同期待値の3候補の小差に再現可能な優劣を認めない。small はその中で命令数が最少。minimal は補正項数の検証用。圧縮版は初版から別に作り、前後の CZ 対を残す。

費用は Q × (平均 paid + 平均 T/4 + R × (0.56 log₂(1/ε) + 5.3)/4)。今回は量子ビット数 Q、一般回転数 R、合成誤差予算 ε、平均 T が固定。親からの期待差は 36 × (−0.5) = −18、約0.030%。単に CCX を別の有料ゲートに移した分を計上していない。

## どこを解き直したか

[先行の探索](https://github.com/corcondor/gvqcc/pull/612) は加算器のキャリーの置き方を、[#614](https://github.com/corcondor/gvqcc/pull/614) は重複積と保持区間を、[#615](https://github.com/corcondor/gvqcc/pull/615) と [#616](https://github.com/corcondor/gvqcc/pull/616) は共有積の順序や時間依存のアフィン変換を調べている。測定基底や補正の移動自体も [#480](https://github.com/corcondor/gvqcc/pull/480) と [#484](https://github.com/corcondor/gvqcc/pull/484) に先例がある。

今回はキャリーの定義を含めて局所方程式の未知数にし、出力の一致と、途中で消す積に由来する符号の可解性を同時に要求した。角度は親を引き継いだ。詳細な式、真理値表の番号、再現手順は [LOCAL_JA.md](reproduce/LOCAL_JA.md) にある。行番号は親を KickMix で文字列化した先頭23行の宣言を含む1始まり。

1. 親 L23875 の7線の全128語のうち、合法入力から到達する88語だけを拘束する。到達しない語を固定すると見つけた解は消える。候補の中間積が最終出力を何積で表せるかを交代行列の階数で調べる。
2. 各 HMR の後に残る線の定数、一次、二次の積を列とし、消す中間値を右辺とする GF(2) 方程式を解く。後段で実行が確定している CCX の標的が z から z ⊕ ab へ変わる場合、別の線 w と標的の前後の CZ が作る差は wab になる。この列を加えてから中間積を選ぶ。
3. 58,260,615組から次数検査で430,080組を残し、並列積と入れ子積を調べ、396組を詳しく検査した。即時の符号補償で通る候補は0。後段の列を許すと6件、出力の追加2積までなら3件を得た。探索対象を固定した結果で、全回路の最小性は未証明。
4. 採用した式では b1385 に掛かる残差は 283,099 入力で真。L24236 での q7 q13 q24 と完全に一致する。新たな分岐判定回路は不要。局所5個と後段1個の CZ が46列の辞書中の最短であることを深さ3ずつの木で証明した。角度近似の残差と HMR の符号は別で、修正したのは後者。
5. 親から invsqrt.kmb への局所差は、入力を全域のビット集合、測定を記号変数として検査した。minimal への追加変更は前側標的が恒等的に0であることから従う。後続の命令圧縮については別途全域64ショットの検査を行った。この標本検査を全測定履歴の証明とは扱わない。

## CSWAP の有無

[small_noswap.kmb](small_noswap.kmb) は54個を全て CX(b,c), CCX(a,c,b), CX(b,c) の列に変換した。最初の CX で b ⊕ c が得られ、a=1 のときだけ入れ替わる。命令数は22,027、期待 CCX は1,367.75から1,421.75へ、期待 CSWAP は54から0へ、期待 CCZ は9.25のまま。期待 paid は1,431.00で同じ。[全域1ショット](reproduce/receipts/small_noswap1.json) で PASS。制御置換全体の非線形性が不要という意味ではない。[#471](https://github.com/corcondor/gvqcc/pull/471) の階数の議論は既知。既存の54個が下限という主張もしない。

## 複数の加算器を横断した別の試作

[forest.kmb](forest.kmb) は独立の不採用実験。親は start.kmb。[#640](https://github.com/corcondor/gvqcc/pull/640) の確率的キャリー計画を転用し、q35 を測定して空け、13行で作業線を3本から4本に増やす。状態は確定した桁数、保持中のキャリー集合、未補償の符号、残る予算。計算なら 1 + 次状態の費用、測定なら0と1の子の費用の平均をとり、最安の行動を保存する。出力と符号を各行で比較し、1行10.25から9.50へ下げた。節約は9.75 paid。

[#679](https://github.com/corcondor/gvqcc/pull/679) の4＋4変数の行列補完では復元だけで33 paid。今回は8変数全体のアフィン形式を使い、定数 P₀=1、深さ2までの Pᵢ=(P親 ⊕ Lᵢ) Mᵢ ⊕ Nᵢ と二次式 Qᵢ に対し、q35 = ⊕ᵢ PᵢQᵢ を191語で同時に解いた。6,400個の構造を調べ、解がある253個の係数空間で焼きなましを実施。選択解は係数259個、階数186、零空間73次元。零空間内で動けば全制約が常に満たされる。目的は中間積数、各 Qᵢ の交代行列の階数の半分、非定数 Qᵢ と Pᵢ を結合する積数の和。得た26 paid は上界。HMR 後の符号を Z と CZ で処理し、最後に復元した q35 に最初の測定結果で Z を掛ける。

全体は1431.5 − 9.75 + 26 = **1447.75 paid** で親に負ける。[標準1ショット](reproduce/receipts/forest1.json) は費用60,658.750648で全域PASS。#679 とは親が異なるため、直接比較は復元部分に限定した。

## どこが限界か、何が未探索か

- [独立な可逆圧縮の下限](reproduce/proofs/certificate/README_JA.md) は9本の索引線だけを使う両端の可逆変換に各5積を要求する。10が9.75を上回るので、この型で13行だけから利益を得ることはできない。
- [測定後にq35を独立に再計算する下限](reproduce/proofs/certificate2/README_JA.md) は8入力の XOR と AND の回路で6積。5積以下の第1積が作る10,795平面を、低次元へのアフィン制限で全て排除した。6〜9積の実現可能性は未解決。補助線数を制限しない計算下限であり、36Qへの配置可能性までは保証しない。
- [別の3回転区間](reproduce/proofs/result/README_JA.md) は読み出す線と d の生成を固定すると、その後の6積が最少。上流の d と3出力を一緒に変える探索は範囲外。
- 次に比較すべき対象は、復元の一部を隣の算術の出力と兼用する回路、複数の測定結果に共通な積を残すスケジュール、後段の時点を自由に選んだ符号辞書。これらについて大幅な削減を示す実測はまだない。今回の有限回路の改善から漸近計算量の改善は導かれない。

## 再現

同梱の [検証スクリプト](reproduce/verify_submission_invsqrt.py) は [上流の検証器](https://github.com/Inzainos/quantum-circuit-compilation/blob/4277c767440df9efb8a90860ae2ce47028e46ba9/verifiers/invsqrt/verify_submission_invsqrt.py) のローカルコピー。Python 3.12、KickMix 1.0.0 と NumPy 2.3.5 を使用。探索には g++ と C++17 が必要。assert を有効にした展開先で実行する。

```bash
sha256sum -c SHA256SUMS
cd reproduce
python -m pip install -r requirements.txt
bash verify.sh
WORKERS=8 bash verify.sh full
bash search.sh
```

verify.sh は配布KMBと再生成物をバイト比較し、局所監査と期待費用を確認する。full はさらに3版で両 salt の検証を走らせる。search.sh は積の列挙、下限検査、焼きなましを再実行する。焼きなましは実行環境で解が変わり得るので既知解を solution.json に固定した。リポジトリ一式は研究資料。競技用の逆平方根部分に相当する単一ファイルは small.kmb。

## 参考文献と適用範囲

- C. Gidney, [Halving the cost of quantum addition](https://arxiv.org/abs/1709.06648)。一時 AND の消去と算術コストの分離。
- M. Soeken, [Determining the Multiplicative Complexity of Boolean Functions using SAT](https://arxiv.org/abs/2005.01778)。積数を目的にし、対称性を除いて候補を数える考え方。今回は GF(2) 消去と列挙を使った。
- A. Luongo ほか, [Measurement-based uncomputation of quantum circuits for modular arithmetic](https://arxiv.org/abs/2407.20167)。測定分岐によって変化する算術コストの扱い。
- T. Khattar, C. Gidney, [Rise of conditionally clean ancillae for efficient quantum circuit constructions](https://arxiv.org/abs/2407.17966)。一部の条件でのみ空いている補助線を無条件の0と扱えない理由。上記の数値はこの回路の実験に由来する。
