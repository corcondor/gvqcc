# Chemistry｜実行 3,174 paid/pass、全15本の両 salt と復元記録

2026-12-16 JST。**3,175 未満かつ全体費用も減少**。親は [3,177 の e0825ff3](https://github.com/corcondor/gvqcc/blob/591422913587d2e96b9e665209fd2a791002a738/research/chemistry-3179r-notes/2026-12-15-adaptive-heads-02-ja.md)。今回置換したのは **Bank 1・7・11** の3本。Bank 5 は旧230のまま。Kaggle への提出や main へのマージではない。

|配布検証器の値|親|今回|
|---|---:|---:|
|ANGLE 実行 paid/pass|3,177|**3,174**|
|ANGLE 往復|6,354|6,348|
|全体 Toffoli|12,776|12,770|
|ANGLE 幅／全体幅|128／405|128／405|
|総命令数|642,933|642,000|
|反応深さ|1,542|1,545|
|全体費用|242,474,666.43084347|**242,360,792.91811767**|

差は **−113,873.51272580**。反応深さは3増えた。目的関数に含まれるのは λ_eff × 全体 Toffoli × 全体幅であり、深さ短縮による改善ではない。公式 default、notebook-verification ともに各 1,219 アドレス × 64 = 78,016 ショット、同じ値で PASS。未変更の NPZ と角度語に対して λ_eff=46.86152787070732、error₁=0.019999999979997036、error₂=0.019999999977151114、E_gap=3.914898000050016、Λ=282.42488318975654。精度の緩和はしていない。

## 何を変えたか

[4報の偏極差](https://github.com/corcondor/gvqcc/blob/8b78fe49fec7ea36e33c2b8445e5d215f6137180/research/chemistry-3179r-notes/2026-12-16-adaptive-heads-04-ja.md)と[5報の切断面・位相アンカー](https://github.com/corcondor/gvqcc/blob/b98f76638efaa124263442d0e19717e831ff27c5/research/chemistry-3179r-notes/2026-12-16-adaptive-heads-05-ja.md)を、バンクごとに異なる35ビットの角度語差分に適用した。[6報](https://github.com/corcondor/gvqcc/blob/5bcb8905702205cf95ee8e1d6b1bf62dcad9de0a/research/chemistry-3179r-notes/2026-12-16-adaptive-heads-06-ja.md) の63行の判定は Bank 5 の新しい候補用で、今回の3本の達成根拠とは分ける。

- 旧230は低位4、高位131、混合95。混合積を張る低位平面と出力方向の組を変更し、3本の5点部分列の非線形補正を同時に整合させた。残る13本の4点部分列も合わせて16本の従属を作り、高位の必要次元が定数込み145→144となった。入力14本を除く130本を **130個の実積** で作る。高位1本を数えずに済ませたという計算上の操作ではない。
- 高位入力14本から39次元へ拡張。先行29混合積の制御58本と6次元重ねたので C は39+58−6=91次元。さらに52積で C を実現。残り53積は混合積の使用直前に順次生成。全体の内訳は4+(25+52)+53+95=229。
- 高位と低位の合計151次元の中で、既生成 P と、後段が読む混合制御・保護線・消去用アンカーから作る T の切断を検査。P+T が全体に一致する各生成時点で w=dim P+dim T−151。最大値99には定数1を含む。5タグを固定した語の任意差30本を加えると99−1+30=128Q。切断階数だけから位相費用や paid を推定したのではなく、以下の命令列で確かめた。
- q11–45 は7ビット×5語。各語の bit5 を bit6 に XOR して q17,24,31,38,45 をタグとして利用し、出口で戻す。q46=q4·q5、q47=q4·q6、q48=q5·q6、q49=q4·q48。測定値ごとに Z・CZ・定数符号を、次の b0 上書きより前に生存線から合成。q48 の最後の HMR の直後は CZ q5 q6 if b0。
- Bank 7 では混合積順の従属位置が41,47,51,53,54。6本の位相アンカー制約の最終位置は39,45,49,51,52,56、消去時の二次閉包は15→16→19→67→92。52積の合成は796秒、KMB 化は2.340秒。1本目の追加だけで5,452,957,184試行・455秒。これはこの seed と実行条件での記録で、速度向上率や最適性の証明ではない。

### 置換後の命令表

PC は0始まり。CCX は (制御, 制御, 標的)。全バンクとも入口から出口までの置換で、既存バイナリから1命令を単純削除したものではない。

|位置|Bank 1|Bank 7|Bank 11|
|---|---|---|---|
|命令数|53,808→54,049|54,568→53,965|55,072→54,501|
|タグ化、低位4積|0–4、5–8|0–4、5–8|0–4、5–8|
|高位先行の始点|335 (0,3,50)|352 (0,3,50)|324 (1,3,50)|
|高位先行の終点|8998 (8,1,126)|8907 (51,0,126)|8890 (0,1,126)|
|混合の始点|9199 (1,0,13)|9142 (6,0,13)|9101 (0,1,11)|
|混合の29番目|15253 (1,0,11)|15435 (4,2,12)|15340 (1,0,11)|
|最初の HMR|15631 q46|15805 q47|15713 q46|
|同じ線の再利用|15888 (1,0,46)|16030 (2,1,47)|15938 (9,0,46)|
|混合の終点|44152 (10,1,11)|43976 (5,2,12)|44493 (9,5,12)|
|最後の HMR q48|54042|53958|54494|
|HMR 数|135→134|135→134|135→134|
|無条件 CCX|230→229|230→229|230→229|

Bank 7 の PC 15803,15804 で CX q47→q124,q126。続く HMR q47 b0 では算術復元と符号補正を分離して追った。これら3本を含む全15本の paid はバンク順に 236,229,205,200,205,230,205,229,205,199,199,229,205,199,199。全有料演算は無条件 CCX のみであり、入力や測定の実現値に依存せず3,174。角度往復 6,348 と外部状態準備 335、内部状態準備 4,137、Givens 回転 1,950 の和が12,770である。

## 検査・再現

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export PYTHONPATH=.:native:official:head
# 係数選択は5報。並列探索を繰り返さず、保存した各52積から実装を復元
python -B -u gph4.py 1 x1b 91 actual
python -B -u gph4.py 7 x7b 91 actual
python -B -u gph.py 11 x11b 91 actual
# 以下は最初の認定実行の手順（復元時の再実行はしない）
python -B -u audit3174.py
python -B -u official/dfthcsos/verify.py candidate3174 --shots-per-address 64
python -B -u official/dfthcsos/verify.py candidate3174 --shots-per-address 64 --salt notebook-verification
```

- Python 3.12.16 / NumPy 2.3.5 / KickMix 1.0.0。手元のファイル名で記した。独立検査21.056秒、公式 default 30.519秒、notebook-verification 27.716秒。2回の公式検査はそれぞれ自己 SHA と各 salt を使い、seed の上書きはしていない。独立検査は seed 0x202612163174、別の78,016ショット、誤語0、往復平均6,348.0。
- 15本×1,219×正逆の36,570遷移で35ビット出力・アドレス・作業線・定数位相が一致。データ更新が測定値に依存せず、測定結果が位相の一次項にのみ現れることを検査し、1,498 HMR×2×1,219=3,652,124 個の係数の不一致0。Bank 0 では任意の35自由方向、Bank 1・5・7・11 では固定5タグ下の30自由方向の恒等伝播を別途確認した。到達しないタグを含む任意入力への外挿はしない。
- 保存した係数・合成コード・検証原票を読み戻して別領域で3本を再生成。[原本 3179R](https://github.com/corcondor/gvqcc/tree/0ff839e056202daefc83f684b2f5e503ac655a67/research/chemistry-3179r-backup) の残り12本と NPZ を組み合わせ、15 KMB＋NPZ が16/16、原票3/3でバイト一致。公式のハッシュ計算関数で全体 SHA も再照合した。復元時に公式実行を重複させていない。今回公開するのは本文であり、新しいバイナリや実行ログの配布ではない。

### SHA-256

- Bank 1：`08ab65773101ab39e7845b2c565a6bc4c6d9fd8c0b0486f7b21b4e37c3c87b63`
- Bank 7：`06a9e19b292836ca0859b72d18bcd95a0f59f78ae383233689d0ab155e4ecdf3`
- Bank 11：`edabf7976e808a1ad1be3c458492a0d4c7e8282dd6efaf28b0ed5aa47fdb7ff8`
- NPZ：`b11431443065a3a608113e94442a731925f050961093f4385183a678243c97b0`
- 全体：`c91f44611e4c01a329429690bceb8875de54d0258075c9106d0e5180c5fbb195`
- 両 salt 各原票：`2ac329a9aba87969dfce98d828d284226bf9daee51f17718d4908ffc11e3cb36`
- 独立検査：`786adf5547552769cd5303ac57a366ac67281103e250cb4e6aa6b2496869a0e9`
- 配布検証器 dfthcsos/verify.py：`0775be7a528922367caebe9e4d051d6199811f1aefeaa4b793eaaa4621b8ec9d`
- 配布 scoreinfra/circuits.py：`fc027b52fdcebe14404f403a089122485d097ed65d03e6d989623d620b1ab68c`
- 再構築した16ファイルと原票3件の一覧：`809cbdab4872c0c25c29c46b12214444ba7fddad75cb6e6c7eb4dc2487daf43c`

## 参照した範囲

[Low et al., Table IX・Appendix B.7.b](https://arxiv.org/pdf/2502.15882v1#page=27)、[Khattar et al., Eq. (72)・§§6–7](https://arxiv.org/pdf/2610.23832v2#page=19) は角度語順序・費用の背景。[MBUndo, Theorem 4.1](https://arxiv.org/pdf/2611.02345#page=12)、[Jeon et al., §II.A](https://arxiv.org/pdf/2609.31605#page=3) は測定位相処理の背景。実装面は [C45 の phase1bs5.cpp・hsolve.cpp・chemistry_exact.py](https://github.com/corcondor/gvqcc/blob/86c0abc609312096758b111f88ef4341ef098e4c/research/c45_3215_to_3200/head_search_source.zip)、[3179R の bank5.py・compiler3180.py](https://github.com/corcondor/gvqcc/tree/0ff839e056202daefc83f684b2f5e503ac655a67/research/chemistry-3179r-backup)。費用と正逆の採否は引用からの推定ではなく、上の配布検証器 resource_costs・score_from_metrics・recover_words_from_circuits の実行結果。全ブランチの通読、3,174の一般的最適性は主張しない。
