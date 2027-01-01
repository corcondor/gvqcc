# Chemistry ANGLE 128Q　44列の探索を拡張

44列で検証に合格した [実回路](Chemistry_C44_4020_128Q.zip) は **4,020 paid、費用274,933,954.85**。同じ全語対応の [A3](../chemistry-c44-128q-20261230/records/A3_summary.json) から480 paid、21,666,372.17（7.30%）減らした。**3,013 paid での2.34億台は二体誤差が超過しており、採用できない。** 2.36億未満、3,000 paid 未満も未達。Kaggleには未提出。

[45列の A9G3](../chemistry-prefix-128q-20261230/README.md) は指定正逆で3,013 paid、236,264,344.95。任意の初期35ビットに対する XOR では全バンクに反例がある。指定正逆の費用記録は今回も A9G3 が保持する。

## 2.34億台の候補で何を変えたか

A9G3 の回路を保ち、9群の各127行を44列にする。精度条件を除いた費用換算は $405(6341+2p)\lambda_{\rm eff}$ で、$p$ は片道の実行 paid。公式の一体、二体の誤差上限は各20 mHa。以下は全て二体条件を超えているため、公式の有限スコアはない。

|固定する固有ベクトルと再調整|換算値|一体 mHa|二体 mHa|
|---|---:|---:|---:|
|[前回の tight235](../chemistry-c44-128q-20261230/records/tight235_default.json)|234,999,999|20.000000|21.055340|
|[60と61を保ち、交換閉路を補正](fit/pair.json)|234,999,999|19.989486|21.039510|
|[60だけを保ち、61も動かす](fit/free_pair.json)|234,999,868|19.991738|**21.038077**|
|[2.36億直下](records/newrm1_2_default.json)|235,999,999|19.994931|20.858627|

- [係数と割当て](fit/README_ja.md) で17端点間の補間と符号をそろえた再試行を合わせて延べ1,064点検査した。一体条件と換算2.35億未満の両方を満たした214点でも二体合格は0点。固有ベクトルの固定を全て外すと通常の更新が進まず、刻み幅を変えても改善しなかった。
- [群の交換と巡回](perm/README_ja.md) で2群・3群から各1行を選ぶ全344,708,988通りの射影誤差を計算した。うち163,882,360通りは係数を自由にしても数値下界が20 mHaを超えた。区間保証はない。上位82組を再調整した。4〜9群の巡回では辺重みの和を使った近似探索も行った。
- [一度に2語を変える探索](angles/README_ja.md) で物理条件を満たす角度表の変更数を22,203語から17,573語に減らした。[全語対応にした Close](records/Close_summary.json) では符号の付け直し後に43,457語が変わる。変更語数の最小と費用の最小は別の候補だった。

## 44列で条件を通した実回路

[係数と角度の再調整](relax/README_ja.md) で初期係数6通りを作り、主系列では一体角度とオフセットを62回交互に更新した。最良の有効係数は47.20459434。次の3本は**同じ NPZ、同じ角度表**を使って回路の構成だけを変えた。全て ANGLE 128Q、全体405Q。実行 paid は測定結果によらず一定。

|制御の作り方|各バンク|15バンク片道|公式ローカル費用|
|---|---:|---:|---:|
|[3列ずつ独立に合成](records/Samebands_summary.json)|275|4,125|278,948,705.60|
|[先頭の制御を後続の列にも利用](records/Samebridge_summary.json)|269|4,035|275,507,490.67|
|[残り22方向から共通の左核を探索](records/Main_summary.json)|268|4,020|**274,933,954.85**|

[基本4閉路と回路の関係](circuit/README_ja.md) を使って先頭の制御空間も選び直した。最後の3列に残る行列を15バンク全てで階数72にできた。3列独立と比較して回路の変更だけで105 paid、4,014,750.75減。先頭の積を変えたため、同じ射影をそのまま別の角度表に流用できるとは限らない。

最良版の一体誤差は19.980613 mHa、二体は19.999998 mHa、ギャップは3.914898516。二体とギャップの許容幅が小さい。配布した係数を丸めずに使う。この有効係数が変わらなければ、2.36億未満は3,001 paid以下、2.35億未満は2,975 paid以下が必要になる。この条件は回路の下界を与えない。

[全36,570遷移](records/Main_exact.json)、[任意の初期35ビットへの XOR・全測定履歴](records/Main_domains.json)、公式 [標準](records/Main_default.json) と [notebook-verification](records/Main_notebook.json) の各78,016ショットに合格。提出内容の SHA-256 は `74a28fdae6bf80d0395286866abd905a711d4a62095eda8440080f4e51f1b3a3`。

## 再現

[ZIP](Chemistry_C44_4020_128Q.zip) は `submission.npz` と15本の KMB を含む。配布ZIP自体の SHA-256 は `2536dcec364c9958cd8776e71adef4923fe0e7c4322f89e96aac5e52e14c7939`。

```bash
sha256sum -c SHA256SUMS
python check.py
bash replay.sh /tmp/rebuild-c44
# 同一 NPZ の3方式を全て再検証する場合
bash replay.sh /tmp/compare-c44 ../chemistry-cost-128q-20261230/verify all
```

[check.py](check.py) は標準ライブラリで15件の合格記録、比較点、不合格記録、ZIPのハッシュと費用を照合する。[replay.sh](replay.sh) は公式の dfthcsos とネイティブの KickMix が使える環境で、保存した補正係数から全15本を再合成し、ZIPとバイト比較して [既存の検証手順](../chemistry-cost-128q-20261230/verify/review.sh) を実行する。数値探索は Python 3.12.16、NumPy 2.3.5、SciPy 1.17.0、BLAS 1スレッドで実施。各探索の手順は節ごとに掲載した。数値探索の全工程をつないだ一括実行の再試験は行っていない。

ほかの比較用に、[A3](records/BandsA_summary.json)、[B2](records/BandsB_summary.json) と [前回の混合7候補](../chemistry-c44-128q-20261230/angles/TRANSFER_ja.md) も `bands` で実回路にした。[21,000](records/Mix21000_summary.json)、[21,500](records/Mix21500_summary.json)、[22,000](records/Mix22000_summary.json)、[23,200](records/Mix23200_summary.json)、[24,000](records/Mix24000_summary.json)、[25,000・4.066](records/BandsMix_summary.json)、[25,000・4.074](records/Mix25000_summary.json) の全てが4,125 paid。`bridge` では [RE44](records/BridgeR3_summary.json)、[Close](records/Close_summary.json)、[deep2 の最終点](records/Deep2_summary.json) も4,035 paidで合格した。
