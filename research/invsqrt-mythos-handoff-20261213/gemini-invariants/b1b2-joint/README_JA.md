# B1+B2共同算術・位相再合成：実KMB 1420.0000 paid（2026-12-14）

**新しい全回路を生成し、全域記号等価性検証を完了。公式Verifierは未実行。**

親は所有者提供の be74d28cb413fa6fd5592fe9a413b1e9dd8a0ba54d965904b0b3c23709d42e8d (1420.5)。候補 c254e21e6570b6ff86a5b9249b01579548759dfec08dc91ceb29c890691ff2b3 (1420.0)。36Q、回転セクション不変、全47 Z_POW の制御関数一致。全3,133,452入力と形式的な全HMR履歴で、入力/補助線復元、符号位相、回転条件が一致。期待費用59659.768456（親比 -18）。Geminiの dfdc5f82... 1420.375 より期待paid 0.375低い。ただし別系統からの比較であり、最新親への融合1419.875は独立検証完了まで計上しない。公式64shotの実測ではない。競技提出・採用・マージなし。

## 新しい算術座標

a=q33,b=q12,c=q20,d=q8,e=q24,g=q0、W= q3+2q4+4q19+8q2+16q11（入口座標）。親[4394,4477)を全域監査し、f=29+a+4e+(1+2d)(b+2c)+5d、Y=((W+f+g) mod64) XOR10 が成立（出口 Y の下位5ビットが q3,q4,q19,q2,q11、上位ビット q23）。11本の到達語は1357/2048。

f全6ビットの5-AND合成は不要。下位5ビットのみ、5個の非線形積に共同合成：
p1=a(b+d), p2=(b+c+d)(a+b+p1), p3=ac,
p4=(b+d+p2)(c+e+p3), p5=(d+p3)(d+e+p4)（+はXOR）。
f0=1+a+b+d, f1=a+b+c+d+p1, f2=1+b+d+e+p2,
f3=1+d+e+p3+p4, f4=1+e+p3+p4+p5。
上位出力は到達条件により Y5=1+w4+w4*y4（y4はXOR10前の和のbit4）。5係数積+4キャリー積+1終端積=10 CCX。親は11 CCX。36Qの実配線で5本のクリーン線を再利用。

## 位相の共同清算

新規HMR 9個のうち8個は既存の逆計算が読む旧HMR係数への線形写像＋因果的なZ/CZで清算。旧b274..b283を再設定するBIT_XORの写像を利用し、b476/b477の後段ロジックと逆計算をそのまま活用。
残るp4はp3を消す前に測定する順序に変更し、
p4=(b+c+d)(b+c+e)(b+p3) + b+p3+bd+be+cd+de
という三次+二次の関係により条件付きCCZ一つとCliffordで清算。恒等式は32入力の係数語全域および実到達語で検証。0.5 paidの期待清算費用。よって区間11→10.5 paid、全体1420.5→1420.0 paid、命令20551→20693。
異なる5-AND因子回路59個、スケジュール状態4984、積候補11,123,991組の32秒探索から構成を選択した。探索の打切りは下界ではない。

## 再現・検証

`python apply_verify.py <parent.kmb> --out <output_directory>`
固定SHA・83命令の置換アンカー・新測定ID未使用・幅・期待paidを確認。候補実バイナリの生成後に全回路記号miterを実行。記号miterは13.71秒（ローカル）、全復元と位相一致。ローカルの再実行で同一SHAを生成。実KMBは会話添付で提供し公開リポジトリに置かない。

参考：PR #688 high-order-joint（複数測定係数の共同消去）、#155 post-update HMR、Gemini最新のCSA/P5コイン分離。同じ削減量は加算しない。

Original circuit builder: Syed Asad Ali. Apache-2.0. Preserve inherited NOTICE/LICENSE. This patch changes the B1+B2 forward arithmetic and classical phase map, not the source attribution or competition submission.