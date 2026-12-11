# DQI の位相回路、座標変換と同時反例

元回路の作者は Syed Asad Ali。corcondor/gvqcc の [#665](https://github.com/corcondor/gvqcc/pull/665)、[#671](https://github.com/corcondor/gvqcc/pull/671) から派生させた。利用条件と経緯は NOTICE、LICENSE.txt にある。全ての KMB は 897Q、190,871 paid の位相段階である。先頭 840 線に P と分子を供給して実行する。raw とファイル名にある場合も、70 症候からの前処理はホスト上で行う。元の症候からの復号、逆計算、変換を選ぶ制御回路は未実装である。

## 1　同じ入出力での再現

#671 の direct_full.kmb を起点にする。誤り位置を根に持つ P と分子 N を用い、値多項式 V = N / P′ mod P を得る Schur 計算の前後で、座標を X から X+a へ変換する。前段は P と N、後段は P と V に作用する。標数 2 でこの変換は自身が逆であり、微分と可換である。P はモニックで先頭係数を保持していないので固定の X ゲートも加える。根を調べるときには元の座標系に戻す。逆計算側でも対応する変換を置いた。

シフト a は GF(4096) の元の整数表現で、法は 0x1053。各行の結果は KickMix 1.0.0 の seed 37、217 で一致した。同じ入力を 2 回実行したので、分母を倍にはしていない。

| 回路 | 通常 128 件の位相誤り | ストレス 128 件の位相誤り | 復元異常 |
|---|---:|---:|---:|
| upstream/direct_full.kmb | 0 | 19 | 0 |
| translated_4.kmb | 2 | 0 | 0 |
| translated_31.kmb | 0 | 0 | 0 |

31 は通常・ストレス両集合のピボット判定が全て通る最初の値を 1 から順に探した結果である。ここは調整用データである。追加は X 144、CX 48,856。再生成ファイルの SHA-256 は 6ce2902173c3db384b83e36b552a42fa34e1e20a365eb77d06e5a8be851114a3。記録は choose.json、stress.json、stress31.json、translated_31.json。

## 2　評価点との重複で振幅が消えない分子

復号側で N_raw = Σ eᵢ xᵢ P(X)/(X+xᵢ) を生成すると、根における V の値は eᵢ xᵢ となる。公開マスクの制御を定数 xᵢ⁻¹ 倍の双対写像で置き換えることで、eᵢ と元のマスクの内積を得る。公開制御の CZ は 49,140 から 294,912 に増える。追加 paid は 0。重みが 35 未満なら、重複のない既約二次式 X²+X+c（Tr(c)=1）を固定順に使い、次数差が奇数ならさらに X を使って分母・分子を同じ因子で拡張する。非零の走査点には余分な根が生じない。

#671 の fixtures.bin を使い、従来の生症候版の測定記録と比較した。元の通常 64 件の位相誤りは 0 件、広い重みの 64 件では 25 件だった。今回の古典変換と pn_raw_phase.kmb の組み合わせは両方 0 件。全入力で 70 症候の再構成も一致した。古典変換が含まれるため、元の 613,127 paid の可逆回路全体を直せたとは判定できない。測定記録は native.json と parent_receipt.json。

## 3　別標本と選択の限界

公式 sample_shots を利用し、乱数種 20261212 で 256 件ずつ 8 バッチ、マスク込みで新たに生成した。競技の二つの salt による公式試験は未実施。2,048 件中、重み 35 は 50 件、評価点に誤り位置が重なるものは 859 件。モジュラー復号の片道 58,716 という見積もりをそのまま使える標準分岐は 49 件に限られた。復号の分岐と、位相の Schur 計算が使うピボット判定は別々の判定である。

| 分子と位相の組み合わせ | 2,048 件の位相誤り | 量子線・作業線・公開および私有ビットの復元異常 |
|---|---:|---:|
| pn_raw_phase.kmb | 9 | 0 |
| pn_raw_shift31.kmb | 3 | 0 |
| pn_raw_shift4.kmb | 7 | 0 |

31 に変えると元の 9 件は全て直るが、別の 3 件が失敗する。正解ラベルを使わずに P のみから Schur 計算の分母が消えないかをホストで判定すると、元の方式を 2,035 件、31 を 13 件に使い分けて 0 件だった。別々に実行した出力を選んだ結果である。位相回路を重ね合わせ入力に対して制御する費用は未計上。heldout*.json、selector.json に入力番号と結果がある。

次に、公式の重み分布で重みと支持だけを生成し、17 段全ての B と D を調べた。最終段も非零を要求した保守的な検査で、位相誤り数とは区別する。large_guard.json に支持を記録した。

| 独立した乱数種 | 件数 | 0 で非零判定に失敗 | 0 と 31 で失敗 | 0、31、4 で失敗 |
|---|---:|---:|---:|---:|
| 481234 | 102,400 | 837 | 10 | 0 |
| 578927 | 102,400 | 858 | 9 | 0 |

この 19 支持に計 128 通りの振幅とマスクを当て、実 KMB で 0、31、4、1 を試すと、位相誤りはそれぞれ 69、54、0、0 件だった。

さらに重み 35 に限定した探索で、0 では B（添字 11）、31 では D（添字 1）、4 では B（添字 12）が消える合法な支持を得た。添字は 0 始まり。支持を固定して 128 組の振幅とマスクを生成し直すと、各回路の位相誤りは順に 70、65、60 件で、**同一の 18 件で 3 回路が同時に失敗**した。追加の 1 はこの標本で 0 件。四つで十分という保証はない。counter.json には 35 個の根、witness.json には同時失敗の番号と、そのうち 2 件の全症候・マスク・正解位相を保存した。反例用の標本から一般入力での確率を推定しない。

次の実装候補は非零ピボットを選択する可逆処理である。ゼロの場合に隣の行・列を併用する小さなブロックで入れ替えと消去を試し、失敗の識別、履歴、逆計算、幅を計上する。[#659](https://github.com/corcondor/gvqcc/pull/659) にも複数の座標系を扱う先行例がある。入力ごとに古典的にシフトを選ぶだけでは競技用回路に入らない。現段階でも位相側はリポジトリの目標 889Q を 8Q 超える。

## 再現

最上位で README_JA.md の環境変数を設定する。回路を再生成しない場合は、先頭の build_phase.py と二つのループを飛ばせる。KMB と結果を上書きするため、保存用の原本とは別のコピーで再実行すると比較しやすい。

~~~sh
python dqi/build_phase.py dqi/upstream/direct_full.kmb dqi/pn_raw_phase.kmb
for a in 4 31; do
  python dqi/translate.py dqi/upstream/direct_full.kmb dqi/translated_$a.kmb "$a" 0
done
for a in 1 4 31; do
  python dqi/translate.py dqi/upstream/direct_full.kmb dqi/pn_raw_shift$a.kmb "$a" 1
done
python dqi/choose.py
python dqi/stress.py dqi/upstream/direct_full.kmb dqi/translated_4.kmb
python dqi/stress.py dqi/translated_31.kmb
python dqi/native.py
python dqi/heldout.py
python dqi/heldout.py pn_raw_shift31.kmb
python dqi/heldout.py pn_raw_shift4.kmb
python dqi/guard_test.py
python dqi/large_guard.py
python dqi/counter.py
python dqi/witness.py
~~~

