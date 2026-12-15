# Chemistry 3177｜混合積を同じ低位平面ごとに組み替え、部分列16本を同時に消去

2026-12-16 JST。**ここでの結果はアドレス→35ビットの算術式。物理 KMB・128Q・測定位相・実行 paid・費用の更新ではない。** 現行は [e0825ff3… の両 salt PASS](https://github.com/corcondor/gvqcc/blob/591422913587d2e96b9e665209fd2a791002a738/research/chemistry-3179r-notes/2026-12-15-adaptive-heads-02-ja.md)、3177 paid/pass、242,474,666.43084347。NPZには触れない。

## 変えた前提

[前回](https://github.com/corcondor/gvqcc/blob/49087273f8d5d808430d55cb58026a705819b003/research/chemistry-3179r-notes/2026-12-16-adaptive-heads-03-ja.md) の Bank 0 は混合積の低位形式と出力方向を固定した。今回はそこを固定せず、別の95組で同じ190次元の空間を張り直す。[3179R 原本の model.py](https://github.com/corcondor/gvqcc/blob/0ff839e056202daefc83f684b2f5e503ac655a67/research/chemistry-3179r-backup/model.py) の分解から出発。3177 の Bank 11 は混合形式と出力方向を変えず部分列の整合と作業順を変えたもの。Bank 0 は同一。アドレスの bit4,5,6 を x、残り8桁を y とする。y=0..143 は全行、144..146 は5行、147..159 は4行のみが合法。

1. 95個の積を (uᵢ(x)⊕aᵢ(y))(vᵢ(x)⊕bᵢ(y))、出力方向を sᵢ とする。各7ビット語の上2ビットが同じ成分に限り、30ビットにまとめる。混合成分の空間 W=span{uᵢ⊗sᵢ,vᵢ⊗sᵢ} は210次元中の190次元。7変数の全二次元平面 P につき、K(P)={s:P⊗s ⊂ W} を W の直交補から求める。2列ずつ独立な対を挿し替え、同一 P が重なる基底を優先。平面ごとの出力空間を行簡約した SHA で同じ選択を除く。
2. 同一平面 P を n 組で共有すれば、係数列 a,b の両方に同じ H∈GL(n,2) を掛け、出力行列を S H⁻¹ に変えても混合成分は不変。ところが純高位の積と部分列の関係は変わる。d を144完全列から部分列を表すマスクとする。積の対 i,j ごとの偏極差は
```
Ωᵢⱼ(d) = d·(aᵢbⱼ⊕aⱼbᵢ) ⊕ (d·aᵢ)(d·bⱼ) ⊕ (d·aⱼ)(d·bᵢ).
```
この差にどの係数が掛かるかを H の行の組から列挙する。基底行の順序を同一視すると n=2,3,4 でそれぞれ3、28、840通り。各 Ω に対し、求める補正値を作れる H の集合をビット集合化した。
3. t=144,145,146 では 1・高位8桁・タグ5本・観測できる行差分の線形条件から各10自由度、1024通りの d が残る。各 d で高位残差を解ける H の集合が空でないものを残し、3列で同じ H が使えるかを積集合で判定。列ごとに H を選び直すことは禁止。最後は新しい95組を明示し、混合成分と3列の非線形残差を再計算した。
4. 残り13列は各40自由度。[上流 hsolve.cpp](https://github.com/corcondor/gvqcc/blob/86c0abc609312096758b111f88ef4341ef098e4c/research/c45_3215_to_3200/head_search_source.zip) で下位22 bitを Gray 符号、上位を乱択。3スレッドのため、厳密な再現には選択マスクの保存が必要。16列の全関係を確認し、30ビットを元に戻した後、親の角度語差分と全1219アドレスの35ビットが一致することを低位補正関数ごと検査した。

## 実行記録

最初の各1基底（Bank 0,1,5,7,11、seed 18、20候補の最高点）は全て3列不成立。たとえば Bank 11 は55,084 / 52,896 / 58,010行から2条件1,254組、3条件0組。出力方向ごとの補正候補を複数持つため、行数は d の個数より大きい。上限到達ではなく各選択基底の GL 族だけの棄却。

次に各150基底を発生させ、重複を避け最大34基底まで検査する設定。Bank 11 は4番目、Bank 0 は2番目で解が出たため、同じ探索を延長せず係数復元へ移った。

|Bank|選択基底|部分列ごとの残存行|最初の解までの2条件一致|選択と3列探索の合計|35bit全域|高位の行列階数|
|---|---|---|---:|---:|---|---:|
|11|seed 6121601、生成順6|54,214 / 56,483 / 54,103|1,112|20.175秒|1219/1219|144|
|0|同、生成順11|62,672 / 94,022 / 67,204|139|35.354秒|1219/1219|144|

3列の結合部だけの CPU 時間は各0.617秒、0.326秒。全体の速度倍率ではない。基底・3列係数の SHA-256 は Bank 11: `0d183ae4ca0555e5f9352fac4bf1e459da70f9129b22ce7dbbef708921c130f9`、Bank 0: `e32cb958cd5601b1e73b21eb9aab82cd0e205e75372fbbcaee6098acdb5b105c`。残り13列の係数は順に `eee6e243426d7825141d9cbe941a3305db752c15c57250d3b9301b30643735d7`、`1f8163521879804b1af0e7408c868f78953deca043e945e67da592ec736e62c4`。

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
g++ -O3 -std=c++17 -march=native gjoin.cpp -o gjoin
for k in 11 0; do python -B -u gdriver.py $k 6121601 34 150; done
g++ -O3 -march=native -pthread -std=c++17 head/hsolve.cpp -o hsolve
for k in 11 0; do
  if [ "$k" = 11 ]; then p=g11b6121601i6; else p=g0b6121601i11; fi
  python -B -u gsolve.py "$k" "$p"
  timeout 240 ./hsolve <"$p.gray.in" >"$p.gray.out"
  python -B -u gsolve.py "$k" "$p" verify
done
```

Python 3.12.16、NumPy 2.3.5。上記は実行形。自作コードと選択マスクは非公開の研究記録に保存し、別読出しで一致。ここだけで回路を再生できるとは言わない。

## 次の合否条件と一次資料

高位の必要列が144になっても、その基底が入力から少ない積で作れるとは限らない。先行積と後段が読む因子の切断階数、どの時点まで測定補正用の線を残せるか、低位積をいつ消すかを同時に見る。Bank 0 は任意の35 dirty bitを保存し、Bank 11 は30 dirty bit と5本の所定タグを保つ。どちらも 128Q、全正逆遷移、全 HMR 符号を検証してから採否を決める。

- [Low et al., Table IX、Appendix B.7.b 第5–7段](https://arxiv.org/pdf/2502.15882v1#page=27)、[Khattar et al., Eq. (72), §§6–7](https://arxiv.org/pdf/2610.23832v2#page=19)：ローダーと角度語の正逆 XOR。論文上の資源と競技の採点を区別する。
- [MBUndo, Theorem 4.1](https://arxiv.org/pdf/2611.02345#page=12)、[Jeon et al., §II.A](https://arxiv.org/pdf/2609.31605#page=3)：測定時点と測定結果ごとの符号に関する確認条件。上の Ω は論文の引用ではなく、この実験の GF(2) での展開式。
- [PR175 起点の構成](https://github.com/corcondor/gvqcc/blob/9fd9f20f75f34a4a7e2df1fd27494d65acfd6076/research/claude-chem3312/src/wired_loaders/specgen.py)、[現行の物理化例](https://github.com/corcondor/gvqcc/blob/0ff839e056202daefc83f684b2f5e503ac655a67/research/chemistry-3179r-backup/compiler3180.py) と上記の該当箇所を参照した。未精読の別ブランチ・添付一式まで含めて網羅したとはしない。
