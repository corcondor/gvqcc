# Bank 3、8 の探索記録

親 3,156 の `dfthcsos` を `parent/` として参照する。再生には Python、NumPy、付属の係数が必要。Bank 3 の 198→197 と Bank 8 の 203→202 は各単独差分で、他バンクとの統合検査は別に行う。

```sh
BANK=3 python -c 'import glue; glue.do("good3_2.pkl")'
BANK=8 python -c 'import glue; glue.do("good8_200.pkl")'
```

c 行を補正する 36 点は、b 専用 2 積を除いて 12 点ずつ 3 群に分けた。Bank 3 では c 行評価の階数が 75 しかなく、当初の第 2 マスクを線形合成できなかった。親 G[:94] の c 行像の直交補空間は 71268938976830412059147 が生成する。これと直交する条件を重なり符号に課して解き直した。Bank 8 では最初の 12 点から第 2 群へ 2 通り、第 3 群へ 4 通りの重なりを許した。

b 行では Bank 3 に search2 の 4 積初期延長、Bank 8 に search3 の 5 積初期延長を使用。後者は g が 0 の点も許し、各ラベル V の条件を V·x=0、V·w=g[y] とする。g&h のラベル評価は選択された点上の g と一致する。adv.py は g=0 も含めて検算し、後段を 52 方向まで拡張する。Bank 3 は alt3 の 0 始まり 2 番、Bank 8 は beta8 の先頭を採用。

探索を再実行するときは親以外を空にした別フォルダではなく、このディレクトリの作業用コピーで実行する。元の係数と区別する。探索結果の順番は実行環境に依存する。

```sh
for p in pair par advance extend kg search2 search3 overlap; do g++ -O3 -std=c++17 -march=native "$p.cpp" -o "$p"; done
sed 's/if(all.size()<=16)break;/if(found)break;/' twelve.cpp > one.cpp
g++ -O3 -std=c++17 -march=native one.cpp -o one
python new.py 3
python par.py
python dual.py
./search2 4 50 < q3.in > alt3
./search3 5 20 < q8.in > beta8
BANK=3 python -c 'import growg; growg.grow(2,open("alt3").readlines()[2])'
BANK=8 python -c 'import growg; growg.grow(200,open("beta8").readline())'
BANK=3 python expand.py K3_2.pkl
BANK=8 python -c 'import adv; adv.solve(200,300000)'
BANK=3 python glue.py good3_2.pkl
BANK=8 python glue.py good8_200.pkl
```

dual.py は log8 の最初の 12 点の組を利用する。初期 12 点は solvegroup の seed 8433 で得た。
