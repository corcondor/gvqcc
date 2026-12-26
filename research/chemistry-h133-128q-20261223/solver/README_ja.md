# 217 paid 回路の作り方と検査

検証した4本の係数は certs にある。初期の探索名が残っており、例えば U81_199 の 81 と 199 は実際の次元を表さない。長さは各 JSON の配列、nr、dimH から読む。採用版は219行で、U は64本または66本。

## 積を探し直さずに再生する場合

上の階層で replay.sh を使う。emit.py が高位基底と混合積の入力を計算し、stage3 と stream の各積について生成時の空間への所属、目的空間への所属、独立性を検査する。シャッフルや乱数を使わずに生の KMB を書く。certs 内の sha256 はこの時点の値。最後に prune.py が冗長な命令を落とすため、提出物のハッシュは results/circuits.sha256 で検査する。

## 探索を途中から再開する場合

作業はリリースのルートで行う。ANGLE_PARENT に展開先の絶対パスを入れる。探索器には C++17、GCC、OpenMP と x86 の BMI2 を使った。一部の初期探索では AVX-512 を使う。Python 3.12、NumPy、配布版 KickMix の環境で動作を確認した。

```bash
export ANGLE_PARENT="$(realpath extracted)"
make -C initial
make -C solver
mkdir trial
python -B solver/search.py 11 90 trial/step.json
python -B solver/emit.py 11 trial/step.json --plan
python -B solver/emit.py 11 trial/step.json trial/b11.kmb
python -B prune.py trial/b11.kmb trial/angle_k_11.kmb
python -B validation/exact.py trial/angle_k_11.kmb --bank 11
```

上の exact.py には、先に validation/reference.py で作る reference.u8 が必要。search.py の引数は Bank、再開ランク、未使用の出力先。再開ランクは69から91。90なら最後の1本を再探索し、69なら22本すべてを探す。Bank 7 は p1 に依存する2本までがランク69の初期状態に含まれる。中断した探索は同名の .pairs があればそれを検査して再開する。別の条件は別の出力名にする。同じ環境で4本ともランク90から再探索し、最後の積が証明書の値と一致した。

--plan は指定された順序と末尾での消去の検査を行う。これだけでは、必要な高位関数が1積ずつ生成できることは分からない。実際に emit.py で生成して検査する。別の積が得られた場合、同一の得点や位相の合格を仮定せず、改めて統合版を検証する。

## 初期空間で何を動かしたか

1. initial/init513.py の実際の分割制御はタグ0と住所ビット2の積を利用する。初期の双対候補は gen.py、search.cpp、faster.py を経て seed.json となる。探索前の候補生成では gen.py に Bank 番号を渡し、その出力を search の標準入力にする。使用した引数列は seed の開始値、1000、1、86、84、6。得た候補行ファイルを faster.py に Bank、1、ファイル名の順で渡す。採用候補の行は run_K/seed.json の line に保存した。
2. anchor2.py、compact.py、keep.py は、高位の消去連鎖、対で作る積、短い繊維の補間を順に求める。run_K/chain.json、pair.json、new.json が途中結果。ここから先に追加した二つの積が今回の焦点である。
3. s2all.c は各行の補間を列挙する。変数が34個を超えるときは余りを0に固定する。各 run_K/choices.rows は探索済みの候補集合であり、すべての分割の全解ではない。1では solver/reuse.py、5と11では initial/reuse.py が二つの積に共通する補間を選ぶ。目的ファイルと同じ幹名の .rows をコピーしてから、入力の new.json と目的ファイル名を渡す。7は [twins](../twins/README_ja.md) を使う。
4. 補間を選び直した後で末尾の40組を増減なしで選び直す。Bank 1 と11は solver/tail.py、5と7は initial/roottail.py を使用。環境変数 FROM に補間後の JSON、INTO に出力先、PYTHONPATH に initial の絶対パスを追加し、Bank 番号を引数にする。最終の順序は certs の ord_full にある。
5. ランク69から core.py と tight.cpp が群内の差分と基準値を分離し、必要な行だけに制約を掛ける。中盤は rise.py と joint.cpp、後半は best.py と nextstep.cpp が差分の候補順を変更する。残りは cover.cpp で積に因数分解する。run.py、more.py、up.py は探索時に各段を個別で動かした版。search.py は採用した切替点をまとめた。

これらの探索には候補数の上限、乱数と選択順の依存性がある。探索不成功から不可能性は結論しない。前段を再実行せずに係数から再生する手順を、提出物の再現方法とする。
