# 2abc4bb8 の一般階数補完と短縮経路の実測予算

要求された完全KMBは未完成です。症候からパデ近似の基底を求める可逆回路、根での位相計算と逆計算を、`2abc4bb8` の短縮経路に接続していません。下記のCPU位相誤り0件は、完全KMBの公式結果とは別です。

## 比較基準と予算

比較基準は、展開後のSHA-256が `2abc4bb871ce5c1ddf97d0ea63971e613e138728b83a52e0671f196ea409384e` である889Qの既存KMBです。命令53,147,388直前までのディスパッチを実KMBから切り出し、同じ入力・初期測定seedをNative KickMix 1.0.0に渡して短縮経路への分岐を読みました。

| パネル | 件数 | 短縮経路に入った件数 | 基準の位相誤り | 基準の平均実行paid | 短縮経路全体に使える平均paid |
|---|---:|---:|---:|---:|---:|
| 同一入力・測定seed | 25,600 | 3,881 | 1,943 | 284,749.87 | 10,043.916 |
| 公式・既定 | 102,400 | 15,751 | 8,010 | 284,027.93 | 14,713.567 |
| 公式・notebook-verification | 102,400 | 15,722 | 7,874 | 284,119.94 | 14,125.992 |

基準の公式判定は両saltともFAILで、復元誤りは両方0件です。同一入力パネルの1,943件はすべて短縮経路でした。表の右端は、短縮経路の8,394 paidを取り除き、他の経路と分岐をそろえた場合の上限です。既定・notebookの計算には `2abc4bb8` 固有の入力を使いました。

## 症候からの未知位置の復号

位置127、3125の体要素を $a,b$ とし、$A(z)=(1+az)(1+bz)$ と置きます。70症候 $S$ を68症候 $T$ に射影すると、$AS=D+z^2T$ が70次未満で成り立ちます。$D=S_0+(S_1+(a+b)S_0)z$ です。68症候に対するパデ近似行 $(Q,N)$ ごとに $DQ+z^2N$ の値を $z=a^{-1},b^{-1}$ で持ち回ります。行の加算と桁シフトには、この2値だけを更新すれば足ります。両端で零となるように行を合成すると、元の70症候に対する未知位置のロケータが得られます。

CPU版は全4,095位置でロケータの根を調べ、公開マスクのアンカー成分を $S_0,S_1$ に移してから、射影後の振幅で残りの位相を計算します。元の70症候を直接使う別の復号器のロケータと、公開マスクを使って作った正解の位相を照合しました。同一入力の25,600件、`2abc4bb8` の両salt各102,400件すべてで、ロケータと位相の不一致は0件です。

## Native KickMix で検査した区間

| 区間 | 量子線 | paid | 検査内容 |
|---|---:|---:|---|
| アンカー2点の射影・最初の境界値 | 864 | 0 | 70症候から68症候と4個の評価値を生成 |
| 階数34の境界補完・往復 | 889 | 2,556・5,112 | 2行の係数と4境界値を入力。係数ごとの積を35点の評価・補間に置換 |
| 正規化済みの射影側の行が次数35の境界補完・往復 | 889 | 2,430・4,860 | 既定saltの1件と人工256件を検査。ずらす桁数が1の場合と1を超える場合を各128件 |
| 射影側の階数33から両アンカーを加える区間 | 420 | 0 | 既定saltの1件のロケータを復元 |
| 公開マスクの変換、線形位相、マスク復元 | 840 | 0 | 3パネル計3,072件で値・位相・マスクを照合 |

階数34の区間へは、CPUが同じ入力から求めた基底を渡しています。Nativeの比較は通常形27,183件で、元のバッチとレーンの位置、初期測定seedを対応させました。片方または両方の境界値が零の場合は保持した行から参照側が結果を読み分けます。この読み分けを位相段に接続する回路も未実装です。

係数ごとの乗算を使う場合、階数34の終端は往復7,800 paidでした。評価・補間版では5,112 paidを使います。これをそのまま使うなら同一入力パネルの残りは1回の短縮経路当たり4,931.916 paidで、この中で未知位置を求め、位相を付けて、作業線を戻す必要があります。この上限は既存の他経路を固定した場合に適用されます。

Lean 4.35.0で、射影の残差、端点を運ぶ行演算と桁シフト、端点の消去、評価点での積の合成を局所的に検査しました。`evidence/lean-endpoint.log` に結果があります。

## 更新後のCPU再生

パデ近似で最後の次数更新前の行と逆元を保持し、付け足すアンカーの数が次数上限に収まる場合は端点の連立計算を省きます。同じ入力と比較したCPUの演算回数、Nativeで再実行した部品、Leanの局所証明を記録しました。

- [更新後の実装](general889/complete.cpp) · [CPUと部品の再生結果](evidence/delayed-replay.json) · [Lean](evidence/delayed-lean.log)
- [同じ25,600件の内訳](evidence/paired-contraction-coverage.json) · [81aef7bcのNative原票](evidence/81aef7bc-paired.jsonl) · [81aef7bcの公式結果](evidence/81aef7bc-official.json)

更新前のCPU演算回数を含む実行票は、元のソースとともにコミット `7a8b4e7f` にあります。下のコマンドで更新後の実装を再生できます。`audit_method.py` の引数は親の固定パネル原票、81aef7bcの固定パネル原票、再生で生成される `paired-boundary.bin` です。

## 再実行

ZIPを展開した場所で実行します。C++20、Python、NumPy、zstandard、KickMix 1.0.0を使います。Windows x64のNative検査用アダプタを収録しています。

```powershell
zig c++ -O3 -std=c++20 general889/complete.cpp -o complete.exe
zig c++ -O3 -std=c++20 general889/make_lift_records.cpp -o chart.exe
zig c++ -O3 -std=c++20 -Icompletion/support general889/emit_boundary.cpp -o emit.exe
New-Item -ItemType Directory -Force rebuilt | Out-Null
.\emit.exe seed rebuilt/anchor-seed.kmb 127 3125
.\emit.exe lift rebuilt/rank34-lift.kmb 127 3125
.\emit.exe lift rebuilt/rank34-lift-roundtrip.kmb 127 3125 --roundtrip
.\emit.exe dual rebuilt/dual-lift.kmb 127 3125
.\emit.exe dual rebuilt/dual-lift-roundtrip.kmb 127 3125 --roundtrip
.\emit.exe two-anchor rebuilt/two-anchor-lift.kmb 127 3125
python -B general889/transport_mask.py rebuilt/mask-project.kmb 127 3125
python -B general889/transport_mask.py rebuilt/mask-roundtrip-phase.kmb 127 3125 --restore
python -B general889/replay_completion.py --cpu complete.exe --chart chart.exe --kmb rebuilt --scratch replay --scored evidence/baseline --out replay/checked.json --projected-phase
python -B general889/check_extras.py --kmb rebuilt --scored evidence/baseline --raw replay/default-raw.bin --chart chart.exe --cpu complete.exe --out replay/extras.json
```

短縮経路の実行率を再計測する場合は、既存の `GVQCC_889Q_f8108a0e_rank34_completion.kmb.zst` を展開し、`python -B general889/audit_short_budget.py 2abc4bb8.kmb dispatch.kmb evidence/baseline budget.json` を実行します。基準のSHA-256と回路上の分岐位置を照合します。
