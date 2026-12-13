# InvSqrt36 全積関係と5積以上の縮約探索 — 2026-12-13

**NOT ADOPTED / 未採用。** 物理回路の費用削減・新規公式検証・提出は未達。親回路の再検証を新規候補の検証とみなさない。

## 完全成果物
- [InvSqrt36_full_product_relations_20261213_NOT_ADOPTED.zip](./InvSqrt36_full_product_relations_20261213_NOT_ADOPTED.zip) — 元のZIPを変更せず収録。64ファイル、732,594 bytes。
- SHA-256: `fe2b1ca1d9019735d9a9e990e18f9d86d0e6d08673ade3d4a3822fcccf7ab13d`
- Git blob SHA: `d148946e27be75c38d411ee778a353eff4989018`
- アーカイブ内部のSHA256SUMS.txt掲載63ファイルの照合は63/63一致。展開後、詳細な README_JA.md と再現コマンドを参照。

## 基準と結果
- 親 `parent.kmb`: SHA-256 b1bf192354e906b5f4dde5d3efb1f5baa58fedd314f9613e65c832739cefe183、36Q、20,616命令、33一般角回転、期待paid 1421.9375、旧default費用 59729.51768311712。
- 有効な積更新関数1,462、階数878、独立関係584。合法入力3,133,452点、形式的測定変数1,221個によるANF検証。
- 窓ごとの高次基本関係226本。25,425組のペアXORから5項以上の最小従属支持13,852本（ちょうど5項723本）。13,852本は独立関係の数ではなく、全最小従属支持の完全列挙でもない。
- 例: P_6048 XOR P_6123 XOR P_7120 XOR P_9118 XOR P_9226 = 0。
- 5〜24積の523連続部分区間、542方向走査、XOR因子369,777候補、標的線変更1,272,065候補。物理削減採用0。XOR因子拡張の271区間中211区間は未探索。一般の非単調再合成を排除していない。

## 引き継ぎ
`full_product_basis.json` (全関係空間の生成基底)、`exact_relations.json` (226件の厳密原票)、`pair_all.json` (13,852件の全リスト)、`direction_transport.json`、`synth.py`、`native_kmb.py`、`pair_rank.cpp`、全個別探索原票と親KMBをZIPに保存。独立した新規回路が完成するまで、費用削減やスコア更新を主張しない。次は既存制御値を固定せず、5積以上・非連続・測定位相と復元条件を含む非単調な同時再合成を行う。基準以下の完全KMB・新規公式両salt検証を採用条件とする。

## ライセンス・帰属
元回路の作者: Syed Asad Ali (Kaggle syed3000)。Apache-2.0。アーカイブ内の完全な LICENSE.txt と NOTICE を保持すること。今回の研究成果物は未採用であり、既存の親を新規生成回路として扱わない。
