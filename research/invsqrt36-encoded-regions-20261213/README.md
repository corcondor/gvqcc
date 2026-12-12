# InvSqrt 36Q　加算段と符号化に関する研究メモ

原回路の作者は Syed Asad Ali。[帰属](previous/NOTICE)・[ライセンス](previous/LICENSE.txt)。

[日本語の実装記録](previous/README_ja.md) · [証明](previous/proofs/BOUNDS_JA.md) · [KMB 8本と全再現資料](InvSqrt36_joint_recovery.zip) · [公開検証器の原票](previous/receipts/)

研究用で、採用・提出・main へのマージはしていない。early36 は36Q、33回転、期待1,422.1875 paid。第2・第3段の分岐版は両saltで合計401,081,856ショットを通過し、期待paidは同額だった。

先行の [共同復元検査](../invsqrt36-q24-q31-joint-recovery-20261212/README.md) に加え、未参照7本を任意の5ビットへ符号化し、他線を親の命令11217と同じ値にした状態から戻すには最低10積が必要と確認した。未参照の7本以外を非線形に使う場合や、復元を途中の算術と共有する場合には適用できない。

12月12日の保存版で未特定とした10区間の実物は、[long37.kmb](../invsqrt36-q9-recovery-20261212/longadder/long37.kmb) にある。12月13日に再生成し Git blob ecf2330837a0c653fee1a135ef622218f700d7f3 と一致した。親と等価で37Q、1,416.6875 paid。q24 と q31 がともに未参照の区間とは重ならない。
