# 889Q DQI 短縮経路の物理差替え検査（診断のみ）
親は GitHub の dqi889-rank-completion-20261209 にある 2abc4bb8。旧 61c77130 の復元ではない。
splice.py は展開済み親を入力とし SHA-256、b217934、命令区間、レジスタ・オペランド境界を検査する。外側の条件分岐と終端を保存。差し替え部品のローカル古典線を親の末尾以降に割り付ける。
`python3.12 splice.py base.kmb identity.kmb.zst` の展開後 SHA は親と完全一致した。新しい復号器はまだない。
empty-probe-build.json は復号をしない診断。native-pair.jsonl は固定seed 678 の同じ256ショットを stock KickMix 1.0.0 で比べた。短縮本体を空にしても症候・補助線・公開マスクの不一致各0、位相20→22。空の短縮部は正しくないので使用しない。この paid を改善値に数えない。
公式CLIのシリアライズは Failed to write to file で停止。固定seed比較は別の runner で行った。公式204,800ショット、Leanは未実施。
