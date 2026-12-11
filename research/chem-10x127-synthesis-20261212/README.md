# GVQCC　10 群の化学回路と低幅演算の検証

2026-12-12 JST。原回路の作者は Syed Asad Ali。各派生元と変更点は fast/NOTICE*、chemistry/NOTICE*、dqi/NOTICE を参照。実験用の保存ブランチ。競技への送信、採用、マージは行っていない。

## 比較用の固定点

- [C41 4,280 の回路と記録](chem/C41_4280.zip) に 15 本の実 KMB、submission.npz、SHA256SUMS を収録した。公式ローカル実行は default と追加の s1 で各 86,144 ショット、両方 PASS。再展開後にも実行し、[default](fast/best_default.json) と [s1](fast/best_s1.json) の JSON がバイト単位で一致した。405Q、ANGLE 4,280 paid/pass、一体 19.812517、二体 19.813861 mHa。化学費用 298,272,732.84。
- [比較元 C45 3,185](chemistry/official_3185.json) は費用 242,778,329.13。今回の C41 では λ_eff が 49.01669774 なので、405Q のまま比較元に勝つには A < 2,882.28019 が必要。C41 の追加 127 行で得た 73 積という数値は、この特定の表と符号表現についての実測。
- [形状と精度](chemistry/README_JA.md)、[C41 の学習](chemistry/C41_JA.md)、[回路生成](fast/README_JA.md)、[C45 の局所置換検査](alt/README.md) を参照。
- [DQI の局所検証と同時反例](dqi/NATIVE_JA.md) は、P と分子を与える 897Q の位相段階のみ。実際の復号器を含む 889Q の完成条件は未達。公式 DQI の両 salt や Lean は未実施。生の症候を古典的に変換した試験も含む。位相回路だけの paid を総費用に使わない。
- [逆平方根の全入力検算](invsqrt/README.md) と [他参加者の公開記録](outside/README.md) も収録した。

## 再現

この README のあるディレクトリを起点にする。Python 3.12、KickMix 1.0.0、NumPy 2.3.5、SciPy 1.17.0 を使用。競技配布の公式評価器と入力は別途必要。dfthcsos と dqi がインポートできるように PYTHONPATH を設定する。C41 の検証は最初の 4 コマンドだけで再現できる。

~~~sh
unzip -q chem/C41_4280.zip -d replay4280
(cd replay4280 && sha256sum -c SHA256SUMS)
python -m dfthcsos.verify replay4280/C41_best
python -m dfthcsos.verify replay4280/C41_best --salt s1

unzip -nq chem/inputs.zip
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python fast/gauge.py
python fast/extend.py
python fast/final.py 11 3000
python fast/best.py 12 4000

unzip -nq dqi/fixtures.zip
zstd -dc --long=28 dqi/phase.tar.zst | tar -xf - -C dqi
(cd dqi && sha256sum -c SHA256SUMS)
export PYTHONPATH="$PWD/dqi/upstream:$PYTHONPATH"
python dqi/witness.py
~~~

[圧縮済みの位相回路](dqi/phase.tar.zst) は #671 の親と派生 6 本を含む。展開時に約 1.82 GB を要する。研究中の経過ログや未採用候補も明示して残す。
