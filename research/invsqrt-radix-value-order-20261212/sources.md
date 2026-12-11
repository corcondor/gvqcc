# 先行研究と比較範囲

- [Gu et al., §III.2](https://arxiv.org/html/2610.22367v1#S3.SS2): 逆平方根、正規化・指数偶奇と仮数による128区間選択、整数評価の打ち切り込みの係数探索、測定型QROM消去。出力形式・精度・幅が異なるため競技費用を直接比較しない。
- [Häner, Roetteler, Svore (2018)](https://arxiv.org/abs/1805.12445): 固定小数点の区分多項式評価と可逆算術。逆平方根には別途Newton方式も扱う。今回の方式は最終積を位相に直接反映する。
- [Brisebarre, Muller, Tisserand, Sparse-Coefficient Polynomial Approximations](https://perso.ens-lyon.fr/nicolas.brisebarre/Publi/asilomar04-sparse.pdf): 古典の逆平方根例でゼロ桁を持つ係数を構成。桁や回路上の費用を係数選定に組み込む先例だが、量子ゲート削減の実証ではない。
- [Brisebarre and Chevillard, Efficient Polynomial L∞-Approximations](https://www.lirmm.fr/arith18/papers/brisebarre-chevillard-Linfini.pdf): 係数表現が制限された近似。連続近似してから丸めるだけではなく、丸めを最適化に入れる理由。
- [Sun et al. (2024), Low-depth phase oracle](https://arxiv.org/abs/2409.04587): 区分線形関数の直接位相、QROM・位相勾配・作業幅のトレードオフ。今回のpaid基準とは異なる。
- [Lim and Nagarakatte, RLIBM-32](https://arxiv.org/abs/2104.04043): 各入力に許される出力区間を使い係数をフィットする発想。今回は丸めの一致ではなく、逆平方根位相のVerifier許容区間に適用。
- [Dimitrov, Jullien, Miller, Theory and applications of the double-base number system](https://www.acsel-lab.com/arithmetic/arith13/papers/ARITH13_Dimitrov_theory.pdf): 任意の2^i3^jの疎な和。今回の順序付きの累積基数積とは別方式。

調べた範囲では、競技条件の下で二・三進の配置、打ち切り、量子回路での係数読み出しの順をまとめて比較した同一実装は確認できなかった。網羅的な新規性証明ではない。実効基数が e に近いことはゲート最小化の条件ではない。
