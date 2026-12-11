# ecc4edfd capture and seam diagnostic (research only)

Exact public parent: https://github.com/corcondor/gvqcc/releases/tag/dqi900-restoration-ecc4edfd
Raw SHA-256: ecc4edfdc6e93298b182f330f333353a0947f9e9313ea9f51340134c7fa23cc0.
Raw 2,156,107,933 bytes, 900Q and 248,226,140 operations. SHA verified before replay.
Sibling 091097cf is NOT this tape. Prior 32-shot search: https://github.com/corcondor/gvqcc/pull/682#issuecomment-7620282628.

The two actual models are monic P / matching weighted numerator N and both
multiplied by 1/P(0), with 35 low P coefficients and 35 N coefficients.
222 of 251 cuts had >=96 active input lanes. Model 0 matched only N[34]
at 44 cuts, all exactly on the physical input S0 wires (the first moment,
S_1 in the algebra). No locator coefficient, other numerator coefficient,
or model 1 membership. Correct input values, phase and public mask at final:
256/256 each in the independent C++ interpreter with gate-index-derived coins.
Not Native or official. Rounded C++ paid output is not a performance benchmark.
No candidate KMB was spliced, generated, or adopted.

The synthetic lifted test uses a hypothesized 12-wire bank for g, in any fixed
basis, without knowing canonical g values. Each bit of c*g is a linear
combination of at most 144 pairwise products of c and g bit signatures.
256 lanes: 192 fit / 64 holdout. Exact-g and lifted banks each find 840/840
randomized scrambled coefficients; missing g and wrong anchor find 0/840,
no false memberships. Lifted membership is necessary only. No verified
gauge bank in the real capture; the lifted test was not applied to it.
The limited cuts and gauge models do not rule out other seams.

The separately archived research capture contains the source, exact cut list,
physical bit histories and fit/holdout receipts. The stand-alone CPU fixture
in this directory runs with python fingerprint.py. This research result does
not supersede the 889Q performance goal or the sibling 33.71 portfolio.