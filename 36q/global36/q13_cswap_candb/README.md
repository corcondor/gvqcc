# q13 CSWAP section on candb (1aecded0, 1,419.375 paid) — no reduction

Ops 7439–8513: per bit lane (6 lanes) a controlled linear permutation of 4 registers
A, B, hA, hB with controls s and t. Current cost 7 per lane (forward 3, middle 1, reverse 3) = 42 paid.

Model: each paid gate is one controlled transvection I + u v^T (u.v even) on a lane, which covers
CCX with free CX fan-in/fan-out and CSWAP. All 7 nonzero control subsets of the 4 (s,t) cases are
allowed, so the bound also holds if s·t were shared for free across lanes.

Results (perm.py, relax.py; exhaustive BFS, normalized by the free common left factor):
- dist(identity, part-1 configuration) = 3, also when only the two data rows are constrained.
- part-2 configurations (data rows only): none within distance 2 of the identity.
- Lower bound per lane 3 + 1 + 3 = 7 = current. Removing the 12 CSWAPs alone fails the miter (t1.py).

Rotation side checked at the same time: the 33 arbitrary rotations (ops 7474–8428) have angles
-2^-j turns for j = 4..36, each j once (plus LP corrections), so Hamming-weight phasing has no
repeated weight to merge.
