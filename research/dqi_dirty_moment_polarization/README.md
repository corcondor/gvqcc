# Dirty-moment polarization of half-Bezout phase (research, NOT ADOPTED)

New connector for #669, not a new competitive DQI. The Schur phase recursion itself is adapted from #669 and #665. Same locator/numerator ABI as #655/#665, 840 data bits plus 57 scratch. No external quantum mask-dual input or complete amplitude polynomial V. Not raw-S, not the owner's 315072-paid parent. Preserve Syed Asad Ali and all upstream attribution and licenses.

## Algebra
For monic squarefree split P=A^2+X B^2 of degree 2n+1, N=C^2+X D^2, B monic degree n, define
Q_P(N)=Tr([X^(n-1)](C D A^-1 mod B)).
Evaluate by an inverse Bezoutian pairing of the two original numerator halves. For root r let e_r=N(r)/P'(r), and q(e)=Tr(sum_{r<s}e_r e_s). The even-even and odd-odd polar terms reduce respectively to the top coefficient and zero; the cross term is the half-Bezout residue pairing. For a singleton residue h at r, write A+sqrt(r)B=(X+r)K; residue reciprocity gives Q_P(h P/(X+r))=Tr(h sqrt(r)(A/B)'(r)).
Thus F=A A'+X B B', f_r=F(r)/P'(r), Q_P(N)=q(e)+Tr(sum e_r f_r), and the top coefficient of F is n mod 2 (1 at degree35).

Let h_r be the trace-dual public mask and M=sum h_r P/(X+r). Shift N by F, apply Q_P, transform the existing numerator in place to moments s_j=sum (e_r+f_r)r^j, and sweep the field. At each root apply Tr(s_0 h_r) before shifting all moments by h_r r^j. Convert back, apply Q_P again, undo the translation without phase, then undo F. The two Q phases and the prefix-sum correction equal Tr(sum e_r h_r). Temporary products and zero-predicate/inverse debts are repaid through HMR. The mask shift is not separately stored; both RHS reuse the existing numerator. This is not yet a single fused traversal: two root sweeps remain.

## Serialized circuit and cost
897Q, 50,831,560 instructions, 239,378 CCX/paid, 0 CCZ, 120,974 HMR. SHA256 e18fd102f7277afae12a30e0be9908eb746b7ac7eda8a11588d07de98067b438.
- gauge 1386 x2
- mixed-gauge direct Q phase 60910 x2
- dirty moment translation 57393 x2 = (45045 root tests + 2*6174 conversion) x2

Historical same-P,N-stage #665 costs 202043; new circuit is 37335 higher, NOT adopted. With Q and gauge fixed, each translation would have to cost strictly below 38725.5; eliminating triangular conversions alone cannot pass because the root sweep costs 45045. Saving one entire sweep would hypothetically reduce to 194333, but no such reversible implementation is established. No subtraction from competitive baseline.

## Verification
Independent arithmetic: 896 cases degrees 1,3,5,9,17,35, 13440 gauge evaluations, 560 singleton cases. Actual serialized KMB independent bitpacked C++ replay, 128 degree35 inputs and two HMR histories each: 252 scalar-chart executions have zero phase errors; 2 phase errors over 4 off-chart executions. All 256 have zero input restoration, workspace, public mask and private bit errors. This is not Native KickMix or Lean/official validation. No universal correctness, competition score, adoption, submission or merge.

Companion source archive GVQCC_dirty_moment_polarization_897Q_sources_RESEARCH.zip SHA256 30769cb4eab33294670194449e6476178e031b0789ba8cff59fa0bc834998b1d.
Companion KMB archive GVQCC_dirty_moment_polarization_897Q_239378_RESEARCH_KMB.zip SHA256 5fa85cfd089426a7c278a8444dcbd3c2ce1787c489778c6b81c1fbbf22d98197.
Rebuild using the companion's polarization_reference.py, fixtures.py, polarized_phase.py full, and replay.cpp; inherited #665 source dependencies and fixtures included separately. No runtime redistributed.