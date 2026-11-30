# DQI packed-root phase: borrowed ANF dictionary and amplitude DFS

Research only. Stacked on #425 (2ea88cc9c98de339c5a59d568361d6e2a44de50d). Actual #425 comparator SHA256 ee7430878926cb8cbc99725dee61080718acdb7aeb35cb9ba669f12b3c46ba9b. Recovered its companion archive and checked both original KMB hashes. #428 is newer full 316k reference; this donor is not connected to raw-S or a replacement full decoder. No main/adoption/submission change.

## Physically generated, independent replay
| Variant | Q | CCX | CCZ | paid (static and mean) | HMR | instructions |
|---|---:|---:|---:|---:|---:|---:|
| #425 deferred |900|4270|26460|30730|4270|4074222|
| borrowed8 |900|28595|0|28595|14665|3705363|
| borrowed DFS8 |900|27930|0|27930|14560|3650728|
| borrowed hybrid8 |900|21210|6720|27930|7840|5139208|

All four serialized KMBs independently reread by #425 C++ evaluator extended to four 512-lane panels and three seeds (611,977,19316). Each variant and comparator 6144 executions, zero value, work, public-mask, private-bit and phase mismatch counts. Panels: legal distinct roots/padding; every root address covered; fully random arbitrary roots/amplitudes; all-zero/all-one/onehot/random adversarial roots and amplitudes. Same input/initial seeds, not identical HMR histories. #425 original SHA256SUMS verified. New raw hashes:
- borrowed8: 4c540851f2474d869e16adb1a90660544d2cadbf0546855556b7e5d6b10c09f6
- borrowed DFS8: 15d4b9bae24c9c0a879ba28848d7a7f1dc643c38738efed4cf3b147266a9df43
- hybrid8: 22ae0cfe60e2911750f059ab42f55ba2e102ec232de4d2cd17d041561d0eba1c

## Architecture and exact scope
Boolean ANF of the 12-bit address splits as 8+4, lower 8 further split 4+4. For the current 24-bit root/amp slot, 816 other data bits are idle and available as DIRTY workspace. Store 56 lower nonlinear monomials clean (22 internal and 34 cross), translate 191 distinct other-slot lines d_l -> d_l XOR m_l, apply phase before and after the translation, and reverse every translation. Identity c*f*d XOR c*f*(d XOR p)=c*f*p for arbitrary d. The borrowed wires are never measured. Other-slot data is restored exactly; basis-wise equal phases imply coherent correctness within the ideal gate semantics and explicit interface assumptions. High side: DFS rooted at each amplitude bit; all 15 nonempty high subsets visited once per pass, 4 clean flags, live parent for each HMR refund. Hybrid leaf-only CCZ replaces eight flag create/erase sequences per amplitude per pass by direct phase through a linear accumulator. Paid 35*(56+2*191+2*12*15)=27930. Width 840+56+4=900. Compared to #425, 2800 fewer paid; compared to the initial 31920 donor, 3990 fewer. Pure DFS lowest instruction count among tested; hybrid lowers HMR count at same paid, with larger instruction count. Neither official reaction depth nor native KickMix measured.

This is a post-root donor with arbitrary packed root+amp states and public masks. It is NOT a physical splice to the 316k decoder. No full score claim, no reduction of 2800 from full mean paid. Require verified raw-S seam, 499M limit, full width <=900, all dense/zero/captured regressions, native official 102400 and independent salt, before adoption. AGENTS.md is binding. Do not replace full decoder or main.

## Reproduction
Owner archive GVQCC_DQI_Borrowed_ANF_27930_RESEARCH.zip, SHA256 b6f8ab0af4a9d7cc8e7569c1e6f3d7815485c359bce952570e50e2ea59088978, includes exact Python sources, independent interpreter, three actual KMBs, JSON receipts, logs, upstream license/notice. Raw KMBs not committed. Extract it and run:
```sh
python borrowed_phase.py borrowed8.kmb 8
python borrowed_dfs.py borrowed_dfs8.kmb 8
python borrowed_hybrid.py borrowed_hybrid8.kmb 8
sha256sum -c BORROWED_KMB_SHA256SUMS
g++ -O3 -std=c++20 -mavx512f -mavx512vpopcntdq verify_extended.cpp -o verify_extended
for f in borrowed8 borrowed_dfs8 borrowed_hybrid8; do ./verify_extended "$f.kmb"; done
```
Regenerate #425 comparator with deferred_phase_qrom.py or use hash-matched source. BorrowedANF.lean formalizes whole-list dirty phase cancellation, restore, HMR refund, flag induction, concrete DFS order/coverage and resource arithmetic. Not formal proof of the serialized generator, full native execution, or raw-S seam. Lean CI must be checked before any PASS claim.

## Literature
- Low, Kliuchnikov, Schaeffer, *Trading T gates for dirty qubits in state preparation and unitary synthesis*, arXiv:1812.00954: dirty-space trade-off.
- Gidney, *Halving the cost of quantum addition*, Quantum 2, 74 (2018), DOI:10.22331/q-2018-06-18-74: measurement uncomputation.
- Xu et al., *Bona: Automatic Management of Dirty Ancilla Borrowing in Quantum Circuits*, arXiv:2608.08765 (preprint): borrowed-wire lifetime discipline.
- #425 deferred phase and #428 full-tape research. Prior work not claimed as new; new contribution is the ANF borrowed-dictionary phase difference plus amplitude DFS at this packed-root interface.
