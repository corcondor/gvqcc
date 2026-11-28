# Gray128 D01–D04 observer/cubic frame mux

Research only; not a score improvement. Original full 900Q KMB SHA256
429a1329a141c1bb65805d35aed4b3a5f1cf77e95e2655d1690d87c0aac675d0.
New complete KMB SHA256
47cc8fd1ac2df8f90460fd06378387c1bab2a8c55393938e2530c79c1d66b124.
Actual six physical intervals replaced, 48 -> 12 static CCZ, full static
317994 -> 317958, width 900 unchanged, classical bits 795683 -> 795684,
instructions 437614889 -> 437616369. NOT adopted: executed paid unchanged.

## Mathematics

For an affine frame T_j and phase product p_j(x)=(T_j x)_0
(T_j x)_1 (T_j x)_2, suppose classical flags in a color C are pairwise
exclusive. Then XOR_j g_j p_j(x) equals one product evaluated after the
classically selected reversible frame. Compute OR(g_j), execute one
guarded CCZ, and undo all selected frames in reverse order. Restore
the original final affine frame. No HMR changes. The executed paid
count is exactly sum g_j = OR(g_j) on this reachable guard domain.

The original classical guard prefixes of length 515 at all six sites
were replayed exhaustively, with 3 external bits and arbitrary initial
803/804 values; 32 assignments per site. Exact reachable mask set
{0,8,9,48,68,130}; no HMR occurs in the guard prefix. Two colors are
{0,1,2,4} and {3,5,6,7}, each containing at most one active flag. The
original additional ninth CCZ remains unchanged. FrameMux.lean states
the local theorem and guard tables; check_normalized.py reproduces
the six normalized charts with the actual SDK. These are not a Lean
proof of the entire KMB.

## Measured receipts

* Native full paired 512 ordinary + 512 dense stratified weights 0..35,
  final 900 quantum wires/phase/public mask byte-identical. Ordinary
  paid sum 161828364; mean 316071.0234375; union errors 0. Dense paid
  sum 161861247; union errors 251 (value 245, phase 129, dirty/mask 0).
  Both before/after identical. Known dense failures preserved.
* SDK kickmix==1.0.0 wheel recovered from #332 CI artifact 15269793058.
  Physical local KMB serialized/reloaded, 24576 exhaustive comparisons,
  phase/value/classical bits/paid identical; 5632 paid per site on both.
* SDK full actual 32 paired shots (16 ordinary + 16 dense), 37 neutral
  segments, cut only if all active scope guard versions unchanged,
  balanced scope reopening and identity X X / BIT_FLIP BIT_FLIP to
  retain register sizes. All final 900 wires, phase, 49140 public bits
  and per-shot paid match. Both total 10118442 paid, ordinary mean
  316215.4375, dense mean 316187.1875; ordinary union0, dense union16.
  Same-seed paired runs; no forced outcomes or postselection.
* No official 102400 verifier run; no official score or error improvement.
* Negative experiments: whole 33 affine CCZ blocks 693 terms zero
  rank-2 intersection pairs; 4026 adjacent CCX/CCZ clean-target
  quadruples all rank4 in conservative affine abstraction. 11811
  cubic decomposable forms yielded 24 high-weight masks with 3-term
  representation; none of these masks reachable in the six guard
  charts. Actual nine-term joint phase has no cheaper 1/2-term
  representation on the observed 8 guard states. Sampled zeros of
  q112 and q375 not used for deletion; universal proof absent.

Reproduction archive delivered as GVQCC_Gray128_317958_FrameMux.zip
SHA256 245dfd0e2ebdf7325d581bfce466fbc76e6288718219a1420987b683e08390f8.
Includes physical patch plan, original interval extracts, exact guard
prefixes, native parser/rewriter, original/new local KMBs, full SDK
neutral split/replay code, source and receipts. mux.plan SHA256
50aa388cc9a46a461cb1007556459f765eac06209e236bca2f0e124a8861c077.
No main/competition changes. Keep original lower-instruction tape for submission.
