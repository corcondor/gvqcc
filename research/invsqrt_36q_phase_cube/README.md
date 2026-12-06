# InvSqrt concrete terminal phase cube (research only)

Pinned 36Q parent SHA-256 f5d4cad34d4d5fa93f8950db8916ee9bc532087689bb0e210f58eef0a6c012e4, expected paid 1432.75. Source circuit builder Syed Asad Ali; retain original Apache-2.0 attribution and NOTICE. No binary is published in this branch.

The contract is for operations [34117,34241), in particular the q24 HMR at 34213. On the eight local input words [40,7,31,23,37,10,2,26], the surviving frame q16..21,q22,q23 is an affine 3-cube with base 36 and directions 8,16,131. The retired q24 signs have odd parity. The finite Lean theorem checks the cube's formula and the mod-8 phase equations: all seven parity coefficient classes must be odd, hence at least seven T/T-dagger gates on this fixed affine frame if no further nonlinear state changes are used. Clifford phases do not help since Z, S, and CZ contribute even coefficients. This is a local conditional theorem; it is not a proof of full-circuit reachability or a lower bound for a jointly redesigned arithmetic circuit.

No new KMB, paid reduction, official evaluation, adoption, merge or Kaggle submission. This branch only runs the short Lean certificate. The point is to reject a score-regressing fixed-frame T substitution, not to optimize the 37Q donor or count negative experiments as a score gain.
