# InvSqrt temporal dual-guided phase feature selection (REJECTED)

Original builder: Syed Asad Ali. Full inherited NOTICE and Apache-2.0 license included. New research integrates #614 temporal lifetime ideas, #615–616 affine frames and product banks, #679 partial Boolean rank completion, and #685 phase minimax refit. #684's 88-error 32-angle tree is a separate historical candidate. No main merge, adoption, Kaggle submission, or score improvement.

Pinned parent f5d4cad34d4d5fa93f8950db8916ee9bc532087689bb0e210f58eef0a6c012e4 (36Q, 33 precision rotations; prior #685 official cost 60109.68 with one shot/x). Parent was obtained from owner library and SHA verified; do not redistribute the parent here. KMB op indices in this directory are zero-based binary opcodes, not text line numbers.

## New algorithm
1. Capture the time-indexed live Boolean features u_j(x) directly from the parent.
2. Remove two angles, optimize the remaining coefficients under a uniform absolute margin constraint on active care inputs.
3. Use signed dual multipliers lambda_plus-lambda_minus to score a new existing feature c by |lambda^T c|, then refit on its actual binary column. Full-domain verification is separate; a dual heuristic is not a global sparsity certificate.
4. For fixed other 31 angles and summed replacement angle, use GF(2) column rank on forced labels to screen all unconditionally accessible cuts for any affine selector. This rejects arbitrary XOR combinations, not just a list of short masks. At ten selected cuts also screen degree <=2.
5. Test direct bit replacement, XOR/AND pairs, and isolated phase-only gate lifetimes. Respect HMR phase debts and clean-workspace restoration in any future physical patch.

## This session's measured results
- Independent exact full-domain 128-bit replay of pinned parent: 0 restoration and phase errors in each of two histories; minimum margin 58,803,291 units (2^-64 turns). One history all HMR coins zero; second common random coin per executed measurement instruction shared across x (seed 20261212). These are NOT official histories, salts or expected paid.
- Fixed summed two smallest angles using per-rotation rounded 64-bit screen: 416263 forced-one, 437759 forced-zero, no conflict, margin 58803290 units. (Screen rounds each rotation separately; exact final replay accumulates 128-bit phase and rounds once.) 23853 care/sample inputs, 8104 distinct direct bit patterns; full evaluation of top 40, best 1108 violations at zero margin, 3954 violations at parent margin.
- 83177 sampled pair XOR/AND patterns at cuts 8700..11700; 102 distinct full-domain patterns among retained candidates. Best fixed-angle tolerance failure count among reported candidates 1106, still fails.
- All-cut rank screen: 5989 forced input labels, 21269 distinct quantum states outside conditional scopes, zero affine matches; all ten selected cuts also rejected by quadratic span. Only for fixed other 31 angles, fixed sum, target parent margin, zero measurement history. Does not exclude angle refit or multi-time accumulation.
- 528 pairs of original precision rotations, 3168 choices of two levels among original four, sampled screen; only original smallest pair had zero sampled failures at parent margin; that pair also has zero full-domain oracle failures. Not a theorem for arbitrary replacement angles.
- Direct paid substitution: 1652 active CCX gates screened on 20405 input/coin lanes, no affine candidate. Six isolated phase-only one-paid lifetimes had no exact affine replacement at the phase cut or other sampled unconditionally accessible cuts (22775 distinct states on the separate relocation screen).
- Dual-guided search: 3867 sample inputs, 11615 distinct direct features; four dropped-pair choices, top 16 dual-ranked features with both polarities; best sample margin for each ~ -3.898748e7 units. No candidate can pass the full domain if it already fails this subset.
- Rejected actual 32-angle circuit SHA 706ac7bf4e88d68bb34ee46e2f8f5349336b0b3816659da2807f941fe947d879: 36Q, one fewer precise rotation, no new paid gates. Full independent 128-bit replay, 3,133,452 x each for two histories: 89 phase violations each, 0 restoration failures, minimum margin -38,987,485 units. Reconstructed byte-for-byte. DO NOT ADOPT. Raw parent not uploaded; patch reconstructs exact rejected binary. KickMix, official verifier and Lean not installed/executed here.

## Reproduce
Python + NumPy + SciPy. From this directory:
```sh
python audit.py /path/to/InvSqrt_36Q_1432_75.kmb --rank --verify
python dual_search.py /path/to/InvSqrt_36Q_1432_75.kmb
```
The combined audit/dual source was assembled from locally executed component scripts; the remote copy is not independently executed in this session. See candidate_receipt.json for exact angle words and independent replay results. The rejected binary is not a usable submission.
