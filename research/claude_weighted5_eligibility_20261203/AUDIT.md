# Weighted5 DQI: static soundness audit (2026-12-03)

Scope: `pkg/receipts/weighted/*` read only (nothing from the package compiled or run), official `dqi` verifier source,
and small local experiments with kickmix 1.0.0. The 3.7 GB KMB was NOT opened. Nothing pushed or submitted.

## Verdict
No defect found in the wrapper logic. Not yet confirmed on the real file: that the KMB matches the emitter, and that
`live_tail.txt` is a sound liveness closure (run `w5static`, below). Decoder correctness itself is statistical only.

## Checked, could not refute
1. Equivariance. Rotation e'_{j+s} = e_j gives S'_i = alpha^{(i+1)s} S_i, E'_j = E_{j-s} (mod 4095), phase invariant.
   Emitter does exactly this; post applies shift 4095-s to mask and syndromes. kickmix GF2Field(12): modulus 0x1053,
   primitive 2 (same as emitter). All 560 constant multipliers (4 shifts x 70, forward and inverse) re-implemented and
   verified; gate totals 18,250 / 18,168 reproduce pre = 400,571,647 and post = 779,900 to the op.
2. Isolation. Each prepass: private bits [49140,B) zeroed, mask fully rewritten, counter cleared; candidate copied
   before the shadow slice; best/sel/save initialised at k=0. After the loop private bits are zeroed and live bits
   restored from `save`. All 49,140 mask bits are in `live_tail.txt`. kickmix: PUSH_CONDITION is latched, so the
   neg_scratch reuse is correct; HMR under a false condition does nothing. Cost counter max 50,647 < 65,536.
   Selection depends on the mask only (no HMR, no gates in pre), never on the syndromes or real outcomes.
3. Compaction (compact.hpp). Both rewrites equal for every allowed aliasing of t, g, c and an outer-scope bit
   (180 + 240 cases in kickmix); negative control shows the t != g guard is needed. Captures break pattern windows.
4. Stitching. Header words 32.. are ops, 3q, 2q, 1q, bit, cond counts (confirmed with kickmix serialisation); emitter
   updates exactly those and the bit count; sections 10/11 are copied unchanged (11 holds INFO_TAG text, and the
   prefix cannot contain tags).
5. Counting. Score counts executed CCX/CCZ/CSWAP per shot (kickmix test); wrapper adds none, qubits stay 900.
   A reset of a dirty qubit gets a random phase in kickmix (so the verifier can see it); tagged (negated) condition ids
   are rejected by the loader. No verifier flaw is used by the wrapper.

## Open / adverse
- [high] 33.62430 assumes 0 errors. Official formulas: 1 failure in 102,400 = -0.051 combined points, 2 = -0.095.
  Claimed gain over #632 = +0.00017. At the quoted ~1e-5 failure rate, about one failure per run is expected
  (P(0) about 0.36). The comparison with #632 would be decided by which test set each hash draws.
- [medium] Liveness closure unproven (only the list is shipped). A missing bit would read 0, maybe only on rare paths.
- [medium] Parent a3b24cb4 absent: "tail verbatim" and "prefix = compaction of parent prefix" are not verifiable.
- [medium] Inherited decoder failures remain. On the OFFICIAL distribution rotation should not change the rate
  (shift is chosen from the mask only; error distribution is shift invariant), assuming failure depends on the error
  word; per-input failures can differ from the parent in both directions.
- [low] 3.4x more ops than the parent. kickmix holds a circuit at about file size (7 bytes/op measured on a 2.4M-op
  file), so RAM looks fine; no op/size limit in the verifiers. "499,000,000" is the lineage's own CI/Lean assert.
- [low] Our `pairsim2.cpp` models R as a silent clear; add the random phase (or count dirty R) before using it here.
- [info] Lean: see below. `__main__.py` (read, not run) only hashes, runs zstd -d --long=27 and re-zips.

## Lean
WeightedSelector.lean: p<=q -> p+c<=q+c; min a b <= a; constant inequalities; subtraction of receipt numbers.
Snapshot.lean: Boolean mux identities matching the compaction rewrite (no aliasing or latching in the model),
a vacuous `restore_live`, commutativity, arithmetic. Nothing refers to the KMB, rotation, liveness or stitching.
Not compiled (per package README).

## Executable checks
A. Static check of the real file (own code, tested on a synthetic miniature: correct file passes; dropped live bit,
   dropped mask bit, dropped rotation gate, stray POP, tail naming an added bit all fail).
   Copy of `w5static.cpp` is already in `kern/` next to `kmbm.h`:

       cd w_push35/weighted5/kern
       python -I mk.py w5-static ../audit/main_w5static.py w5static.cpp kmbm.h --ds <account>/gvqcc-claude-w5pkg
       cd kg/w5-static && kaggle kernels push

   Pass = "RESULT PASS"; expect pre 400571647, tail 50274421, post 779900, B 707918, live 110571. The guard-table
   line is informational: 7553 sites on Toffoli-like gates would support "tail copied from the analysed parent";
   a lower count is not a failure (the index convention is undocumented).
   If liveness reports at-risk bits, they are candidates (the analysis over-approximates): confirm in simulation by
   comparing, per shot, the bit right after the selected chart's prefix with the value the tail actually receives.
   Statements under "Checked" that concern the emitted circuit rest on the source until this passes.
B. Official verifier report: status, value_errors, phase_errors, and circuit_sha256 == 5f2aadc0... (canonical file).
   Extra salts give a failure-rate estimate.
C. Paired failure count against konrad 3fb3bafb on official-distribution and low-weight inputs (compare each circuit
   with the expected phase, not raw phases with each other); >= 1e6 shots to say anything about 1e-5 rates.
D. Optional: Lean 4.35.0 compile (confirms only the identities above).
E. Before any submission: re-read the organiser's eligibility post (discussion 756131) and the rules.

## Files
`audit/w5static.cpp`, `audit/main_w5static.py`, `audit/kmbm.h` (copy of our parser), `kern/w5static.cpp` (copy).
