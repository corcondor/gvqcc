# Chemistry #422: time-dependent measurement-layer coordinate change

Research only. Parent #422 commit 546b749ba891729da856046833fe4a92fae9cd7c, actual final iter4: 3262 CCX/pass, 128Q, 301789 ops, unit model depth 76211. Archived official score 247459615.7063048, both salts 78016 shots PASS, submission SHA256 408b10b002dd7dc750ee260766a166b7d7052bc8fa61b3f15f3744b098110d5a. NPZ SHA256 dcc713f35fcbe66ea80225b81363a8801893a9dbbf1ebf52f89b1b6ebfd06988. Parent KMB hashes checked against its archived independent receipts. No official new score claim.

## Architecture (different from #430 fixed measurement-free polar tensors)

A window is closed under every HMR event and all its associated conditional phase gates; no classical measurement value used outside it is changed. For two reachable endpoints (2438 rows), let E and X be the entry and exit affine function spaces including the constant. The number of paid increments needed is bounded below by dim(E+X)-dim(E), but the quotient rank is NOT an achievable multiplicative complexity bound.

The ten wired banks' terminal 24-product windows have full entry rank 128 (excluding constant), 46 exit dimensions, and 10–12 new quotient directions. Extract a common stable chart: 16 shared coordinates + 82 HMR cache coordinates f_i + 30 dirty output accumulators. Original phase certificates are f_i=P_i(f,S). Each P_i is a sum of affine/quadratic functions; all dependencies are on later measurement coordinates in a topological order. The 30 accumulators can be updated by the 24 original products using a dirty fanout sandwich; they are not used as nonlinear controls.

Construct dependency layers: a ready layer contains cache directions not read by any remaining phase certificate. If A_t is the matrix of all pending product control forms restricted to that layer, retain only rowspan(A_t). Complete the retained rows to a basis of the current layer. For every discarded row l, measure l*f and repay its phase using the same row l applied to the original certificates, XOR_i l_i P_i. The other layers are unchanged. Every retained product control is reconstructed by a reversible affine chart change. A new classical scratch slot is used only inside the closed window. Repeat as the pending control span shrinks; conservatively do not open a deeper layer until the earlier layer is empty. This replaces the physical measured variables, not merely their order. All output accumulator updates and phase repayments are checked independently after serializing the actual KMB.

## Measurements

- 1057 HMR-closed windows; 44 rank gaps. Retaining the entire entry and exit simultaneously cannot fit 128Q on any of the 44. The Bank 0 smallest three-product window fails the stable/independent hypothesis.
- 10 stable wired terminal windows: full-entry left-factor search 3269 lefts, full right-factor kernel, 720 basis directions, all singleton old-product directions; no strict reduction.
- 300 distinct scheduling trials (30 per wired bank, including two deterministic orders). Original early HMR count before last CCX in those windows = 0. Rebuilt: 265, 114 of all 820 replaced measurements are nontrivial linear combinations (not necessarily early). 13–17 dependency layers per bank; 240 old CCX physically regenerated, 240 retained. Max model angle width 128Q. Original 3262 CCX/pass, new 3262, CCZ 0; 1814682 commands (not optimization objective). No accepted paid saving.
- Independent full family replay: 36570 transitions, 3671628 phase-address checks, all pass. Independent parent-relative replay of modified banks: 39008 legal address/independent-five-tag rows × 30 symbolic affine target bits per bank, 390080 total rows; both states equal, both all HMR coefficients and constant phase zero. The checker rejects nonlinear free-data controls and measurement/phase of arbitrary-data directions. This establishes relative correctness, not the parent's strict arbitrary-input XOR contract. Official KickMix unavailable in local environment; not run.
- Separate clean-carrier strategy (all 24 products stored at once) timed out after 9 banks; reached width estimate 140–143, exceeds cap. Do not describe this as a complete run.

## New nonlinear carrier experiment

In the free-space architecture, a new g=a*b outside the span of all old entry/product directions may serve as a second-stage control. For each g, extend U by g, test g, g+x, g+y against all right factors in the 99-dimensional (including constant) pure chart. Reduce new products modulo U+g; old-product quotient directions and residual g coefficient must be jointly repaid. 960 distinct carriers (96 per bank), 2880 full-right-factor kernel tests, 91 basis directions, all singletons; no strict net gain even before the lifetime test. New carrier generation costs 1 CCX; a saving needs downstream+1<old. No nonlinear-carrier physical replacement accepted. This is a finite dictionary + one carrier model, not a lower bound on general synthesis. The reported default best cost in lift.json is the unchanged fallback, not a realized carrier circuit.

## Recipe

Use companion archive GVQCC_Chem422_PhaseLayer_NonlinearCarrier_RESEARCH.zip (SHA256 08ee8e90605f6b7b9c5f488a76a2d2981290283bdb9e7b71bedbc2e7b9a4ea8e, 1851626 bytes). Includes complete executed sources, exact serialized KMBs, receipts, README_JA, license/notice and SHA manifest; NPZ omitted, use owner's pinned #422 iter4 parent. No raw angle data or binary in public repo.

    python scan.py /path/to/iter4 scan.json
    python synth_search.py /path/to/iter4 synth.json --extra 128
    python layered_compile.py /path/to/iter4 rebuilt --trials 30
    python relative.py /path/to/iter4 rebuilt relative.json
    python nonlinear_lift.py /path/to/iter4 lift.json --limit 96
    python verify_native_extended.py rebuilt --out rebuilt/independent.json

Python 3 + NumPy. Parent SHA and per-bank KMB SHA in scan/build receipts. Strict Lean 4.35.0 formalizes row evaluation, HMR recoding, pending control preservation, fanout, nonlinear carrier expansion and cost. Numerical rank, extraction, actual circuit compilation and entire verifier are not formally verified by Lean. No adoption, merge or submission.

## Literature (primary sources)

- Kornerup, Sadun, Soloveichik, Tight Bounds on the Spooky Pebble Game: Recycling Qubits with Measurements, Quantum 9, 1636 (2025), https://doi.org/10.22331/q-2025-02-18-1636 — measurement-assisted space/time tradeoff.
- Quist, Laarman, Trade-offs between classical and quantum space using spooky pebbling, LMCS 21(4), 29 (2025), https://doi.org/10.46298/lmcs-21(4:29)2025 — joint classical/quantum resource scheduling.
- Meuli, Soeken, De Micheli, Xor-And-Inverter Graphs for Quantum Compilation, npj QI 8, 7 (2022), https://doi.org/10.1038/s41534-021-00514-y — nonlinear synthesis, Clifford frame and pebbling.
- Gidney, Halving the cost of quantum addition, Quantum 2, 74 (2018), https://doi.org/10.22331/q-2018-06-18-74 — phase repayment of temporary AND.

Next distinct target: replace the layer independence restriction by multi-layer quadratic directional-derivative kernels, allowing recoded constraints and phase-preserving basis exchange. Jointly synthesize two or more fresh nonlinear carrier coordinates and require real paid reduction. Do not repeat the singleton tests unchanged. DQI #428 (complete 900Q v6 derivative, 22 executed paid saved over 2624 replays) is the newest accessible full-tape improvement; #432 is a 27930-paid post-root donor without raw-S seam. No new DQI circuit modified in this PR. Follow AGENTS.md.
