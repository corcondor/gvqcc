# Chemistry #421: dynamic affine chart compiler and nonlinear differential reentry

Research only; no paid/score gain, no adoption, no submission, no main change. Parent PR #421 at a0c649638c56af79e4fb3142c730e4af9ee0cb1c. 15 loaders, 3262 CCX, max 128Q, 301968 instructions, model depth 76610, official default/fresh 78016-shot PASS as recorded by #421. Same NPZ SHA256 dcc713f35fcbe66ea80225b81363a8801893a9dbbf1ebf52f89b1b6ebfd06988. Chemistry instructions are not an optimization objective.

## Architecture

Rather than commute a fixed gate set or require individual products to remain in a fixed span, transport the exact difference between the reference and a circuit with paid gates omitted. The nonlinear transport rule is
d_t' = d_t + x*d_y + y*d_x + d_x*d_y,
all in GF(2). Track each HMR event's coefficient difference, and the latest classical slot version. A later cut permits reentry only if all physical wire functions (including the affine constant) span the same subspace and all phase differences can be repaid from still-live measurement bits and available affine coordinates. Synthesize the invertible X/CX/SWAP frame by row reduction. If two omitted gates leave rank deficit one, attempt to synthesize the missing coordinate by one product of current affine forms: solve for a full right factor for each chosen left factor modulo the live chart. No admission based merely on dimension.

A separate virtual-frame compiler starts with 46 independent symbolic input variables, representing logical wire functions as affine forms in physical coordinates and newly introduced symbolic AND atoms. It defers X/CX/SWAP as changes to the virtual map, isolates the target quotient direction when necessary, emits product or phase on chosen affine pivots, and handles HMR with event-associated coins. It uses the Boolean polar identity ab=a(a+b)+a. Each actual KMB is reread and a separate interpreter compares all public outputs, nonzero scratch expression list, measurement-event coefficient vector and constant phase with the parent in a shared conservative symbolic atom registry. This is equality relative to the parent, not a proof of compliance with the arbitrary-target XOR ABI (the inherited defect remains).

A third test treats the 11 address bits and 5 target tags as independent inputs over all 65536 possibilities, with 30 additional independent affine target directions. It asserts that the latter never occur in nonlinear data controls and screens exact live-span membership of each actual CCX product. CZs with free target directions are counted but not phase-verified by this table test; the virtual-frame symbolic comparison and independent endpoint interpreter check phase.

## Executed results

Single deletion: 3262 starts, 402122 cut checks, 140967 nonlinear crossings and 22646 HMR crossings; 389064 cuts outside old span; no equal-rank reentry. Two-deletion/one-replacement: banks 2,4,6,12; 4180 pairs, 267520 cut checks; 10364 contained charts, rank-deficit distribution 2:8960, 3:1198, 4:128, 5:45, 6:14, 7:19. No gap 0 or 1, hence no candidate. These scans use the two reachable endpoints and bounded windows (128/64 nonlinear events). They are not global lower bounds.

Exact table: all 15 banks, 3262 CCX; no repeated exact product and no product in the live affine span. 352 CZs involving free target directions counted, not included as paid data controls.

Virtual-frame compiler: actual 15 serialized KMBs, max 128Q, 3262 CCX, 1108315 instructions. All 15 symbolic comparisons pass. Separate endpoint verifier: 36570 transitions, 3671628 HMR coefficient/address checks, zero mismatches. No new paid reduction; not adopted. Instruction growth alone is not the rejection criterion. Native KickMix/official evaluator not run on this candidate. DQI v5/v6 unchanged in this experiment.

## Reproduction and evidence

Local source/physical KMB archive GVQCC_Chem421_DynamicAffine_RESEARCH.zip SHA256 2b0d562202362a6173a7bc39098347d25d6e2d9e23fa89cbf1268effad98c06d, 15 emitted KMBs, source, per-bank hashes, independent receipts, license/NOTICE; no private NPZ committed or included in the new archive. Supply the exact #421 pass3/ parent and its original NPZ separately. Python3 + NumPy:

    python temporal_quotient.py /path/to/pass3 run_all --events 128 --limit 25000
    python pair_reentry.py /path/to/pass3 pairs --banks 2 4 6 12 --events 64 --gap 5
    python exact_table.py /path/to/pass3 exact_a.json --banks 0 1 2 3 4 5 6
    python exact_table.py /path/to/pass3 exact_b.json --banks 7 8 9 10
    python exact_table.py /path/to/pass3 exact_c.json --banks 11 12 13 14
    python virtual_frame.py /path/to/pass3 vm_all
    python verify_native_extended.py vm_all --npz /path/to/pass3/submission.npz --out recheck.json

Source archive contains all scripts and exact receipts. virtual_frame.py SHA256 83c0d2ab5cd796c2b0bf0d9e95f14fd6e05c1935bf9d649e917cb9f2d74bb84c. Lean checks 13 local transport, HMR, affine and cost theorems; not the numeric rank or entire compiler.

## Literature and next non-duplicate work

- Meuli, Soeken, De Micheli, Xor-And-Inverter Graphs for Quantum Compilation (2022), https://doi.org/10.1038/s41534-021-00514-y — joint multiplicative complexity and scheduling.
- Meuli et al., Reversible Pebbling Game for Quantum Memory Management (2019), https://arxiv.org/abs/1904.02121 — constraint-based reversible memory reuse.
- Boyar and Find, Multiplicative complexity of vector valued Boolean functions (2018), https://doi.org/10.1016/j.tcs.2018.02.023 — synthesize full output jointly; do not equate a rank gap with a realizable AND count.
- Morse, Unrestricted Boolean Multiplicative Complexity of Four-Term Binary Polynomial Multiplication (2026), https://arxiv.org/abs/2608.30238 — nonlinear feedback/Boolean idempotence and higher-degree defects; no direct lower-bound transfer to these circuits.

The next architecture must *replace upstream generators* and jointly resynthesize consumers, rather than delete a fixed generator and expect equal span. Include time-varying bases, nonlinear replacements, explicit HMR debt and clean-space constraints in a SAT/CEGIS model, with both arbitrary-target contract and actual KMB acceptance. DQI donor #415, v5 bank quotient #418 and zero-phase v6 #419 remain separate; do not claim DQI improvement. 3260 and <316000 unmet. Original builder Syed Asad Ali (Apache-2.0); chemistry lineage maoxin123 / Team ThemBones and goodpjw2008; #417 and #421 sources, keep notices.
