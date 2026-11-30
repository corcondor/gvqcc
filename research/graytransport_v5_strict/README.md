# GrayTransport v5 strict semantics audit

Research only; stacked on #410 (98d5bc1f2815ced9589004362f9ce419aac2e109), inherits its temporal Toeplitz/HMR proofs. No KMB/NPZ/raw panels, no change to main or adopted or submission. This is not a proof of the full decoder. In particular the 68 dense restoration errors and zero phase errors remain.

Source archive GVQCC_GrayTransport_Integrated_Sources_Receipts.zip re-opened and independently audited:
- raw final KMB SHA256 53af3b2fc9285a3ffab0deab4f42ad822725f30c175422e0412d69fc8f355b6a;
- compact_lifetimes.cpp / audit_mapping.cpp: 1001428 old IDs, exactly 475147 non-sentinel IDs, sorted images equal [0,475147); first 49140 public IDs fixed. Map bytes SHA256 8dac15889a9712096a1f64f1ba82c220b363486c0dbb02c140baff4cc0c8e3e5. Rechecked actual map in Python in this turn. Previous C++ full-column audit reports 887214548 classical references. No aliasing of live IDs in this concrete mapping.
- mapped_intervals.tsv and mapped_patches/: independently checked all 154 ranges nonoverlap, exact patch headers and new gate counts, sum old range lengths 615464. Previous C++ seam audit established old records match; that alone does not establish replacement semantics.
- gray/gray_joint.cpp and gray_joint_fused.cpp lines 20–41: comparison-exchange fusion and negative guard for saturating count.
- 2624 paired whole-circuit replays recorded in prior receipt, not an exhaustive proof.

Semantics.lean proves injective classical-ID relabelling commutes with guarded actions, fixed-coin HMR, scope capture/pop and arbitrary-length composition. The payload is abstract (can contain quantum values, sign/phase and paid counters), and each physical opcode must implement the corresponding semantic action. Model uses a common measurement history and the pullback of the initial classical store. Unused old IDs are excluded from the domain of the injection. It proves a splice theorem with a boundary-equality premise, comparison-exchange bit identities, HMR product debt and numeric resource inequalities. It does NOT verify KMB parsing, establish the splice premise for all 154 patches, prove decoder correctness, certify probabilistic collision guarantees, or report a new score. Native KickMix/full official check remains separate.

Newest 60-clean detector archive independently located: 640 static/expected paid, requires 60 clean and retains 24 spectators; it solves only the workspace-count condition, not AB+CD coordinate equivalence or net paid reduction. Not connected to v5; no false claim of 613 detector integration.
