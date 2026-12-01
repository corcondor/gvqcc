# Expected paid: guarded polar transport and symbolic control simplification
Exact full #488 source SHA256 4400707e65260205c82a7cdc66df32ce21bdbcf8e223c92d8b28c33726b3f98e, 36Q, 35340 operations, expected executed paid 1435 (exact rational BDD).

Completed local experiments:
- 41 positive-budget fixed/early HMR cuts, 8192 training lanes. No target in sampled quadratic span, even allowing arbitrary affine factor controls.
- Guarded affine transport: 1744 CCX/CSWAP starts, 31483 steps, 1412 paid pairs, zero exact merges.
- Phase debt and HMR debt transport, including nonlinear conjugation when the rank-one form survives: 34252 steps, 1780 paid pairs, 685 phase-debt crossings, 26 HMR-debt crossings, zero admissible merges/erasures.
- Uncapped BDD-valued symbolic affine coefficient analysis over all 35340 operations and 1751 paid sites: zero constant/equal/complement control simplifications. Capped canonical product-plane reuse: 114 reused symbolic product atoms, zero affine replacement fits. Uncapped canonical product reuse timed out after the 22000-op checkpoint; not a completed run.

No positive paid reduction or new circuit. No official verifier run, no score claim, no main merge or submission. The local reproducibility bundle contains the complete scripts, logs and exact source binary. The Lean file checks local identities only, not whole circuit equivalence or an optimality bound.
