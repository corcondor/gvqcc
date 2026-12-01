# v6.3 paid-only search — rejected, 2026-12-01

Exact full parent raw SHA256: 082aa2fc1d65bcc613746d43804a38021ab3e26ad3fd41150999098b094178e9.
900Q; 498524055 instructions; 317958 static paid = 311032 CCX + 6818 CCZ + 108 CSWAP. No instruction optimization in this experiment.

- Clean product-tree conditioning: 12 origins, 587 paid queries, zero removable. One q268 origin stopped at the 65536-atom cap. For 25 controlled linear windows (586 paid), augmented matrix rank equaled existing paid count in the conservative conditional model.
- Whole-tape affine/product tracking and common-factor / plane polarization dictionaries: all 317958 paid gates covered, 331486 product queries including hypothetical CCZ products, 1459 live-affine-preserving rebases, no certified reusable live product and no removal.
- These are restricted, incomplete abstraction results, NOT lower bounds on actual reachable states or unrestricted nonlinear synthesis.
- PR444's direct-residue 34429 paid / 895Q and 34254 paid / 900Q are components. No raw-syndrome splice from the paired L,H representation in PR442 has been established. No component saving is counted against the full circuit.
- Accepted replacements: 0. New full KMB: none. New full execution, native KickMix, official verification or score improvement: none. Parent unchanged, including existing errors.
- Local replay source and logs: GVQCC_v63_Paid_Only_Exact_Search_REJECTED.zip, SHA256 b5fe0b159fcb913dc3f84b652fdd65237b36130b5b6ff6a46549b968002c7792. Run reproduce.sh with the exact parent. This is a rejected-search archive, not a submission.
- PaidOnly.lean proves only Boolean identities used in the abstraction and the static count arithmetic, not the numerical scans or the full KMB.
