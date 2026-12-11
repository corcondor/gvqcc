# Rejected ordered-phase physical rewrite (2026-12-11)

Parent: def25a7d4151738846b8aeacdb1adc38e45a93cc7567f29286af9a3f62f058cd.
Candidate raw KMB SHA256: 371daeabb2c074ba071c1e8df2d27eb78b871e8a1f8f11495426548d27c80fff.
889 qubits, 268782 classical bits, 184790498 instructions, 714920 static paid, 1596836791 raw bytes.

4026 NORMAL cells rewritten to calculate the root conjunction while root/amplitude coordinates are live, apply public-mask parity phase via one selected CCZ, undo the parity transform, and erase the conjunction with HMR and immediate conditional CZ payment. No extra quantum wires; routing retained; SHORT arm not changed. No fixed outcomes or externally injected correct answers in this physical candidate.

Independent serialized C++ replay, forced NORMAL only, same frozen panels and random HMR seed 17:
- Parent: 128 + 131 = 259/512 phase errors, mean paid 282463.453125.
- Candidate: 131 + 137 = 268/512 phase errors, mean paid 326706.61328125.
- Candidate value, workspace and mask errors: zero on these panels.
- Candidate phase masks agree with previous mathematical marker injection. This validates implementation of the marker, NOT general decoder correctness or a reduction in errors.

Zero-syndrome shadow comparison confirmed remaining errors depend on input. Conservative degree<=3, 128-term constraint propagation certified zero HMR replacement sites. This attempt is inconclusive regarding existence of other valid replacements.

Rejected: more errors, >310k paid, SHORT unmodified. No official salts, Native KickMix or Lean verification for this candidate. No adoption or submission.

Reproduction archive delivered in the conversation (binary not hosted in this repository):
GVQCC_889Q_371daeab_ordered_phase_REJECTED.zip
214641896 bytes; SHA256 a22318e85db9a8e7596588da099a83d057974cbe04807dc143dc9142c002d8f3
Compressed full KMB: GVQCC_889Q_371daeab_ordered_phase_NOT_REPAIRED.kmb.zst
211255314 bytes; SHA256 2d40df2590eba5530c2155f2362971e2c01041dd8d8d10225b271e0609794e5a.
Archive CRC verified; contains full KMB, generator, replay, frozen panels, logs, receipt, constraint experiment and reproduction instructions.
