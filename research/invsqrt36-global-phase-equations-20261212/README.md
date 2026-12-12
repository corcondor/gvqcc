# Global guarded phase equations — research-only score-neutral candidate

Original circuit author: Syed Asad Ali. See the inherited [NOTICE](../invsqrt36-conditional-arithmetic-20261212/NOTICE) and [license](../invsqrt36-conditional-arithmetic-20261212/LICENSE.txt). Parent: [path36.kmb](../invsqrt36-conditional-arithmetic-20261212/path36.kmb), fixed commit 8d8824df57fb8d9d074f1f367a46c7482a13c5d6. Not submitted or adopted.

The full KMB is parsed directly. For each measurement-guard version, expand Z/CZ/CCZ signs in independent symbolic wire epochs. Unconditional affine operations update their equations; any nonlinear or guarded write introduces a new independent atom (a conservative relaxation). Eliminate the phase columns over GF(2) with free columns first. Explicitly XOR all deleted polynomial columns per guard and require zero. Guard versions are taken at push time; each classical write creates a new epoch. No rotation, HMR, arithmetic or classical control is changed. The identity therefore holds for all assignments of the formal symbols and all classical histories in the basis-permutation/measurement KMB model. This is not a native official verifier run.

- Full real KMB: 22,083 -> 22059 instructions.
- 24 deleted sign gates; 0 paid reduction. Width 36, rotations and expected paid inherited unchanged (1,427.6875). No new score claim.
- Independent bit-parallel replay of the removed sign parity: 8,192 input/history pairs for each of two fixed seeds; zero mismatches.
- Candidate SHA-256: `9f8a911a815413c4f1d7b45699ddff78524135d5fc658ab6f1713f664901785b`.
- Parent default/notebook costs 59,936.483689 / 59,936.535830 (parent receipts only).
- Official candidate shots: 0. No official PASS claim.
- Failed paid hypothesis: sample affine replacements at ops 15833 and 15894. The first fails on 3,219 of 3,133,452 legal inputs with a fixed activating measurement history (first x=1482); do not use the sampled equation. Neither paid replacement was applied.
- Run `python optimize.py` to recompute the symbolic certificate and compare the generated KMB byte-for-byte. The JS execution produced and checked the binary; the Python reproduction has not been separately executed in this session.
