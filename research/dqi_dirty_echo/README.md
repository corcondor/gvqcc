# Packed-root dirty-table echo with an asymmetric cached adjoint

Research donor extension of PR #425, not a full DQI replacement. Latest full 316k comparison checkpoint is #428, not the old v5. The #425 packed-root input contract has 35 root/amplitude words (12+12 bits per slot), 840 data and 60 work lines. Its parent raw SHA256 ee7430878926cb8cbc99725dee61080718acdb7aeb35cb9ba669f12b3c46ba9b was recovered and verified, as was the old a66ace602a89d3d36f06c06164b68e9d8497cffe3dd91603cd289ff8c54b0247.

## Mathematical architecture

Möbius transform the public table coefficients, split the 12-bit root as 4 low and 8 high bits. The 16x12 table of high-side evaluations is held on 24 clean and 168 borrowed data lines from other slots. For each scalar table entry, with u = low monomial times amplitude bit, dirty value d and lookup increment v, the two phases ud and u(d+v) XOR to uv. Apply the lookup again to restore d. The identity is pointwise for arbitrary dirty values, so no basis-state or independence assumption about the borrowed register is required. On clean targets the first phase is omitted.

A canonical high-side DFS covers every mask. Select 33 cache masks with dynamic programming over the prefix tree, retaining those values across both lookup passes; only three additional transient quantum lines are needed. The two complete clean rows are low masks 15 and 7, which avoids two low products on the first traversal. For each slot:
- high CCX = 2*247-33 = 461;
- low CCX = 9+11 = 20;
- CCZ = 2*12*15-24 = 336;
- paid = 817; width = 840+24+33+3=900.
  
Separate ledger variant: cache contains all half-basis products from a 5+3 split. XOR the HMR coins of each mixed monomial into one classical coefficient. Repay once using CZ between cached half factors; then clear the basis in reverse degree order. No added paid beyond the same 817/slot. This differs from simply reordering the original #425 chain.

## Actual serialized KMB results
| variant | CCX | CCZ | HMR | paid | ops |
|---|---:|---:|---:|---:|---:|
| old |5460|26460|5460|31920|4075208|
| #425 |4270|26460|4270|30730|4074222|
| echo, 42 clean |17675|11130|17675|28805|4095473|
| echo, 53 clean |17920|10745|17920|28665|4095823|
| cache, 33 retained/3 transient |16835|11760|16835|28595|4093583|
| cache, 4 retained/5 transient |17780|10815|17780|28595|4095473|
| 5+3 ledger |16835|11760|16835|28595|4109029|
| 4+4 ledger |17220|11410|17220|28630|4110394|
| SSA ledger |16835|11760|16835|28595|4125864|

All six new non-SSA variants were independently checked as serialized KMB using C++ (3072 shots each, five error counters zero). The 33-retained cache, both ledgers, SSA ledger and #425 parent were also checked with native KickMix 1.0.0 (3072 shots each, all errors zero, paired input panels within each engine). Different HMR schedules do not imply identical measurement-event histories. Native reaction depth is 12 for #425 and 60 for cache/ledger/SSA. A separate grouped dirty-bank allocation reached 95 (structural diagnostic only, not replay-admitted). Time tradeoff remains unresolved. Prefer cache4_3_33 as the smallest-instruction 28595-paid candidate. Full DQI score not changed.

Selected raw KMB SHA256:
- cache4_3_33: 0c9df26d94820dab3b8342b23fa9fb7ece44747ed674d09f591c0b925528228a
- ledger4_3_33_5: 337c642f90f38ca17363ce72c855e9aa17d385668f9582257d60762fdf53b9f2

## Reproduction
Use the separately delivered research ZIP. Source hashes:
- cached_echo.py 988ccf18a59ea29155ebcd530f1454a44320986fbc840a4f29d7c5d18499e2a8
- ledger_echo.py c82aa1488255a97b246de7bb5242895e4c1bc068886227dd4815d5f461796403
- native_verify.py 30b3fabfe47d294689a6e141d97b3473c2c16ebff51d6e228b0461f4b4c74cee

```sh
python cached_echo.py cache4_3_33.kmb 4 3 33
python ledger_echo.py ledger4_3_33_5.kmb 4 3 33 5
g++ -O3 -std=c++20 -mavx512f -mavx512vpopcntdq verify_root_phase.cpp -o verify
./verify cache4_3_33.kmb
python native_verify.py cache4_3_33.kmb 512
python native_verify.py ledger4_3_33_5.kmb 512
```

Lean: DirtyEcho.lean covers dirty data restoration, scalar and list phase echo, HMR debt merge, Möbius laws, exact DFS cache masks and path budgets, 5+3 factor availability and 65536 concrete mask/input pairs, paid and width. Consult actual GitHub Actions job status, not registration alone. It does not certify the generator or whole circuit.

## Literature and next physical boundary

- Low, Kliuchnikov, Schaeffer, Trading T gates for dirty qubits in state preparation and unitary synthesis, https://arxiv.org/abs/1812.00954 : motivation for borrowing dirty space; the present echo is a direct phase contraction without SelectSwap.
- Gidney, Halving the cost of quantum addition, https://doi.org/10.22331/q-2018-06-18-74 : measurement-based temporary AND cleanup.
- Khattar et al., Verifiable quantum advantage via optimized DQI circuits, https://arxiv.org/abs/2510.10967 : decoder interfaces and space constraint.
- Bostan and Mori, https://doi.org/10.1137/1.9781611976496.14 : recurrence evaluation, not proof of an efficient contraction against arbitrary public masks.

#428 raw-S physical seam is not established; do not subtract 2135 from full-circuit paid. A root-free contraction may use the locator quotient and syndrome functional, but arbitrary public tables still require modular reduction and a verified physical interface. A new full candidate must satisfy repository AGENTS.md, with independent panels, error repair, native official evaluation and 499M cap. No main/adoption/submission changes.
