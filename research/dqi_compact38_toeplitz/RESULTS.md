# Compact38 exact Toeplitz24 — research only

Recovered exact post-DCE PR385 raw SHA256 9c2eaf6383f096a9cfad72c13c97f70126f491431d5bf6d4d35b372f92cf79d9. Actual full 900Q candidate with 846959 classical bits, static paid 317980, 945684974 instructions. Raw SHA256 ac0e24c0d086e2f88cf17abbe8fe08ab988252fde8a15a9a514a917a8c279bed. Zstd SHA256 fca8bd814e76e2f42ecb95df2ca9277c96d6c02263a4341a7911cc747a98aa21.

Reproduce Exact38 anchor order and once-only reserve, defer intercept reconstruction, use ripple classical increment and virtual zero padding. Joint exact source/target basis transformations in all 4096 field transpose matrices; 165029 fmadd calls, 11884277 -> 9629718 emitted operations. Physical guarded sparse recurrence and inverse jointly resynthesized: 8228 -> 5877 CX per direction, 840 basis maps/inverses checked. Total 979513005 -> 945684974 instructions against #389, no change in static paid. Still 77651679 more instructions than #385.

Independent full serialized replay on 1312 matched shots:
| panel | n | #385 paid | new paid |
|---|---:|---:|---:|
| ordinary |512|161842414|161842304|
| batch165 |512|161861217|161861096|
| dense |144|45519639|45519595|
| zero |144|40459507|40459155|
| total |1312|409682777|409682150|

All four binary output receipts byte-identical to #389 archived results. 68 dense restoration / 35 phase errors remain; other panels clean. Native KickMix 1.0.0 full serialized candidate, scope-neutral segmented execution, same explicit seed 20261129 and official-source sampler, 8x256 shots: total paid 647367175, mean316097.25341796875, all value/phase/restoration/dirty/mask errors zero, panel cost 1922270554278.0488. Archived #385 same-seed receipt: paid647368066, mean316097.6884765625, zero errors, cost1922273199983.809. Difference -891 paid, mean -0.43505859375; no new direct #385 native rerun. NOT standard 102400-shot verification or Kaggle score. Ordinary matched mean316098.25 remains +9.087890625 versus adopted316089.162109375.

#387's 5040 local value-update saving and #384's 640-paid residual predicate have not been spliced; existing interpolation and different observer/return contracts preclude counting these as whole-tape savings. Full paid implication scan admitted no new deletion. Local Lean identities registered separately. Actual source/receipts ZIP supplied separately (compiler, linear plan, reproduction instructions, sampler, aggregate receipts; no KMB or raw fixture). No submission, adoption, main modification or merge.
