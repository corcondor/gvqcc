# DQI direct residue echo: PR438 + PR442 (research)

This is a new physical **post-factor** module, not a raw-syndrome decoder or a full score improvement. Keep #443/#428 whole 316k circuits unchanged. No submission or merge.

#438 reconstructs weighted amplitudes by scaling and product operations in both directions. #442 extracts the physical L,H polynomials in a separate v5 diagnostic, but neither source proves a cheap reversible factorization and packing seam.

Given a known split quadratic X^2+bX+c with nonzero distinct roots x,y, b=x+y, and H mod quadratic = h0+h1 X, use h0 as dirty payload. Compute h0+=h1*x, evaluate the phase at x, move x to y=x+b, add h1*b, evaluate at y, add h1*y to restore h0, and restore x. Exactly three rank42 products and no extra amplitude register. Only c/b^2 and Artin-Schreier normalization remain in the initial chart. Public scale correction required to interpret the physical H weights must be performed and undone separately; the module expects already correctly transformed masks. In particular, the fitted scale in #442 is not an all-domain proof.

## Measured on serialized KMBs
Same 4096 root/weight/mask fixtures, weights 0..35, three independent HMR histories per fixture. Compare old and new input encodings of exactly the same phase contract, not bitwise equal inputs. Independent C++ replay checks value, work, public mask, private bits and phase.

| module | Q | paid mean/static | ops | checks | errors |
|---|---:|---:|---:|---:|---:|
| #438 |895|35109|5089710|12288|0|
| direct |895|34429|3826096|12288|0|
| direct |900|34254|3792671|12288|0|

895Q normalization forward/reverse 1836 each, phase 30757, 16204 HMR, CCX 34429, CCZ 0. SHA256 fb8fc1a600407a8159c2b6734d667c27420cf7113fd20d450b0c9cc7c2af24e9.
900Q SHA256 f7d9409f193e4d76f5a1d22b0440d690b9b35cf235762d7330b791a6c04f68ba.

## Conditional full-circuit budget, not a predicted score
#428 exact raw SHA 8fee4d46e66eff350209c9f47d9189ef16cc6fe757ea0b54132be27387755fa7. Its archived fresh 512 mean is 316104.349609375; old 4025 phase windows mean 44177.9765625. With equivalent replacement by the 895Q donor, remaining conversion/return budget is strictly <9644.626953125 average paid to reach <316000; 680 more than #438. Must include gauge, ghost data, factor/residue transformation, restoration and errors. For original #428 instruction counts, IF the entire old 4643652-command region is removable and IF the #442 paired affine chart (154168 roundtrip instructions, extracted on v5) ports exactly, then 498903339-4643652+3826096+154168=498239951 before nonlinear connector and other corrections (760049 commands headroom). This is not a physical splice. #443 496702928-op baseline provides more potential headroom, but savings within a replaced region cannot be counted twice. #443 also reports a separate 498524055-op configuration with ordinary mean 316088.259765625; this is not our new measured score.

Only ten clean lines reported in #442. Current module assumes 55 clean lines initially at 895Q, plus subsequently certified loans. Additional 50 varying wires cannot be declared clean. Raw L/H to factor-residue coordinates needs reversible factorization, ghost retention, and coherent variable degree. No approved raw-S seam. Attempted rebuild of #428 from existing #428/#412 sources reached SHA-matched v5/adopted/mux, timed out before compiling the complete v6.2 binary. No whole-circuit output claimed. The module is not a valid submission on its own. Native KickMix not available locally for the new circuits.

## Reproduction
Use the owner #438 source archive (including upstream licensed donors and the original KMB). Run make_direct.py from its repro directory, then:
```sh
python direct_residue.py 895
# To generate 900Q with the patch-produced script, run separately:
python direct_residue.py 900
g++ -O3 -std=c++20 -march=native direct_verify.cpp -o direct_verify
g++ -O3 -std=c++20 -march=native paired_old_verify.cpp -o paired_old_verify
./direct_verify direct_residue_895.kmb 8 3
./direct_verify direct_residue_900.kmb 8 3
./paired_old_verify weighted_borrowed_895.kmb 8 3
```
The companion ZIP contains the original executed direct generator, not only the patch recipe. Validate serialized SHA and receipts. Local proof covers in-place transport assuming distributivity, phase contract and arithmetic budgets; not the full compiler or decoder. #442 paired chart and #443 full-tape compression are distinct dependencies, not new results in this PR.

References: #438 weighted CRT, #442 paired physical code, #443 instruction compression. Gidney (2018), Halving the cost of quantum addition, DOI 10.22331/q-2018-06-18-74; Low, Kliuchnikov, Schaeffer (2024), Trading T gates for dirty qubits in state preparation and unitary synthesis, DOI 10.22331/q-2024-06-17-1375. Reuse licensed sources with attribution. No raw user panels or binary committed.
