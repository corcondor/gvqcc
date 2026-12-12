# Three-row CSA joint arithmetic result

This concerns the existing merger operations [15961,16077), before the two-row replacement shifts downstream offsets. It uses all 11,520 distinct legal local words obtained from the pinned merger. Grant the three original first-column products as already computed (they still cost three ANDs in a circuit). From this rank-18 entrance, two independent output directions must be generated and six independent total directions are available in the rest of the original arithmetic trace. A five-product implementation confined to that trace must fit within one of 15 hyperplanes containing both output directions.

Twelve fail even relaxed quadratic closure. Three reach rank 23 under that relaxation, but the solver fixes a first affine factor, eliminates the other factor's coefficients outside the target trace, and checks that an actual nonzero new product direction is obtained. All three stop at rank 22. Each last cut exhausted all 2,097,151 nonzero first factors modulo constants. The procedure is exact for each fixed target space because every realizable product is included in the fixed-point search, independently of product order.

This excludes 9→8 data ANDs with the first-column products fixed and the remaining trace confined to the old span and local wires. It is not a lower bound on unrestricted three-row synthesis: a new nonlinear carry coordinate outside the old span, replacing the low-column products, borrowing nonlocal wires, or changing the boundary are not covered. The experiment is separate from the one-paid score improvement in csa5_merged36.kmb.

Run `g++ -std=c++17 -O3 first.cpp -o first.exe` and `python three_row_exact.py` on a Linux-compatible g++ toolchain with the pinned parent and KickMix.
