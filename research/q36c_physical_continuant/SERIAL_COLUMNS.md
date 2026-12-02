# q36c continuant arithmetic with one transfer column at a time

This uses the physical recurrence and the public weights from [PR #596](https://github.com/corcondor/gvqcc/pull/596), pinned to the 900-qubit q36c tape with SHA-256 `3fb3bafb43fe78f55c2d3f8b8ca996dd20738f177992cef3fca227b481ffcc0f`. The arithmetic schedule starts with the first transfer column and accumulates its two contributions from the input polynomial P. It then builds the second column and adds the two contributions from Q with the initial public weight factored out. The arithmetic test covers terminal blocks of three to eleven steps and compares both polynomial outputs against the original recurrence, the simultaneous transfer matrix, and independent schoolbook arithmetic.

| Terminal steps | Tests | Original variable field products | One-column products before cleanup | Transfer coefficient bits held during application, simultaneous to serial | Modeled CCX saved before cleanup | Modeled CCX added with full reversal of column builds |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 5 | 64 | 160 | 160 | 240 to 132 | 0 | 1260 |
| 6 | 64 | 189 | 173 | 288 to 156 | 672 | 1134 |
| 7 | 64 | 217 | 188 | 336 to 180 | 1218 | 1218 |
| 11 | 256 | 319 | 268 | 528 to 276 | 2142 | 3654 |

All 768 comparisons matched, including zero factors and degree drops. The table converts one modeled variable field product to 42 CCX, as in the pinned arithmetic model. It counts the two retained coefficient polynomials during application. Input, output, build scratch, and input or output restoration are outside that storage calculation. Full reversal of the column builds already raises the product count for every tested length before pricing the other restoration costs.

In the original KMB, the last six stages contain 7,938 unconditional CCX instructions. Starting with all wire values unknown at instruction 89,000,000, direct constant propagation certifies 47 individual wires as zero at the first CCX of the block. Across the interval from instruction 92,623,529 to just before 92,889,261, 51 wires do not occur as operands, including 9 wires among the 47 certified zeros. These counts apply to the original operands and original wire basis. Changes of basis and shorter wire lifetimes would require a separate placement and restoration check.

The independent physical [PR #394](https://github.com/corcondor/gvqcc/pull/394) demonstrates in-place finite-field updates in a triangular map. Reusing that method here would require a physical schedule for both output polynomials, a bank for the transfer coefficients and exact correction of the phases left by measurement-based resets. The arithmetic results give no qubit placement, repaired KMB, executed paid or score.

```sh
python3 research/q36c_physical_continuant/serial_columns.py
python3 research/q36c_physical_continuant/audit_scratch.py /path/to/dqi.kmb
```
