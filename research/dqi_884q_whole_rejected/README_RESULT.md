# Whole raw-S DQI Thiele integration — NOT ADOPTED
Target: less than 315072 mean executed paid; NOT achieved. The exact 315072 parent was not recovered. The 315844.9447265625 parent in the owner's measurement handoff was located but is not the parent used in this experiment. This candidate is a deliberately rejected research branch, not a submission.

Actual parent is the fixed-profile Thiele + derivative quotient tape (README.md), original hash 94afff1f22bd058a85034a9c1b04335520b3e7aa0f5eb102785e248aaa576f4d. Original declared 900Q but only used wires 0–895; normalization changes the header to 896 and removes four zero fixture wires for native runtime compatibility. Parent native SHA d4d291bfbf53a6e909cae2022061e783cc7b4f13958a9400cb3109e187f31b8d. The actual new tape is 884Q, SHA bb9ad883dcaf8be5ec13b92d0f13c315d83aa88ac821651d9f013b8d0a050709.

| | Parent | Candidate |
|---|---:|---:|
| Physically used width | 896 | 884 |
| Executed paid | 952744 | 771199 |
| HMR | 1218160 | 627115 |
| Instructions | 64557236 | 45854496 |
| Classical bits | 51239 | 79529 |

All 2485 forward and reverse Thiele inversions replaced, with measured old-conjugate debt paid by Z on the recreated inverse word. Forward 66, reverse 75 CCX instead of 102 each. Integrate rank42 multiply-add in 7036 calls and all identified scaling macros. Added 29820 retained classical coin slots, net classical width increase 28290. No claim of novelty of field tower or rank42 themselves. The complete circuit has no host-supplied locator/quotient/selector. It retains parent fixed-chart correctness limitations.

Actual Native KickMix 1.0.0 with numpy 2.2.6: 256 matched executions per tape (2 panels, 64 inputs, seeds 37 and 217). All restore, scratch, public mask and private-bit error counts zero. Fixed-chart panel 128/128 phase correct; broad panel 22/128 phase errors on both tapes. Broad panel is not an official distribution. Independent full binary replay confirmed the same result. These inherited errors are not repaired. Lean not compiled; official evaluator not run, no submission, remote merge, or score update. Cost and correctness gates fail. See inverse_audit.json for symbolic coin-coefficient checks of inversion pair only.

Reproduction in this directory, using Python and g++:
```
python inverse_audit.py
python whole_debt.py
 g++ -O3 -std=c++17 expand_new.cpp -o expand_new
./expand_new new_program.bin new_full_884.kmb
 g++ -O3 -std=c++17 replay_new.cpp -o replay_new
./replay_new new_full_884.kmb new_fixtures.bin
python native_whole.py new_full_884.kmb new_fixtures.bin
 g++ -O3 -std=c++17 expand.cpp -o expand_parent
./expand_parent program.bin original_896_native.kmb
python normalize_parent.py
python native_whole.py original_896_native.kmb fixtures_896.bin
```
Native runs require competition-provided wheel/runtime, not redistributed. Original parent README.md has the original construction and source attribution. Compiler dependencies and exact original macro program included. All paid figures are measured on these diagnostic panels, not official scores.
