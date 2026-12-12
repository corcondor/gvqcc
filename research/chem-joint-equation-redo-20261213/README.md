# Joint Chemistry suffix equations and free Givens tag gauge — research only

2026-12-13 JST. Executed in Vercel Sandbox gvqcc-joint-equations-redo-1213 (Python 3.14.4, NumPy 2.5.5, SciPy 1.18.1, KickMix 1.0.0).

**No paid gain, no new full KMB, no official verification or submission.** Actual parent is #639 research candidate, 3202 paid/pass, not the accepted 3185-pass family. Parent ZIP SHA256 1dd2ed28d2e4e1b35b60e5a6847ecc2c1a6172f3977fd23c9754ee1eed86a352. Preserve Syed Asad Ali and subsequent contributors' Apache-2.0 license and full NOTICE from rebuild.zip.

- joint.py: 1594 terminal deletion variables and 3060 affine updates, full column rank 4654. 4455 additional single quadratic trials, 162 dependent signatures, no gain. Sufficient conservative condition: unchanged nonlinear controls, HMR and phase arguments.
- retarget.py: variable fanout through CNOT conjugation. All 14 adjacent intersections of affine-address + terminal-product function spans have dimension 12 (affine only). Redundant pair variables do not give independent physical freedoms. No removable nonlinear gate found.
- tree_order.py: 900 commuting same-slot edge moves. Fixed-partition mixed-rank proxy saturates at 1905; not a useful price of actual KMB synthesis.
- tag_gauge.py: projected GF(2) constraint rank zero at every one of 1219 addresses. All 32 common tag assignments are algebraically feasible in the model.
- tag_construct.py: explicitly constructs a zero-tag integer angle table, preserving every vector up to sign. 91425 zero tag bits, 31258 changed words, 86764 changed bits; max signed vector difference 1.2058654946299543e-15. First-bank output-function rank modulo address-affine space 35 -> 30; all other banks unchanged at 30. This does not establish a paid reduction. The NPZ was created in Vercel; binary transfer was truncated, so only reconstruction source and receipt are stored. No new ANGLE circuit or strict arbitrary-target XOR proof. The separate partial fanout-extension receipt is retained; its source was not recovered before the nonpersistent session stopped.

## Reproduction
```sh
set -e
BASE=https://raw.githubusercontent.com/corcondor/gvqcc/86c0abc609312096758b111f88ef4341ef098e4c/research/c45_3215_to_3200
curl -fsSL "$BASE/candidate.zip" -o candidate.zip
curl -fsSL "$BASE/rebuild.zip" -o rebuild.zip
echo '1dd2ed28d2e4e1b35b60e5a6847ecc2c1a6172f3977fd23c9754ee1eed86a352  candidate.zip' | sha256sum -c -
unzip -oq candidate.zip -d parent
unzip -oq rebuild.zip -d rebuild
python -m pip install numpy scipy kickmix==1.0.0
python joint.py
python product_rank.py
python retarget.py
python tag_gauge.py
python tag_construct.py
python tree_order.py
```

Next algorithm should co-optimize shared tag functions, nonlinear product generation, Givens order/geometry and reverse/HMR compensation. Zero tags may destroy useful cache structure. Recompile and verify actual circuits before acceptance. No main merge, adoption or submission.
