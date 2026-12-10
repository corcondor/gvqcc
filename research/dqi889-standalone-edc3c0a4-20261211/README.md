# Standalone 889Q DQI edc3c0a4 — NOT ADOPTED

Actual build: 889Q, 49141 classical bits, 122067121 instructions, 7154529 paid/shot. Raw KMB SHA256 edc3c0a49b4dfbe74d87cd57520d961ce66e10b29c90a917899624004a3122c1. Native KickMix 1.0.0: 768 shots (first 256 each official salt + 256 independent balanced), 0 errors on each axis. Not full official evaluation. Existing general divisor-fraction decoder, modified root HMR guard and shared public-mask dual contraction. This circuit still enumerates roots and does not implement the proposed low-cost polynomial remainder. Not a 285k repair; not a submission.

The temporary Vercel session timed out before binary/source export. No saved full KMB or copied dependency tree is claimed. The exact source transformation, public pinned source archive, verifier script and copied actual receipt are preserved here. The recipe below has not been rerun after export, and checks the previously recorded source and binary SHA256.

Prerequisites: Python 3.14, ziglang 0.14.1, KickMix 1.0.0, numpy, scipy, unzip, curl, ~8 GiB RAM and several GiB disk.

1. Set RECIPE to absolute path of this directory.
2. mkdir -p /tmp/dqi && cd /tmp/dqi
3. curl -fL -o src.zip https://github.com/corcondor/gvqcc/releases/download/dqi889-rank-completion-20261209/GVQCC_889Q_000523bf_reproduction.zip
4. echo 'cd8dbb009411ac3f5f6d695f2476f1f8ffbb9cacd5265a9cdbac8d043bde47da  src.zip' | sha256sum -c
5. unzip -q src.zip; cd work/restart/source
6. python3 "$RECIPE/apply_exact_patch.py"
7. python3 -m ziglang c++ -O3 -std=c++20 -I support standalone.cpp -o standalone
8. ./standalone /tmp/dqi/standalone.kmb --shared
9. echo 'edc3c0a49b4dfbe74d87cd57520d961ce66e10b29c90a917899624004a3122c1  /tmp/dqi/standalone.kmb' | sha256sum -c
10. cp "$RECIPE/standalone_verify.py" .; python3 standalone_verify.py

Prior shared divisor-fraction fragment static paid: 7338804. New 7154529 (184275 less static paid). Not a same-parent whole-circuit cost comparison. Official full 204800 shots and Lean checks not run. Cost target unmet. No adoption or submission.
