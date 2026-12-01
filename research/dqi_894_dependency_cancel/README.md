# 894Q dependency-cancel: exact #508 source

Research only. The source is GVQCC_PR508_894Q_ParityBlocked_FULL_RESEARCH.zip, not a general DQI or an authenticated Kaggle submission. Recreated both converters byte-for-byte against the source receipt. Delete six exact inverse word-macro pairs per converter. Crossed 41 and 16 read/write-disjoint macros in the nonadjacent pairs. Remaining four pairs are adjacent after cancellations. 1236 -> 1224 macros, 80648 -> 78800 CCX per converter; cache lifetimes remain 71. Eliminate 3696 unconditional paid over both converter directions. New phase gauge and #501 inverse remain intact. All 18 serialized operand streams checked in each splice.

| profile | #508 dense | new dense | instructions | sha256 |
|---|---:|---:|---:|---|
|34|227537|223841|19749190|dd82f9c789da96b9825fcea17f57c805f63bf1c4e0b35c06419595558b2d5ba4|
|33|231921|228225|19840814|ab17c509f687db8974eb3eb0ae9ab710426b1ee3d505fbfbecc038e29664dbbf|
|30|247149|243453|20265310|c2c18b84483bc9fb9868f0fb5f059c77e1f9842e649ada8da9f4bca77eb02a68|
|26|278193|274497|21289274|369274ef00aa6acbf1f4484b5a6aaa115d9f3eba950a97054dcefd4f91ba0659|

Independent full-tape C++ AVX512 runs: 4x1024 dense, profile34 1024 uniform (223834.027344 paid), 2048 mixed (217162.453125 paid); all five error counters zero. 480 word-level forward/reverse comparisons on six sizes. Lean local commutation and finite support certificates do not prove all serialized quantum semantics.

Reproduce in #508's reproduction directory with frobenius_tower.py from the earlier coset archive and qv2/gf64_parent.kmx from #501. Copy scripts here, run PYTHONPATH=.:base:base/parent python cancel_word.py and fuse_cancel.py; outputs at /mnt/data/pr509. Full KMBs and receipts in research bundle. Original licenses and attribution preserved. Related literature: https://doi.org/10.22331/q-2024-02-19-1258 and https://doi.org/10.1145/3689785. No official score, general DQI, submission or merge claimed.
