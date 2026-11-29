# PR381 independent source transfer

Original archive: GVQCC_PR381_Integrated_Sources_Receipts.zip
Original ZIP SHA-256: 871e072a6fa9ed930656d792ba73d1889b219f0c0945737d6579441192480095
Original research commit: a92adb9800f44415b2198afc10fc4037ed33361e

All 54 selected source/metadata files were checked byte-for-byte against their extracted SHA-256 before transfer. Four large original patch texts are stored as lossless gzip blobs; all other files are readable text. Before following REPRODUCE.md:

```sh
cd research/pr381_reproduction
python3 unpack_patches.py
sha256sum -c SHA256SUMS
```

The original REPRODUCE.md is retained verbatim. Supply the adopted raw base.kmb locally with SHA-256 429a1329a141c1bb65805d35aed4b3a5f1cf77e95e2655d1690d87c0aac675d0. Supply the pinned official verifier separately (its expected SHA-256 is in TRANSFER_README.md). No generated circuits, raw fixtures/panels or per-lane binary results were transferred. Fixture-dependent validation commands are optional and require local fixtures. Do not infer new verification or submission readiness. No new experiments, no changes to main or existing research branches, no PR.

Aggregate receipts are the original archived results. #381 target raw SHA-256: a453b2d223f0c08031d4ba67a935c8dd0d683e0efb1ee08a9005049ea7054816.
