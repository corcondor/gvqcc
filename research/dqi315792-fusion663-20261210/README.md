# DQI 315792 lineage + #663 HMR transfer — RESEARCH ONLY / NOT ADOPTED

2026-12-10 JST. Owner-directed comparison target is the historical 315,792.03515625 paid, 900Q four-chart lineage, not 315,072. This is a physical fusion of existing ledger/alias transformations with the already published 24-CCX transfer in PR #663, not a newly discovered 24-gate identity.

Original builder: Syed Asad Ali (Kaggle syed3000). Preserve the original Apache-2.0 LICENSE and full NOTICE on every redistribution.

## Actual full KMB and matched independent C++ replay
- Parent SHA256: `7c819f9f7c7e5e2909fb9a932cabdbff2fb4d52b66b7eb81d617029a2a26a4d9`
- Child raw SHA256: `6da361bb95250758dac539cedf2ae3d7e378a480b32e62d01239068f523044f4`
- 900Q, 1,405,026 classical bits, 479,694,228 instructions, static paid 318,457 (parent 318,481).
- Ordinary 512 shots: 315,802.96484375 -> 315,778.96484375 executed paid; zero value, phase and public-mask errors in both.
- Stress 128 shots (weights 0–35): 315,885.203125 -> 315,861.203125; inherited 70 union errors in both (68 value, 34 phase, 0 mask). No parent-child quantum, phase or public-mask differences on either panel.
- All 640 matched executions save exactly 24 paid per shot (the group aggregates show -1536 per group of 64). Same input and measurement seed per pair, independent packed C++ interpreter drawing random coins per reset/HMR instruction. Not Native KickMix; do not subtract 24 from the historical Native mean and label that an actual measurement.

## Fusion method
The 180,269-instruction structural template from #663 has zero exact matches in the already normalized parent body. A unique match is obtained in parent_paid.kmb before neighboring instruction normalization. Apply 132 edits (-24 CCX, -84 instructions), then replay the existing ledger and classical storage-alias transformations. Serialize seven physical slices. The additional CCX/CCZ commute/factor search found zero savings among 316,340 target gates; straightforward normalization of the template also found no match.

## Artifact manifest
The actual compressed KMB and complete companion source/receipt archive were produced in the ChatGPT session and are provided separately; they are not uploaded in this PR. SHA256 of compressed KMB: `78037532c4c5fb7cdf16b6ddbb3870a6aabd1c1ed033e2fb7e818069e3ffef5e`, 351,236,861 bytes. Raw 4,162,415,545 bytes.
Companion `GVQCC_315792_fusion663_source_and_receipts.zip`, 2,165,535 bytes, SHA256 `1658c6cb94737728af45a7c70ab102b6592b4f6d3f45e6b0ef0110a59bcc320f`. Includes full source, template.bin, prior ledger-alias generator archive, notices and logs.
Binary dependencies from companion:
- template.bin (4,328,684 bytes): `3d272614710aa92fc34dca6dabe56fc40b111edcfef11b523f79b3327f42c365`
- GVQCC_315792_Ledger_Alias_Fusion_RESEARCH.zip (1,803,240 bytes): `5e973a504215ebe73b3b9f59fd36bfb6fc1eea4a64f4b3f0cec04b11517a1c72`
- Upstream raw KMB extracted from GVQCC_score_verified.zip: `fe62ecc92e62ffe1b37388d031cd1b5be199cc88c28450fdbd7bfe09782190bb`
Rebuild in companion source directory with bash rebuild_fusion.sh /path/to/fe62ecc9.kmb (C++20, Python3 + NumPy, zstd, unzip, 25 GB disk recommended). Individual stages were run; packaged end-to-end shell rerun not performed.

## Limits
NOT ADOPTED. Classical bit count and instruction count exceed submission constraints. New Native KickMix, Lean compilation, both official 102400-shot salts, stress repair and official portfolio improvement not performed. The current 33.71001456 portfolio's five-chart DQI (091097cf...) was not available as a real KMB and has not received this patch. No merge, adoption or submission. This historical 900Q comparison is separate from the latest <=285k 889Q shortened lineage. See #659 and #663 for upstream research.
