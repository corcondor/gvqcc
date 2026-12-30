# GVQCC highscore v2 — reproducibility release preparation (2026-12-11)

**Status: PREPARATION / NOT REPLAYED / NOT A NEW LEADERBOARD RESULT.**

Historical local report: default 33.71001456, conservative 33.70997993. DQI 900Q, historical DQI prefix 091097cf; InvSqrt 36Q; chemistry 405Q overall. These values are reported historical context, not fresh measurements. The actual v2 archive and receipt could not be recovered from accessible GitHub/Library/Drive records; the recorded archive byte counts are inconsistent, so no size or full hash is asserted. Do not release a replacement circuit as v2.

## Files

- [GVQCC_highscore_v2_reproduction.ipynb](GVQCC_highscore_v2_reproduction.ipynb): CPU notebook; strict 18-member CRC/SHA-256 checks, two salts on all three tasks, local score recomputation, byte-preserving output ZIP.
- [capture_release_manifest.py](capture_release_manifest.py): captures original owner-supplied archive and verification JSON with full digests (not proof of score).

## Owner-side release steps

1. Recover the exact `candidate_highscore_v2_verified.zip` and `candidate_highscore_v2_official_verification.json`. Check receipt-to-archive identity (all component fingerprints), original source/license/NOTICE, and any upstream redistributions. Do not distribute private paths or credentials.
2. Capture the manifest using Python 3.11+:
   ```bash
   python capture_release_manifest.py candidate_highscore_v2_verified.zip candidate_highscore_v2_official_verification.json
   ```
   The utility checks exact 18-member layout, CRCs, KMB headers and known widths/prefix. It records bytes but does not independently certify the receipt.
3. Publish the original archive, original receipt (after removing private metadata, with a separately identified sanitized copy and matching manifest if required), manifest and applicable upstream licenses/notices as a versioned public dataset or GitHub release asset. A large ZIP must not be committed as a regular Git blob. Attach the official competition data.
4. Import the notebook in Kaggle; run all cells with CPU. Save the six actual verifier JSONs, environment fingerprints and exact submission ZIP. Only then publish a confirmed local reproduction result. Do not claim Kaggle LB without an actual scored submission.

This is an artifact replay, not a from-source generator reproduction. A second notebook may include the full pinned generators once recovered. No submission, adoption or merge is authorized by this branch.

## Japanese

33.71の申告済みローカル候補を対象とする再現用ノート。元ZIP・原票・全SHAの回収待ち。公開用ブランチでは回路本体や新規PASSを主張しない。公式既定saltと notebook-verification の両方を全検証し、実測値でスコアを再計算する。

## Sources

- [Official competition](https://www.kaggle.com/competitions/google-verifiable-quantum-circuit-compilation)
- [Repository notices](../../NOTICE.md)
- [Research rules](../../AGENTS.md)

Original upstream license terms and notices must be preserved, including Syed Asad Ali's documented DQI lineage; per-component attribution of the actual v2 remains to be checked. No third-party circuit data are redistributed by these files.
