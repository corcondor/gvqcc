"""Audit the two complete stock-KickMix replays of official input batches."""
from argparse import ArgumentParser
from decimal import Decimal
from hashlib import sha256
from pathlib import Path
import json

import numpy as np


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("artifacts", type=Path)
    cli.add_argument("kmb_receipt", type=Path)
    cli.add_argument("out", type=Path)
    args = cli.parse_args()
    archive = json.loads(args.kmb_receipt.read_text(encoding="utf-8"))
    h = archive["full_right_roundtrip.kmb.zst"]["raw_sha256"]
    report = {"sha256": h, "width": 889, "salts": {}}
    for tag in ("default", "notebook-verification"):
        salt = "" if tag == "default" else tag
        start = int(sha256((h+salt).encode()).hexdigest(), 16) if salt else int(h, 16)
        seeds = np.random.SeedSequence(start, pool_size=8).generate_state(
            3200, dtype=np.uint64).reshape(-1,2,4)
        folder = args.artifacts / ("raw-right-salt-"+tag)
        summary = json.loads((folder/"own_sha.json").read_text(encoding="utf-8"))
        rows = [json.loads(s) for s in (folder/(tag+".jsonl")).read_text(encoding="utf-8").splitlines()]
        assert len(rows) == 400 and summary["sha256"] == h and summary["width"] == 889
        assert summary["verifier_source_sha256"] == "f14274bc0943fb9769ddb01131be6063191a15009fe1caf1d4bdd9fd25194e65"
        for i, row in enumerate(rows):
            assert row["batch"] == i and row["sha256"] == h and row["salt"] == salt and row["shots"] == 256
            assert row["sample_seed"] == int.from_bytes(seeds[i,0].tobytes(),"little")
            assert row["measurement_seed"] == int.from_bytes(seeds[i,1].tobytes(),"little")
        totals = {k:sum(r[k] for r in rows) for k in ("shots","restore","phase","scratch","mask","union","paid")}
        assert all(summary["salts"][tag][k] == v for k,v in totals.items())
        totals["mean_paid"] = str(Decimal(totals["paid"])/Decimal(totals["shots"]))
        report["salts"][tag] = totals
    args.out.write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(report),flush=True)


if __name__ == "__main__":
    main()
