"""Audit the exact 900Q DQI member from Kaggle submission 59633099."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess
from zipfile import ZipFile


PIN = "1a854030307cec0b0df744ad4be285ca61dac6a7fb8ad0bdea4a8466d4f760c5"
EXPECTED_BYTES = 1398355570


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("scanner", type=Path)
    parser.add_argument("plan", type=Path)
    parser.add_argument("report", type=Path)
    args = parser.parse_args()
    if args.plan.exists() or args.report.exists():
        raise FileExistsError("scan output already exists")
    digest = hashlib.sha256()
    with ZipFile(args.archive) as archive:
        if archive.getinfo("dqi.kmb").file_size != EXPECTED_BYTES:
            raise ValueError("unexpected size for the accepted DQI member")
        with archive.open("dqi.kmb") as source, subprocess.Popen(
            [str(args.scanner.resolve()), str(args.plan.resolve())],
            stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=False,
        ) as process:
            try:
                while data := source.read(8 << 20):
                    digest.update(data)
                    process.stdin.write(data)
            finally:
                process.stdin.close()
            output = process.stdout.read()
            if process.wait() or digest.hexdigest() != PIN:
                raise ValueError("the scan did not consume the complete pinned 900Q circuit")
    report = json.loads(output) | {"parent_sha256": PIN, "source_submission": 59633099}
    args.report.write_text(json.dumps(report, indent=2)+"\n", encoding="utf-8")
    print(json.dumps(report), flush=True)


if __name__ == "__main__":
    main()
