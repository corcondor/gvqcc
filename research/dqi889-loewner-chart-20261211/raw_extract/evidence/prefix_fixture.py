"""Recreate input and expected KMB snapshots from the all-weight prefix receipt."""
from argparse import ArgumentParser
from pathlib import Path
import json
import struct
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"physical"))
import fixtures as ref


def main():
    cli=ArgumentParser(description=__doc__)
    cli.add_argument("receipt",type=Path)
    cli.add_argument("fixture",type=Path)
    a=cli.parse_args()
    rows=json.loads(a.receipt.read_text(encoding="utf-8"))["rows"]
    with a.fixture.open("wb") as out:
        out.write(struct.pack("<IIII",len(rows),889,49140,846))
        for row in rows:
            roots,values=row["support"],row["values"]
            s=ref.moments(roots,values)
            p=ref.loc(roots)
            right=[ref.product(ref.peval(p,x),ref.inverse(ref.DELTA)) for x in ref.B]
            want=ref.pack(s[:35]+right)|((35-row["weight"])<<840)
            out.write(ref.pack(s).to_bytes(112,"little"))
            out.write(want.to_bytes(112,"little"))
            out.write(bytes(6143))  # all public mask bits zero
            out.write(b"\0")


if __name__ == "__main__":
    main()
