"""A constructive upper bound with three work wires. Original builder Syed Asad Ali."""

import hashlib
import sys
from pathlib import Path

import kickmix


def build(src, dst):
    assert (
        hashlib.sha256(Path(src).read_bytes()).hexdigest()
        == "8f175a39e4dfb50980a8b133b84bb34f2a8f9d7cbabead2999ed9b9b56358407"
    )
    orig = str(kickmix.Circuit.from_file(src)).splitlines()
    assert all("b2146" not in row.split() for row in orig)
    i = orig.index("Z_POW q19 1.75")
    j = orig.index("Z_POW q18 1.75", i)
    assert orig[i - 1] == "CX q34 q19" and orig[j - 1] == "X q18"
    # Store T1, phase T1 XOR T2 once, then erase T1
    # with T1 = (1 XOR q20) * (q26 XOR q34).
    rows = (
        orig[:i]
        + ["CX q19 q36"]
        + orig[i + 1 : j]
        + [
            "CX q36 q18",
            orig[j],
            "CX q36 q18",
            "HMR q36 b2146",
            "Z q26 if b2146",
            "Z q34 if b2146",
            "CZ q20 q26 if b2146",
            "CZ q20 q34 if b2146",
        ]
        + orig[j + 1 :]
    )
    kickmix.Circuit("\n".join(rows) + "\n").to_file(dst, format="kmb")
    print(hashlib.sha256(Path(dst).read_bytes()).hexdigest())


if __name__ == "__main__":
    build(*sys.argv[1:])
