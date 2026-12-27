"""Check rejection of a missing CZ, mismatched coin and incorrect final state."""

from pathlib import Path
from tempfile import TemporaryDirectory

import kickmix as km

from audit34 import verify


def main():
    text = str(km.Circuit.from_file(str(Path(__file__).with_name("invsqrt.kmb"))))
    rows = text.splitlines()
    j = next(
        i
        for i in range(1, len(rows))
        if rows[i - 1].startswith("CZ ") and rows[i].startswith("CZ ")
    )
    for name, mutant in [
        ("missing shared CZ", rows[:j] + rows[j + 1 :]),
        (
            "unrelated measurement",
            rows[:j] + [rows[j].split(" if ")[0] + " if b0"] + rows[j + 1 :],
        ),
        ("dirty scratch", rows + ["X q33"]),
        ("wrong phase", rows + ["Z_POW q0 1.0"]),
    ]:
        with TemporaryDirectory() as tmp:
            f = Path(tmp) / "mutated.kmb"
            km.Circuit("\n".join(mutant) + "\n").to_file(str(f), format="kmb")
            try:
                verify(f)
            except AssertionError:
                print("Rejected", name)
            else:
                raise AssertionError(name)


if __name__ == "__main__":
    main()
