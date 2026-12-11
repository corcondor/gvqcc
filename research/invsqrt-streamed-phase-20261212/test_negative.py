"""Mutate one operation at a time to check the audit fails closed."""

import tempfile
from pathlib import Path

import kickmix as km

from audit import verify


def main():
    original = km.Circuit.from_file(str(Path(__file__).with_name("invsqrt.kmb")))
    tape = str(original).splitlines()
    i = next(i for i, row in enumerate(tape) if row.startswith("HMR "))
    assert tape[i + 1].startswith("CZ ")
    # Wrong fresh coin, wrong Boolean payment, a dirty ancilla, and an extra
    # 1/2 turn on odd inputs. They exercise different independent checks.
    for label, rows in [
        (
            "coin",
            tape[: i + 1] + [tape[i + 1].replace("if b0", "if b1")] + tape[i + 2 :],
        ),
        ("controls", tape[: i + 1] + ["CZ q0 q1 if b0"] + tape[i + 2 :]),
        ("scratch", tape + ["X q35"]),
        ("phase", tape + ["Z_POW q0 1.0"]),
    ]:
        with tempfile.TemporaryDirectory() as tmp:
            f = str(Path(tmp) / "mutant.kmb")
            km.Circuit("\n".join(rows) + "\n").to_file(f, format="kmb")
            try:
                verify(Path(f))
            except AssertionError:
                print(f"Rejected {label} mutation")
            else:
                raise RuntimeError(f"Missed {label} mutation")


if __name__ == "__main__":
    main()
