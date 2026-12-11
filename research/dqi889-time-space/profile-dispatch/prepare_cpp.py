"""Produce C++ support from a verified #682 source staging directory."""

import argparse
from pathlib import Path


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path)
    args = parser.parse_args()
    src = (args.reference / "integrated.cpp").read_text(encoding="utf-8")
    src = src[:src.index("int main(")]
    for old, new in (
        ("h[1]==888", "(h[1]==888||h[1]==889)"),
        ("reg(\"N\"+", "reg(\"S\"+"),
    ):
        assert src.count(old) == 1, old
        src = src.replace(old, new)
    Path("dispatch_support.hpp").write_text(src, encoding="utf-8")
