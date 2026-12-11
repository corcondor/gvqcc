"""Materialize the pinned Apache-licensed packed arithmetic for the experiment."""
import argparse
import hashlib
from pathlib import Path
import zipfile

DONOR_SHA256 = "cd8dbb009411ac3f5f6d695f2476f1f8ffbb9cacd5265a9cdbac8d043bde47da"
TOP = "work/restart/source/"
FILES = {
    "divisor_fraction.cpp", "rank34_tail.cpp", "LICENSE", "NOTICE",
    "support/gates.hpp", "support/integer_labels.hpp", "support/inverse12.hpp",
    "support/kmb_writer.hpp", "support/projected_syndrome_basis.hpp",
    "support/rank42.hpp", "support/small_ranks.hpp", "support/tower.hpp",
    "support/truncated_series.hpp",
}


def replace_once(data, old, new):
    if data.count(old) != 1:
        raise ValueError("pinned source anchor differs: " + old)
    return data.replace(old, new)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("archive", type=Path)
    cli.add_argument("directory", type=Path)
    args = cli.parse_args()
    with args.archive.open("rb") as f:
        actual = hashlib.file_digest(f, "sha256").hexdigest()
    if actual != DONOR_SHA256:
        raise ValueError("archive SHA-256 does not match the historical input")
    with zipfile.ZipFile(args.archive) as bundle:
        for name in sorted(FILES):
            text = bundle.read(TOP + name).decode("utf-8-sig")
            if name == "support/gates.hpp":
                includes = ("algorithm", "array", "bit", "cassert", "cstdint", "cmath", "cstdlib",
                            "fstream", "functional", "iostream", "map", "memory", "numeric",
                            "set", "stdexcept", "string", "tuple", "unordered_map", "utility", "vector")
                text = replace_once(text, "#include <bits/stdc++.h>",
                                    "\n".join(f"#include <{x}>" for x in includes))
            if name == "divisor_fraction.cpp":
                text = replace_once(text, "void toggle_index(const Row& row) {",
                    """void toggle_index_ladder(const Row& row);
bool use_ladder = false;
void toggle_index(const Row& row) {
    if (use_ladder) {
        toggle_index_ladder(row);
        return;
    }""")
                text = replace_once(text, "void invert_series(const Row& row) {",
                    """void invert_series_blocked(const Row& row);
bool use_block = false;
void invert_series(const Row& row) {
    if (use_block) {
        invert_series_blocked(row);
        return;
    }""")
                text = replace_once(text, "void rational_function() {",
                    """size_t contracts_end = 0;
void rational_function() {""")
                text = replace_once(text, "    for (int i = 34; i >= 0; --i) assemble(Row(i));",
                    """    contracts_end = tape.size();
    for (int i = 34; i >= 0; --i) assemble(Row(i));""")
            dest = args.directory / name
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_text(text, encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
