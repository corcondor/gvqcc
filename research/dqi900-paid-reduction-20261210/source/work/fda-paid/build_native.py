"""Build the paid-only Native adapter with the reference AVX coin order."""
import argparse
from pathlib import Path
import shutil
import subprocess


HERE = Path(__file__).resolve().parent
WORK = HERE.parent


def build(source, zig, output, all_counters=False):
    overlay = HERE / "native_headers"
    simd = overlay / "kickmix/simd"
    simd.mkdir(parents=True, exist_ok=True)
    for header in (source / "kickmix/simd").glob("*.h"):
        shutil.copyfile(header, simd / header.name)
    avx = simd / "b256_avx.h"
    text = avx.read_text(encoding="utf-8")
    call = "_mm256_set_epi64x(rng(), rng(), rng(), rng())"
    if text.count(call) != 2:
        raise ValueError("KickMix AVX RNG implementation changed")
    # The pinned baseline's SIMD key initializes lane 0 first. A call containing
    # four rng() arguments does not fix the argument evaluation order in C++.
    text = text.replace("return {" + call + "};", "b256_avx result; result.randomize(rng); return result;")
    text = text.replace("v = " + call + ";", "const uint64_t a = rng(), b = rng(), c = rng(), d = rng();\n"
                        "        v = _mm256_set_epi64x(d, c, b, a);")
    avx.write_text(text, encoding="utf-8", newline="\n")
    path = overlay / "kickmix/sim/sim.h"
    path.parent.mkdir(parents=True, exist_ok=True)
    text = (source / "kickmix/sim/sim.h").read_text(encoding="utf-8")
    counter = "new_op_counters[(uint8_t)kind].masked_increments(cond);"
    if text.count(counter) != 1:
        raise ValueError("KickMix operation counter changed")
    if not all_counters:
        text = text.replace(counter, "if (((uint8_t)kind & 127u) >= 48u && ((uint8_t)kind & 127u) <= 50u) " + counter)
    path.write_text(text, encoding="utf-8", newline="\n")
    names = ("util/fixed_width_int.cc", "util/fixed_precision_angle_128.cc", "circuit/op_type.cc")
    subprocess.run([str(zig.resolve()), "c++", "-O3", "-std=c++20", "-mavx2", "-target", "x86_64-windows-gnu",
                    "-shared", "-I", str(overlay), "-I", str(source), str(WORK / "dqi-315072/native_slices.cpp"),
                    *[str(source / "kickmix" / name) for name in names], "-o", str(output.resolve())], check=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("zig", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--all-counters", action="store_true")
    build(**vars(parser.parse_args()))
