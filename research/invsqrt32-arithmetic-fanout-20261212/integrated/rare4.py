"""Modified phase block of the circuit originally built by Syed Asad Ali. See NOTICE."""

import sys

import kickmix


def transform(src):
    i = src.index("HMR q19 b1718") + 3
    j = src.index("CCZ q32 q33 q21 if b522", i) + 1
    assert src[i] == "CCX q28 q34 q18" and src[j - 1] == "CCZ q32 q33 q21 if b522"
    tt, uu, vv = [l for l in src[i:j] if l.startswith("Z_POW")]
    assert (
        tt == "Z_POW q19 1.75"
        and uu.startswith("Z_POW q19 ")
        and vv.startswith("Z_POW q18 ")
    )
    rows = []

    def gates(s):
        rows.extend(s.strip().splitlines())

    def mn(k, *g):
        rows.extend(
            [
                f"PUSH_CONDITION if b{k}",
                "PUSH_CONDITION if b517",
                *g,
                "POP_CONDITION",
                "POP_CONDITION",
            ]
        )

    def sp(b, *g):
        rows.extend([f"{l} if b{b}" for l in g])

    # g=a(c+e)
    gates("""CX q26 q34
CCX q20 q34 q19
CX q34 q19
Z_POW q19 1.75
CX q34 q19
CX q26 q34
Z q19 if b291""")
    mn(514, "Z q19", "CZ q3 q19", "CZ q7 q19")
    # U = g + (a+c+d)(b+c+d) + c
    gates(f"""CX q34 q20
CX q34 q28
CX q18 q20
CX q18 q28
CCX q20 q28 q19
CX q18 q28
CX q18 q20
CX q34 q28
CX q34 q20
CX q34 q19
X q19
{uu}
X q19""")
    mn(513, "CZ q19 q32", "CZ q19 q28", "CZ q20 q28")
    # Q=d+U
    gates("""CX q18 q19
HMR q18 b518""")
    sp(518, "NEG", "Z q32", "Z q33", "CZ q32 q33", "CZ q32 q21")
    # J=a*(b+c+Q)
    gates("""CX q28 q19
CX q34 q19
CCX q20 q19 q18
CX q34 q19
CX q28 q19
CX q26 q18
CX q34 q18
X q18
Z_POW q18 1.75
X q18
CX q34 q18
CX q26 q18
Z q18 if b291""")
    mn(514, "Z q18", "CZ q3 q18", "CZ q7 q18")
    mn(513, "Z q18", *[f"CZ q18 q{k}" for k in [34, 26, 32, 33, 28]])
    # V=Q+J+b(a+c+J)
    gates(f"""CX q18 q19
CX q20 q18
CX q34 q18
CCX q28 q18 q19
CX q34 q18
CX q20 q18
X q19
{vv.replace("q18", "q19")}
X q19""")
    mn(513, "CZ q19 q28")
    gates("HMR q19 b519")
    sp(
        519,
        "CZ q20 q34",
        "Z q20",
        "Z q28",
        "CZ q20 q33",
        "CZ q28 q33",
        "CZ q20 q32",
        "CZ q28 q32",
        "CZ q32 q33",
    )
    gates("HMR q18 b520")
    sp(520, "CZ q20 q34", "CZ q20 q26")
    # b522 = b518 + b515 + b503
    gates("""BIT_INVERT b521 if b518
BIT_INVERT b522 if b515
BIT_INVERT b522 if b521
BIT_INVERT b522 if b503
CX q20 q19 if b519
CX q28 q19 if b519
CX q33 q19 if b519
CX q33 q19 if b522
CCZ q32 q19 q21 if b522
BIT_INVERT b522
PUSH_CONDITION if b522
CCZ q32 q19 q21 if b519
POP_CONDITION
BIT_INVERT b522
CX q33 q19 if b522
CX q33 q19 if b519
CX q28 q19 if b519
CX q20 q19 if b519""")
    k = src.index("CZ q24 q1 if b526", j)
    tail = [
        "Z q27 if b519",
        "Z q24 if b519",
        "CZ q22 q3 if b519",
        "CZ q24 q3 if b519",
        "CZ q24 q0 if b520",
    ]
    return src[:i] + rows + src[j:k] + tail + src[k:]


if __name__ == "__main__":
    inp = sys.argv[1] if len(sys.argv) > 1 else "parent.kmb"
    out = sys.argv[2] if len(sys.argv) > 2 else "rare4.kmb"
    c = kickmix.Circuit.from_file(inp)
    lines = transform(str(c).splitlines())
    cc = kickmix.Circuit("\n".join(lines) + "\n")
    cc.to_file(out, format="kmb")
