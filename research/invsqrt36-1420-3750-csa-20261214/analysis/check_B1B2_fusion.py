# 1) Check EVERY occurrence of b274..b283 in be74d28c.kmx!
# 2) Check EXACT MC of (63 - f) mod 32 AND (64 - f) mod 32 AND (f + c) mod 32 for ALL c in 0..31!
#    Wait: for HI_2 = HI_0 + f + q0 (mod 32) AND carry-out Y9 = [HI_0 + f + q0 >= 64] (or >= 32):
#    We want `MC` of the 5 bits of `h(q33,q12,q20,q8,q24) = (63 - f)` (or `f - 32` or `f - 16`)!

KMX_PATH = r"be74d28c.kmx"
with open(KMX_PATH, "r") as f:
    lines = [l.rstrip("\r\n") for l in f]

print("=== ALL OCCURRENCES OF b274..b283 IN be74d28c.kmx ===")
for b in range(274, 284):
    tok = f"b{b}"
    lns = [ln for ln, l in enumerate(lines, 1) if tok in l.split()]
    print(f"  {tok}: lines {lns}")

# Check exact MC of (f + c) and (63 - f + c) for ALL c!
def f_val(q33, q12, q20, q8, q24):
    return 29 + q33 + 4*q24 + (1 + 2*q8)*(q12 + 2*q20) + 5*q8

st32 = [tuple((k >> i) & 1 for i in range(5)) for k in range(32)]
ALL = (1 << 32) - 1
def mof(fn):
    m = 0
    for i, s in enumerate(st32):
        if fn(*s) & 1: m |= (1 << i)
    return m

V0 = [ALL] + [mof(lambda *s, k=k: s[k]) for k in range(5)]
n0 = ["1", "q33", "q12", "q20", "q8", "q24"]

def gf2_basis(vecs):
    b = []
    for v in vecs:
        for x in b:
            if (v ^ x) < v: v ^= x
        if v: b.append(v); b.sort(reverse=True)
    return b

def in_span(v, b):
    for x in b:
        if (v ^ x) < v: v ^= x
    return v == 0

def lin_span(vecs):
    out = [0]
    for v in vecs: out = out + [x ^ v for x in out]
    return out

def fmt(names, m):
    ts = [names[i] for i in range(len(names)) if (m >> i) & 1]
    return " ^ ".join(ts) if ts else "0"

def check_chain4(label, fn):
    bits = [mof(lambda *s, b=b: (fn(*s) >> b) & 1) for b in range(6)]
    Vcur = list(V0); ncur = list(n0)
    steps = []
    for tb in range(6):
        bcur = gf2_basis(Vcur)
        if in_span(bits[tb], bcur):
            steps.append((tb, "LIN", None))
            continue
        sp = lin_span(Vcur)
        hit = None
        for m1 in range(2, len(sp)):
            u = sp[m1]
            for m2 in range(m1 + 1, len(sp)):
                if in_span(bits[tb] ^ (u & sp[m2]), bcur):
                    hit = (m1, m2); break
            if hit: break
        if hit:
            steps.append((tb, "1-AND", (fmt(ncur, hit[0]), fmt(ncur, hit[1]))))
            Vcur.append(bits[tb]); ncur.append(f"b{tb}")
        else:
            steps.append((tb, "FAIL", None))
    n_and = sum(1 for _, st, _ in steps if st == "1-AND")
    n_fail = sum(1 for _, st, _ in steps if st == "FAIL")
    vals = [fn(*s) for s in st32]
    if n_fail == 0 and n_and <= 4:
        print(f"\n*** {label} (range [{min(vals)}..{max(vals)}]): {n_and} ANDs (ALL 6 BITS!) ***")
        for tb, st, h in steps:
            if st == "1-AND": print(f"  bit[{tb}]: ({h[0]}) & ({h[1]})")
            else: print(f"  bit[{tb}]: {st}")
    else:
        # Also check bits[0..4] ONLY (mod 32!)
        n_fail5 = sum(1 for tb, st, _ in steps if tb < 5 and st == "FAIL")
        n_and5 = sum(1 for tb, st, _ in steps if tb < 5 and st == "1-AND")
        if n_fail5 == 0 and n_and5 <= 4:
            print(f"\n*** {label} [MOD 32 ONLY] (range [{min(vals)}..{max(vals)}]): {n_and5} ANDs ***")
            for tb, st, h in steps[:5]:
                if st == "1-AND": print(f"  bit[{tb}]: ({h[0]}) & ({h[1]})")
                else: print(f"  bit[{tb}]: {st}")

for c in range(-29, 35):
    check_chain4(f"f + ({c:+d})", lambda *s, c=c: (f_val(*s) + c) & 63)
for c in range(48, 80):
    check_chain4(f"{c} - f", lambda *s, c=c: (c - f_val(*s)) & 63)
