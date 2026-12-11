"""Verify the obstruction to replacing b474 CCZ by temporal signs only.

Run: python dual_b474.py integrated/reference33.kmb
Needs kickmix 1.0.0. The witness is a subset W of valid inputs. On one
classical branch, XOR over W is zero for every available 1, qi and qi*qj
after b474 but one for the removed CCZ predicate. This rules out exact
replacements by arbitrary NEG/Z/CZ on the unchanged trajectory, including
Clifford-affine basis changes undone locally and classical feed-forward.
This is not a lower bound for altered arithmetic or approximate phases.
"""

import hashlib
import json
import sys
from pathlib import Path

import kickmix


def check(ok, why):
    if not ok:
        raise ValueError(why)


path = Path(sys.argv[1] if len(sys.argv) > 1 else "integrated/reference33.kmb")
check(
    hashlib.sha256(path.read_bytes()).hexdigest()
    == "8f175a39e4dfb50980a8b133b84bb34f2a8f9d7cbabead2999ed9b9b56358407",
    "wrong parent",
)
w = json.loads(Path(__file__).with_name("witness.json").read_text())
check(w == sorted(set(w)) and 1 <= min(w) <= max(w) <= 3133452, "invalid inputs")
check(len(w) % 2 == 0, "NEG")
one = (1 << len(w)) - 1
q = [sum(((x >> k) & 1) << j for j, x in enumerate(w)) for k in range(22)] + [0] * 14
bits, stack = {}, [True]
started = False
checks = 0
hits = 0
for n, line in enumerate(str(kickmix.Circuit.from_file(str(path))).splitlines(), 1):
    gate, _, b = line.partition(" if ")
    op, *args = gate.split()
    active = stack[-1] and (not b or bits.get(b, False))
    if op == "PUSH_CONDITION":
        stack.append(active)
    elif op == "POP_CONDITION":
        stack.pop()
    elif active:
        k = [int(a[1:]) for a in args if a.startswith("q")]
        if op == "HMR":
            # Fix outcomes, independent of x. The branch need not be typical.
            bits[args[1]] = args[1] == "b474"
            if bits[args[1]]:
                check(not started and q[k[0]].bit_count() % 2, "HMR parity")
                started = True
            q[k[0]] = 0
        elif op == "BIT_INVERT":
            bits[args[0]] = not bits.get(args[0], False)
        elif op in ("SWAP", "CSWAP"):
            a, c = k[-2:]
            t = (q[a] ^ q[c]) & (one if op == "SWAP" else q[k[0]])
            q[a] ^= t
            q[c] ^= t
        elif op in ("X", "CX", "CCX"):
            t = one
            for i in k[:-1]:
                t &= q[i]
            q[k[-1]] ^= t
        elif op == "CCZ" and b == "b474":
            check(
                started and (q[k[0]] & q[k[1]] & q[k[2]]).bit_count() % 2, "CCZ parity"
            )
            hits += 1
        else:
            check(
                op
                in ("NEG", "Z", "CZ", "CCZ", "Z_POW", "REGISTER", "APPEND_TO_REGISTER"),
                op,
            )
        # Affine updates preserve zero XOR for all degree <=2 products.
        # Recheck the entire basis at the initial cut and after each
        # nonlinear update. HMR only resets a wire to zero.
        if started and (op in ("CCX", "CSWAP") or line == "HMR q18 b474"):
            for i, v in enumerate(q):
                for u in q[: i + 1]:
                    check((u & v).bit_count() % 2 == 0, ("quadratic", n, i))
            checks += 1
check(hits == 1 and checks > 1 and len(stack) == 1, "missing target or cut")
print(
    json.dumps(
        dict(inputs=len(w), basis_checks=checks, quadratic_parity=0, target_parity=1)
    )
)
