"""Check the adaptive erasure against the measured coefficient at the 6-bit cut."""
from check_suffix import basis, linear, products, solve, primary, work, incoming

rows = [128, 256, 32, 64, 12, 6, 18, 1, 2]
active = {12, 64, 32}
seed = (primary[1] ^ primary[5]) & (primary[2] ^ primary[3])


def recover(live, target):
    terms = products(live)
    mask = solve(basis(terms), target)
    assert mask is not None
    return linear(terms, mask)


def check():
    assert len(basis(rows)) == 9
    phase_table = recover(primary + work, incoming)
    live = primary + [linear(work, r) for r in rows]
    checks = []
    for row in reversed(rows):
        y = live.pop()
        other = live + ([seed] if row in active else [])
        checks.append((row, y, recover(other, y)))
    erase_seed = recover(primary, seed)
    assert live == primary
    hist = [0, 0]
    for outcome in range(4096):
        m = outcome & 1
        expected = incoming * m
        phase = phase_table * m
        made = False
        count = 0
        for i, (row, value, correction) in enumerate(checks, 1):
            if outcome >> i & 1:
                phase ^= value
                if row in active and not made:
                    count += 1
                    made = True
                phase ^= correction
        if (outcome >> 10 & 1) and made:
            phase ^= seed ^ erase_seed
        # Bit 11 measures a clean zero, preserving the total draw count.
        assert phase == expected and count == int(made)
        hist[count] += 1
    assert hist == [512, 3584]
    print("64 inputs x 4096 histories, paid histogram", hist)


if __name__ == "__main__":
    check()
