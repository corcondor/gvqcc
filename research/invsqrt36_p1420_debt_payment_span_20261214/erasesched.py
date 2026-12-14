# Optimal erase schedule for a ripple of carries c1..c7 (c0 = live input carry, c8 written to the digit wire).
# create c_i needs c_{i-1} live; erase c_i: cost 0 if c_{i-1} live, 1/2 if c_{i-2} live (c_{i-1} gone), 1 if c_{i-3} live
# (degree-4 phase = one temp AND + CCZ under the coin), else forbidden.  Live carries (c1..c7) <= L at all times.
import functools, sys
N = 7
def solve(L, deg4cost=1.0):
    @functools.lru_cache(None)
    def f(created, live):
        # created: number of carries created so far (c1..c_created); live: frozenset of live carries (subset of 1..created)
        best = (float('inf'), None)
        if created == N + 1 and not live:   # c8 created (needs c7 live at that moment), all erased
            return (0.0, ())
        # create next
        nxt = created + 1
        if nxt <= N + 1 and (nxt == 1 or (nxt - 1) in live):
            if nxt == N + 1:
                r = f(nxt, live)
                if r[0] < best[0]: best = (r[0], ('C8',) + r[1])
            elif len(live) + 1 <= L:
                r = f(nxt, live | {nxt})
                if r[0] < best[0]: best = (r[0], ('C%d' % nxt,) + r[1])
        # erase some live carry
        for i in sorted(live):
            def alive(j):
                return j == 0 or j in live
            if alive(i - 1): c = 0.0
            elif alive(i - 2): c = 0.5
            elif alive(i - 3): c = deg4cost
            else: continue
            # c7 must stay live until c8 created
            if i == N and created < N + 1: continue
            r = f(created, live - {i})
            if r[0] + c < best[0]: best = (r[0] + c, ('E%d(%g)' % (i, c),) + r[1])
        return best
    return f(0, frozenset())
for L in range(2, 8):
    v, sch = solve(L)
    print("L=%d  min erase cost %s  schedule %s" % (L, v, " ".join(sch) if sch else "infeasible"))
