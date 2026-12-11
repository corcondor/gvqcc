"""Count each recursive level from the same logical gate tape as #682."""

import json

import deferred
import solve


class Logged(deferred.Deferred):
    def __init__(self, work, blocked):
        super().__init__(work, blocked)
        self.levels = []

    def _projective(self, x, y, rhs, profile):
        depth = len(self.levels)
        self.levels.append(None)
        start = len(self.ops)
        reciprocal_start, scale_start = self.reciprocals, self.scales
        super()._projective(x, y, rhs, profile)
        child = self.levels[depth+1:]
        level = dict(n=len(x), k=profile[0],
                     ordinary=sum(g[0] == 1 for g in self.ops[start:]) - sum(r["ordinary"] for r in child),
                     reciprocals=self.reciprocals - reciprocal_start - sum(r["reciprocals"] for r in child),
                     scales=self.scales - scale_start - sum(r["scales"] for r in child))
        k = profile[0]
        assert level["scales"] == (2 * len(x) + 1 if k else 0)
        assert level["reciprocals"] == (6 if k else 0)
        level["guard_runs"] = 3 if k else 0
        self.levels[depth] = level


if __name__ == "__main__":
    solve.Fusion = Logged
    for profile in (list(range(16, -1, -1)), [0], [16, 2, 0]):
        tape, _ = solve.construct(profile)
        ordinary = sum(g[0] == 1 for g in tape.ops)
        outer = dict(ordinary=ordinary - sum(r["ordinary"] for r in tape.levels),
                     reciprocals=2, scales=34, guard_runs=1)
        assert outer["ordinary"] == 12096
        levels = [outer] + tape.levels
        forward = sum(r["ordinary"] + 66*r["reciprocals"] + 42*r["scales"] + 11*r["guard_runs"]
                      for r in levels)
        print(json.dumps(dict(profile=profile, outer=outer, recursion=tape.levels,
                              forward=forward), separators=(",", ":")), flush=True)
