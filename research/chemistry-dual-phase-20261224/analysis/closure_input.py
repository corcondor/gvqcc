"""Feed the fixed 38-gate tail, followed by a completion to H + L."""
import contextlib, io
with contextlib.redirect_stdout(io.StringIO()):
    from audit_T90 import d, complete, fix, last, low, lift
V=complete(fix,last)
G=complete(V,[lift(x)for x in d['H_199']]+[low[1<<j]for j in range(7)])
assert (len(fix),len(V),len(G))==(12,88,138)
print(len(fix),len(V),len(G))
for x in G:
    print(*(format((x>>(64*i))&((1<<64)-1),'x')for i in range(20)))
