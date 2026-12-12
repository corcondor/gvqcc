"""Replay the Bellman search without the prefix rank bound."""
import bellman as b

# Drop the prefix lower bound, keep the suffix function.
b.lower=lambda *args:0
for n in [2,3,4]:
    opt=b.plan(n,10-n)
    print(n+5,opt['mean'],opt['popped'],flush=True)
