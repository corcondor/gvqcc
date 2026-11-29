import itertools
for a,b in itertools.product(range(32),repeat=2):
    gt=0;d=b
    for k in range(5):
        ai=a>>k&1
        d^=ai<<k
        gt^=ai
        if d>>k&1:gt=0
        gt^=ai
    assert gt==(a>b)
    u=a^d if gt else a
    v=d^u
    assert (u,v)==((b,a) if a>b else (a,b))
print("1024 comparator/exchange input pairs: PASS")
