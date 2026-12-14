import itertools
n=5
T=[(i,j) for i in range(n) for j in range(i+1,n)]
def app(p,t):
    p=list(p); i,j=t; p[i],p[j]=p[j],p[i]; return tuple(p)
rots=[tuple((i+k)%n for i in range(n)) for k in range(n)]
for m in range(4,7):
    found=0
    for seq in itertools.product(T,repeat=m):
        if seq[0]!=(0,1): continue
        reach=set()
        for mask in range(1<<m):
            p=tuple(range(n))
            for b in range(m):
                if mask>>b&1: p=app(p,seq[b])
            reach.add(p)
        # need some relabel? rotations as a set up to conjugation: check if reach contains a cyclic group of order5
        for c in [x for x in reach if x!=tuple(range(n))]:
            # generate group by c
            g=[tuple(range(n))]; q=c
            while q!=tuple(range(n)): g.append(q); q=tuple(c[i] for i in q)
            if len(g)==5 and all(x in reach for x in g): found+=1; break
        if found: print(m,seq); break
    print(m,'found' if found else 'none')
