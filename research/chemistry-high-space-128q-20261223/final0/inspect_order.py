"""Evaluate all codimension-one and codimension-two intermediate cuts."""
from verify import F,R,D,pairs,bs,red,apply,add,products,rank
for n in [1,2]:
    for m in range(1,8):
        stay=[apply(R,j) for j in range(1,8) if not (m&j).bit_count()%2] if n==1 else [apply(R,m)]
        G=F+stay
        B=bs(G)
        Q=bs(products(G))
        use=[]
        for i in D['ord_full'][56:]:
            a,b=pairs[i]
            if red(B,a)[0] or red(B,b)[0]:continue
            use.append(i)
            for v in G:add(Q,a&b&v)
        unpaid=rank([v for v,_ in Q.values()]+R)-len(Q)
        print('first',n,'mask',m,'remaining phase dimension',unpaid,'eligible products',use)
