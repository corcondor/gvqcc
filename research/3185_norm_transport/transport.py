"""Coefficient-level norm transport identity; local component, not a full DQI rewrite."""
def transport_columns(mul, A, B, C, E, a, b, c, d, e, f, nbits=12):
    sq = lambda x: mul(x,x)
    q = lambda x,y: mul(C,sq(x)) ^ mul(x,y) ^ mul(E,sq(y))
    D = mul(a,d) ^ mul(b,c)
    L = q(a,c) ^ mul(D,A)
    M = q(b,d) ^ mul(D,B)
    U = mul(a,f) ^ mul(c,e)
    V = mul(b,f) ^ mul(d,e)
    K = q(e,f)
    cols = ([mul(L,sq(1<<i)) ^ mul(U,1<<i) for i in range(nbits)] +
            [mul(M,sq(1<<i)) ^ mul(V,1<<i) for i in range(nbits)] +
            [mul(D,1<<i) for i in range(nbits)])
    return K, cols

def emit_x_cx(K, cols, nbits=12):
    # x,y,n are retained; z is dirty output. Requires n=q(x,y).
    dst = 3*nbits
    return ([("X",dst+j) for j in range(nbits) if K>>j&1] +
            [("CX",i,dst+j) for i,v in enumerate(cols)
             for j in range(nbits) if v>>j&1])
