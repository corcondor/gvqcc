from find333 import *
X=[i,o,j,l,h,n,z,r,b,c,d,e]; names='iojlh nzrbcde'.replace(' ','')
axes=[i,o,j,h,z,r,b,c,d,e,I,J]
def comb(A,sel):return reduce(int.__xor__,[v for j0,v in enumerate(A)if sel>>j0&1],0)
def span(X):
    L=[0]
    for v in X:L += [z^v for z in L]
    return L
def space(X,d=2,start=M):
    result={}
    for i0 in range(d+1):
        for t in combinations(range(len(X)),i0):reduce_gf2(result,reduce(int.__and__,(X[k]for k in t),start),0,True)
    return result
def degl(X,tgt,care=M):
    b0={}
    for deg in range(10):
        for c0 in combinations(X,deg):reduce_gf2(b0,reduce(int.__and__,c0,care),insert=True)
        if not reduce_gf2(b0,tgt&care)[0]:return deg
    return 100
def chain(AA,LL):
    F=comb(axes,LL[5]);G=[0]*6
    for k in range(4,-1,-1):
        G[k+1]=comb(axes,AA[k])&(F^comb(axes,LL[k]))
        F=G[k+1]^comb(axes,LL[k])
    assert E==C&F
    return G
AA=(21,18,1050,419,65);LL=(1025,6,17,2729,514,2048)
_,g1,g2,g3,g4,g5=chain(AA,LL)
if __name__=='__main__':
    XX=X+[I,J,g4,g3,g2]
    print('Y no C',degl(XX,Y))
    print('G dependencies')
    for a,(ga,lb,lc)in enumerate(zip(AA,LL,LL[1:])):
        print(a+1,[ ''.join('iojhzrbcdeIJ'[j0]for j0 in range(12)if m>>j0&1)for m in [ga,lb,lb^lc]])
    for pos,tag in enumerate(names+'IJ432'):
        if pos not in [4,12,13,14,15]:continue
        xp=XX[:pos]+XX[pos+1:]
        print('clear',tag,'after g2 then newC; Y=',degl(xp+[C],Y),'pure g4 g3 g2',[degl([x for x in xp+[C] if x!=q],q)for q in (g4,g3,g2)])
        print('dirty',tag,'Y formula deg',degl(xp+[C^XX[pos]],Y),'pure g4 g3 g2',[degl([x for x in xp+[C^XX[pos]] if x!=q],q)for q in (g4,g3,g2)])
    print('constraints Y if I unused',degl(X+[J,g4,g3,g2,C],Y),'alternatives')

