from f65 import *
F=[z for t in zip(hu_136,hv_136)for z in t]
def image(v):return apply(piP,v)
def quad(U):
    Q=[v&w for i,v in enumerate(U)for w in U[:i]]
    return U+[apply(Q,m) for m in null([image(v)for v in Q])]
def prep(U,path):
    X=quad(U); R=build_rref(X);Y=bs([]);V=[]
    for v in F:
        r,m=add(Y,R(v),1<<len(Y))
        V.append(1<<(len(Y)-1) if r else m^(1<<len(Y)))
    log('space',path,len(U),rank(X),len(Y),rank(F+X),max(v.bit_length() for v in V))
    with open(path,'w') as f:
        print(40,(len(Y)+3)//2,33,file=f)
        for v in V:print(v&((1<<64)-1),v>>64,file=f)
def pick(U):
    while True:
        a,b=[rng.randrange(2,1<<len(U))for i in range(2)]
        v=apply(U,a)&apply(U,b)
        if not image(v) and red(bs(U+E1_136),v)[0]:return a,b,v
if __name__=='__main__':
    U=fix14_136.copy()
    for j in range(14,21):
        prep(U,f'probe{j}.in')
        U.append(pick(U)[2])
