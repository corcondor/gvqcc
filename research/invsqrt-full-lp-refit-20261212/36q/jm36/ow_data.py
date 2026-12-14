import sys, pickle
import os
D=os.environ["SUFFIX_CARRY_DIR"]  # commit 8c5169a: research/invsqrt36-suffix-carry-20261212
sys.path.insert(0,D)
import triple_shared as T
X,Y=T.reachable()
B=T.basis(X); prods=[]
for (a,b,c),tg in zip(T.PUBLISHED_TERMS,(3,4,7,None,9,None,10,None,11,6,8)):
    A_=T.linear(B,a); B_=T.linear(B,b); C_=T.linear(B,c)
    prods.append((A_,B_,C_,tg)); B.append((A_&B_)^C_)
pickle.dump(dict(X=X,Y=Y,B=B,prods=prods),open("ow.pkl","wb"))
print(len(B), [len(T.basis(X)),len(T.basis(Y)),len(T.basis(X+Y))])
