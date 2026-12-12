from nonrev import *
from time import time
def all6():
 return {rref(b+(x,))for b in families()for x in range(1,512) if x not in span(b)}
def alltargets():
 M=target();T=all6()
 print(len(T),flush=True)
 valid=[]
 for V in sorted(T):
    r=check3(V,M)
    if r[1]:
        valid.append(V)
        print(V,60 in span(V),r[0],flush=True)
 print('num',len(valid),flush=True)
if __name__=='__main__':alltargets()
