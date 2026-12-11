"""Carry out follow-up tests at fixed cutoff, then test different drop masks."""
from sweep import *
from collections import Counter

BEST='223323333333'
def changes(rad):
    s=skips(rad)
    yield s
    for i in range(len(s)):
        if s[i]=='A':
            break
        for offset in (-1,1):
            yield s[:i]+chr(ord(s[i])+offset)+s[i+1:]
def followup():
    seeds=[PARENT, GROUP, PERIOD, BEST, SEED,'223332333333','232332333333','233232333333','223233333333','2223222333333']
    cases = [(rad,skips(rad),'233',3,m) for rad in seeds for m in (1,2,3,4)]
    cases += [(rad,s,'233',3,1) for rad in seeds for s in changes(rad)]
    rows=search('cuts',cases)
    picks={}
    for rd in seeds:
        valid=[r for r in rows if r['rad']==rd and r['mode']==1 and not r['bad_charts']]
        if valid:
            best=max(valid,key=lambda r:math.log2(r['margin_floor_ps'])*4-r['linear_rot'])
            print(rd,best['sk'],best['margin_floor_ps'],flush=True)
            picks[rd]=best['sk']
    cases=[(rd,picks[rd],edge,d,1) for rd in [PARENT,GROUP,PERIOD,BEST,SEED] if rd in picks for edge in ['233','234','243','244','333','334','343','344'] for d in [0,1,2,3,5,6,7,11,15]]
    search('quadratic',cases)
if __name__=='__main__':
    followup()
