"""Final piece7373 check: complete 2-AND search over the JOINT enrichment {a,b,c,e,m, z=q9^q24, w=q34}
(the single-generator analysis left exactly the cosets q9^q24, q34, q34^q9^q24).  Both branches."""
import sys, json, time, numpy as np
sys.path.insert(0,'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/tools'); sys.path.insert(0,'.')
import invsim as S
from fast2 import Fast
from heavy import heavy
u=S.unpack
out={}
with heavy('p7373-joint'):
    for tag,(fa,fb) in {'zero':('Qa.npy','Qb.npy'),'s1':('Qa_s1.npy','Qb_s1.npy')}.items():
        Qa=np.load(fa); Qb=np.load(fb)
        a,b,c,e,m=u(Qa[18]),u(Qa[7]),u(Qa[15]),u(Qa[1]),u(Qa[14])
        f=(u(Qb[24])^u(Qa[24])).astype(np.uint8)
        z=(u(Qa[9])^u(Qa[24])).astype(np.uint8); w=u(Qa[34]).astype(np.uint8)
        for nm,planes,names in (('6:+w',[a,b,c,e,m,w],list('abcemw')),('6:+w^z',[a,b,c,e,m,w^z],['a','b','c','e','m','wz']),
                                ('7:+z,+w',[a,b,c,e,m,z,w],list('abcemzw'))):
            t0=time.time(); F=Fast(planes,f,names)
            sols=F.search(first_only=False)
            out[tag+'/'+nm]=dict(care=len(F.care),N=F.N,determined=F.determined,nP1=F.nP1,ntests=F.ntests,nsol=len(sols),sols=[list(map(str,s)) for s in sols[:5]],sec=round(time.time()-t0,1))
            print(tag,nm,out[tag+'/'+nm],flush=True)
json.dump(out,open('joint_result.json','w'),indent=1)
