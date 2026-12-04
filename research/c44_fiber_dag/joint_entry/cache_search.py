"""Jointly synthesize one common control shear and an affine target correction."""
import argparse,json,sys
from pathlib import Path
import numpy as np
from sparse_gf2 import canonical, shortened

def main():
    ap=argparse.ArgumentParser();ap.add_argument('family',type=Path);ap.add_argument('verifier',type=Path);ap.add_argument('output',type=Path);ap.add_argument('banks',type=int,nargs='+');ap.add_argument('--paired',action='store_true');ap.add_argument('--head',action='store_true');ap.add_argument('--output-gates',action='store_true',help='Target public word outputs instead of cached intermediates');ap.add_argument('--singletons',action='store_true',help='Solve every one-address selector rather than only enumerating a kernel basis');a=ap.parse_args();sys.path.insert(0,str(a.verifier))
    from verify_native_extended import parse,targets,initial
    W=np.load(a.family/'submission.npz')['angle_words'];T=targets(W);n=len(W);mask=(1<<n)-1;records=[];stats=[];seen=set()
    for k in a.banks:
        c=parse(a.family/f'angle_k_{k}.kmb');S=initial(c,T[k],n);G=initial(c,T[k+1],n);nsite=0;nbasis=0;nn=0
        for i,(op,q,m,b) in enumerate(c['ops']):
            if op==49 and ((11<=q[-1]<46) if a.output_gates else (46<=q[-1]<128)) and (a.paired or (S[q[0]],S[q[1]])==(G[q[0]],G[q[1]])):
                nsite+=1
                forms=canonical([(mask,1<<128)]+[(S[j],1<<j) for j in range(128) if j not in q and S[j]==G[j] and (j<11 or j>=46)])
                p,t=S[q[0]],S[q[1]]; universe=mask
                if a.paired:
                    universe=mask|(mask<<n)
                    forms=canonical([(universe,1<<128)]+[(S[j]|(G[j]<<n),1<<j) for j in range(128) if j not in q])
                    p|=G[q[0]]<<n;t|=G[q[1]]<<n
                for factor,which in ((p,1),(t,2),(universe^p^t,3)):
                    aug=canonical(forms+[(v&factor,tag<<129) for v,tag in forms])
                    for r in ([-1] if a.head else range(9)):
                        start,end=(0,76) if r<0 else (76+r*127,76+(r+1)*127)
                        inside=((1<<(end-start))-1)<<start;outside=mask^inside
                        if a.paired:outside|=outside<<n
                        ker=shortened(aug,outside)
                        if a.paired:ker=shortened([(v|(((v&mask)^(v>>n))<<(2*n)),tag) for v,tag in ker],mask<<(2*n))
                        if not ker:continue
                        nbasis+=len(ker)
                        vals=list(ker)
                        if len(ker)<=6:
                            vals=[(0,0)]
                            for v,tag in ker:vals+=[(x^v,h^tag)for x,h in vals]
                        if a.singletons:
                            from finite_cofactor import insert,reduce_value
                            solver={}
                            for vect,witness in ker:insert(vect,witness,solver)
                            vals=[]
                            for xx in range(start,end):
                                gg=(1<<xx)|((1<<(xx+n)) if a.paired else 0)
                                rem,witness=reduce_value(gg,0,solver)
                                if not rem:vals.append((gg,witness))
                        for delta,tag in vals:
                            delta&=mask
                            if not delta or delta.bit_count()>8:continue
                            key=(i,k,delta)
                            if key in seen:continue
                            seen.add(key);nn+=1
                            change=tag>>129;aff=tag&((1<<129)-1)
                            if not change:continue
                            records.append(dict(bank=k,index=i,wires=list(q),group=r,da=change if which in(2,3) else 0,db=change if which in(1,3) else 0,aff=aff,rows=[x for x in range(start,end) if delta>>x&1]))
            for s in (S,G):
                if op==17:s[q[0]]^=mask
                elif op==33:s[q[1]]^=s[q[0]]
                elif op==34:s[q[0]],s[q[1]]=s[q[1]],s[q[0]]
                elif op==49:s[q[2]]^=s[q[0]]&s[q[1]]
                elif op==80:s[q[0]]=0
        stats.append(dict(bank=k,sites=nsite,kernel_generators=nbasis,sparse_unique_site_maps=nn))
        print(stats[-1],flush=True)
        a.output.write_text(json.dumps(dict(stats=stats,records=records)))
if __name__=='__main__':main()
