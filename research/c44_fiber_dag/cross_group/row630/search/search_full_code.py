"""Screen quantized orbital overlaps across sign gauges in a finite binary code.

All binary carries and 75 Givens rotations enter the distance. The shortlist
is ranked by an exact finite fixed-coefficient Hamiltonian change, including
the full quadratic contraction with the original residual on each finalist.
"""
from ctypes import CDLL,c_void_p,c_int,c_ulonglong
from pathlib import Path
import argparse,json
import numpy as np
from scipy import linalg as la
from dfthcsos.scoreinfra.dfthc_math import reconstruct_u_vectors
from affine_regroup import packed

def run(parent,ref,charts,out,cap,keep):
    z=np.load(parent);W=z['W'];r,b,c=W.shape;aw=z['angle_words'];xx=packed(reconstruct_u_vectors(aw/64,z['tree_edges']));F=np.load(ref)['F']
    X=xx[:,76:].reshape(len(F),r,b).transpose(1,0,2)@W;xf=np.concatenate(list(X),axis=1);E=xf@xf.T-F;f0=np.sum(E*E);Et=np.array([E@(a@w.T)for a,w in zip(X,W)]);T=X@W.transpose(0,2,1)
    data=json.loads(charts.read_text());ed=np.array(data['edges'],dtype=np.int32);lib=CDLL(str(Path(__file__).with_name('angle_orbit.so').resolve()));sf=lib.smallest
    sf.argtypes=[c_void_p,c_void_p,c_void_p,c_int,c_int,c_int,c_ulonglong,c_void_p,c_void_p];sf.restype=c_ulonglong
    scores=[];n=0;exhaust=0;cnt=0;lower_seen=0;members=0
    for line in data['rows']:
        row=line['row'];g=(row-76)//b;idx=(row-76)%b
        chart=line['vectors'];rank=len(chart);base=np.array(line['base'],dtype=np.uint8)
        if rank>=64:raise ValueError(rank)
        nums=[int(t['mask'],16)for t in chart]
        codes=np.array([[(v>>(7*j))&127 for j in range(75)]for v in nums],dtype=np.uint8)
        cts=np.zeros(keep,dtype=np.uint64);ds=np.zeros(keep);ptr=lambda x:x.ctypes.data
        n+=sf(ptr(ed),ptr(base),ptr(codes),rank,keep,cap,row*15313+131,ptr(cts),ptr(ds))
        exhaust+=int(rank<=cap)
        choices={}
        for ct in cts:
            ct=int(ct)
            if not ct:continue
            ll=[k for k in range(rank)if ct>>k&1];x=0;cert=set()
            for k in ll:x^=nums[k];cert.symmetric_difference_update(chart[k]['recipes'])
            if not cert:continue
            choices[x]=sorted(cert)
        if not choices:continue
        masks=np.array([[(v>>(7*j))&127 for j in range(75)]for v in choices]);new=aw[row]^masks
        dd=(packed(reconstruct_u_vectors(new/64,ed))-xx[:,[row]]).T.copy();nr=np.sum(dd*dd,axis=1);p=dd@T[g,:,idx];a=W[g,idx]@W[g,idx]
        approx=4*(dd@Et[g,:,idx])+2*nr*(T[g,:,idx]@T[g,:,idx])+2*p**2+4*a*nr*p+a*a*nr**2
        lb=approx-2*a*nr*np.sqrt(f0);cnt+=len(lb);members+=1
        # Retain five candidates per row and all with a possibility of beating parent.
        ib=np.union1d(np.argsort(lb)[:5],np.flatnonzero(lb<0));lower_seen+=len(ib)
        D=dd[ib];change=approx[ib]+2*a*np.sum((D@E)*D,axis=1)
        for i,s in zip(ib,change):
            v=list(choices)[i];scores.append(dict(g=g,address=row,mask=hex(v),recipes=choices[v],e2=float(np.sqrt(f0+s)*1000)))
    scores.sort(key=lambda x:x['e2']);ans=dict(explored=n,rows=len(data['rows']),exhaustive_rows=exhaust,retained=cnt,scored=lower_seen,rows_with_physical_entries=members,top=scores[:240])
    out.write_text(json.dumps(ans,indent=2));print({k:v for k,v in ans.items()if k!='top'},scores[:6],flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ['parent','ref','charts','out']:p.add_argument(k,type=Path)
    p.add_argument('--cap',type=int,default=16);p.add_argument('--keep',type=int,default=32)
    a=p.parse_args();run(a.parent,a.ref,a.charts,a.out,a.cap,a.keep)
