"""Independently toggle product outputs using the original physical wire tape."""
from pathlib import Path
import sys
import subprocess
import json
import itertools
import numpy as np
import kickmix as km
here=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(here))
from drop import read, initial, ALL
from audit import data

def simulate(folder,k,tapes):
    # One giant truth table per wire packs all assignments across all cases.
    w=np.load(folder/'submission.npz')['angle_words']
    c=km.Circuit.from_file(str(folder/f'angle_k_{k}.kmb'))
    pos=0
    for group in tapes:
        base=initial(w,k)
        rows=ALL.bit_length()
        repeat=(1<<(rows*(1<<len(group))))-1
        spread=repeat//ALL
        q=[v*spread for v in base]
        forced=[sum(ALL<<(rows*r)for r in range(1<<len(group))if (r>>j)&1)
                for j in range(len(group))]
        j=0
        for line in str(c).splitlines():
            op,*a=line.split()
            if op not in ('CCX','CX','X','HMR'):continue
            args=[int(x[1:])for x in a]
            if op=='HMR':q[args[0]]=0
            elif op=='X':q[args[0]]^=repeat
            elif op=='CX':q[args[1]]^=q[args[0]]
            else:
                i,l,m=args
                delta=q[i]&q[l]
                if j in group:delta=(delta&ALL)*spread^forced[group.index(j)]
                q[m]^=delta
                j+=1
        mismatch=0
        for v in q[:46]:mismatch|=v^((v&ALL)*spread)
        bad=0
        for a in range(1,1<<len(group)):bad|=ALL^(mismatch>>(rows*a)&ALL)
        yield bad

def test(folder):
    for k in [0,1,8,9,10,12]:
        vals,steps,mxy,u,lin=read(folder,k)
        sets=[[0,1],[1,30],[25,70],[30,31],[0,len(steps)-1],[21,22,23,24],
              [len(steps)-3,len(steps)-2,len(steps)-1]]
        if k==8:sets.extend([[117,118,120],[154,155,157]])
        if k==10:sets.append([120,124,125,127])
        if k==12:sets.append([177,182,183])
        res=subprocess.run([str(here/'influence')],input=data(u,mxy,lin,sets),
                           text=True,capture_output=True,check=True)
        total=0
        for v,line in zip(simulate(folder,k,sets),res.stdout.splitlines(),strict=True):
            predicted=sum(x<<(64*i) for i,x in enumerate(map(int,line.split())))&ALL
            if v!=predicted:raise ValueError((k,total))
            total+=1
        print('bank',k,'direct comparisons',total,'PASS')

if __name__=='__main__':test(Path(sys.argv[1]))
