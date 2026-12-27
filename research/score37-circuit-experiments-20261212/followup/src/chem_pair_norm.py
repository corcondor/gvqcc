"""Reduce the LCU norm of a rank-reduced seed along exact two-column rotations."""

from argparse import ArgumentParser
from itertools import combinations
import json
from pathlib import Path

import numpy as np


def pair(u, v):
    period = np.pi/2
    knots = np.unique(np.r_[0, np.arctan2(v, u) % period, period])
    cos = np.cos(knots)
    sin = np.sin(knots)
    a = np.abs(u[:,None]*cos+v[:,None]*sin).sum(axis=0)
    b = np.abs(v[:,None]*cos-u[:,None]*sin).sum(axis=0)
    values = a*a+b*b
    winner = np.argmin(values)
    best, theta = values[winner],knots[winner]
    middle = 0.5 * (knots[1:]+knots[:-1])
    sc = np.cos(middle)
    ss = np.sin(middle)
    first = np.sign(u[:,None]*sc+v[:,None]*ss)
    second = np.sign(v[:,None]*sc-u[:,None]*ss)
    a,b = u @ first,v @ first
    c,d = v @ second,-u @ second
    bc = (a*a+c*c-b*b-d*d)/2
    bs = a*b+c*d
    centers = 0.5*((np.arctan2(bs,bc)+np.pi) % (2*np.pi))
    inside = (knots[:-1] < centers) & (centers < knots[1:])
    for i in np.flatnonzero(inside):
        x = centers[i]
        value = (a[i]*np.cos(x)+b[i]*np.sin(x))**2 + (c[i]*np.cos(x)+d[i]*np.sin(x))**2
        if value < best:
            best,theta=value,x
    if best >= values[0]-1e-13:
        return 0.0
    return float((theta + period/2) % period - period/2)


def optimize(matrix, sweeps):
    last = np.square(np.abs(matrix).sum(axis=0)).sum()/4
    trail = [float(last)]
    pairs = list(combinations(range(matrix.shape[1]),2))
    for sweep in range(sweeps):
        for i,j in pairs if sweep%2==0 else reversed(pairs):
            a,b=matrix[:,i].copy(),matrix[:,j].copy()
            theta=pair(a,b)
            if theta:
                c,s=np.cos(theta),np.sin(theta)
                matrix[:,i]=c*a+s*b
                matrix[:,j]=-s*a+c*b
        value = np.square(np.abs(matrix).sum(axis=0)).sum()/4
        trail.append(float(value))
        if last-value < 1e-8:
            break
        last=value
    return trail


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("source",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--sweeps",type=int,default=4)
    args=parser.parse_args()
    with np.load(args.source,allow_pickle=False) as src:
        w=src["w"]
        wb=src["offsets"]+w.sum(axis=1)
    original=np.concatenate((w,wb[:,None,:]),axis=1)
    changed=original.copy()
    result=[]
    for i,block in enumerate(changed):
        values=optimize(block,args.sweeps)
        result.append(values)
        print(json.dumps({"rho":i,"lambda_h2":values}),flush=True)
    drift=float(np.max(np.abs(original@original.transpose(0,2,1)-changed@changed.transpose(0,2,1))))
    if drift>1e-11:
        raise ValueError(f"Gram drift {drift}")
    w=changed[:,:-1]
    np.savez_compressed(args.output,w=w,offsets=changed[:,-1]-w.sum(axis=1))
    args.output.with_suffix(".json").write_text(json.dumps({"gram_drift":drift,"trajectories":result},indent=2)+"\n")


if __name__ == "__main__":
    main()
