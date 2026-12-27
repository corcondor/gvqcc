"""Exact old-span membership and rank gains on actual packed angle-word changes."""
from pathlib import Path
import json,sys, argparse
import numpy as np
from finite_cofactor import insert,reduce_value

def main():
    p=argparse.ArgumentParser();p.add_argument('family',type=Path);p.add_argument('new',type=Path);p.add_argument('output',type=Path);p.add_argument('old',type=Path,nargs='+');a=p.parse_args()
    words=np.load(a.family/'submission.npz')['angle_words'];old={};combined={};counts={};out=[];N=35*127
    def decode(r):
        ids=r['rows'];g=r['group'];k=r['bank'];d=(np.asarray(r['words'])^words[ids]).reshape(len(ids),15,5);inc=d.copy();inc[:,1:]^=d[:,:-1];res=0
        for i,x in enumerate(ids):
            chunk=0
            for w in reversed(inc[i].ravel()):chunk=(chunk<<7)|int(w)
            res^=chunk<<(525*(x-(0 if g<0 else 76+127*g)))
        return g,res
    for fn in a.old:
        for r in json.loads(fn.read_text()):
            g,x=decode(r);insert(x,0,old.setdefault(g,{}))
    for g,b in old.items():combined[g]=dict(b)
    for r in json.loads(a.new.read_text()):
        g,x=decode(r);rem=reduce_value(x,0,old.get(g,{}))[0];grow=insert(x,0,combined.setdefault(g,{}))[0]
        if rem:out.append(r['id'])
    ans=dict(old_span_rank=sum(map(len,old.values())),combined_rank=sum(map(len,combined.values())),outside=len(out),outside_ids=out)
    a.output.write_text(json.dumps(ans)+'\n');print({k:v for k,v in ans.items()if k!='outside_ids'})
if __name__=='__main__':main()
