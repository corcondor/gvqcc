"""Local row controls for the physical projector, retaining recipe provenance."""
import argparse,json
from pathlib import Path
import numpy as np
from givens_gauge import graph,gauge,pack,reduce_basis
from orbit_span import localized,elimination_add,BITS,FULL

def run(parent,recipe_file,out):
    z=np.load(parent);words=z['angle_words'];edges=z['tree_edges'];nodes=graph(edges)
    gauges=[gauge(w,edges,nodes) for w in words];rs=json.loads(recipe_file.read_text());rows=[]
    for g in range(9):
        start=76+127*g;stop=start+127;basis={};columns=[];indices=[]
        for rec in rs:
            if rec['group']!=g:continue
            vec=quot=0
            for i,rw in zip(rec['rows'],rec['words']):
                d=pack(words[i]^np.asarray(rw));shift=BITS*(i-start);vec^=d<<shift;quot^=reduce_basis(d,gauges[i])<<shift
            if elimination_add(basis,vec,0)is None:indices.append(rec['id']);columns.append((vec,quot))
        for i in range(start,stop):
            chart=localized(columns,[i],start)
            if not chart:continue
            rows.append(dict(row=i,base=words[i].tolist(),vectors=[dict(mask=hex(v),gauge=hex(reduce_basis(v,gauges[i])),recipes=[indices[k] for k in range(len(indices)) if c>>k&1]) for v,c in chart]))
        print(g,len(indices),len(rows),flush=True);out.write_text(json.dumps(dict(edges=edges.tolist(),rows=rows),separators=(',',':')))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ['source','recipes','out']:p.add_argument(k,type=Path)
    a=p.parse_args();run(a.source,a.recipes,a.out)
