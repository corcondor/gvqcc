"""Run from unpacked PR448/repro. Copy pivot_stream_v2.py here first.
No change to the raw-S decoder or adopted package.
"""
from pathlib import Path
s=Path('streaming_residue.py').read_text()
s=s.replace('from streaming_dict import make_stream','from streaming_dict import make_stream\nfrom pivot_stream_v2 import make_pivot, EXTRA')
s=s.replace('sum(c.stats[g] for g in (49,177,48))','sum(c.stats[g] for g in (49,177,48,176))')
line='            c,p=make_stream(n);choices.append((sum(c.stats[g] for g in (49,177,48,176)),len(c.cols[1]),8,c,p))'
assert s.count(line)==1
s=s.replace(line,line+'\n            c,p,_=make_pivot(n);choices.append((sum(c.stats[g] for g in (49,177,48,176)),len(c.cols[1]),8,c,p))')
s=s.replace('p0=paid();anf.mobius12(w);models={};plan=[]','p0=paid();anf.mobius12(w);models={};plan=[]\n    _,_,prep=make_pivot(15)\n    for k in w.cols:w.cols[k].extend(prep.cols[k])\n    w.stats.update(prep.stats)')
s=s.replace('d=fused.append(w,c,root,amp,work)','d=fused.append(w,c,root,amp,work,width)')
s=s.replace('2,width,tl.B,4165','2,width,tl.B+EXTRA,4165').replace('CCZ=st[48]','CCZ=st[48]+st[176]').replace('streaming_residue_{width}.kmb','adaptive_pivot_{width}.kmb')
s=s.replace('phase(lf.W(68),lf.W(69),loan+anc);anf.mobius12(w,True);p1=paid()','phase(lf.W(68),lf.W(69),loan+anc)\n    for k in range(tl.B,tl.B+EXTRA):w.clear(k)\n    anf.mobius12(w,True);p1=paid()')
Path('adaptive_pivot.py').write_text(s)
p=Path('build_fused_loan.py')
s=p.read_text()
assert 'def append(w,p,root,amp,work):' in s
p.write_text(s.replace('def append(w,p,root,amp,work):','def append(w,p,root,amp,work,width=900):').replace('list(range(850,900))+list(range(840))','list(range(850,width))+list(range(840))'))
s=Path('normalized_verify.cpp').read_text().replace('j<900;j++','j<r.Q;j++')
Path('pivot_verify.cpp').write_text(s)
s=s.replace('int mode=(batch*512+l)/36%6;','int mode=3;').replace('for(int j=850;j<r.Q;j++)if(rng()&1)bit(p.q[j],l);','for(int j=850;j<900;j++)if((rng()&1)&&j<r.Q)bit(p.q[j],l);')
Path('dense_verify.cpp').write_text(s)
