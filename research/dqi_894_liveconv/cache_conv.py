"""Retain inverse across read-only convolution using in-place evaluation charts.
Apache-2.0 inherited; requires exact #500 and #502 archives (see README).
"""
import json, collections, inspect
from pathlib import Path
import retained_full as rf, full_integrate as fi, build, magnitude_convert as mc, splice
from build import *
ct=mc.ct; sk=rf.sk; COUNTS=collections.Counter()
def emit_conv_live(w,words,X,Y,Z,k,temp):
    assert not (set(X)&set(Z) or set(Y)&set(Z) or set(X)&set(Y))
    ds=[(x,y,Z[i+j-k]) for i,x in enumerate(X) for j,y in enumerate(Y) if 0<=i+j-k<len(Z)]
    terms=factors(len(X),len(Y),k,len(Z))
    if len(terms)>=len(ds):
        for x,y,z in ds:seam.madd(w,words[x],words[y],words[z])
        return
    xx,yy,zz=[words[i] for i in X],[words[i] for i in Y],[words[i] for i in Z]
    for l,r,v in terms:
        pivot=next(i for i,c in enumerate(l) if c);p=xx[pivot];c=l[pivot]
        frame(w,p,c)
        for j,d in enumerate(l):
            if j!=pivot and d:add_linear(w,xx[j],p,d)
        emit_eval(w,yy,r,temp,0);add_output(w,p,temp,zz,v);emit_eval(w,yy,r,temp,0)
        for j,d in reversed(list(enumerate(l))):
            if j!=pivot and d:add_linear(w,xx[j],p,d)
        frame(w,p,inv(c))
def frob_work(w,work,k):
    for off,n,mu in [(0,6,sk.mul6),(6,3,sk.mul8),(9,3,sk.mul8),(12,6,sk.mul6)]:
        cols=[]
        for j in range(n):
            x=1<<j
            for _ in range(k%n):x=mu(x,x)
            cols.append(x)
        t=sk.Tape();t.frame(work[off:off+n],cols);seam.emit(w,t)

def lower_live(w,ops,rev=False,words=None,scratch=None):
    if words is None:words=[W(i) for i in range(70)]
    if scratch is None:scratch=list(range(840,882))
    cache,work,temp=scratch[:12],scratch[12:30],scratch[30:42];active=None
    def erase():
        nonlocal active
        if active is not None:
            t=sk.Tape();sk.inverse_cache(t,list(words[active]),cache,work,erase=True);seam.emit(w,t);active=None
    def start(a):
        nonlocal active
        if active==a:return
        erase();t=sk.Tape();sk.inverse_cache(t,list(words[a]),cache,work);seam.emit(w,t);active=a;COUNTS["cache_start"]+=1
    for op,*args in (reversed(ops) if rev else ops):
        if op=='mx':
            a,b,z=args
            if active==z:erase()
            seam.madd(w,words[a],words[b],words[z])
        elif op in ('ix','sx'):
            a,z=args;start(a);t=sk.Tape();sk.scale(t,list(words[z]),list(words[a]),cache,temp,divide=(op=='ix')^rev);seam.emit(w,t)
        elif op=='conv':
            X,Y,Z,k=args
            if active is None or active in Z or set(X)&set(Y):
                erase();ct.emit_conv(w,words,X,Y,Z,k,scratch)
            else:
                COUNTS['live_conv']+=1;emit_conv_live(w,words,X,Y,Z,k,temp)
        elif op=='recipmx':
            a,b,z=args;assert a!=z;start(a);seam.madd(w,cache,words[b],words[z])
        elif op=='frob':
            a,k=args
            k=(-k if rev else k)%12
            if active==a:
                seam.frob(w,cache,k);frob_work(w,work,k);COUNTS['frob_transport']+=1
            seam.frob(w,words[a],k)
        elif op=='one':
            a=args[0]
            if active==a:erase()
            w.x(words[a][0])
        elif op=='sw':
            a,b=args
            if active in (a,b):active=b if active==a else a;COUNTS['swap_transport']+=1
            seam.swap(w,words[a],words[b])
        elif op=='xor':
            a,b=args
            if active==b:erase()
            seam.xor(w,words[a],words[b])
        else:raise ValueError(op)
    erase()

def main():
    build.one_direct=fi.direct;build.best=fi.weighted_best;sk.inverse_cache=rf.retained
    ct.lower=lower_live;cs=[]
    for back in (False,True):
        COUNTS.clear();v=rf.gen(None,back,'liveconv');print('NEWCONV',back,COUNTS,flush=True);cs.append(v)
    scan=Path('direct_44_dirty0.kmb').read_bytes();assert splice.digest(scan)=='ef0766824cfc5437f220bbfba38ff0bbcaf4d39429f1f75af3ec19403dfb830f'
    oldc=[Path(f'retained_None_{int(b)}.kmb').read_bytes() for b in (False,True)]
    rec=[]
    for v in (34,33,30,26):
        suffix='V34' if v==34 else f'Profile{v}'
        fn=f'Retained_CosetFrob_RawS_W35_{suffix}_UnitGap_894Q.kmb'
        base=Path(fn).read_bytes();pre=Path(f'retained_{v}_0.kmb').read_bytes();post=Path(f'retained_{v}_1.kmb').read_bytes()
        raw,r=fi.serialize(base,[pre,cs[0][0],scan,cs[1][0],post],[pre,oldc[0],scan,oldc[1],post]);r.update(profile=v,file='LiveConv_'+fn,scope='fixed profile weight35; no general DQI claim');Path(r['file']).write_bytes(raw);print(r,flush=True);rec.append(r)
        Path('liveconv_receipt.json').write_text(json.dumps(rec,indent=2))
if __name__=='__main__':main()
