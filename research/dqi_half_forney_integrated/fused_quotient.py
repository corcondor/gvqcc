"""Exact in-place quotient-return fusion. Based on #672 and live_inverse branch.
Fixed descending Euclidean profile; P,N phase stage only. Apache-2.0, preserve upstream attribution.
"""
from pathlib import Path
import inspect,sys, json,collections,gc
import solve, deferred, shared, packed_return as pr

def install(merge=True, outer=True):
    # The quotient tail of each descending Euclid step has one word.
    # Its cross-update is precisely the first row of the same upper-triangular Toeplitz transform.
    if merge:
        src=Path('deferred.py').read_text()
        old="""            if d and k:self.toeplitz(t,row[:k],row[k:],d-1,-1,1,self.blocked)
            self.upper(t,row[:k]);self.rotate_words(row,k)"""
        new="""            if d==1:
                self.upper(t,row[k:]+row[:k])
            else:
                if d and k:self.toeplitz(t,row[:k],row[k:],d-1,-1,1,self.blocked)
                self.upper(t,row[:k])
            self.rotate_words(row,k)"""
        assert src.count(old)==1
        exec(compile(src.replace(old,new),'deferred_merged','exec'),deferred.__dict__)
    if outer:
        # A = a_top B + R. After solve, the A-low bank still contains R.
        # Therefore A/B = a_top + R/B: compute only the remaining 16
        # Laurent coefficients, leaving A reduced until after couple.
        src=inspect.getsource(solve.construct)
        old="""    t.ops.extend(reversed(t.ops[s:e]))
    tr=A[::-1][:m];s=len(t.ops)
    t.divide(tr,B[::-1],True);e=len(t.ops)
    t.couple(tr,C,D,c,True)
    t.ops.extend(reversed(t.ops[s:e]))"""
        new="""    reduction=t.ops[s:e]
    tr=A[::-1][:m];s=len(t.ops);t.divide(tr[1:],B[::-1],True);e=len(t.ops)
    t.couple(tr,C,D,c,True)
    t.ops.extend(reversed(t.ops[s:e]))
    t.ops.extend(reversed(reduction))"""
        assert src.count(old)==1
        exec(compile(src.replace(old,new),'construct_fused','exec'),solve.__dict__)
    solve.Fusion=deferred.Deferred

def stats(t):
    return {'ordinary_CCX':sum(g[0]==1 for g in t.ops),'scales':t.scales,'inverse_calls':t.reciprocals,'macro_ops':len(t.ops)}

if __name__=='__main__':
    pr.check_rank42()
    solve.Fusion=deferred.Deferred
    old,_=solve.construct(list(range(16,-1,-1)))
    base=stats(old);del old;gc.collect()
    install()
    new,work=solve.construct(list(range(16,-1,-1)))
    newstats=stats(new)
    print(json.dumps({'base':base,'fused':newstats,'delta_CCX':newstats['ordinary_CCX']-base['ordinary_CCX']}),flush=True)
    # Reuse measured 889Q live inverse emitter and serializer exactly.
    for name,ops in [('forward',iter(new.ops)),('reverse',solve.reverse_ops(new.ops))]:
        c=shared.emit(ops,work);c.q=888
        assert all(max(g[1:4])<888 for g in c.g)
        r=solve.serialize(c,name+'.kmb')
        print(json.dumps(r),flush=True)
        Path(name+'.json').write_text(json.dumps(r,indent=2)+'\n')
        del c;gc.collect()
    # Generate precisely the same independent integrated emitter used by the parent.
    src=inspect.getsource(shared.main)
    s=src[src.index("    p=Path('integrated.cpp')"):src.rindex("    Path('integrated_shared.cpp').write_text(s)")+len("    Path('integrated_shared.cpp').write_text(s)")]
    import textwrap
    exec(textwrap.dedent(s),{'Path':Path})
    p=Path('integrated_shared.cpp');p.write_text(p.read_text().replace('int Q=889,B','int Q=888,B').replace('h[1]==889','h[1]==888'))
    Path('macro_receipt.json').write_text(json.dumps({'base':base,'fused':newstats},indent=2)+'\n')
