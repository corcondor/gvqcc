"""Commutation-aware cleanup of unrestricted CX/X and same-guard CZ/Z pairs."""
import kickmix as km,sys
def clean(ops):
    out=[];last={};control={};target={}
    for j,op in enumerate(ops):
        t=op.split()
        q=t[1:t.index('if')] if 'if'in t else t[1:]
        if t[0] in ('CX','X','CCX'):
            ctrs=q[:-1];dest=q[-1];key=op
        elif t[0] in ('Z','CZ','CCZ'):
            ctrs=q;dest=None;key=' '.join([t[0],*sorted(q),*t[len(q)+1:]])
        else:
            out.append(op);last={};control={};target={};continue
        removable=t[0] in ('Z','CZ','CX','X')
        if removable and key in last and last[key]>max([control.get(dest,-1)]+[target.get(a,-1)for a in ctrs]):
            out[last.pop(key)]=None;out.append(None);continue
        if removable:last[key]=j
        for a in ctrs:control[a]=j
        if dest is not None:target[dest]=j
        out.append(op)
    return [q for q in out if q]
def compact(c):
    ops=str(c).splitlines()
    while True:
        shorter=clean(ops)
        if len(shorter)==len(ops):break
        ops=shorter
    return km.Circuit('\n'.join(ops)+'\n')
if __name__=='__main__':
    c=km.Circuit.from_file(sys.argv[1],format='kmb')
    cc=compact(c)
    print(len(c),len(cc),c.reaction_depth(),cc.reaction_depth())
    cc.to_file(sys.argv[2],format='kmb')

