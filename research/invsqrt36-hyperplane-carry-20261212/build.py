"""Two time-separated changes in InvSqrt. Original builder Syed Asad Ali. See NOTICE."""
from pathlib import Path
import hashlib,json,kickmix
from kmb import read
from cost import cost
PIN='117850570fe31942abee7f8f2287952ee188ab1f0b837caae00d2782a9865613'
def load():
    assert hashlib.sha256(Path('small.kmb').read_bytes()).hexdigest()==PIN
    a=str(kickmix.Circuit.from_file('small.kmb')).splitlines()
    return a[:23],a[23:]
def qphase(w,ls):
    out=[]
    for i,j in ls:
        if not j:out.append('NEG' if not i else f'Z q{w[i]}')
        else:out.append(f'CZ q{w[i]} q{w[j]}')
    return out
def replace(r):
    assert r[15750]=='HMR q9 b1776' and r[15832]=='CCX q23 q8 q15 if b1393'
    # q9 keeps G. q15 holds A. c,d on q7,q14. q20 is 1+p up to the X.
    out=r[15752:15753]+[z.replace('q9','q15') for z in r[15753:15762]]+['X q20']
    out+='''CX q7 q14
CX q7 q15
CX q8 q15
CCX q14 q15 q30
CX q8 q15
CX q7 q15
CX q7 q30
HMR q7 b1387
CX q14 q30
CX q11 q30
CX q14 q15
CX q8 q15
CCX q30 q15 q7
CX q8 q15
CX q14 q15
CX q11 q30
CX q14 q30
CX q15 q30
CX q15 q7
HMR q15 b1777
Z q24 if b1777
CZ q20 q24 if b1777
CZ q24 q8 if b1777
CX q7 q30
CX q14 q30
CX q11 q30
CX q8 q2
CX q14 q2
CCX q30 q2 q15
CX q14 q2
CX q8 q2
CX q11 q30
CX q14 q30
CX q7 q30
CCX q11 q7 q15
Z q15 if b291
HMR q7 b1385'''.splitlines()
    # R0 can be built now for b1385. When b1385=0 we may need it after U.
    def R0():
        return ['CX q8 q20','CX q24 q20','X q9','CCX q20 q9 q7','X q9','CX q24 q20','CX q8 q20']
    out+=['PUSH_CONDITION if b1385']+R0()
    out+=qphase([None,2,11,20,8,24,19,9,14,30,15,7],
        [(4,0),(4,2),(4,3),(5,0),(5,3),(7,0),(7,3),(8,0),(8,2),(8,3),(8,4),(8,5),(8,7),(9,3),(9,5),(9,7),(11,8)])
    out+=['POP_CONDITION','HMR q30 b1778','PUSH_CONDITION if b1778','BIT_INVERT b1385','PUSH_CONDITION if b1385']+R0()
    out+=['POP_CONDITION','BIT_INVERT b1385']
    out+=qphase([None,2,11,20,8,24,19,9,14,15,7],
        [(0,0),(4,3),(5,3),(6,0),(6,3),(8,0),(8,4),(8,6),(10,6)])
    out+=['CX q20 q19','CX q20 q7','CCZ q19 q14 q7','CX q20 q7','CX q20 q19',
           'POP_CONDITION','HMR q14 b1388','BIT_INVERT b1387 if b1388',
           'SWAP q15 q9','SWAP q7 q30']
    # b1387,b1388 now encode the original c and d signs. q30=R0 on b1385|b1778.
    out+=r[15802:15818]+r[15824:15832]
    out+=['BIT_INVERT b1385','BIT_INVERT b1778','PUSH_CONDITION if b1385','PUSH_CONDITION if b1778']
    out+=r[15833:15842]+['POP_CONDITION','POP_CONDITION','BIT_INVERT b1778','BIT_INVERT b1385']
    # Enable the old HMR of R0 if it was made by any of the three guards.
    out+=['BIT_INVERT b1391','PUSH_CONDITION if b1391','BIT_INVERT b1391 if b1385',
           'POP_CONDITION','PUSH_CONDITION if b1391','BIT_INVERT b1391 if b1778',
           'POP_CONDITION','BIT_INVERT b1391']
    out+=r[15842:15980]+r[15981:15983]
    return out
def main():
    import build_double
    from fractions import Fraction
    from verify_submission_invsqrt import rotation_t_count
    h,r=load()
    new=build_double.patch(r)
    assert new[:15984]==r[:15984]
    mid=replace(r)
    b=new[:15750]+mid+new[15984:]
    result={}
    for name,rows in [('small',r),('double36',new),('combined36',b)]:
        f=Path(name+'.kmb')
        if name!='small':
            kickmix.Circuit('\n'.join(h+rows)+'\n').to_file(str(f),format='kmb')
        data=f.read_bytes()
        head,_,ops=read(data)
        circ=kickmix.Circuit.from_file(str(f))
        assert head[2]==36
        v=cost(ops)
        # Rotation layout and eps are unchanged. Only evaluate expectation for fixed eps.
        eps=json.loads(Path('small64_default.json').read_text())['rotation_eps']
        val=36*(float(Fraction(v['paid']))+(5.5+33*rotation_t_count(eps))/4)
        result[name]=dict(sha256=hashlib.sha256(data).hexdigest(),ops=len(rows),
                          reaction_depth=circ.reaction_depth(),cost=v,expected_score_fixed_eps=val)
    assert result['combined36']['sha256']=='8c437657f3ddb48704bf250b04b6117c04e3d7820bfb387de9c9177b83dfa5df'
    assert [o['cost']['paid'] for o in result.values()]==['1431','1430','22877/16']
    assert result['double36']['sha256']=='d6ab9bb93712127c2727cb5a5381a31ecbac1c758d3e3a9d9b6ad1e64164f106'
    assert str(kickmix.Circuit.from_file('combined36.kmb')).splitlines()==h+b
    print(json.dumps(result,indent=2))
if __name__=='__main__':
    main()
