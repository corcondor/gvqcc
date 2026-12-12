"""Check the formulas on the entire reachable local support.
InvSqrt original builder Syed Asad Ali. See LICENSE.txt and NOTICE.
"""
from search import observed,A,F,T
from fractions import Fraction
import json
def prove():
    (one,r,y,p,s,a,c,d),(j,g),lift=observed()
    assert a&(one^p^s)==lift(A)
    b=lift(A)
    e=c^d
    h=(g^one)&(p^s^a)
    P=e&(b^c^s)
    Q=(P^y^d)&(b^e^s)
    u=P^c^b
    v=Q^b
    out=((e^u^v^y)&(e^s^r))^(y&v)
    assert out==lift(F)
    extra=(p^j)&e&(p^h)
    phase_u=one^(s&p)^(a&p)^j^(p&j)^e^(e&s)^(e&j)^(h&j)
    phase_v=s^(s&y)^(s&p)^a^(a&p)^g^(g&p)^(e&(one^y^p^s^a^g^h))^(u&(p^a^g))
    assert u==phase_u^extra and v==phase_v^lift(T)
    # Costs affected by the four measurements of the new block, plus b1384.
    before=after=0
    for t in range(32):
        m,z,w,k,l=[(t>>i)&1 for i in range(5)]
        left=z^w
        right=w
        before+=int(m or left or right)+int(left or right)
        after+=int(left or right or k or l)+l
        assert ((c if z else 0)^(e if w else 0))==((c if left else 0)^(d if right else 0))
    assert (before,after)==(52,46)
    return dict(support=one.bit_count(),wrong_output=0,wrong_U_sign=0,wrong_V_sign=0,
                affected_old_paid=str(Fraction(before,32)),affected_new_paid=str(Fraction(after,32)),
                equalities_checked_for_branches=32,net_saving=str(Fraction(before-after,32)))
if __name__=='__main__':print(json.dumps(prove(),indent=2))
