"""Square-root residues in GF(4096) without inverting a polynomial."""
import argparse
import functools
import json
from pathlib import Path
import random
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/"norm900/class_integration"))
from upstream import standalone_generator as gf


ORDER = 4095
DEGREE_LIMIT = 35


def trim(values):
    while values and not values[-1]:
        values.pop()
    return values


def xor(left, right):
    result = [0] * max(len(left),len(right))
    for poly in (left,right):
        for i,value in enumerate(poly):
            result[i] ^= value
    return trim(result)


def scaled(poly, scale):
    return trim([gf.m(scale,value) for value in poly])


def product(left, right):
    if not left or not right:
        return []
    result = [0] * (len(left)+len(right)-1)
    for i,a in enumerate(left):
        if a:
            for j,b in enumerate(right):
                if b:
                    result[i+j] ^= gf.m(a,b)
    return trim(result)


def divide(poly, divisor):
    if not divisor:
        raise ValueError("polynomial division by zero")
    remainder = trim(list(poly))
    quotient = [0] * max(0,len(remainder)-len(divisor)+1)
    inv = gf.pw(divisor[-1],-1)
    for i in reversed(range(len(quotient))):
        factor = quotient[i] = gf.m(remainder[i+len(divisor)-1],inv)
        for j,value in enumerate(divisor):
            remainder[i+j] ^= gf.m(factor,value)
    return trim(quotient),trim(remainder)


def eval_at(poly, point):
    result = 0
    for value in reversed(poly):
        result = gf.m(result,point) ^ value
    return result


def sqrt(value):
    return gf.pw(value,2048)


TRACE = tuple(functools.reduce(int.__xor__,(gf.pw(x,1<<k) for k in range(12))) for x in range(4096))
if not all(value in (0,1) for value in TRACE):
    raise ValueError("the field trace must take values in GF(2)")


def derivative(poly):
    return trim([value if degree&1 else 0 for degree,value in enumerate(poly) if degree])


def square_root_numerator(denominator, numerator):
    """Produce the numerator with square-root residues at the same simple poles."""
    d0,d1 = ([sqrt(value) for value in denominator[parity::2]] for parity in range(2))
    n0,n1 = ([sqrt(value) for value in numerator[parity::2]] for parity in range(2))
    return xor(product(d0,n1),product(d1,n0))


def euclid_from_moments(moments):
    """Return the unnormalized adjacent rows and proper rational pair."""
    if len(moments) != 2*DEGREE_LIMIT:
        raise ValueError("expected the 70 moments of the DQI interface")
    previous,current = [0]*len(moments)+[1],trim(list(reversed(moments)))
    d_prev,d_cur = [],[1]
    n_prev,n_cur = [1],[]
    while len(current) > DEGREE_LIMIT:
        quotient,remainder = divide(previous,current)
        previous,current = current,remainder
        d_prev,d_cur = d_cur,xor(d_prev,product(quotient,d_cur))
        n_prev,n_cur = n_cur,xor(n_prev,product(quotient,n_cur))
    if len(n_cur)>=len(d_cur) or len(d_cur)>DEGREE_LIMIT+1:
        raise ValueError("the moments do not produce a bounded proper rational fraction")
    return d_prev,n_prev,d_cur,n_cur


def inverse_mod(value, modulus):
    """Reference inverse used to compare the adjacent-row route."""
    previous,current = list(modulus),divide(value,modulus)[1]
    u,v = [],[1]
    steps = 0
    while current:
        quotient,remainder = divide(previous,current)
        previous,current = current,remainder
        u,v = v,xor(u,product(quotient,v))
        steps += 1
    if len(previous) != 1:
        raise ValueError("the polynomial is not a unit in the residue ring")
    return divide(scaled(u,gf.pw(previous[0],-1)),modulus)[1],steps


def build_moments(points, amplitudes, count):
    accum = [0]*count
    for point,weight in zip(points,amplitudes,strict=True):
        for j in range(count):
            accum[j] ^= weight
            weight = gf.m(weight,point)
    return accum


def truncated_even_numerator(d, moments):
    """Reconstruct the same numerator from only the first degree(D) even moments."""
    samples = [sqrt(value) for value in moments[::2]]
    degree = len(d)-1
    reverse = product(list(reversed(d)),samples[:degree])[:degree]
    return trim(list(reversed(reverse+[0]*(degree-len(reverse)))))


def square_root_mask(coefficients):
    """Frobenius conjugate of a mask on the nonzero field elements."""
    if len(coefficients) > ORDER:
        raise ValueError("first reduce the public polynomial modulo X^4095+1")
    mask = [0]*ORDER
    for k,value in enumerate(coefficients):
        mask[(2048*k)%ORDER] = sqrt(value)
    return trim(mask)


def dual_weights(denominator, public_mask):
    """Adjoint coordinates for the coefficient of X^-1 in public_mask*W/D."""
    degree = len(denominator)-1
    if not denominator or not denominator[-1]:
        raise ValueError("the locator polynomial needs a nonzero leading coefficient")
    if degree == 0:
        return []
    normalization = gf.pw(denominator[-1],-1)
    monic = scaled(denominator,normalization)
    remainder = divide(public_mask,monic)[1]
    remainder.extend([0]*(degree-len(remainder)))
    output = []
    for _ in range(degree):
        top = remainder[-1]
        output.append(gf.m(normalization,top))
        remainder = [0]+remainder[:-1]
        if top:
            for j in range(degree):
                remainder[j] ^= gf.m(top,monic[j])
    return output


def case(rng, weight):
    points = rng.sample(range(1,4096),weight)
    amplitudes = [rng.randrange(1,4096) for _ in points]
    moments = build_moments(points,amplitudes,2*DEGREE_LIMIT)
    a,b,d,n = euclid_from_moments(moments)
    if xor(product(a,n),product(d,b)) != [1]:
        raise ValueError("the rows lost their joint determinant")
    if len(d) != weight+1 or any(eval_at(d,x) for x in points):
        raise ValueError("the decoded locator does not have the input support")
    w = square_root_numerator(d,n)
    if w != truncated_even_numerator(d,moments):
        raise ValueError("the two inverse-free numerator formulas disagree")
    dprime = derivative(d)
    if weight:
        inv,divisions = inverse_mod(square_root_numerator(d,a),d)
    else:
        inv,divisions = [],0
    expected = observed = adjacent = 0
    for x,amplitude in zip(points,amplitudes,strict=True):
        denominator = eval_at(dprime,x)
        y = gf.m(eval_at(w,x),gf.pw(denominator,-1))
        if y != sqrt(amplitude) or eval_at(inv,x) != y:
            raise ValueError("the decoded square-root residue is wrong")
        public_mask = rng.randrange(4096)
        expected ^= TRACE[gf.m(public_mask,amplitude)]
        observed ^= TRACE[gf.m(sqrt(public_mask),y)]
        adjacent ^= TRACE[gf.m(sqrt(public_mask),eval_at(inv,x))]
    if expected != observed or expected != adjacent:
        raise ValueError("the weighted phase changed")
    return d,n,divisions,moments


def verify(out):
    rng = random.Random(202612110949)
    adj_divisions = adj_degree35 = 0
    cases = 0
    for weight in range(DEGREE_LIMIT+1):
        for _ in range(16):
            _,_,count,_ = case(rng,weight)
            adj_divisions += count
            adj_degree35 += count if weight == DEGREE_LIMIT else 0
            cases += 1
    result = dict(cases=cases,weights=[0,DEGREE_LIMIT],phase_errors=0,
                  locator_errors=0,unknown_positions=True,
                  adjacent_eea_modular_inverse_divisions=adj_divisions,
                  adjacent_degree35_mean_divisions=adj_degree35/16,
                  square_root_numerator_modular_inverse_divisions=0,
                  common_step="70 raw moments to unnormalized adjacent Euclid rows")
    out.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(result),flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("receipt",type=Path)
    verify(parser.parse_args().receipt)
