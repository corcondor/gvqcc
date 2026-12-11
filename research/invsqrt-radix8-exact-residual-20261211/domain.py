import math,json
from pathlib import Path
hi = 3133452
A33=1<<66
A35=1<<70
worst=(0,0);maxz=(0,0);maxr=(0,0)
for x in range(1,hi+1):
    y=min((1<<33)-1,math.isqrt(A33//x));z=x*y;r=A33-x*y*y
    maxz=max(maxz,(z,x));maxr=max(maxr,(r,x))
    y=min((1<<35)-1,math.isqrt(A35//x))
    assert x*y*y <= A35 and (x*(y+1)*(y+1)>A35 or x==1)
    worst=max(worst,((1-y*math.sqrt(x)*2**-35)*2**24,x))
result=dict(exact_integer_floor_validated_inputs=hi,worst_numerical_ratio=worst,z33_max=maxz,r33_max=maxr,
            simultaneous_separate_raw_operand_bits=22+maxz[0].bit_length()+maxr[0].bit_length(),bound_analytic=math.sqrt(hi)/2**11)
Path("domain_receipt.json").write_text(json.dumps(result,indent=2)+"\n")
print(json.dumps(result))
