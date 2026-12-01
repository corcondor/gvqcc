#!/usr/bin/env python3
"""Reproduce the exact locally generated GF64 inverse and joint zero-flag gate lists.
Independent bit-parallel semantics; no official KickMix or DQI score claim.
All 64 inputs, all 128 dirty output states, every one of 64 HMR histories.
"""
import base64,zlib,hashlib,json
from pathlib import Path
ROOT=Path(__file__).resolve().parent
DATA={
 False:("b7f2d55a62485a6aea761f7d988389c7ba8696dec61321b7d8898186e26e8c6a","eNqdVsuO2zAMvPsrhHyBKZGWcwzSoO2hbZBdoItcgjX6wB7aIm4u/ftaD0qUbWWLXgKSM+RQlGRldzwePr65PH66nA5v3z88Hk7q2qqxbXYrANQAXQNMDcAaQA5I7tiqzc9f44/NKrdTI6wCtgb0NWBbA6CtIlBFtEPyIkBtvryMtz+X2/P4/evt96bZP7lpXjUbpnn4vDu6ecWYnraBDWADvWEYSmQjIIqViGPILHQyziAuQAwlcjupGS4lLOJGozXVAkz9ZYu4HCSpiIIpzYkZBbMSCKl1OgRpswC0VAVeYFiy0MFyEiCmnEZSZpAIr+5Lmh23vN4nlmSf7jH/i/6X/G+fk7ps2mxGAuYohmgWyxAFM89LUDH63UonxUlDsdhwYrbuZqRBQTdFZPzJ3cFrzwZT3QGaXCvjicpj6aeLXe6Oy4mzkFW3hb4VYUkUycvtdmIRTCU6zuwWa+xkfEa184LLo+JBW1fbFlPqRLiuZUuJO1vm2BAUTFhOL+PzhTEXZ90suDZzKTRlZby4b1aOezFl88qURbr8mJl7W/l67cXGkaiN/7Rx/zG1u9vphd99OPmeh7Y5+8v78o1tFDZFe39ONzoEQr5VAwTMpEQQiRB5vRq0qK0FRed8DoQcowbjeK2PetNEc3+OX9DsugcsE0kgkN1QGNWAjU9xUWSSie6ZKyHrSFdnN+lgqZOI7AZZUgP5dfso5Q4oL404VbrAksQNUUlOrjxV8vlty1PtH+3ZQ+4f9/lzr8tbr4v3JX2FZn8uQLx/uvkL6od9LA=="),
 True:("bd3586a1ac19c42c40f6921034b5b9320277a900d3307992e7ea697dc69ee702","eNqdVsuO2zAMvPsrhHyBKZGWcwzSoO2hbZBdoItcgjX6wB7aIm4u/ftaD0qUbWWLHjYgOUOOSEnW7o7Hw8c3l8dPl9Ph7fuHx8NJXVs1ts1uBYAaoGuAqQFYA8gByR1btfn5a/yxWeV2aoRVwNaAvgZsawC0VQSqiHZIbgLU5svLePtzuT2P37/efm+a/ZOb5lWzYZqHz7ujm1eM6Wkb2AA20BuGoUQ2AqJYiTiGzEIn4wziAsRQIreTmuFSwiJeaLSmWoBpfdkiLgdJKqJgSnNiRsGsBEJqnQ5B2iwALVWBGwwtCx0sJwFiymkkZQaJ8Oq+pNnxktfXiSXZp3vM/6L/5SY9f/qz0bcOc8fKs/pctMumzWYkYI5ijpKoa6LfRx+j362tTJ48FM2HE7R1NyUNDropIuNP7k5eezaYCqE5K+OJymPqp4te7pYfSLeoui30rQhLokhebr8Ti2Aq0XFmt+ixk/EZ1c4LLo+OB21dbVtMqRPhupYtJe5smWNDUDChnV7G540xF2erWXBt5lJYlJXx4v5ZOe7FlM0rUxbp8uNm7m3l67UXG0eiNv7Txv3H1O5upxd+9+Hk1zy0zdlf3pdvbKOwKdr7c7rRIRDyrRogYCYlgkiEyOvVoEVtLSg653Mg5Bg1GMdrfdSbJpr7c/yiZtc9aJlIAoHshsKoBmx8iosik0x0z1wJWUe6OrtJB0udRGQ3yJIayPfto5RXQLk14lTpAksSL4hKcnLlqZLPcVueav+Izx52/9jPn39d3npdvDfpKzT7ZwPEe6ibv0U3gPg=")}
def mul(a,b):
    z=0
    while b:
        if b&1:z^=a
        b>>=1;a<<=1
        if a&64:a^=0x43
    return z
INV=[0]+[next(b for b in range(1,64) if mul(a,b)==1) for a in range(1,64)]
def parse(raw):
    ops=[]
    for line in raw.decode().splitlines():
        s=line.split()
        if not s or s[0] in ('REGISTER','APPEND_TO_REGISTER'):continue
        name=s[0];qs=tuple(int(x[1:]) for x in s[1:] if x.startswith('q'));bits=[int(x[1:]) for x in s[1:] if x.startswith('b')]
        ops.append((name,qs,bits[0] if bits else None))
    return ops
def validate(raw,flag):
    ops=parse(raw);N=8192;F=(1<<N)-1;w=1+max(i for _,qs,_ in ops for i in qs)
    old=[sum(1<<i for i in range(N) if i>>j&1) for j in range(13)]+[0]*(w-13)
    want=[sum(1<<i for i in range(N) if (INV[i%64]|((i%64==0)<<6 if flag else 0))>>j&1) for j in range(7)]
    assert w==19 and sum(k=='HMR' for k,*_ in ops)==6
    for history in range(64):
        q=old[:];phase=0;ms=[F if history>>j&1 else 0 for j in range(6)]
        for name,ws,m in ops:
            if name=='X':q[ws[0]]^=F
            elif name=='CX':q[ws[1]]^=q[ws[0]]
            elif name=='SWAP':a,b=ws;q[a],q[b]=q[b],q[a]
            elif name=='CCX':a,b,t=ws;q[t]^=q[a]&q[b]
            elif name=='HMR':t=ws[0];phase^=q[t]&ms[m];q[t]=0
            elif name in ('NEG','Z','CZ'):
                z=ms[m]
                for t in ws:z&=q[t]
                phase^=z
            else:raise ValueError(name)
        bad=0
        for j,(a,b) in enumerate(zip(old,q)):bad|=a^b^(want[j-6] if 6<=j<13 else 0)
        assert not bad and not phase,(history,bad.bit_count(),phase.bit_count())
    paid=sum(k=='CCX' for k,*_ in ops);assert paid==21+int(flag)
    return dict(flag=flag,paid=paid,qubits=w,hmr=6,ops=len(ops),checks=N*64,errors=0,sha256=hashlib.sha256(raw).hexdigest())
def main():
    out=[]
    for flag,(sha,blob) in DATA.items():
        raw=zlib.decompress(base64.b64decode(blob));assert hashlib.sha256(raw).hexdigest()==sha
        path=ROOT/('gf64_tower_joint.kmx' if flag else 'gf64_tower_inverse.kmx')
        path.write_bytes(raw);out.append(validate(raw,flag))
    (ROOT/'replay.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':main()
