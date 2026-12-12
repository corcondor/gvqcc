"""Build a seed-free ripple that keeps q8's output instead of the old q23."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import json
import re
import kickmix
import sym
from expected import count
from native_kmb import NativeKMB

A=(20,26,35,16,34,21,18,1,27)
D=(8,9,24,25,31,22,32,0,3,4)
BEGIN,END=17093,17270
SHA="49fbf8fb859e21785396a6254db08e4d718f64308341d3b1b56453eda89bdee2"

def x(t):return f"X q{t}"
def cx(a,t):return f"CX q{a} q{t}"
def ccx(a,b,t):return f"CCX q{a} q{b} q{t}"
def cz(a,t):return f"CZ q{a} q{t}"
def ccz(a,b,t):return f"CCZ q{a} q{b} q{t}"
def z(t):return f"Z q{t}"
def when(b,ops):return [f"PUSH_CONDITION if b{b}",*ops,"POP_CONDITION"]

def build(rows, plan, defer_old=False):
    emit=[]
    bit=4000
    used=set(re.findall(r"\bb\d+\b","\n".join(rows)))
    left=[7,15,30,14,23]
    live={}
    def hmr(t):
        nonlocal bit
        assert f"b{bit}" not in used
        b=bit;bit+=1
        emit.append(f"HMR q{t} b{b}")
        return b
    def emit_hmr_into(lst,t):
        nonlocal bit
        assert f"b{bit}" not in used
        b=bit;bit+=1
        lst.append(f"HMR q{t} b{b}")
        return b
    uv=[cx(5,2),cx(12,33)]
    emit.extend(rows[17094:17096])
    emit.extend(rows[17098:17110])
    emit += [cx(8,23),*uv,ccx(2,33,8),*uv[::-1],cx(33,8),x(8),cx(20,8)]
    live[0]=left.pop(0)
    first=live[0]
    emit += [cx(8,23),cx(8,20),ccx(23,20,first),cx(8,20),cx(8,23),
             cx(8,first),cx(23,first),cx(20,first)]
    def clear_old():
        m=hmr(23)
        emit.extend(when(m,["NEG",z(8),z(20),z(33),*uv,cz(2,33),*uv[::-1]]))
    if defer_old:
        left.remove(23)
    else:
        clear_old()
    emit += [f"Z q{first} if b97",cx(first,9)]
    m0=m1=None
    for mode,i,*rest in plan[1:]:
        if mode=="make":
            a,d=A[i],D[i]
            prior=live[i-1]
            target=left.pop(0)
            emit += [cx(prior,a),ccx(a,d,target),cx(prior,a),cx(prior,target),
                     f"Z q{target} if b{97+i}",cx(target,D[i+1])]
            live[i]=target
        elif mode=="end":
            p=live[8]
            emit += [x(p),ccx(p,4,19),x(p),cx(p,19)]
        else:
            cutoff=live.pop(i)
            a,d=A[i],D[i]
            kind=rest[0]
            if kind=="prev":
                p=live[i-1]
                emit += [cx(p,cutoff)]
            b=hmr(cutoff)
            if kind=="zero_cubic":
                m0=b
                if defer_old:
                    # c0 = a + (z+x)*(1+a+z) in this frame.
                    a0=[cx(20,8),x(8)]
                    gates=[z(20),cx(8,23),*a0,cz(23,8),*a0[::-1],cx(8,23)]
                    emit += when(b,gates)
                    clear_old()
                    left.append(23)
            elif kind=="one_seed_recompute":
                m1=b
            elif kind=="prev":
                emit += when(b,[cz(a,d),cz(p,d)])
            elif kind=="prevprev":
                p=live[i-2]
                h=A[i-1]
                emit += when(b,[cz(a,d),x(d),cz(d,p),cx(p,h),ccz(h,D[i-1],d),cx(p,h),x(d)])
            else:
                raise ValueError(kind)
            left.append(cutoff)
    assert not live and m0 is not None and m1 is not None
    w=left[0]
    S=[cx(20,8),x(8)]
    only0=[z(20),*S,cz(8,20),z(8),cz(8,33),*uv,ccz(2,33,8),*uv[::-1],*S[::-1]]
    # If m1 is one, the common residual is (1 + m0 + D1)c0 + A1*D1.
    shift=[] if defer_old else [f"X q9 if b{m0}"]
    one=[cz(26,9),x(9),*shift,cz(9,20),*S,ccx(9,8,w),
         cz(w,20),z(w),cz(w,33),*uv,ccz(2,33,w),*uv[::-1]]
    helper=emit_hmr_into(one,w)
    one += [f"CZ q9 q8 if b{helper}",*S[::-1],*shift,x(9)]
    emit += when(m1,one)
    if not defer_old:
        emit += [f"BIT_INVERT b{m1}",*when(m1,when(m0,only0)),f"BIT_INVERT b{m1}"]
    emit += [cx(A[i],D[i]) for i in range(1,9)]
    emit += rows[17253:17263]
    return emit

def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("circuit",type=Path)
    ap.add_argument("plan",type=Path)
    ap.add_argument("output",type=Path)
    ap.add_argument("--defer-old",action="store_true")
    a=ap.parse_args()
    assert sha256(a.circuit.read_bytes()).hexdigest()==SHA
    text=str(kickmix.Circuit.from_file(str(a.circuit))).splitlines()
    rows=text[23:]
    plan=json.loads(a.plan.read_text())["schedule"]
    repl=build(rows,plan,a.defer_old)
    s=sym.State();s.apply(rows[:BEGIN])
    want=s.fork();got=s.fork()
    want.apply(rows[BEGIN:17389],True)
    got.apply(repl+rows[END:17389],True)
    different=[q for q in range(36) if want.q[q]!=got.q[q]]
    debt=sym.add(want.sign,got.sign)
    still_live=set(re.findall(r"\bb\d+\b","\n".join(rows[17389:])))
    classical={k for k in want.bits.keys()|got.bits.keys()
              if k in still_live and want.bits.get(k)!=got.bits.get(k)}
    assert not (different or debt or classical),(different,[(list(x),y.bit_count()) for x,y in debt.items()],classical)
    assert want.rot==got.rot and want.stack==got.stack
    assert len(set(got.hmr))==len(got.hmr)
    new=rows[:BEGIN]+repl+rows[END:]
    kickmix.Circuit("\n".join(text[:23]+new)+"\n").to_file(str(a.output),format="kmb")
    circ=kickmix.Circuit.from_file(str(a.output))
    assert str(circ).splitlines()==text[:23]+new
    assert dict(NativeKMB.read(a.circuit).sections)[10]==dict(NativeKMB.read(a.output).sections)[10]
    old=count(str(a.circuit)); stats=count(str(a.output))
    assert stats["qubits"]==36
    result={"parent":old,"candidate":stats,"edits":[BEGIN,END],"proved_through":17389,
            "all_inputs":sym.N,"arbitrary_hmr":True,"phase_difference":0,
            "reaction_depth":circ.reaction_depth(),
            "expected_paid_delta":stats["mean_paid"]-old["mean_paid"],
            "adopted":False}
    a.output.with_suffix(".json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print(result,flush=True)
if __name__=="__main__":
    main()
