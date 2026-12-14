import sys; import os; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','early36'))
import sim, random
OPS=sim.OPS; H=23
NS=4096; ONES=(1<<NS)-1
def cost(force, lo, hi, seed=3):
    rnd=random.Random(seed); bits={}; stack=[ONES]; tot=0.0
    for n,(op,idx,cond,bit) in enumerate(OPS):
        if n<H: continue
        if n>hi: break
        m=stack[-1]
        if cond is not None: m&=bits.get(cond,0)
        if op=="PUSH_CONDITION": stack.append(m); continue
        if op=="POP_CONDITION": stack.pop(); continue
        if op=="BIT_INVERT": bits[bit]=bits.get(bit,0)^m; continue
        if op=="HMR":
            r=rnd.getrandbits(NS)
            if bit in force: r=ONES if force[bit] else 0
            bits[bit]=(bits.get(bit,0)&~m)|(r&m)
        if n>=lo and op in ("CCX","CCZ","CSWAP"): tot+=bin(m).count('1')/NS
    return tot
lo,hi=int(sys.argv[1]),int(sys.argv[2])
for b in sys.argv[3:]:
    print(b, 'r=0',round(cost({b:0},lo,hi),2),'r=1',round(cost({b:1},lo,hi),2),'rand',round(cost({},lo,hi),2))
