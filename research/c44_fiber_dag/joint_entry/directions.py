from collections import defaultdict
def products(c):
    mask=[0]*128
    regs=c['registers']
    for j,q in enumerate(sum((regs[f'word_{i}'] for i in range(5)),())):mask[q]=1<<j
    for j,q in enumerate(regs['selection']):mask[q]=1<<(35+j)
    for j in range(46,128):mask[j]=1<<j
    serial=128;sites=defaultdict(list)
    for i in reversed(range(len(c['ops']))):
        op,q,m,b=c['ops'][i]
        if op==33:mask[q[0]]^=mask[q[1]]
        elif op==34:mask[q[0]],mask[q[1]]=mask[q[1]],mask[q[0]]
        elif op==49:
            if mask[q[2]] and mask[q[2]].bit_length()<=35:sites[mask[q[2]]].append(i)
            for t in q[:2]:mask[t]^=1<<serial;serial+=1
        elif op==80:mask[q[0]]=1<<serial;serial+=1
        elif op not in (17,):
            for t in q:mask[t]^=1<<serial;serial+=1
    return sites
if __name__=='__main__':
    from cuts import *
    from collections import Counter
    for k in range(15):
        z=products(parse(base/f'angle_k_{k}.kmb'))
        print(k,len(z),Counter(map(len,z.values())),[(hex(v),len(js)) for v,js in sorted(z.items(),key=lambda x:-len(x[1]))[:2]])
