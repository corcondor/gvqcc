import numpy as np
In=np.load('fam_in.npy'); Out=np.load('fam_out.npy')
NS=In.shape[1]
def tob(r): return int(''.join(map(str,r[::-1])),2) if r.any() else 0
inb=[tob(r) for r in In]; outb=[tob(r) for r in Out]; ONES=(1<<NS)-1
def ins(B,v):
    while v:
        p=v.bit_length()-1
        if p in B: v^=B[p]
        else: B[p]=v; return True
    return False
F={}; ins(F,ONES)
for v in inb: ins(F,v)
blocks={'B1':(6,10),'B2':(5,33),'B3':(0,22),'B4':(3,32),'B5':(12,16,21,26),'B6':(18,20,34,35),'C7':(7,),'C14':(14,)}
used={'B1':1,'B2':1,'B3':3,'B4':3,'B5':6,'B6':6,'C7':1,'C14':1}
tot=0
for k,b in blocks.items():
    B=dict(F); d=sum(ins(B,outb[w]) for w in b)
    print(k,b,'gates',used[k],'new directions',d); tot+=d
print('sum',tot)
for combo in [('B3','B4'),('B5','C7'),('B6','C14'),('B3','B5','C7'),('B4','B6','C14','B2')]:
    B=dict(F); d=sum(ins(B,outb[w]) for k in combo for w in blocks[k]); print(combo,d,'gates',sum(used[k] for k in combo))
