# 決定的な一掃：有料ゲートを可換な範囲で前後に動かし、同じゲートとの打ち消しや HMR 直前での置き換えができるか調べる
import sys; sys.path.insert(0,'/home/claude/e36t'); sys.path.insert(0,'/home/claude/e36q')
from rw import *
import sim
items=parse(sim.rows)
print('items',len(items),'top-level paid',cost(items))
found=[]
for i,g in enumerate(items):
    if not g.paid and g.op not in ('CX','X','CZ','Z','SWAP'): continue
    # 前方
    for j in range(i+1,min(len(items),i+3000)):
        h=items[j]
        if same(g,h): found.append(('cancel',i,j,g.text[0])); break
        if g.op=='CCX' and h.op=='HMR' and h.q[0]==g.q[2]: found.append(('hmr',i,j,g.text[0])); break
        if not commute(g,h): break
print(len(found))
import collections; print(collections.Counter((f[0],f[3].split()[0]) for f in found))
for f in found[:30]:
    if f[3].split()[0] in PAID: print(f, items[f[2]].text[0])
