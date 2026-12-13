# 全有料積の因子値と、100命令ごとの状態を標本で集める（条件付きデータ命令・コイン込み）
import sys, pickle, json; sys.path.insert(0,'.'); import sim2
rows=sim2.load('/home/claude/b1/data/parent.kmb'); H=23
w=json.load(open('/tmp/b1_w19.json'))['w']
N=int(sys.argv[1]); xs=sim2.sample(N,seed=7); NS=len(xs)
st=0; paid=[]
for n in range(H,len(rows)):
    a=rows[n].split()
    if a[0]=='PUSH_CONDITION': st+=1
    elif a[0]=='POP_CONDITION': st-=1
    elif a[0] in('CCX','CSWAP') and not st and 'if' not in a: paid.append(n)
P=set(paid); G={}; S={}
def rec(n,q,b):
    if n%50==0: S[n]=list(q)
    if n in P:
        a=rows[n].split(); i=[int(t[1:]) for t in a if t.startswith('q')]
        if a[0]=='CCX': G[n]=(q[i[0]],q[i[1]],i)
        else: G[n]=(q[i[0]],q[i[1]]^q[i[2]],i)
sim2.run(rows,xs,rec,seed=1)
pickle.dump(dict(NS=NS,G=G,S=S,paid=paid,w={n:w[n-H] for n in paid}),open('col%d.pkl'%N,'wb'))
print('paid',len(paid),'sum w',round(sum(w[n-H] for n in paid),2),'NS',NS)
