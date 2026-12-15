from kq622 import *
start=4554;stop=4623;source=[1<<k if k in active else 0 for k in range(36)];act=list(active)
q=source[:];events=[];idx=36
for i,g,p,h,qq,b in replay(xx,0,stop):
 if i<start or not h:continue
 if i==stop:break
 if g=='CX':q[p[1]]^=q[p[0]]
 if g=='HMR':q[p[0]]=0
 if g=='CCX':
   a,c,t=p;x=1<<idx;events.append((i,x,q[a],q[c]));act.append(idx);idx+=1;q[t]^=x
Q=basis(q)
if __name__=='__main__':
 print('active',active,len(act),'rank',len(Q))
 for i,x,a,c in events:print(i,'out',axes(lookup(Q,x)),'ctrl',axes(lookup(Q,a)),axes(lookup(Q,c)))
 for z in (1<<36,1<<37):
   QQ=basis(q+[z])
   print('extra',axes(z),len(QQ))
   for i,x,a,c in events:print(i,'out',axes(lookup(QQ,x)),'ctrl',axes(lookup(QQ,a)),axes(lookup(QQ,c)))

