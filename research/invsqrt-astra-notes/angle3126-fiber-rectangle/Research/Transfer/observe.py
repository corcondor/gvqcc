from emit import *
banks=[2,3,4,6,8,9,10,12,13,14]
def info(k):
 G,M,S,R=data(k);H=len(G)-17
 print('bank',k,'h',H,'n',len(M)-H,'S rank',rank(S[H:]))
 rows=[[rx(x,i)^rx(x,0)&C for x in G]for i in range(16)]
 print('rows',[(i,rank([a&C for a in l])) for i,l in enumerate(rows)])
 ex=[i for i,l in enumerate(rows)if rank([a&C for a in l])>1]
 good=[i for i in range(16)if i not in ex]
 print('tags',[[w.bit_count() for w in [G[i]]]for i in range(12,17)],'domain',ex,'heads',len(G))
 T=[v for i,p in enumerate(M[H:])for v in p[1:3]]
 print('X',rank(T),'reg',rank([v&sum(mx[i] for i in good)for v in T]),'SLow',rank([v&65535 for v in T]),'basis',rank(G),rank([v&sum(mx[i] for i in good)for v in G]))
 print('tails ctrl',[sum(1 for i,v in enumerate(T)if u>>i&1) for u in []],len(set(S[H:])),Counter(S[H:]).most_common(4))
 if k in [2,9]:
  print([(j,hex(x&65535),hex(y&65535),hex(S[j])) for j,(pc,x,y,z,u,v)in enumerate(M)if j>=H][:22])
if __name__=='__main__':
 for k in banks:
  try:info(k)
  except Exception as e:print('fail',k,e);import traceback;traceback.print_exc();break
