import json, numpy as np
J=json.load(open('deg3_result.json')); WQ=J['wires']; terms=J['terms']
print('result:',J['result'],'  #terms',len(terms))
byd={0:[],1:[],2:[],3:[]}
for t in terms: byd[len(t)].append(tuple(WQ[i] for i in t))
for d in range(4):
    print(' degree %d (%d): %s'%(d,len(byd[d]),byd[d]))
