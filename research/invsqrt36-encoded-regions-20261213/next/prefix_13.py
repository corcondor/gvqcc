"""Enumerate possible selector masks for 13 rank-one gates. Input prefix_selector.json."""
import sys,json
from itertools import product
dist=json.load(open(sys.argv[1]))['joint_pair_ranks']
d01,d02,d12=dist[1][0],dist[2][0],dist[2][1]
assert d01+d02+d12==26
m=(13-d12,13-d02,13-d01)
def counts(level):
 for row in product(*(range(j+1) for j in m)):
  if all(sum(row)+n-2*y>=d for d,n,y in zip(dist[level],m,row)):yield row
profiles=[]
for u,v in product(counts(3),counts(4)):
 for overlap in product(*(range(max(0,i+j-n),min(i,j)+1) for i,j,n in zip(u,v,m))):
  if sum(u)+sum(v)-2*sum(overlap)<dist[4][3]:continue
  blocks={}
  for k,(a,b,c,n) in enumerate(zip(u,v,overlap,m)):
   for i,j,t in [(1,1,c),(1,0,a-c),(0,1,b-c),(0,0,n-a-b+c)]:
    if t:blocks[''.join(str(int(x==k)) for x in range(3))+str(i)+str(j)]=t
  profiles.append(dict(three=u,four=v,intersection=overlap,gate_masks_levels_0_to_4=blocks))
assert len(profiles)==1
print(json.dumps(dict(minority_counts_0_1_2=m,profiles_up_to_permutation_and_complement=profiles),indent=2))
