import sys,json; sys.path.insert(0,'/home/claude/q23')
import av,mk
raw,K=mk.load('/home/claude/q23/candb.kmb');ops=K[-1]
idx=[7466,7467,7468,7469,7470,7471,8447,8450,8457,8460,8467,8476]
assert all(ops[i][0]&127==50 for i in idx)
new=mk.apply(ops,[(i,i+1,[]) for i in idx])
print(json.dumps(mk.miter(K,ops,new,n=int(sys.argv[1]),chunk=4096)))
