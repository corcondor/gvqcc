"""Free input relabelings, fixing the first 76 addresses and all valid addresses as a set."""
from refit import *

def square(src,order):
    H,T,Y,ir=projection(*src,order)
    C=gram(Y)
    return src[-1]+np.sum(C*((H@C[None]@tr(H)).sum(1)-2*T))

def transform(c,m):
    return np.array([x ^ (m if (x & c).bit_count()%2 else 0)for x in range(1219)])

if __name__=='__main__':
    src=prepare()
    tested=0
    by={}
    for c in range(128,2048,128):
        if (c&1216).bit_count()%2:continue
        for m in range(1,64):
            p=transform(c,m)
            assert np.array_equal(p[p],np.arange(1219))
            assert np.array_equal(p[:76],np.arange(76))
            order=p[76:]-76
            key=np.sort(order.reshape(g,n),axis=1).tobytes()
            tested+=1
            if key in by:
                by[key]['count']+=1
                continue
            changed=int(np.sum(order//n!=ids//n))
            by[key]=dict(controls=c,mask=m,count=1,changed=changed,projected=np.sqrt(square(src,order)))
    ranked=sorted(by.values(),key=lambda t:t['projected'])
    items=[t for t in ranked if t['changed']>0]
    print('tried',tested,'groupings',len(by),'nontrivial',len(items),items[:3],flush=True)
    assert tested==441
    for row in items[:2]:
        p=transform(row['controls'],row['mask'])[76:]-76
        result,w=refit(src,p,95)
        row['refitted']=result['finish']
        print(row,flush=True)
    Path('affine.json').write_text(json.dumps(dict(tested=tested,distinct=len(by),nontrivial=len(items),
             equivalent=sum(t['count'] for t in ranked if not t['changed']),best=items[:10],improves=int(sum(t["projected"]<.020575726 for t in items))),indent=2)+'\n')
