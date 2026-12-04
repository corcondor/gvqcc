"""Transport factor rows under an address involution that preserves each physical group."""
import argparse,json
from pathlib import Path
import numpy as np

def transport(source,out,d,mask,bias):
    z=dict(np.load(source));words=z['angle_words'];W=z['W'];r,b,c=W.shape
    addr=np.arange(len(words));perm=np.array([int(x)^(d if (((int(x)&mask).bit_count()&1)^bias)else 0)for x in addr])
    labels=np.maximum(-1,(addr-76)//b)
    np.testing.assert_equal(np.sort(perm),addr);np.testing.assert_equal(perm[perm],addr);np.testing.assert_equal(labels,labels[perm])
    z['angle_words']=words[perm];z['W']=W.reshape(r*b,c)[perm[76:]-76].reshape(r,b,c)
    z['U']=z['U'].reshape(r*b,76)[perm[76:]-76].reshape(r,b,76)
    np.savez_compressed(out,**z)
    return dict(permuted_rows=int(np.sum(addr!=perm)),changes_first_bank=int(np.count_nonzero(z['angle_words'][:,:5]!=words[:,:5])),head_rows=int(np.count_nonzero(addr[:76]!=perm[:76])),new_address_of_630=int(perm[630]))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('source',type=Path);p.add_argument('out',type=Path)
    for v in ['d','mask','bias']:p.add_argument(v,type=int)
    a=p.parse_args();print(json.dumps(transport(a.source,a.out,a.d,a.mask,a.bias)))
