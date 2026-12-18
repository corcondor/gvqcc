from cols import *
print('constexpr u Y=%du,Z=%du;'%(H[3],H[4]))
print('constexpr u inputs[6]={'+','.join(f'{w}u'for w in inputs)+'};')
rows=sorted(set((w>>7&31)|((w>>3&15)<<5)for w in z))
assert len(rows)==47
print('constexpr ul lift0[32]={'+','.join(f'{sum((r&31==i)<<j for j,r in enumerate(rows))}ull'for i in range(32))+'};')
print('constexpr ul D[4]={'+','.join(f'{sum(((r>>(5+i))&1)<<j for j,r in enumerate(rows))}ull'for i in range(4))+'};')
print('constexpr u prefix[6]={'+','.join(f'{w}u'for w in H)+'};')
