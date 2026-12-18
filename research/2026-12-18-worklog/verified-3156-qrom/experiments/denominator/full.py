from cols import *
print('using big=__uint128_t;')
def enc(x):return f'(big({x>>64}ull)<<64 | {x&(2**64-1)}ull)'
print('constexpr big o[4]={'+','.join(enc(x) for x in [O[2],O[4],O[0],O[1]])+'};')
print('constexpr big low[2]={'+','.join(enc(x)for x in I[5:])+'};')
print('constexpr big lift1[32]={'+','.join(enc(sum(((k&31)==i)<<j for j,(k,y,c)in enumerate(truth)))for i in range(32))+'};')
