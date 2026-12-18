from collections import Counter
P=[tuple(map(int,l.split()))for l in open('survive.txt')]
print('mask size',sorted(Counter((a|b).bit_count() for a,b in P).items()))
print('directions',[(i,sum((1<<i) in (a,b,a^b)for a,b in P))for i in range(10)])
print('no post',sum((a|b)<256 for a,b in P))
print('one post',sum(((a|b)>>8).bit_count()==1 for a,b in P))
print('both masks include P21035',sum(bool(a&8) and bool(b&8)for a,b in P))
