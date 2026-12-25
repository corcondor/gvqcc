"""Verify the class assumed for the fixed-space lower bound on the actual bank 0."""
from pathlib import Path
import sys,json
sys.path.insert(0,'flex')
from membership import actual
from heavy import *
d=json.load(open('release2/batch85.json'))
H,V,P,X,Y,D=extract(d)
coeff=bs(H)
Q=actual(Path('best/angle_k_0.kmb'),0)
assert len(Q)==220
assert all(not red(coeff,x)[0]for pair in Q for x in pair)
A=[M]+addresses+[x&y for x,y in Q]
assert rank(A)==rank(A+H+P)==rank(H+P)==232
print('220 CCX, 440 controls in H, rank G = 232, both orientations PASS')
