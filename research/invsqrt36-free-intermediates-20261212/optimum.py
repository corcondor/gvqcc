"""Tight lower bound for logical path 293 under the sequential helper model."""
from screen import *
from place import values,TAGS
import sibling as S
def probe():
 p=json.loads(Path('paths.json').read_text())[293]
 U=values(p)
 for j in (14,16,18):S.B[j]=U[j]
 print('space before B10 erasure')
 print(S.solve(TAGS,2.0))
 S.B[16]^=B[10]
 print('space after B10 erasure')
 print(S.solve([j for j in TAGS if j!=10],2.0))
if __name__=='__main__':probe()
