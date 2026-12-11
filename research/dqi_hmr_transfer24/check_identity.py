"""Run after inspect_region.cpp has produced region.txt."""
from pathlib import Path
import json
Y=[54,151,121,83,243,48,328,232,287,188,97,215]
Z=[223,448,349,320,325,119,590,783,401,416,345,591]
O=[200,378,527,601,716,730,735,741,780,801,824,843]
rows={x:1<<i for i,x in enumerate(Y+O)}; orig=rows.copy(); paid=0;n=0
for l in open('region.txt'):
 i,g,a,b,c,*_=map(int,l.split())
 if not 142458920<=i<142459566:continue
 n+=1;assert g in (33,34,49)
 if g==33 and b in rows:
  assert a in rows;rows[b]^=rows[a]
 if g==34:
  assert (a in rows)==(b in rows)
  if a in rows:rows[a],rows[b]=rows[b],rows[a]
 if g==49:
  assert c in Z and a in rows and b in rows;paid+=1
assert rows==orig and n==646 and paid==42
print('exact 24-wire linear transport identity PASS; 42 CCX targets confined to Z')
