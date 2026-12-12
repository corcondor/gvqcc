from pathlib import Path
import random,subprocess
random.seed(923452)
A=[int(l.split()[0])for l in open('idx.txt')];p=Path('test');p.mkdir(exist_ok=True)
cases=[list(map(int,l.split())) for l in open('pairs.txt')]
for i in range(100):
 u,v,c,d=random.choice(cases)
 rows=[]
 def parity(x):return x.bit_count()%2
 g,h=random.randrange(512),random.randrange(512)
 a,b=random.randrange(1024),random.randrange(1024)
 e,f=random.randrange(2048),random.randrange(2048)
 k=random.randrange(2048)
 for x in A:
  x|=(parity(x&u)&parity(x&v))<<7
  x|=(parity(x&c)&parity(x&d))<<8
  x|=(parity(x&g)&parity(x&h))<<9
  x|=(parity(x&a)&parity(x&b))<<10
  y=(parity(x&e)&parity(x&f))^parity(x&k)
  rows.append(f'{x&127} {y}\n')
 (p/'idx.txt').write_text(''.join(rows))
 r=subprocess.run(['../exact'],input=f'{u} {v} {c} {d}\n',text=True,cwd=p,capture_output=True)
 if not r.stdout:
  raise AssertionError((i,u,v,c,d,g,h,a,b,e,f,k))
else: print('100 synthetic examples recognized')
