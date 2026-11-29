"""Create signed targets by addition of an R=10 target and rotated R=5 certificates; merely seeds exact native construction."""
import random
from pathlib import Path
from collections import defaultdict
p=Path(__file__).resolve().parent;E=defaultdict(set)
for l in (p/'pair-r10-signed.dat').read_text().splitlines():
 h=l.split();s=int(h[1]);E[s].add(tuple(sorted(map(int,h[5:]))))
rng=random.Random(716302);E={s:sorted(z)for s,z in E.items()}
def rotate(L):
 P=list(range(2,7));rng.shuffle(P);a=rng.randrange(2);G=[a,1-a,*P];O=[]
 for s in L:
  t=sum(1<<G[j]for j in range(6)if s>>j&1);O.append(t^127 if t>=64 else t)
 return O
with(p/'mixed-r10-five.dat').open('w')as f:
 for s in range(1,60):
  r=(29*s+11)//12;R=60*r-145*s
  if R<10:continue
  j=(R-10)//5;z=(s-55*j)%60
  for it in range(32):
   d=rotate(rng.choice(E[z]))
   for _ in range(j):d.extend(rotate([12,13,14,15]))
   print('POS',s,R,0,len(d),*sorted(d),file=f)
