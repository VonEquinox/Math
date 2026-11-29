"""Count-audit the freshly exhausted branches and cross-check the sign convention for every native 2111 sheet on 64 points; regenerate rather than trust its labels."""
from pathlib import Path
from itertools import combinations
from collections import Counter
import gzip
p=Path(__file__).resolve().parent;D=[53,32,18,9,4,2];Z=[0,20587,591209,5593,7800,0];S=[0,1077,412,128,0,0];nums=[0,76372,164,0,0,0]
def wal(q,mask):return -1 if (q&mask).bit_count()%2 else 1
for k,(b,c)in enumerate(combinations(range(2,7),2)):
 T=set(range(2,7))-{b,c}
 for i in (0,1):
  for z in T:
   a=[1 if j==i or j in T and j!=z else -1 if j==z else 0 for j in range(7)]
   raw=[sum(a[j] for j in range(6)if s>>j&1)==1 for s in range(64)];assert raw[3] and not raw[0]
   Q=sum(1<<t for t in T|{i})
   for t in range(128):
    if t.bit_count()not in(0,4,6):continue
    val=sum(wal(t,s)for s,h in enumerate(raw)if h)
    assert val==(24 if t==0 else -24 if t==Q else 0)
    nr=sum(wal(t,s)*(11-raw[s]) for s in range(64)if s not in(0,3))
    assert nr==sum(wal(t,s)*11 for s in range(64)if s not in(0,3))+wal(t,3)-val
for h in range(1,6):
 logs=(p/f'crossless-h{h}-mitm.log').read_text().splitlines();assert len(logs)==D[h] and [int(L.split()[1])for L in logs]==list(range(D[h]))
 dat={int(l.split()[1]):int(l.split()[-1])for l in logs}
 with gzip.open(p/f'crossless-h{h}-surv.txt.gz','rt')as ff:
  c=Counter()
  for l in ff:
   j,e,*y=l.split();assert e=='E' and len([i for i in y if 64<=int(i)<74])==h;c[int(j)]+=1
 assert all(c[j]==a for j,a in dat.items()) and sum(c.values())==Z[h]
 out=(p/f'crossless-h{h}-upper.log').read_text().splitlines()
 assert {int(t[1]):int(t[3])for l in out if(t:=l.split())}==dict(c)
 assert all(t[5]==t[7]=='0'for l in out if(t:=l.split()))and(p/f'crossless-h{h}-orient.in').stat().st_size==0
 if h>=2:
  q=(p/f'crossless-h{h}-special.log').read_text().splitlines();assert len(q)==1+S[h]and int(q[-1].split()[-1])==nums[h]
  z=(p/f'crossless-h{h}-special-upper.log').read_text().splitlines();assert (p/f'crossless-h{h}-special-orient.in').stat().st_size==0
  assert all(int(l.split()[9])==int(l.split()[13])==0 for l in z)
  assert sum(int(l.split()[4])for l in z)==(3444 if h==2 else 0)
 print('h=',h,'all signed survivors',sum(c.values()),'completed mixed-quartic configurations = 0; marked nondual fixed branches',S[h])
print('PASS: every 27-plane pair-hole 11-cover would contain an A--B crossing cut, not just a crossing arbitrary sheet.')
