"""Self-contained integer checks for the graphic face, hard tenfold point, and signed witnesses."""
from collections import Counter
from itertools import combinations,permutations,product
from pathlib import Path
import json
P=Path(__file__).resolve().parent
def h(a,x):return int(sum(z*y for z,y in zip(a,x))==1)
def gen(d):
 assert all(len(b)==7 and sum(map(int,b))==5 and all(z in '012345'for z in b) and type(m)==int for b,m in d.items())
 return [sum(m*h([1-int(z)for z in b[:6]],x) for b,m in d.items()) for x in product(range(2),repeat=6)]
def get(name):return json.loads((P/name).read_text())
for x in product((0,1),repeat=3):
 cuts=[(1,0,0),(1,1,0),(0,1,1),(0,0,1)]
 assert sum(h(c,x) for c in cuts)==2*(-h((-1,1,1),x)+h((0,0,1),x)+h((0,1,1),x)+h((1,1,-1),x))
print('four-cycle equality PASS all eight Boolean points')
C=Counter()
for i,j in combinations(range(7),2):
 b=[1]*7;b[i]=b[j]=0;C[''.join(map(str,b))]+=1 if i//3==j//3 else 2
for G in ((0,1,2),(3,4,5)):
 for i,j in permutations(G,2):
  b=[0]*7;b[i]=4;b[j]=1;C[''.join(map(str,b))]+=1
C['0000005']+=2;assert C==get('hole10_posx2.json')
yc=gen(C);assert yc[0]==0 and all(v%2==0 for v in yc);target=[v//2 for v in yc]
print('specific 25-target from 50 planes',sorted(Counter(target[1:]).items()))
V=[v for v in range(128)if v.bit_count()<=3]
for v in V:
 s=v.bit_count()
 if not v:continue
 key=v if not v&64 else v^127
 y=target[int(f'{key:06b}'[::-1],2)]
 u=(v&7).bit_count();t=(v&56).bit_count()
 expect=(12 if v==64 else 10)if s==1 else 10 if s==2 else 12-(u*(3-u)+t*(3-t))//2
 assert y==expect
T=list(combinations(range(7),3));E=list(combinations(range(7),2))
for ij in E:
 one=[int(len(set(s)&set(ij))==1)for s in T];assert sum(one)==20
 for i in range(7):assert sum(v for s,v in zip(T,one)if i in s)==(10 if i in ij else 8)
cert=get('k10_neg1.json');z=gen(cert);assert sum(cert.values())==25 and sum(-min(v,0)for v in cert.values())==1 and min(z[1:])==10
pc=get('k10_neg1_posx24.json');assert all(x>0 for x in pc.values())and gen(pc)==[24*q for q in z]
print('different signed 25-target: one negative; its separately checked positive 24-fold representation; PASS')
for p in sorted(P.glob('hole*_posx2.json')):
 k=int(p.stem.split('_')[0][4:]);q=get(p.name);v=gen(q);assert sum(q.values())==2*((49*k+19)//20) and min(v[1:])>=2*k and all(t%2==0 for t in v)
 print('2-hole upper witness',k,len(q),'columns',sum(q.values()),'planes')
