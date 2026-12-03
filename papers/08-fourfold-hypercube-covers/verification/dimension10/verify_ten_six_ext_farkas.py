from itertools import combinations,permutations
from pathlib import Path
import json,sys
def pc(u):return u.bit_count()
def canon(g,i,j):
 return min(tuple(sorted((p[a],p[b])for a,b in g))+(tuple(sorted((p[i],p[j]))),)for p in permutations(range(5)))
E=[(i,i)for i in range(5)]+list(permutations(range(5),2));P=set()
for g in combinations(E,3):
 V={0}
 for a,b in g:
  m=1<<a if a==b else (1<<a)^(1<<b);V|={x^m for x in V}
 if len(V)!=8:continue
 for i,j in combinations(range(5),2):
  if 1<<i not in V and ((1<<i)^(1<<j)) in V:P.add(canon(g,i,j))
W={tuple(map(tuple,t)):v for t,v in json.loads((Path(__file__).resolve().parent/'ten_six_ext_farkas.json').read_text())}
assert P==set(W) and len(P)==57
H=list(map(int,open(sys.argv[1])));assert len(H)==len(set(H))==2629
smallest=None
for key,y in W.items():
 assert len(y)==31 and min(y)>=0
 *g,(i,j)=key;D=0
 for x,t in enumerate(y,1):
  bit=lambda k:x>>k&1
  G=sum(2*bit(a) if a==b else (bit(a)^bit(b))+bit(a)*(1-bit(b))for a,b in g)+bit(i)*bit(j)
  D+=max(0,4-G)*t
 cap=max(sum(v for i,v in enumerate(y)if h>>i&1)for h in H);assert D>5*cap
 val=D-5*cap;smallest=val if smallest is None else min(smallest,val)
print('PASS: all 57 exterior incidence configurations; integer minimum positive gap',smallest)
