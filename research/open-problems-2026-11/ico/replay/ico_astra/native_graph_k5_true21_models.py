"""Create a catalogue of all actual two-dimensional oriented profile-vector
types with enough positive circuits to contain the 21 separate native row
requirements. Distinct real projective angles are represented by (1,t). Use
only cyclic order and reflection for pruning, never impose factor symmetry."""
from native_graph_k5_planar_truecircuits import *
import json,sys
from itertools import combinations
P=Path(__file__).resolve().parent;D=P/'nativeGraph/cal2';Z={}
def canon(q):
 n=len(q);u=list(sum((tuple(x)for x in zip(*q)),()));return min(tuple(j[i:]+j[:i])for j in(u,u[::-1])for i in range(2*n))
def marks(q):
 rays=[(s,s*j)for j,(aa,bb)in enumerate(q)for s,ct in((1,aa),(-1,bb))for z in range(ct)];num=len(rays);assert num==9;det=lambda i,j:rays[i][0]*rays[j][1]-rays[i][1]*rays[j][0];z=[]
 for i,j in combinations(range(num),2):
  if rays[i][0]!=rays[j][0] and det(i,j)==0:z.append((1<<i)|(1<<j))
 for i,j,k in combinations(range(num),3):
  v=(det(i,j),det(j,k),det(k,i))
  if min(v)>0 or max(v)<0:z.append((1<<i)|(1<<j)|(1<<k))
 assert len(z)==cir(q);return z
for k in range(2,10):
 for q in rec(k):
  g=sum(min(a,b)>0 for a,b in q)
  if g<2 or cir(q)<21:continue
  Z.setdefault(canon(q),q)
data=[(q,marks(q))for key,q in sorted(Z.items())];(D/'true21Catalog.json').write_text(json.dumps(data,separators=(',',':')))
print('angular-isomorphism classes',len(data),'by (lines,opposite,circs)',Counter((len(q),sum(a*b for a,b in q),len(x))for q,x in data),flush=True)
