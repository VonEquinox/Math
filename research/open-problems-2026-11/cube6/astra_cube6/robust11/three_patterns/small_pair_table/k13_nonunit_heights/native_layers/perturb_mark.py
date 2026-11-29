from itertools import combinations
from pathlib import Path
import sympy as sp,json
p=Path(__file__).resolve().parent;S=p.parents[1]/'height_spectrum';V=[tuple((s>>i)&1 for i in range(6))for s in range(64)];q=3
def hrow(d,c,s):return sum(u*x for u,x in zip(c,V[s]))==d
def subs(f):
 rs=[tuple(map(int,l.split()))for l in f.read_text().splitlines()[1:]];rows=[(a[0],a[1:7])for a in rs];v=[sum(hrow(d,c,s)for d,c in rows)for s in range(64)];h=v[q];moved=[]
 for j,(d,c)in enumerate(rows):
  if not hrow(d,c,q):continue
  anchors=[s for s in range(1,64)if s!=q and v[s]==13 and hrow(d,c,s)]
  aa=sp.Matrix([V[s]for s in anchors])if anchors else sp.zeros(0,6);dirs=aa.nullspace();good=[w for w in dirs if sum(u*x for u,x in zip(w,V[q]))!=0]
  if not good:continue
  w=good[0];g=sp.ilcm(*[z.q for z in w]);w=[int(e*g)for e in w];C=tuple(257*x+t for x,t in zip(c,w));D=d*257;loss=[s for s in range(1,64)if s!=q and hrow(d,c,s)and not hrow(D,C,s)];moved.append((j,(D,C),loss))
 print(f.name,'degree',h,'single removable q planes',[(g,len(loss))for g,_,loss in moved])
 for n in range(1,len(moved)+1):
  for a in combinations(moved,n):
   deck=list(rows)
   for i,r,loss in a:deck[i]=r
   w=[sum(hrow(d,c,s)for d,c in deck)for s in range(64)]
   if w[q]!=h-n or min(w[s]for s in range(1,64)if s!=q)<13:continue
   out=dict(k=13,m=32,actual_h=h-n,planes=[[d,[*c,2*d-sum(c)]]for d,c in deck],hits=w,source='exact rational row perturbation '+f.name);fn=p/f'demax-genuine-h{h-n}.json';fn.write_text(json.dumps(out,separators=(',',':')));print('TRUE!',h-n,'perturbed',n,'rows',flush=True);break
for v in (3,5):subs(S/f'h{v}.txt')
