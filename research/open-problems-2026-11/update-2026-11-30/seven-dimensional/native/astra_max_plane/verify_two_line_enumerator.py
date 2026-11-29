"""Brute-force every word over tiny fields, not an instance of shortening."""
from math import comb
from itertools import product
from collections import Counter
import numpy as np
def J(d,c1,c2,m):
 h=0
 for p in range(d+1):
  k=d-p;q=next((j for j in range(k+1) if j+c2*max(0,m-j)<=k),None)
  if q is not None:h+=max(0,k+1-c1*max(0,m-p)-q)
 return h
checks=0
for q,x,y,D,m in [(2,[0,1],[0,1],2,2),(3,[0,1],[0,2],2,2),(3,[0,2],[0,1,2],2,1),(3,[0,1],[0,1,2],2,2),(5,[1,3],[0,2,4],2,2),(2,[0,1],[0],3,2)]:
 n=len(x)+len(y);T=[(a,0) for a in x]+[(a,1) for a in y];mons=[(u,k-u) for k in range(D+1) for u in range(k+1)];rr=[(i,k-i) for k in range(m) for i in range(k+1)];E=[]
 for a,b in T:
  for i,j in rr:E.append([comb(u,i)*comb(v,j)*a**(u-i)*b**(v-j)%q if i<=u and j<=v else 0 for u,v in mons])
 E=np.array(E);seen=set();counter=Counter()
 for co in product(range(q),repeat=len(mons)):
  z=(E@co%q).astype('uint8');h=z.tobytes()
  if h in seen:continue
  seen.add(h);tag=z.reshape(n,-1).any(1);counter[int(tag[:len(x)].sum()),int(tag[len(x):].sum())]+=1
 b1=len(x);b2=len(y);base=J(D,b1,b2,m)
 for u in range(b1+1):
  for v in range(b2+1):
   ar=comb(b1,u)*comb(b2,v)*sum((-1)**(u+v-i-j)*comb(u,i)*comb(v,j)*q**(J(D,b1-i,b2-j,m)-base) for i in range(u+1) for j in range(v+1))
   assert ar==counter[u,v],(q,u,v,ar,counter[u,v]);checks+=1
 print(q,b1,b2,D,m,'enumerated words',len(seen),'distribution',sorted(counter.items()))
print('PASS',checks,'complete word-count bins')
