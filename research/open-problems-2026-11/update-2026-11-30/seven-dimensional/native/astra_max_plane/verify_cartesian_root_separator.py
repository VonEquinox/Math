from math import comb
from collections import defaultdict
import sys
def check(a):
 b=a-1;P=defaultdict(int)
 for d,sgn in [(a+1,1),(a,-1)]:
  for w in range(1,d):
   z=d-w
   for i in range(w+1):
    for j in range(z+1):P[b*i,b*j]+=sgn*(-1)**(i+j)*comb(w,i)*comb(z,j)
 P={k:c for k,c in P.items() if c};assert P[0,0]==1 and max(i+j for i,j in P)==a*a-1
 for i in range(a):
  for j in range(a-i):
   T=defaultdict(int);X=defaultdict(int);Y=defaultdict(int)
   for (u,v),h in P.items():
    if u<i or v<j:continue
    z=h*comb(u,i)*comb(v,j);s=(u-i)%b;t=(v-j)%b;T[s,t]+=z
    if v==j:X[s]+=z
    if u==i:Y[t]+=z
   assert not any(T.values()) and not any(X.values()) and not any(Y.values())
 print(f'a={a}, red={a*a-1}, degree={a*a-1}, all red multiplicity >= {a}, constant white=1 PASS')
for a in range(2, int(sys.argv[1])+1 if len(sys.argv)>1 else 19):check(a)
