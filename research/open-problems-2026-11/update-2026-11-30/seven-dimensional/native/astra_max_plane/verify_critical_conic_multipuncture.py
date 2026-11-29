"""Original Hasse check for no-three-collinear T of size 2g+1, not on a conic."""
from verify_guardo_multipuncture import evalblock,HF,rho
from verify_guardo_first_jumps import rowrank
import itertools,random,numpy as np
a,b=4,7;g=b-a;X=list(itertools.product(range(a),range(b)));r=random.Random(28444)
Ts=[]
while len(Ts)<6:
 t=tuple(sorted(r.sample(X,2*g+1)))
 if t in Ts or any((y[0]-x[0])*(z[1]-x[1])==(y[1]-x[1])*(z[0]-x[0]) for x,y,z in itertools.combinations(t,3)):continue
 if HF(t,2)!=6:continue
 Ts.append(t)
v=0
for m in range(1,5):
 mr=0
 for t in Ts:
  D=(m-1)*a+(a-1)+(b-1)-rho(t)
  for d in (D-1,D):
   E=[evalblock(2,d,m,x) for x in X];v1=rowrank(np.vstack(E))-rowrank(np.vstack([h for x,h in zip(X,E) if x not in t]))
   assert (v1>0)==(d==D),(m,t,d,v1);v+=1;mr+=1
 print('m',m,'raw comparisons',mr,flush=True)
print('PASS',v,'strictly beyond the 2g cardinality threshold, with no conic')
