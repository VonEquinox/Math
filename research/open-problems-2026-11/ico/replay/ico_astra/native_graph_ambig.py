from native_graph_ray_lift import *
from residual_screen import sign as ss,add,div,sub,mul
def sign(z):return ss(tuple(Fraction(x) for x in z))
R,P,Q,N,se,g=build(int(sys.argv[1]));absent=[j for j in range(30)if j not in se];cur=0
for j in absent:
 if g[j][1]!=1:cur+=g[j][1];continue
 v=N[cur];cur+=1;lo=[];hi=[]
 for i,x in enumerate(v):
  if x:
   # intercept a + b phi in x * t; lower/upper roots exact
   p,q=P[j][i],Q[j][i];val=(-p/x,-q/x);(lo if x>0 else hi).append((i,val))
 low=next(x for i,x in lo if all(sign(sub(x,y))>=0 for k,y in lo));high=next(x for i,x in hi if all(sign(sub(x,y))<=0 for k,y in hi));print('COLUMN',j,low,high,'free',[(i,int(v[i]),P[j][i],Q[j][i])for i in range(len(v))if v[i]],flush=True)
 for s in (low,high):
  z=[add((P[j][i],Q[j][i]),mul((v[i],0),s))for i in range(len(v))];assert all(sign(a)>=0 for a in z);print('actual end point active',[(i,x)for i,x in enumerate(z)if x!=(0,0)])
