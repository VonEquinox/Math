"""Exact small primitive lift of the actual rank-six q16 hyperplane.
The 12-coordinate calibrated cone with one height constraint has 16
reachable single/pair primitive generators. All real coefficient fibres
over each true native column are reconstructed, not selected."""
from q16_beta_forms import actual
from real_rays import *
from native_global_balance_joint_exact import S as SS,X,Gp
from itertools import combinations
from collections import Counter,defaultdict
from fractions import Fraction as F
from polar_threelevel_pencils import add
import json
d=json.loads((H/'nativeGraph/globalBalancedLinearRank6Price.json').read_text())[-1]
q,= [x for x in actual()[-1]if x[0]==tuple(d['q'])]
Q=q[-1]
R=[]
for i,v in enumerate(Q):
 if v==O:
  a=[O]*12;a[i]=(1,0);R.append((1<<i,tuple(a)))
for i,j in combinations(range(12),2):
 if sign(Q[i])*sign(Q[j])>=0:continue
 b=(1<<i)|(1<<j)
 if not any(b&s==b for s in SS):continue
 a=[O]*12;a[i]=(1,0);a[j]=div(neg(Q[i]),Q[j]);assert sign(a[j])>0
 R.append((b,tuple(a)))
assert len(R)==16
if __name__=='__main__':
 print('16 useful actual theta rays',[(m,sum(m&s==m for s in SS))for m,v in R],flush=True)
L=[];CA=Counter();A=[]
for j,s in enumerate(SS):
 ix=[i for i,(m,v)in enumerate(R)if s&m==m];Y=[O if kk<0 else [(1,0),(0,1)][kk] for kk in X[j]]
 T=set()
 for k in range(1,len(ix)+1):
  for J in combinations(ix,k):
   B=list(zip(*(R[i][1]for i in J),Y));p,X0=ref(B)
   if p!=list(range(k)):continue
   v=[X0[i][-1]for i in range(k)]
   if not all(sign(z)>0 for z in v):continue
   a=[O]*16
   for i,c in zip(J,v):a[i]=c
   T.add(tuple(a))
 assert T, j
 Q0=[sum(1<<i for i,c in enumerate(x)if c!=O)for x in T]
 lo=(1<<16)-1;hi=0
 for a in Q0:lo&=a;hi|=a
 L.append((j,ix,sorted(T),lo,hi))
 CA[len(T)]+=1
 if len(T)>1:A.append(j)
if __name__=='__main__':print('all exact coefficient fibre shapes',dict(CA),'ambiguous',A,flush=True)
# Map the original pure marked cells to the genuine theta-row support
# that can touch them at their native column.
E=[(i,j)for i in range(12)for j in range(30)if SS[j]>>i&1]
marks=[(i,j)for(i,j),v in zip(E,d['w'])if v==10_000_000]
mr=[]
for i,j in marks:
 z=[k for k,(m,v)in enumerate(R)if (m>>i&1)and L[j][4]>>k&1];mr.append((i,j,z))
if __name__=='__main__':print('theta-lift original16 exact marker coverage',mr,flush=True)
def put(v):return [[str(a),str(b)]for a,b in v]
if __name__=='__main__':
 (P/'q16_theta_ray_lift.json').write_text(json.dumps(dict(R=[(m,put(v))for m,v in R],L=[(j,x,[put(u)for u in d],a,b)for j,x,d,a,b in L],marks=mr),separators=(',',':'))+'\n')
