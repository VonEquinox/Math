from itertools import combinations
from collections import Counter,defaultdict
from pathlib import Path
import json,sys
P=Path(__file__).resolve().parent
f0=P/(sys.argv[1]if len(sys.argv)>1 else 't10_s3_three_gale_detwork.dat')
with f0.open()as f:
 n=int(next(f));Q=[];h=Counter();H=defaultdict(set);C=Counter();PC=[]
 for ix,ll in enumerate(f):
  id,c,*L=map(int,ll.split());T=L[:3];J=10-c
  X=list(zip(L[3:3+2*J:2],L[4:3+2*J:2]));D=L[3+2*J:]
  T0=tuple(combinations(range(J),3));assert len(T0)==len(D)
  d=dict(zip(T0,D))
  def g(i,j,k):
   return (-1)**((i>j)+(j>k)+(i>k))*d[tuple(sorted((i,j,k)))]
  h[id,'states']+=1
  ok=True
  for i,j in combinations(range(J),2):
   if X[i][0]==X[j][0]:continue
   D0=[d[tuple(sorted((i,j,k)))]*(-1)**((i>j)+(j>k)+(i>k))for k in range(J)if k!=i and k!=j]
   if D0.count(1)<2-c or D0.count(-1)<2-c or 2+D0.count(0)>5:
    ok=False;break
  if not ok:
   h[id,'side support excluded']+=1;continue
  if 'outside' in f0.name:
   GP=True
   for i in range(J):
    O=[q for q in range(J)if q!=i]
    for a,b,c1,d1 in combinations(O,4):
     v=(g(i,a,b)*g(i,c1,d1),-g(i,a,c1)*g(i,b,d1),g(i,a,d1)*g(i,b,c1))
     if any(v) and not(min(v)<0<max(v)):
      GP=False;break
    if not GP:break
   if not GP:
    h[id,'sign Pluecker excluded']+=1
    continue
   if not any(D):
    h[id,'not rank three']+=1;continue
  P2=[(1<<i)|(1<<j)for i,j in combinations(range(J),2)if X[i][0]==X[j][0] and X[i][1]!=X[j][1]]
  P3=[];P4=[]
  p=sum(ai==aj and xi!=xj for (ai,xi),(aj,xj) in combinations(X,2))
  t=0;m=0
  for (i,j,k),x in d.items():
   if x or len({X[i][0],X[j][0],X[k][0]})!=3:continue
   z=next((a for a in range(J)if a not in (i,j,k)and g(i,j,a)),None)
   if z is None:
    assert c
    t+=1
    continue
   a,b,e=g(j,k,z),g(k,i,z),g(i,j,z)
   t+=bool(a and a==b==e)
   if a and a==b==e:P3.append((1<<i)|(1<<j)|(1<<k))
  for i,j,k,l in combinations(range(J),4):
   a,b,e,f1=d[i,j,k],-d[i,j,l],d[i,k,l],-d[j,k,l]
   if a and a==b==e==f1:
    m+=1;P4.append((1<<i)|(1<<j)|(1<<k)|(1<<l))
  N=p+t+m;M=p+t
  C[id,c,N,M,p]+=1
  if not c and (N<19 or M<8):
   h[id,'whole balanced slice shortage']+=1
   continue
  if not c:
   groups={sum(1<<k for k in range(J)if k==i or k==j or not g(i,j,k))for i,j in combinations(range(J),2)if X[i][0]!=X[j][0]}
   t5=p5=0
   for q in groups:
    if q.bit_count()!=5:continue
    n0=sum(s&q==s for s in P3)
    if n0:t5+=n0;p5+=1
   if 4*N+9*M+p-3*(t5-3*p5)>200:
    h[id,'perturbation price excluded']+=1;continue
  h[id,'chart can survive']+=1;H[id].add((N,M,p))
  Q.append((id,c,N,M,p,ix))
  if not c:PC.append((id,T,P2,P3,P4,X))
 assert ix+1==n
print('conditional direction-chart actual signed counts:',dict(h),flush=True)
for i,z in sorted(H.items()):print(i,sorted(z),flush=True)
label='outside'if 'outside' in f0.name else 'inside'
(P/f't10_s3_three_gale_{label}_circuits.json').write_text(json.dumps(PC,separators=(',',':'))+'\n')
(P/f't10_s3_three_gale_{label}_positive_frontier.json').write_text(json.dumps(Q,separators=(',',':'))+'\n')
