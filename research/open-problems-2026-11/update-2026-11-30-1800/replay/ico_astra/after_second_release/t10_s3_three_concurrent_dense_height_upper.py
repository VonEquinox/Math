"""Safe sign relaxation after quotienting the shared 3-slot axis of three
concurrent dense true failure planes. Height ties retained; arbitrary signs
may overestimate achievable deformations, so only upper bounds from this."""
from collections import Counter,defaultdict
from itertools import combinations,product
def pc(x):return x.bit_count()
def det(a,b):return a[0]*b[1]-a[1]*b[0]
def dot(a,b):return a[0]*b[0]+a[1]*b[1]
def circuits(V):
 S=[]
 for i,j in combinations(range(7),2):
  if not det(V[i],V[j])and dot(V[i],V[j])<0:S.append((1<<i)|(1<<j))
 for i,j,k in combinations(range(7),3):
  q=(det(V[j],V[k]),-det(V[i],V[k]),det(V[i],V[j]))
  if all(x>0 for x in q)or all(x<0 for x in q):S.append((1<<i)|(1<<j)|(1<<k))
 return S
C=Counter();Mx=defaultdict(int);live=[]
for v in (-1,1,3,5):
 for s in (-1,1):
  D=[(u,u*x)for x in (0,2,4)for u in (1,-1)]+[(s,s*v)]
  S=circuits(D);assert len(S)==8 and S[:3]==[3,12,48]
  # An outside full fourth-order positive circuit uses the two quotient
  # extreme rays of the rank-two 4-slot positive null cone.
  T=[]
  for q in combinations(range(7),4):
   h=sum(1<<i for i in q);C0=[j for j,s in enumerate(S)if (h&s)==s]
   if len(C0)==2 and (S[C0[0]]|S[C0[1]])==h:T.append(tuple(C0))
  for p in (1,3): # invert the common axis if its all-sign case is negative
   n=3-p
   for H in product((-1,0,1),repeat=8):
    sh=[p*n+(1 if h==0 else p if h<0 else n)for h in H[:3]]
    if min(sh)<3:continue
    zeros=[i for i,h in enumerate(H)if h==0]
    if not any(pc(S[u]|S[w])<=5 for u,w in combinations(zeros,2)):continue
    C[p,'pass short samples']+=1
    N=p*n+sum(1 if h==0 else p if h<0 else n for h in H)+sum(H[u]*H[w]==-1 for u,w in T)
    Mx[p]=max(Mx[p],N)
    if N>=19:live.append((v,s,p,H,N,sh));C[p,'N>=19']+=1
print('two-dimensional height sign relaxation',dict(C),'max',dict(Mx), 'live',len(live),flush=True)
print('N hist',Counter((p,N)for v,s,p,h,N,sh in live),flush=True)
print('example',live[:3])
