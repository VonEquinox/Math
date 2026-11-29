"""Check integer compatibility and attempt exact finite tiny-slack cover via augmented-label orbits. Positive returns verified from real normals."""
import itertools,sys,random
import numpy as np
from pathlib import Path
from math import gcd,comb
from scipy.optimize import Bounds,milp,LinearConstraint
from star_cover_witness import zeta,solve_mod
from one_tight_construct import verify
import json,warnings
warnings.filterwarnings('ignore',message='Unrecognized options')
def pars(N):
 if not N:yield [];return
 def ret(n,m):
  if n==0:yield [];return
  for k in range(min(n,m),0,-1):
   for r in ret(n-k,k):yield [k]+r
 yield from ret(N,N)
def gens(A,parts,parity):
 G=[];p=A
 for t in parts:
  for i in range(t-1):
   if parity and t>=3:
    if i+2>=t:continue
    G.append((p+i,p+i+1,p+i+2))
   else:G.append((p+i,p+i+1))
  p+=t
 return G
def mk(n,s,k):
 N=1<<n;t=np.array([v.bit_count()for v in range(N)],dtype='int64');M=np.arange(N,dtype='int64');X=np.stack([(M>>i)&1 for i in range(n)],axis=1);E=(1<<s)-1;Y=np.array([0]+[k+int(i==E)for i in range(1,N)],dtype='int64');norms=[]
 for ids in itertools.combinations(range(2*n-1),n):
  b=[-1]+list(ids)+[2*n-1];v=tuple(2+b[i]-b[i+1]for i in range(n+1))
  if v[0] in(0,1):norms.append(v)
 normix={v:i for i,v in enumerate(norms)};A=(X@np.array(norms).T[:n]==1).astype('int64');Z=zeta(A,-1);ps=[]
 for p in range(2,n+1):
  if any(p%d==0 for d in range(2,int(p**.5)+1)):continue
  m=p
  while m*p<=n:m*=p
  ids=np.flatnonzero((t!=0)&(t%p==0));fac=np.array([m//gcd(m,int(t[i]))for i in ids]);ps.append((p,m,ids,fac,zeta(Y,-1)[ids]*fac%m))
 return t,normix,norms,A,Z,Y,ps
def otest(n,s,k,G,data,hard=False,T=1):
 t,ix,norms,A,Z,Y,ps=data; parent=list(range(len(norms)))
 def find(i):
  while parent[i]!=i:parent[i]=parent[parent[i]];i=parent[i]
  return i
 for cyc in G:
  perm=list(range(n+1))
  for i,j in zip(cyc,cyc[1:]+cyc[:1]):perm[i]=j
  for i,c in enumerate(norms):parent[find(i)]=find(ix[tuple(c[k]for k in perm)])
 groups={}
 for i in range(len(norms)):groups.setdefault(find(i),[]).append(i)
 reps=list(groups.values());C=np.stack([A[:,v].sum(axis=1)for v in reps],axis=1);ZZ=zeta(C,-1)
 for p,m,ids,fac,b in ps:
  aa=ZZ[ids]*fac[:,None]%m
  try:solve_mod(aa,b,p,m)
  except AssertionError:return False,len(reps),0,None
 R=np.unique(C[1:],axis=0,return_index=True)[1]+1
 if not hard:return True,len(reps),len(R),None
 # Raw signed relation on sum of full orbit equations only; oracle success still requires nonnegative integral cover checked below.
 r=milp(np.zeros(len(reps)),integrality=np.ones(len(reps)),bounds=Bounds(0,k*4),constraints=LinearConstraint(C[R],Y[R],Y[R]),options={'time_limit':T,'mip_rel_gap':0,'threads':1,'presolve':True})
 if r.x is not None:
  x=np.rint(r.x).astype('int64');assert np.array_equal(C@x,Y);P=[{'normal':norms[j][:n],'mult':int(c)}for g,c in zip(reps,x)if c for j in g];w=dict(n=n,k=k,size=sum(v['mult']for v in P),excess_mask=(1<<s)-1,G=s*comb(n,s),protected_index=0,planes=P)
  # Some real equations can have >1 negative coefficient, so native verification independently below.
  for mask in range(1,1<<n):assert sum(v['mult']for v in P if sum(c for j,c in enumerate(v['normal'])if mask>>j&1)==1)==Y[mask]
  q=Path(__file__).parent/'certificate_examples'/('one_tight_actual_n%d_k%d.json'%(n,k));q.write_text(json.dumps(w,separators=(',',':'))+'\n')
 return True,len(reps),len(R),r.status
def go(n,s,k,T,sl=0):
 data=mk(n,s,k);forms={}
 for a in pars(s-1):
  for b in pars(n+1-s):
   for u,v in itertools.product(range(2),repeat=2):
    G=gens(1,a,u)+gens(s,b,v);forms.setdefault(tuple(G),(a,b,u,v))
 rng=random.Random(181031)
 # combinations also tying permutations across both sides to have no fixed exactly-ordered relation.
 tag=[]
 for G0 in list(forms):
  for inv in [0,1]:
   left=[g for g in G0 if max(g)<s];right=[g for g in G0 if min(g)>=s]
   # union generators as joint disjoint cycles; written as a pair of one-cycles not implemented in standard partition representatives.
  pass
 ok=[];nt=0
 for G,g in forms.items():
  ok0,d,l,_=otest(n,s,k,list(G),data)
  if ok0:ok.append((d,l,G,g))
 print('n,k',n,k,'finite signed compatible',len(ok),'of',len(forms),'smallest',[(d,l,g)for d,l,G,g in sorted(ok)[:12]],flush=True)
 for d,l,G,g in sorted(ok)[sl:]:
  zz=otest(n,s,k,list(G),data,True,T);print('tested',g,d,l,result:=zz[-1],flush=True)
  if result==0:break
if __name__=='__main__':go(*map(int,sys.argv[1:]))
