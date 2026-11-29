"""Minimal true local equivariant-response packets fixing a failed global modular charge.
A failed heuristic search never contributes a negative certificate.
"""
import itertools,json,warnings,sys
import numpy as np
from pathlib import Path
from scipy.optimize import milp,LinearConstraint,Bounds
from one_excess_symmetry import norm
warnings.filterwarnings("ignore",message="Unrecognized options")
R=Path(__file__).parent/'certificate_examples'
def left(A,b,p):
 a=A.copy()%p;t=np.eye(len(b),dtype='int64');h=0
 for j in range(a.shape[1]):
  v=np.flatnonzero(a[h:,j])
  if not len(v):continue
  i=h+v[0];a[[i,h]]=a[[h,i]];t[[i,h]]=t[[h,i]];z=pow(int(a[h,j]),-1,p);a[h]=a[h]*z%p;t[h]=t[h]*z%p;f=a[:,j].copy();f[h]=0;a=(a-f[:,None]*a[h])%p;t=(t-f[:,None]*t[h])%p;h+=1
  if h==len(b):break
 return [v for v in t[h:]if int(v@b)%p]
def search(k,G,PP,ps,B,orb,obj,tags,sgn,add,g1,g2):
 path=R/('seven_macrorep_%d_%d.json'%(g1,g2));saved=json.loads(path.read_text())if path.exists()else[];cands=[]
 def append(z):
  C={tuple(v['a']):v['m']for v in z};Z=[sum(w for a,w in C.items()if sum(a[i]for i in range(7)if m>>i&1)==1)for m in ps];add(Z,('M',C),sum(C.values()),'R',sum(C.values()));return Z
 for z in saved:append(z)
 m=(363*k+1)//140; Y=np.array([k+(s==15)for s in ps]);local={}
 for size in range(3,8):
  C=norm(size-1,None);loc=np.array(C,dtype='int64')
  sets={sum(1<<j for j in v)for v in itertools.combinations(range(8),size)}
  while sets:
   V=min(sets);lab=[i for i in range(8)if V>>i&1];orbs={int(x)for x in PP[:,V]};sets-=orbs;cross=[G[next(i for i,p in enumerate(PP[:,V])if p==s)]for s in sorted(orbs)];H=[p for p in G if sum(1<<p[i]for i in lab)==V];N=1<<(size-1);rr=[]
   def toreal(s):return min(s,(2*N-1)^s)
   X=np.array([[m>>j&1 for j in range(size-1)]for m in range(1,N)]);A=(X@loc[:,:-1].T==1).astype('int64');per=np.array([[toreal(sum(1<<lab.index(p[lab[i]])for i in range(size)if s>>i&1))for s in range(1,N)]for p in H]);sec=per.min(axis=0);D=A-A[sec-1];D=D[np.any(D,axis=1)]
   Z=np.zeros((len(ps),len(C)),dtype='int64')
   for p in cross:
    yy=[toreal(sum(1<<j for j,i in enumerate(lab)if s>>p[i]&1))for s in ps]
    Z+=np.array([A[z-1] if z else np.zeros(len(C),dtype='int64')for z in yy])
   cands.append((len(orbs),len(C),V,lab,cross,D,Z,C))
 cands.sort(key=lambda a:(a[0]*a[1]**.45,a[1]))
 for prime in [2,3,5,7,11]:
  for repeat in range(10):
   zz=np.array(B,dtype='int64').T;rows=left(zz,Y,prime)
   if not rows:break
   counts=0;best=None
   # Try to repair one failed dual, then recompute because the target may change basis character.
   for lam in rows[:2]:
    for l,nc,V,lab,cross,D,Z,C in cands:
     if l>m or nc>500:continue
     a=lam@Z%prime
     if not any(a):continue
     # First ensure defect can be nonzero even subject to unrestricted local invariance over F_p.
     h=left(D.T,a,prime) if len(D) else [1]
     if not h:continue
     counts+=1;bound=m//l;rr=np.block([[D,np.zeros((len(D),1),dtype='int64')],[a[None,:],np.array([[-prime]])]])
     rh=np.array([0]*len(D)+[1]);so=milp(np.array([1.0]*nc+[0.0]),integrality=np.ones(nc+1),bounds=Bounds(0,np.array([bound]*nc+[bound*(prime-1)])),constraints=[LinearConstraint(rr,rh,rh),LinearConstraint(np.array([1]*nc+[0]),0,bound)],options={'time_limit':1.3 if nc<100 else 3,'mip_rel_gap':0.5,'threads':1,'presolve':True})
     if so.x is None:continue
     x=np.rint(so.x[:-1]).astype('int64')
     if np.any(D@x)or int(a@x)%prime!=1 or min(x)<0:continue
     cost=int(sum(x))*l
     if best is None or cost<best[0]:best=(cost,x,lab,cross,C)
     if cost<=2*l+2 or counts>=12:break
    if best is not None:break
   if best is None:print('no local modular repair',k,g1,g2,prime,len(rows),'tries',counts,flush=True);break
   cost,x,lab,cross,C=best;CC={}
   for p in cross:
    for h,c in zip(x,C):
     if h:
      a=[0]*8
      for i,j in enumerate(lab):a[p[j]]=c[i]
      a=tuple(a);CC[a]=CC.get(a,0)+int(h)
   w=[dict(a=a,m=h)for a,h in sorted(CC.items())];zb=append(w);saved.append(w);path.write_text(json.dumps(saved,separators=(',',':'))+'\n')
   print('local modular repair',k,g1,g2,prime,cost,'planes',len(w),'labeled support',lab,flush=True)
