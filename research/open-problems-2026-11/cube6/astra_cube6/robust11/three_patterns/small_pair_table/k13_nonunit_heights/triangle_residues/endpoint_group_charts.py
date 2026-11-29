"""Change a native chart and enforce only selected symmetric orbit inputs for positive search (negative output does not prove anything). CRT and every reported target recomputed as whole original planes."""
from pathlib import Path
from itertools import permutations
import numpy as np,math,itertools,collections,sys,random,json,warnings
from scipy.optimize import linprog,milp,LinearConstraint,Bounds
warnings.filterwarnings('ignore');p=Path(__file__).resolve().parent;exec((p/'endpoint_modular_rounding.py').read_text().split('def lin(')[1].split('def npcast')[0].join(['def lin(','']))
from math import comb,gcd
from itertools import combinations,combinations_with_replacement
V=frozenset(range(7));allr=sorted({tuple(1-u.count(i)for i in range(7))for u in combinations_with_replacement(range(7),5)});RID={r:i for i,r in enumerate(allr)};extra={(0,1):3,(0,4):2,(1,4):2,(3,4):2};Xfull=[tuple(t)for l in range(1,4)for t in combinations(V,l)];glob=np.array([[sum(r[i]for i in t)==1 for r in allr]for t in Xfull],dtype=np.int64);globt=np.array([26+extra.get(t,0)for t in Xfull]);groups={}
for gs,gG,g5 in itertools.product([0,1],['0','S2','C3','S3'],[0]):
 fs=[]
 for pm in permutations((2,5,6)):
  if gG=='0'and pm!=(2,5,6):continue
  if gG=='S2'and pm[0]!=2:continue
  if gG=='C3'and sum(pm[i]>pm[j]for i,j in combinations(range(3),2))%2:continue
  for t in range(gs+1):
   pp=list(range(7));pp[0]=t;pp[1]=1-t
   for i,ii in enumerate((2,5,6)):pp[ii]=pm[i]
   fs.append(tuple(pp))
 groups[gs,gG]=fs
class Chart:
 def __init__(self,a,G):
  self.a=a;self.G=G;X=sorted(V-{a});I=[frozenset(x)for n in range(1,7)for x in combinations(X,n)];B=[tuple(2-len(s)if i==a else int(i in s)for i in range(7))for s in I];M=np.array([[((-1)**(len(t&s)+1))*(60//(len(t|s)*comb(6,len(t|s))))for s in I]for t in I],dtype=np.int64);D=np.array([26+extra.get(tuple(sorted(s if len(s)<=3 else V-s)),0)for s in I],dtype=np.int64);AA=lambda rr:np.array([[sum(r[i]for i in u)==1 for r in rr]for u in I],dtype=np.int64)
  assert np.all(AA(B)@M==60*np.eye(63,dtype=np.int64))
  def ora(rr):
   S=set(rr);out=[]
   while S:
    r=min(S);o=sorted({tuple(r[g[i]]for i in range(7))for g in G});assert set(o)<=S;out.append(o);S-=set(o)
   return out
  self.Bo=ora(B);self.Cor=ora(set(allr)-set(B));J=[B.index(o[0])for o in self.Bo];M0=M@AA(allr);MM=np.column_stack([np.sum(M0[:,[RID[r] for r in o]],axis=1)for o in self.Cor]);self.C=MM[J];self.u=(M@D)[J];assert all(np.all(MM[B.index(r)]==self.C[i])for i,o in enumerate(self.Bo)for r in o);self.minc=int(self.u.min())
  C=self.C;self.ord=60//np.gcd(np.gcd.reduce(abs(C),axis=0),60);self.W=C*self.ord//60;self.prem=[]
  for sch in permutations([(5,5),(3,3),(4,2)]):
   b0=C.copy();sc=np.ones(len(self.Cor),dtype=np.int64);banks=[]
   for q,r in sch:
    md=q//np.gcd(np.gcd.reduce(abs(b0),axis=0),q);banks.append((q,r,b0,sc,md));b0=b0*md//q;sc=sc*md
   assert np.all(sc==self.ord);self.prem.append(banks)
  self.pen=np.sum(np.maximum(C,0)/np.maximum(abs(self.u[:,None]),2),axis=0)
 def cert(self,d,x,n,key):
  v=np.zeros(462,dtype=np.int64)
  for s,w in [(self.Bo,x),(self.Cor,n)]:
   for ob,c in zip(s,w):
    for r in ob:v[RID[r]]=c
  assert v.min()>=0 and int(v.sum())==32*d and np.all(glob@v==(d//2)*globt);rows=[(r,int(n))for r,n in zip(allr,v)if n];p.joinpath(f'h5-endpoint-scale{d}-groupcharts.json').write_text(json.dumps({'scale':d,'rows':rows,'method':key},separators=(',',':')));print('PASS original true d',d,'chart',key,'whole rows',v.sum(),'distinct',len(rows),flush=True)
 def solve(self,d,idx,rng,weighted):
  n=np.zeros(len(self.Cor),dtype=np.int64);v=(d//2)*self.u
  for q,r,M,s,md in self.prem[idx]:
   if not np.any(v%q):v=v//q;continue
   class Ord:
    def permutation(o,sz):
     if sz!=len(s):return rng.permutation(sz)
     return np.argsort((.1+self.pen)*s*rng.lognormal(0,1.2,sz))
   z=lin(M,v,q,r,Ord()if weighted else rng)
   if z is None:return None
   z%=md;n+=s*z;v=v-M@z
   assert not np.any(v%q);v//=q
  # A skipped all-zero phase must nevertheless divide v, preserve congruence scale.
  if np.any(60*v!=(d//2)*self.u-self.C@n):
   src=(d//2)*self.u-self.C@n
   if np.any(src%60):return None
   v=src//60
  return n,v
 def fast(self,n,x,rng,more=True):
  W=self.W;dv=np.maximum(-x,0);m=len(n);Z=np.column_stack((W,-W));w=rng.uniform(.7,1.4,len(x));flat=0
  for s in range(45):
   if x.min()>=0:return x,n
   bad=np.maximum(-x,0);score=(np.maximum(Z-x[:,None],0)**2+np.maximum(Z-x[:,None],0)).T@w;score[m:][n<self.ord]=1e20;mn=score.min();base=(bad**2+bad)@w;lo=np.flatnonzero(score<=mn+1e-7)
   j=int(rng.choice(lo));flat=flat+1 if mn>=base-1e-7 else 0
   if flat>=3 or mn>base+2:break
   x=x-Z[:,j];n[j%m]+=self.ord[j%m]*(1 if j<m else-1)
  if not more:return None
  # Whole order integer moves may be added or, when already paid, removed.
  lo=-(n//self.ord);c=np.array([len(o)for o in self.Cor])*(.25+rng.random(m));res=linprog(c,A_ub=W,b_ub=x,bounds=list(zip(lo,[None]*m)),method='highs-ds',options={'threads':1})
  if not res.success:return None
  z=np.rint(res.x).astype(np.int64)
  if (W@z>x).any() or(z<lo).any():
   if rng.random()>.15:return None
   r=milp(c,integrality=np.ones(m),constraints=LinearConstraint(W,-np.inf,x),bounds=Bounds(lo,np.inf),options={'threads':1,'time_limit':.06,'node_limit':50,'mip_rel_gap':1})
   if r.x is None:return None
   z=np.rint(r.x).astype(np.int64)
  if (W@z>x).any()or(z<lo).any():return None
  return x-W@z,n+self.ord*z
rng=np.random.default_rng(180125);charts=[];bset=[]
for i in [2,3,0,4]:
 for nm,G in groups.items():
  if any(g[i]!=i for g in G)or nm[1]=='C3':continue
  o=Chart(i,G);charts.append((i,nm,o));print('chart native',i,nm,'primitive dimensions',len(o.Bo),len(o.Cor),'min anchor potential',o.minc,flush=True)
cnt=collections.Counter();best={};black=set()
for tr in range(int(sys.argv[1])if len(sys.argv)>1 else 30000):
 remaining=[d for d in [4,6,8]if not list(p.glob(f'h5-endpoint-scale{d}-*.json'))]
 if not remaining:break
 d=int(rng.choice(remaining));idx=int(rng.integers(len(charts)));a,nm,h=charts[idx];key=(d,a,nm)
 if key in black:continue
 r=h.solve(d,int(rng.integers(6)),rng,rng.random()<.7)
 if r is None:cnt[key,'signedneg']+=1;continue
 n,x=r;hole=int(np.maximum(-x,0).sum());prior=best.get(key,999999)
 if hole<prior:best[key]=hole;print('signed native chart closest (not positive)',key,hole,flush=True)
 v=h.fast(n,x,rng,more=(hole<70 or rng.random()<.1))
 if v is not None:
  x,n=v;h.cert(d,x,n,str(key))
 if tr%1000==999:print('group chart run',tr,'candidates with an integral residue',len(best),flush=True)
