"""The retained canonical endpoints are vertices of the actual 4D T in a 6D outer. Choose independent origin circuits in the 2D quotient, so each of these and native vertices whose BOTH endpoints are absent needs at most 3 true labels, and has a circuit support distinct from all other T vertices. Other actual native points are extreme in the original codimension-three section and have <=4. Enlarge only rows, keeping true column label masks unchanged. Source-geometry necessary constraints, not a property of an arbitrary factorization of the abstract fixed-cut matrix."""
from polar_b20_true_mother import intrinsic,h
from polar_cutgraph_budget import inf
import polar_b17_last_joint as HP
import refined_cnf as base
from itertools import combinations
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import inspect,sys,subprocess
def data(k,r):
 V,E,inc,g=inf(k);A=[i for i in range(len(V))if not(r>>i&1)];J=[j for j,e in enumerate(E)if any(r>>u&1 for u in e)]
 # The search uses maximal physical masks. The actual mask can be a subset;
 # an optional old ray is guaranteed a T vertex only when both endpoints
 # disappear for EVERY physically possible actual mask in this class.
 masks=[];u=r
 while True:
  J0=[j for j,e in enumerate(E)if any(u>>v&1 for v in e)]
  if len(V)-u.bit_count()+len(J0)==20:masks.append(u)
  if not u:break
  u=(u-1)&r
 assert r in masks
 T=set(range(len(A)))|{len(A)+i for i,j in enumerate(J)if all(all(u>>v&1 for v in E[j])for u in masks)}
 return T,len(A)+len(J)
def mk(T):
 s=inspect.getsource(base.encode);old="   for j in range(m):add(V('b',j,l),*(V('a',i,l) for i in range(n) if (i,j) in D))";assert old in s;s=s.replace(old,'   pass # true column supports are chosen before row maximalization')
 pos=s.index(' print(\'vars clauses shape');s=s[:pos]+''' # True minimum circuits of the transverse 2- or 3-dimensional image; distinct source supports for required genuine T vertices.
 for j in range(m):
  for c in combinations(lab,4 if j in Ttrue else 5):add(*(-V('b',j,l)for l in c))
 for z0 in range(1,4):
  for cb in combinations(lab,z0):
   cb=set(cb);L=[]
   for j in sorted(Ttrue):
    sj=V('truecircuit',j,*sorted(cb));add(sj,*(-V('b',j,l)if l in cb else V('b',j,l)for l in lab));L.append(sj)
   for x,y in combinations(L,2):add(-x,-y)
'''+s[pos:];aux={};exec(s,dict(vars(base),Ttrue=T),aux);return aux['encode']
def work(k,r,secs,rep=False):
 T,n=data(k,r);B=intrinsic(k,r);assert len(B[0])==n==20;print('actual original 6D to balanced 4D cut: fixed mandatory true T vertices',len(T),sorted(T),'other genuine native columns can use at most four factors',n-len(T),flush=True);HP.get=lambda n:B;HP.encode=mk(T);HP.run(1,secs,rep,k,r,f'polar_b20_sparse_{k}_{r}')
def go():
 X=[(3,16387),(2,560),(3,16390),(2,2720),(2,49312),(2,49696),(2,49792)]
 def w(z):
  k,r=z
  if (h/f'polar_b20_mother_{k}_{r}.json').exists():return
  with(h/f'polar_b20_sparse_{k}_{r}.log').open('w')as o:subprocess.run([sys.executable,__file__,str(k),str(r),'500'],stdout=o,stderr=o)
  print('real sparse quotient',k,r,'CERT'if(h/f'polar_b20_sparse_{k}_{r}.json').exists()else'open',flush=True)
 with ThreadPoolExecutor(max_workers=2)as p:list(p.map(w,X))
if __name__=='__main__':
 if len(sys.argv)>1:work(*map(int,sys.argv[1:4]),'--replay'in sys.argv)
 else:go()
