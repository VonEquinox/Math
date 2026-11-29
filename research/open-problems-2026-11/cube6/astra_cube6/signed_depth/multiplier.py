"""Does the actual coverage vector of a signed optimum have a double or higher multiple in the positive unit semigroup?
No infeasibility claims from MILP. Positive certificate is directly checked on the original Boolean cube.
"""
from pathlib import Path
import sys,itertools,json,warnings,argparse,os
P=Path(__file__).resolve().parent;Q=P.parent;sys.path.insert(0,str(Q.parent/'astra_max_plane'))
import numpy as np
from scipy.sparse import csc_matrix
from scipy.optimize import milp,Bounds,LinearConstraint,linprog
from search_other_residues import B,S,A,orbit
from fractions import Fraction
from math import lcm
from functools import reduce
warnings.filterwarnings('ignore',message='Unrecognized options detected')
ap=argparse.ArgumentParser();ap.add_argument('files',nargs='+',type=Path);ap.add_argument('--limit',type=float,default=2.);ap.add_argument('--maxmultiple',type=int,default=4);o=ap.parse_args()
ix={''.join(map(str,b)):j for j,b in enumerate(B)};idx={s:i for i,s in enumerate(S)}
pm=list(itertools.permutations(range(7)))
image=[np.array([idx[tuple(sorted(p[i] for i in s))]for s in S],int) for p in pm]
def buildvec(d):return np.array([d.get(''.join(map(str,b)),0)for b in B],dtype=np.int64)
def out(d,g,r,where,method):
 v=buildvec(d);assert min(v)>=0 and np.all(A@v==r*g)
 f=where.with_name(where.stem+f'_posx{r}.json')
 if not f.exists():f.write_text(json.dumps(d,sort_keys=True)+'\n')
 print('MULTIPLE',where.stem,r,len(d),method,flush=True)
for f in o.files:
 d=json.loads(f.read_text());v=buildvec(d);g=A@v;G=[p for p,r in zip(pm,image)if np.array_equal(g[r],g)]
 groups=[];seen=set()
 def add(z):
  co=orbit(B,z,lambda b,p:tuple(b[i] for i in p))
  if len(co) in seen:return
  seen.add(len(co));ro=orbit(S,z,lambda s,p:tuple(sorted(p[i]for i in s)));rr=[t[0]for t in ro]
  sizes=np.array(list(map(len,co)));M=np.stack([A[rr][:,q].sum(1) for q in co],1)
  groups.append((len(co),co,sizes,M,g[rr]))
 add(G)
 for p in G:
  if p!=tuple(range(7)):add([p])
 for L in range(1,4):
  for marks in itertools.combinations(range(7),L):add([p for p in G if all(p[i]==i for i in marks)])
 add([]);groups.sort()
 yes=False
 for count,co,sizes,M,y in groups:
  if count>250:continue
  lp=linprog(np.arange(len(co))*1e-5,A_eq=M,b_eq=y,bounds=(0,None),method='highs')
  if lp.x is not None:
   fq=[Fraction(z).limit_denominator(1000000)for z in lp.x];r=reduce(lcm,(z.denominator for z in fq),1);z=[int(x*r)for x in fq]
   if all(sum(int(M[i,j])*z[j]for j in range(len(z)))==r*int(y[i])for i in range(len(y)))and r<100000000:
    dd={''.join(map(str,B[j])):n for ids,n in zip(co,z)if n for j in ids};out(dd,g,r,f,'rational-positive');break
 for r in range(2,o.maxmultiple+1):
  if (f.with_name(f.stem+f'_posx{r}.json')).exists():yes=True;break
  for count,co,sizes,M,y in groups:
   h=int(sum(v))*r;lo=y*r;mr=milp(np.zeros(len(co)),bounds=Bounds(0,h//sizes),integrality=np.ones(len(co)),constraints=LinearConstraint(csc_matrix(M),lo,lo),options={'time_limit':o.limit,'mip_rel_gap':0.,'threads':1})
   if mr.x is None:continue
   z=np.rint(mr.x).astype(int);dd={''.join(map(str,B[j])):int(n)for inds,n in zip(co,z)if n for j in inds};out(dd,g,r,f,'integer-multiple');yes=True;break
  if yes:break
 print('checked signed vector',f.name,int(sum(v)),len(G),'small multiple found',yes,flush=True)
