"""Targeted positive real cover with arbitrary fixed simple cut graph; solve only high-unit candidates and verify natively."""
from fractions import Fraction as F
from pathlib import Path
from itertools import combinations,permutations
from collections import Counter
import sys,numpy as np,json,random,warnings
from scipy.optimize import milp,linprog,Bounds,LinearConstraint
warnings.filterwarnings('ignore');P=Path(__file__).parent
Q=np.array([[(s>>i)&1 for i in range(8)]for s in range(1,128)],dtype=np.int8);edges=list(combinations(range(8),2));ca=np.array([[int(i in e)for i in range(8)]for e in edges]);cut=(Q@ca.T==1)
def make(h):
 L=[]
 for l in (P/'seven_augmented_orbits.tsv').read_text().splitlines()[1:]:
  d,v,c,w=l.split('\t');v=tuple(map(int,v.split()));d=int(d)
  if int(w)<h or sorted(v)==[0]*6+[1,1]:continue
  L.extend((d,u)for u in sorted(set(permutations(v))))
 A=(Q@np.array([v for d,v in L],dtype=np.int16).T==np.array([d for d,v in L]));return L,A.astype(np.uint8)
def go(g,k,m,L,A,sec,rng):
 fix=[j for j in range(28)if g>>j&1];t=m-len(fix);req=np.maximum(0,k-cut[:,fix].sum(axis=1));r=linprog(np.ones(A.shape[1]),A_ub=-A.astype(float),b_ub=-req,options=dict(threads=1));
 if not r.success or r.fun>t+1e-7:return 'lp'
 p=-r.ineqlin.marginals;score=p@A;J=np.flatnonzero(score>=r.fun-t+1-1e-6); B=np.vstack([A[:,J],np.ones(len(J))]);y=[*req,t];u=[np.inf]*127+[t];z=milp(rng.random(len(J))*.01,integrality=np.ones(len(J)),bounds=Bounds(0,t),constraints=LinearConstraint(B,y,u),options=dict(threads=1,time_limit=sec,mip_rel_gap=1.,random_seed=g%12345));
 if z.x is None:return f'{len(J)} {r.fun:.4f} {z.status}'
 x=np.rint(z.x).astype(int);assert np.all(B@x>=y)and x.sum()==t;C=[dict(den=1,mult=1,normal=ca[j,:7].tolist())for j in fix]+[dict(den=L[j][0],normal=list(L[j][1][:7]),mult=int(c))for j,c in zip(J,x)if c];V=[sum(a['mult']for a in C if sum(v for i,v in enumerate(a['normal'])if s>>i&1)==a['den'])for s in range(128)];assert V[0]==0 and min(V[1:])>=k;s=dict(k=k,m=m,n=7,g=g,planes=C);(P/'certificate_examples'/f'small7_k{k}_m{m}_unitfiber.json').write_text(json.dumps(s,separators=(',',':'))+'\n');print('YES',g,Counter(V[1:]),flush=True);return 'YES'
if __name__=='__main__':
 k,m,lo,hi,weight,sec,seed=map(int,sys.argv[1:8]);L,A=make(weight);V=[int(l.split()[0])for l in Path(sys.argv[8]).read_text().splitlines()if lo<=int(l.split()[1])<=hi];rng=np.random.default_rng(seed);rng.shuffle(V)
 for i,g in enumerate(V):
  z=go(g,k,m,L,A,sec,rng);print(i,g,z,flush=True)
  if z=='YES':break
