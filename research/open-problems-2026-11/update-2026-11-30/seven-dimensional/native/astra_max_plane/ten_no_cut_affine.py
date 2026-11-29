"""Construction on 11 cyclic labels for the cutless threshold. Optimization solely a source of witnesses."""
import sys,itertools,json,warnings
from pathlib import Path
from collections import Counter
import numpy as np
from scipy.optimize import milp,linprog,Bounds,LinearConstraint
warnings.filterwarnings('ignore')
P=Path(__file__).parent
def norms(n,s,pre=()):
 if n==1:yield pre+(1-s,);return
 for b in range(s+1):yield from norms(n-1,s-b,pre+(1-b,))
def run(g,q,secs):
 G={tuple((a*i+b)%11 for i in range(11))for a in g for b in range(11)};C=set(norms(11,9));C={v for v in C if sum(x!=0 for x in v)>2};O=[];rows=[];S=set(range(1,1024))
 while S:
  x=min(S);rows.append(x);S-={min(u:=sum(1<<w[i]for i in range(11)if x>>i&1),2047^u)for w in G}
 D=np.array([[s>>i&1 for i in range(11)]for s in rows],dtype='int16');A=[];R=[];T=[]
 while C:
  b=C.pop();W={tuple(b[i]for i in w)for w in G};C-=W;W=sorted(W);O.append(W[0]);R.append(len(W));T.append(tuple(sorted(b)));A.append((D@np.array(W,dtype='int16').T==1).sum(axis=1))
 A=np.array(A,dtype='int32').T;k=q*2520;M=q*7381;Y=np.array([k]*len(D)+[M],dtype=int);A=np.vstack([A,R]);r=np.array(R);rng=np.random.default_rng(1845+len(G)+q)
 print('build',len(G),A.shape,flush=True)
 # Remove orbit sizes incompatible with any optimum symmetrized target via exact-ish macro LP upper for each aggregated TYPE.
 ty=sorted(set(T));from eleven_mixed_min import parts,profile
 Q=np.array([[sum(sum(a[i]for i in u)==1 for u in itertools.combinations(range(11),s))for s in range(1,6)]for a in ty]).T
 from math import comb
 eq=k*np.array([comb(11,s)for s in range(1,6)]);lim={}
 for ii,t in enumerate(ty):
  cp=np.zeros(len(ty));cp[ii]=-1;z=linprog(cp,A_eq=Q,b_eq=eq,options=dict(threads=1));lim[t]=int(-z.fun+1e-6)
 U=np.array([lim[t]//int(rr)for t,rr in zip(T,R)]);I=np.flatnonzero(U>0);A=A[:,I];U=U[I];print('survive',len(I),flush=True)
 for att in range(3):
  z=milp(np.zeros(len(I)) if att==0 else rng.random(len(I)),integrality=np.ones(len(I)),bounds=Bounds(0,U),constraints=LinearConstraint(A,Y,Y),options=dict(time_limit=secs,threads=1,presolve=True,mip_rel_gap=1.,random_seed=132+att))
  if z.x is None:print('none',att,z.status,flush=True);continue
  x=np.rint(z.x).astype(int);assert np.all(A@x==Y)and min(x)>=0
  W=[(O[i],int(c))for i,c in zip(I,x)if c];f=P/'certificate_examples'/f'cutless10_k{k}_aff{len(G)}.json';f.write_text(json.dumps(dict(n=10,k=k,m=M,multipliers=g,orbits=W),separators=(',',':'))+'\n');print('YES',len(G),q,len(W),flush=True);return
if __name__=='__main__':run(list(map(int,sys.argv[1].split(','))),int(sys.argv[2]),int(sys.argv[3]))
