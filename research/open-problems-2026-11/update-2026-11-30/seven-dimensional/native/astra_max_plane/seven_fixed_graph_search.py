"""Positive-only 17-plane refinements. Float LP pricing is a heuristic; only native witnesses are reportable."""
import numpy as np,sys,json,warnings
from scipy.optimize import linprog,milp,Bounds,LinearConstraint
from collections import Counter
from pathlib import Path
warnings.filterwarnings('ignore')
P=Path(__file__).parent;A=[];O=[]
for l in (P/'seven_ls_pool.tsv').read_text().splitlines():
 m,n,d,*a=map(int,l.split());Z=m+n*(1<<64)
 if Z.bit_count()==64:continue
 A.append([((Z>>j)&1)for j in range(1,128)]);O.append((d,a))
A=np.array(A).T
def go(f,mv,sec,rng):
 J=[tuple(map(int,l.split()[1:]))for l in Path(f).read_text().splitlines()[1:]]
 G=[a for a in J if a.count(1)==2 and a.count(0)==6]
 if mv:
  gid=(rng.integers(len(G)));G.pop(gid)
  if mv==2:
   while True:
    v=np.zeros(8,dtype=int);v[rng.choice(8,2,replace=False)]=1;v=tuple(map(int,v))
    if v not in G:G.append(v);break
 graph=sorted(G);d=np.array([6-sum(sum(x for i,x in enumerate(a[:7])if s>>i&1)==1 for a in G)for s in range(1,128)]);t=17-len(G)
 r=linprog(np.ones(len(O)),A_ub=-A,b_ub=-d,options=dict(threads=1));l=r.fun
 if l>t+1e-5: return 'lp'
 W=np.flatnonzero(A.T@(-r.ineqlin.marginals)>1-(t-l)-1e-7);B=np.vstack([A[:,W],np.ones(len(W))]);z=milp(np.zeros(len(W)),integrality=np.ones(len(W)),bounds=Bounds(0,t),constraints=LinearConstraint(B,list(d)+[t],[np.inf]*127+[t]),options=dict(time_limit=sec,threads=1,mip_rel_gap=1.))
 if z.x is None:return z.status
 x=np.rint(z.x).astype(int);assert (A[:,W]@x>=d).all()and sum(x)==t
 C=[dict(den=1,normal=a[:7],mult=1)for a in G]+[dict(den=O[j][0],normal=O[j][1][:7],mult=int(u))for j,u in zip(W,x)if u]
 H=[sum(r['mult']for r in C if sum(v for i,v in enumerate(r['normal'])if s>>i&1)==r['den'])for s in range(128)];assert H[0]==0 and min(H[1:])>=6
 (P/'certificate_examples'/'small7_k6_m17_fixedgraph.json').write_text(json.dumps(dict(k=6,m=17,n=7,planes=C),separators=(',',':'))+'\n');print('YES 17/6',flush=True);return 'YES'
if __name__=='__main__':
 rng=np.random.default_rng(int(sys.argv[2]));print('base',go(sys.argv[1],0,15,rng),flush=True)
 for it in range(40):
  st=go(sys.argv[1],1+(it%2),4,rng)
  if st=='YES':break
