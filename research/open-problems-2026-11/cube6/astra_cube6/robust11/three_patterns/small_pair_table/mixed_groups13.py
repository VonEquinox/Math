"""Constructive search over genuine subgroup orbits, including all real nonunit orbits compatible with harmonic budget. Lower claims do not use this MILP."""
from pathlib import Path
from itertools import combinations,permutations
from collections import Counter
import sys,json,numpy as np,random,warnings
from scipy.optimize import milp,LinearConstraint,Bounds
warnings.filterwarnings('ignore')
P=Path(__file__).resolve().parent;out=P.parent/'positive_real_spectrum';k=int(sys.argv[1]);r=int(sys.argv[2]);cap=float(sys.argv[3]);strict=int(sys.argv[4]);R=60*r-145*k;V=[s for s in range(1,64)if s!=3];ss=[1,2,4,8,16,32,63];groups=json.loads((P/'marked-groups.json').read_text());struct=set()
for line in Path(sys.argv[5]).read_text().splitlines():
 z=list(map(int,line.split()));d=z[0];cs=tuple(sorted(z[1:7]+[2*d-sum(z[1:7])]))
 struct.add((d,cs))
C=[];md=np.array([[(s>>i)&1 for i in range(7)]for s in range(64)],int);dmd=np.array([10 if s in ss else 2 if min(s.bit_count(),7-s.bit_count())==2 else 1 for s in range(64)]);dmd[0]=0
for d,c in sorted(struct):
 w=(md@c==d);loss=60-w@dmd
 if loss>R:continue
 for t in set(permutations(c)):
  if (not strict or sum(t[:2])!=d):C.append((d,t,loss))
C.sort(key=lambda v:(v[2],v[0],v[1]));nbasis=sum(not c[2] for c in C);print('native rows by loss',len(C),nbasis,flush=True)
index={(d,c):j for j,(d,c,w) in enumerate(C)};B=(md@np.array([c for d,c,l in C]).T==np.array([d for d,c,l in C],int)).astype(np.int8);X=np.array([l for d,c,l in C]);rng=random.Random(15231)
def im(s,g):
 u=sum(1<<g[j]for j in range(6)if s>>j&1);return min(u,127^u)
def save(O,v,gi):
 R0=[(C[t][0],C[t][1])for g,n in zip(O,v)for _ in range(n)for t in g];y=[sum(sum(c[j]for j in range(6)if s>>j&1)==d for d,c in R0)for s in range(64)];assert len(R0)==r and y[0]==0 and(not strict or not y[3])and min(y[j]for j in V)>=k;fn=out/f'{"free"if y[3]else"strict"}-k{k}-m{r}.json';fn.write_text(json.dumps(dict(k=k,m=r,actual_h=y[3],planes=R0,hits=y,group=f'all real, group {gi}'),separators=(',',':')));print('TRUE',k,r,y[3],gi,Counter(y[j]for j in V),flush=True);sys.exit()
for gi in (list(map(int,sys.argv[6].split(',')))if len(sys.argv)>6 else list(range(1,56))):
 if(out/f'strict-k{k}-m{r}.json').exists()or(not strict and(out/f'free-k{k}-m{r}.json').exists()):sys.exit()
 G=groups[gi];O=[];seen=set()
 for t,(d,c,l)in enumerate(C):
  if t in seen:continue
  o={index[d,tuple(c[j]for j in g)]for g in G};seen.update(o)
  if len(o)<=r and l*len(o)<=R:O.append(sorted(o))
 pr=[];see=set()
 for v in V:
  if v in see:continue
  pr.append(v);see.update(im(v,g)for g in G)
 W=np.array([B[:,o].sum(1)for o in O],dtype=np.int64).T;L=np.array([len(o)for o in O]);loss=np.array([X[o].sum()for o in O]);cheap=np.array([all(X[t]==0 for t in o)for o in O],int)
 T0=np.vstack((W[pr],L,W[3],W[ss].sum(0),loss+2*W[3]+10*W[ss].sum(0),loss))
 def hyp(h=-1,S=-1,non=-1,ct=0,lower=-1,upper=-1):
  lb=[k]*len(pr)+[r,max(h,0),7*k+max(S,0),70*k,max(0,lower)];ub=[r]*len(pr)+[r,0 if strict else h if h>=0 else k-1,7*k+(S if S>=0 else R//10),R+70*k,upper if upper>=0 else R]
  if strict and h>0 or any(l>u for l,u in zip(lb,ub)):return
  T=T0;of=np.array([rng.random()*1e-7 for o in O]);fm=milp(of,integrality=np.ones(len(O)),bounds=Bounds(0,r//L),constraints=LinearConstraint(T,lb,ub),options={'threads':1,'time_limit':cap,'mip_rel_gap':0,'mip_heuristic_effort':.4})
  if fm.x is not None:save(O,np.rint(fm.x).astype(int),gi)
  return fm.status
 st=hyp();print('group',gi,len(G),'atoms',len(O),'pure',sum(cheap),'root',st,flush=True)
 if st!=2 and gi in(49,47,48,50,43,40):
  for h,S in [(0,0),(2,0),(1,0),(4,0),(3,1),(5,0),(1,1),(0,1),(0,2),(6,1),(4,1),(3,0)]:
   hyp(h,S,lower=0,upper=0)
