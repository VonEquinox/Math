"""Search only. Every asserted affirmative is checked independently on 64 points; timeout and finding none in a symmetry class do not produce lower bounds."""
from pathlib import Path
from itertools import combinations_with_replacement
from scipy.optimize import milp,LinearConstraint,Bounds
import numpy as np,json,random,sys,warnings
warnings.filterwarnings('ignore');p=Path(__file__).resolve().parent;r=p.parent;out=r/'positive_real_spectrum';k,m=map(int,sys.argv[1:3]);sec=float(sys.argv[3]);rnd=random.Random(int(sys.argv[4]));strict=bool(int(sys.argv[5]))
C=sorted(tuple(1-z.count(i)for i in range(7))for z in combinations_with_replacement(range(7),5));bits=np.array([[(s>>j)&1 for j in range(6)]for s in range(64)],int);M=(bits@np.array(C)[:,:6].T==1).astype(int);V=[s for s in range(1,64)if s!=3];ss=[1,2,4,8,16,32,63];groups=json.loads((p/'marked-groups.json').read_text());perm={u:i for i,u in enumerate(C)};P0=np.array([5,13,19] if False else[0]);FN=out/f'{"strict"if strict else"free"}-k{k}-m{m}.json'
def move(s,g):
 t=sum(1<<g[j]for j in range(7)if s>>j&1);return min(t,127^t)
def save(O,Z,nm):
 R=[(1,C[j])for t,g in zip(Z,O)for rep in range(t)for j in g];hits=[sum(sum(c[i]for i in range(6)if s>>i&1)==1 for d,c in R)for s in range(64)];assert len(R)==m and min(hits[j]for j in V)>=k and hits[0]==0 and(not strict or not hits[3]);fn=out/f'{"strict"if hits[3]==0 else"free"}-k{k}-m{m}.json';fn.write_text(json.dumps(dict(k=k,m=m,actual_h=hits[3],planes=R,hits=hits,group=nm),separators=(',',':')));print('TRUE',fn,nm,hits[3],flush=True);sys.exit()
for phase in (0,1,2,3):
 gg=[(i,g)for i,g in enumerate(groups)if 2<=len(g)<=120];rnd.shuffle(gg);gg.sort(key=lambda e:-min(15,len(e[1])))
 for idx,g in gg:
  if FN.exists()or(not strict and(out/f'strict-k{k}-m{m}.json').exists()):sys.exit()
  used=set();O=[];pv=[]
  for i,c in enumerate(C):
   if i in used:continue
   A=sorted(set(perm[tuple(c[v]for v in h)]for h in g));used.update(A)
   if len(A)<=m and(not strict or not M[3,A].any()):O.append(A)
  used.clear()
  for s in V:
   if s in used:continue
   used.update(move(s,h)for h in g);pv.append(s)
  W=np.stack([M[:,A].sum(1)for A in O],axis=1);z=np.array([len(a)for a in O]);Z=W[pv];T=np.vstack((Z,z,W[3],W[ss].sum(0)));lo=[k]*len(pv)+[m,0,7*k];up=[m]*len(pv)+[m,0 if strict else k-1,7*k+(60*m-145*k)//10];h=rrS=None
  if phase>=1:
   rrS=rnd.choice([0,0,0,1,1,2]);ls=min(rrS,(60*m-145*k)//10);lo[-1]=up[-1]=7*k+ls
  if phase>=2 and not strict:
   h=rnd.randrange(1,min(k,(60*m-145*k-10*ls)//2+1));lo[-2]=up[-2]=h
  opt=milp(np.array([rnd.random()*1e-8 for _ in O]),integrality=np.ones(len(O)),bounds=Bounds(0,m//z),constraints=LinearConstraint(T,lo,up),options={'threads':1,'time_limit':sec,'mip_rel_gap':0.0})
  if opt.x is not None:save(O,np.rint(opt.x).astype(int),f'all subgroups class {idx} order {len(g)} S {rrS} h {h}')
  if idx%20==0:print('phase',phase,'group',idx,len(g),flush=True)
