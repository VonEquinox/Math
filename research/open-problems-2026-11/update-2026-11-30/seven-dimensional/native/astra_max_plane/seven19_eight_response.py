"""Physical classification of systems with just eight responding original noncuts in a 5-cut graph. Keep every concrete eight-row source set, then test exact six arbitrary remaining sheets on every genuine small cube. No conjugacy assumption on original solution."""
from pathlib import Path
from itertools import combinations,permutations
import numpy as np,sys
from seven19_trigger_sources import gen,E,E7
from seven19_backbone_local import parts,faces
def canonical_maps(gs,trace):
 lab=tuple(range(8));S=set(gs);D={h:i for i,h in enumerate(trace)};maps=[]
 for p in permutations(lab):
  if {tuple(sorted((p[a],p[b])))for a,b in gs}!=S:continue
  tr=[]
  for s in range(1,128):
   h=sum(1<<p[j]for j in range(7)if s>>j&1);tr.append(min(255^h,h))
  maps.append([D[sum(1<<tr[j]for j in range(127)if h>>(j+1)&1)]for h in trace])
 return maps
def sources(g,rank=8):
 assert rank==8
 gs=[e for i,e in enumerate(E)if g>>i&1];old,R=gen(gs);H=sorted(R);V=[R[h][0]for h in H];A=[j for j,v in enumerate(V)if sum(x>=0 for x in v)==2];sing=[[j for j,v in enumerate(V)if sum(x>=0 for x in v)==1 and v[e]>=0]for e in range(5)];tri=[sum(1<<E7.index(q)for q in combinations(t,2))for t in combinations(range(7),3)];maps=canonical_maps(gs,H);family=set();raw=0;ls=[]
 for d in (7,8):
  for sub in combinations(A,d):
   mask=old.copy();feas=True
   for j in sub:
    for i,v in enumerate(V[j]):
     if v<0:continue
     if mask[i]>>v&1:feas=False;break
     mask[i]|=1<<v
    if not feas:break
   if not feas or any(x&t==t for x in mask for t in tri):continue
   rest=[i for i,x in enumerate(mask)if x.bit_count()<7]
   if d==8 and rest or d==7 and (len(rest)!=1 or mask[rest[0]].bit_count()!=6):continue
   if d==8:sups=[sub]
   else:
    e=rest[0];sups=[]
    for j in sing[e]:
     bit=1<<V[j][e]
     if mask[e]&bit or any((mask[e]|bit)&t==t for t in tri):continue
     sups.append(sub+(j,))
   for z in sups:
    raw+=1;key=tuple(sorted(z))
    if key in family:continue
    orb={tuple(sorted(t[j]for j in z))for t in maps};family|=orb;ls.append(min(orb))
 pts=range(1,128);D=np.asarray([7-sum((s>>a^s>>b)&1 for a,b in gs)for s in pts],dtype=np.int8);X=np.asarray([[h>>s&1 for s in pts]for h in H],dtype=np.int8)
 print('native graph',g,'genuine cut edges',gs,'8-trigger full source sets',raw,'automorphism order',len(maps),'orbits',len(ls),flush=True);assert raw==len(family)
 return sorted(ls),np.asarray(H,dtype=object),X,D,gs
def make(dir,gs):
 p=Path(dir);p.mkdir(exist_ok=True,parents=True);ff=faces();cf=[sum(7**j for j in range(7)if m>>j&1)for m in ff];s={0}
 for i in range(6):s={a+b for a in s for b in cf}
 u=np.zeros(7**7,dtype=np.uint8);u[list(s)]=1;v=u.reshape((7,)*7)
 for i in range(7):
  x=v.swapaxes(i,0)
  for t in range(5,-1,-1):x[t]|=x[t+1]
 three=np.array([[min((s:=sum(q[i]for i in range(3)if z>>i&1)),255^s)-1 for z in range(1,8)]for q in parts(4)]);power=np.array([7**i for i in range(7)])
 print('verified six-sheet genuine 3D demand profiles',u.sum(),flush=True)
 for gid in gs:
  keys,H,X,D,graph=sources(int(gid));cds=[sum(1<<j for j,(u,v)in enumerate(E)if e==(u,v))for e in graph];surv=[];survkey=[]
  for row in keys:
   req=np.maximum(0,D-X[list(row)].sum(axis=0));z=req.max()
   if z>6 or not np.all(u[req[three]@power]):continue
   surv.append(req);survkey.append(row)
  arr=np.asarray(surv,dtype=np.int8).reshape(-1,127);arr.tofile(p/(str(gid)+'.need'));np.asarray(survkey,dtype='<i4').tofile(p/(str(gid)+'.key'));(p/(str(gid)+'.sources')).write_text('\n'.join(map(hex,H))+'\n');print('ALL 1701 three-dimensional sections',gid,len(keys),'to',len(surv),flush=True)
if __name__=='__main__':make(sys.argv[1],sys.argv[2:])
