"""Fix an integral histogram of rectangle geometric orbits, never assume that labels are equivariant. Test actual orientations."""
from near_symmetric_support import *
import numpy as np
def form(out,strict0=False,fix=True):
 H=json.loads((here/'orbit_hist_feasible.json').read_text());rr=np.load(here/'rectangle_orbit_counts.npz')['reps'];F=[];nv=0;K=[];ident=[]
 def new():
  nonlocal nv;nv+=1;return nv
 def add(*u):
  if True in [v is True for v in u]:return
  F.append(tuple(v for v in u if v is not False))
 def neg(v):return not v if type(v)==bool else -v
 def atmost(v,t):
  # z means >=j in prefix of v; only need forward implications up to t+1.
  pre=[True]+[False]*(t+1)
  for w in v:
   cur=[True]+[new()for j in range(t+1)]
   for j in range(1,t+2):add(neg(pre[j]),cur[j]);add(neg(pre[j-1]),-w,cur[j])
   pre=cur
  add(-pre[-1])
 def exactly(v,t):
  # full two-way DP through t+1 instead of atmost(n-t)
  pre=[True]+[False]*(t+1)
  for w in v:
   cur=[True]+[new()for j in range(t+1)]
   for j in range(1,t+2):
    add(neg(pre[j]),cur[j]);add(neg(pre[j-1]),-w,cur[j]);add(-cur[j],pre[j],w);add(-cur[j],pre[j],pre[j-1])
   pre=cur
  add(pre[t]);add(-pre[t+1])
 for h,t in H:
  a,b,sz=map(int,rr[h]);S0=sorted({(action(i,a),action(j,b))for i,j in Gtab});assert len(S0)==sz
  ids=[new()for x in S0];K.extend(zip(ids,S0));ident.extend((h,q,v,r)for q,(v,r)in enumerate(zip(ids,S0)));exactly(ids,t)
  if fix and t==1:add(ids[0]);fix=False
 cover=[[q for q,(a,b)in K if a>>i&1 and b>>j&1]for i,j in E]
 for x in cover:add(*x)
 if strict0:
  # Lazy unsat test via strictly necessary subset of pair orbits for the preset rectangle catalogue only.
  from reflection_search import G
  pairs=[((0,1),(24,2)),((0,4),(1,6)),((0,4),(24,12)),((0,3),(8,10)),((0,4),(25,6)),((1,4),(27,6))]
  for x,y in sorted({tuple(sorted((ix[g[i],g[32+j]],ix[g[a],g[32+b]])))for (i,j),(a,b) in pairs for g in G}):
   u=sorted(set(cover[x])|set(cover[y]));# at least two; binary fullprefix for each split is optional (lists short)
   for p in range(len(u)):add(*(u[:p]+u[p+1:]))
 with open(out,'wb')as f:f.write(f'p cnf {nv} {len(F)}\n'.encode());f.writelines((' '.join(map(str,v))+' 0\n').encode()for v in F)
 print('patterns',H,'orient slots',len(K),'single hits min,max',min(map(len,cover)),max(map(len,cover)),'fix one singleton orbit representative','strict sample',strict0,'nvar,nclause',nv,len(F),flush=True);return ident
if __name__=='__main__':form(sys.argv[1],len(sys.argv)>2 and int(sys.argv[2]))
