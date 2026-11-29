"""Transfer cost vectors between two actual augmented graphs. This is only candidate generation: physical support cap must be *recomputed* in the destination graph. Align as many real edges as possible, keeping one explicit representative per pair of graph actions."""
import itertools,sys,numpy as np
from pathlib import Path
E=list(itertools.combinations(range(8),2));F=list(itertools.combinations(range(5),2))
def go(g,h,src,out,limit=3):
 A=[e for j,e in enumerate(E)if g>>j&1];B=[e for j,e in enumerate(E)if h>>j&1];L=list(itertools.permutations(range(8)));dst=[p for p in L if {tuple(sorted((p[i],p[j])))for i,j in B}==set(B)];srcaut=[p for p in L if {tuple(sorted((p[i],p[j])))for i,j in A}==set(A)];mp={}
 best=max(len({tuple(sorted((p[i],p[j])))for i,j in A}&set(B)) for p in L)
 for p in L:
  aa=[tuple(sorted((p[i],p[j])))for i,j in A];score=len(set(aa)&set(B))
  if score<best:continue
  key=min(tuple(sorted(tuple(sorted((q[i],q[j])))for i,j in aa))for q in dst)
  if key not in mp:mp[key]=p
  if sum(p[i]==i for i in range(8))>sum(mp[key][i]==i for i in range(8)):mp[key]=p
 ds=np.loadtxt(src,dtype='i4',skiprows=1);cand=[]
 for p in sorted(mp.values(),key=lambda p:-sum(p[i]==i for i in range(8)))[:limit]:
  ed=[tuple(sorted((p[i],p[j])))for i,j in A];m={i:B.index(q)for i,q in enumerate(ed)if q in B};a=sorted(set(range(5))-set(m));b=sorted(set(range(5))-set(m.values()));m.update(zip(a,b));pt=[]
  for s in range(1,128):
   u=sum(1<<p[i]for i in range(7)if s>>i&1);pt.append(min(u,u^255)-1)
  seq=pt+[127+F.index(tuple(sorted((m[i],m[j]))))for i,j in F];cand.extend(ds[:,np.argsort(seq)].tolist())
 cs=sorted(set(map(tuple,cand)));Path(out).write_text(str(len(cs))+'\n'+''.join(' '.join(map(str,x))+'\n'for x in cs));print('destination candidate relabels',len(mp),'used',min(limit,len(mp)),'prices',len(cs),flush=True)
if __name__=='__main__':go(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3],sys.argv[4],int(sys.argv[5])if len(sys.argv)>5 else 3)
