"""Edge-scaling equalities for arbitrary Minkowski summands, without group invariance of summands."""
from refined_cnf import *
from reflection_search import vs,fs,F
from left_fiber import ref
from construct_ico import diff,add,U
def run():
 F0=[tuple(f)for f in fs];tri=[i for i,f in enumerate(F0)if len(f)==3];pen=[i for i,f in enumerate(F0)if len(f)==5];I={v:k for k,v in enumerate(tri)};G={}
 for p in pen:
  for t in tri:
   e=tuple(sorted(set(F0[p])&set(F0[t])))
   if len(e)==2:G[e]=(p,t)
 assert len(G)==60;A=[]
 for p in pen:
  f=F0[p];adj={i:[]for i in f}
  for(a,b),(h,t)in G.items():
   if h==p:adj[a].append(b);adj[b].append(a)
  assert all(len(x)==2 for x in adj.values());c=[min(f),min(adj[min(f)])]
  while len(c)<5:c.append(next(x for x in adj[c[-1]]if x!=c[-2]))
  assert set(c)==set(f);M=[[O]*20 for k in range(3)]
  for i,j in zip(c,c[1:]+c[:1]):
   v=diff(vs[j],vs[i]);qid=I[G[tuple(sorted((i,j)))][1]]
   for k in range(3):M[k][qid]=add(M[k][qid],v[k])
  A+=M
 piv,re=ref(A);print('regular window P',len(A),'edge-equations for',len(tri),'triangle variables','rank',len(piv),'Minkowski linear dimension',20-len(piv),'free indices',[i for i in range(20)if i not in piv],flush=True)
 return F0,tri,pen,G,A,piv,re
if __name__=='__main__':run()
