"""Every 5-dimensional optimum containing a marked six-cycle must contain a genuine chord by FIVE17_CYCLE_CHORD_ZH. Turn this into a collection of simultaneous necessary capacities per parent graph, summarizing only by additive automorphism-orbit totals."""
from seven19_pair_template_graphs import get,F
from itertools import combinations
import numpy as np
class CycleChords:
 def __init__(self,g,aut):
  Y=get(g);left=set(Y);self.records=[];rhs=[]
  while left:
   e=next(iter(left));orb={tuple(sorted(tuple(sorted((p[i],p[j])))for i,j in e))for p in aut};left-=orb;grp=[]
   for k in sorted(orb):
    blocks,fx,avail=Y[k];deg=[sum((fx>>s)&1 for s,(a,b)in enumerate(F)if i in(a,b))for i in range(6)]
    # Six edges, degree two, connected; reject two disjoint triangles.
    if deg!=[2]*6:continue
    graph={i:set()for i in range(6)}
    for j,(a,b)in enumerate(F):
     if fx>>j&1:graph[a].add(b);graph[b].add(a)
    reach={0}
    for _ in range(6):reach.update(set.union(*(graph[i]for i in reach)))
    if len(reach)<6:continue
    assert not avail;grp.append((np.array([[i in s for s in blocks]for i in range(8)],dtype=np.int16),[(i,j)for l,(i,j)in enumerate(F)if not fx>>l&1],[(i,j)for l,(i,j)in enumerate(F)if not fx>>l&1 and not graph[i]&graph[j]]))
   if grp:self.records.append(grp);rhs.extend((len(grp),2*len(grp)))
  self.rhs=rhs
 def apply(self,V):
  Z=[]
  for group in self.records:
   cost=np.zeros(len(V),dtype=np.int16);extra=np.zeros(len(V),dtype=np.int16)
   for B,L,diam in group:
    a=V[:,1:]@B;d=V[:,:1];nz=np.count_nonzero(a,axis=1);p=a==d;ch=np.zeros(len(V),dtype=bool)
    for i,j in L:ch|=(p[:,i]&p[:,j])
    cut=(nz==2)&(p.sum(axis=1)==2);dd=np.zeros(len(V),dtype=bool)
    for i,j in diam:dd|=(p[:,i]&p[:,j])
    cost+=cut&ch;extra+=cut.astype(np.int16)+(cut&dd)
   Z.extend((cost,extra))
  return np.stack(Z,axis=1)if Z else np.empty((len(V),0),dtype=np.int16)
