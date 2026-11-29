"""Expand the exactly enumerated 14-true-cut four-dimensional 16-plane graph class, and retrieve every possible pair of original noncut traces by sevenfold row intersections. Coordinates are 5 distinct block labels; no noncut maximalization is assumed."""
from four15_real_templates import E,V,C,F
import numpy as np,itertools,sys
from pathlib import Path
from collections import Counter
def allq(cat):
 O=[h for h in F if h and h.bit_count()<8];vv=np.array(V);I=np.array([[(h>>s)&1 for s in V]for h in O],dtype=np.uint8);I2=I[:,None,:]+I[None,:,:];pc=list(itertools.permutations(range(5)));perm=[]
 for p in pc:
  ip=[min((x:=sum(1<<p[i]for i in range(5)if s>>i&1)),31^x)for s in range(16)]
  perm.append({h:sum(1<<ip[s]for s in V if h>>s&1)for h in F})
 fixed=Counter([C[E.index((0,1))],C[E.index((1,2))]]);ans=set();graph=set();total=0;his=[];cc=0
 for row in Path(cat).read_text().splitlines():
  c,g,orb,ok,*other=map(int,row.split())
  if c!=14 or not ok:continue
  cc+=1;gg=[h for j,h in enumerate(C)for n in range((g>>(2*j))&3)];nn=np.array([max(0,7-sum((h>>s)&1 for h in gg))for s in V]);A,B=np.nonzero(np.all(I2>=nn,axis=2));AB=[(O[a],O[b])for a,b in zip(A,B)if a<=b];assert AB;total+=orb*len(AB);his.append((orb,len(AB)))
  for p in perm:
   w=Counter(p[s]for s in gg)
   if any(w[s]<n for s,n in fixed.items()):continue
   w.subtract(fixed);u=tuple(sorted(s for s,n in w.items()for j in range(n)));assert len(u)==12;graph.add(u)
   for a,b in AB:ans.add(u+tuple(sorted((p[a],p[b]))))
 assert cc==13;print('all 14-cut graphs',sum(z for z,c in his),'labelled complete covers',total,'fixed two edge templates',len(ans),'cut multisets',len(graph),'hist',his,flush=True);return sorted(ans)
if __name__=='__main__':
 U=allq(sys.argv[1]);np.save(sys.argv[2],np.array(U,dtype=np.uint16))
