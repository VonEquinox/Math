"""Input enumerates all physical single- and double-trigger source rows and the automorphisms of the entire fixed true-cut graph; does not assume symmetry of a cover."""
from pathlib import Path
from seven19_trigger_sources import gen,E
from seven19_eight_response import canonical_maps
from seven19_backbone_local import parts,faces
import numpy as np,sys
def go(path,g,left,cache=None):
 p=Path(path);p.mkdir(parents=True,exist_ok=True);edges=[q for i,q in enumerate(E)if g>>i&1];old,R=gen(edges);H=sorted(R);A=canonical_maps(edges,H);slices=[[min((x:=sum(b[i]for i in range(3)if s>>i&1)),255^x)-1 for s in range(1,8)]for b in parts(4)];s={0};f=faces();qs=[sum((left+1)**j for j in range(7)if M>>j&1)for M in f]
 if cache is not None and Path(cache).is_file():
  import os
  ref=Path(cache);assert ref.stat().st_size==(left+1)**7;os.link(ref,p/'qsub')
 else:
  for _ in range(left):s={a+b for a in s for b in qs}
  y=np.zeros((left+1)**7,'u1');y[list(s)]=1;v=y.reshape((left+1,)*7)
  for i in range(7):
   z=v.swapaxes(i,0)
   for k in range(left-1,-1,-1):z[k]|=z[k+1]
  y.tofile(p/'qsub')
  if cache is not None:
   import os
   os.link(p/'qsub',Path(cache))
 (p/'graph').write_text(str(g));(p/'left').write_text(str(left))
 with (p/'input').open('w')as f:
  print(g,left,len(H),len(A),*old,file=f)
  print(*[7-sum((s>>a^s>>b)&1 for a,b in edges)for s in range(1,128)],file=f)
  for h in H:print(h%(1<<64),h>>64,*R[h][0],file=f)
  for q in A:print(*q,file=f)
  for s in slices:print(*s,file=f)
if __name__=='__main__':go(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]))
