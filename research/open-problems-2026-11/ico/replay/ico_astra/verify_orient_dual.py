"""Independent certificate replay: rebuild all rectangles as rotated row/column masks and recompute each demand and each per-type maximum."""
from refined_cnf import load,sign,mul,sub,here
from reflection_search import G
from pathlib import Path
import json,numpy as np,sys
def verify(p):
 d=json.loads(Path(p).read_text());S=load(False);H=d['histogram'];R=np.load(here/'rectangle_orbit_counts.npz')['reps'];fid,base=d['fixed'];W=d['weights'];known={};sf=0
 for k,(q,w)in enumerate(W):
  assert isinstance(w,int)and w>0;assert len(q)in(1,2) and all(S[i][j]!=(0,0)for i,j in q)
  if len(q)==2:
   (i,j),(a,b)=q;assert sign(sub(mul(S[i][j],S[a][b]),mul(S[i][b],S[a][j])))>0
 d0=sum(len(q)*w for q,w in W)
 def val(a,b):return sum(w for q,w in W if any((a>>i)&(b>>j)&1 for i,j in q))
 maxsum=0;caps=[]
 for k,t in H:
  a,b,sz=map(int,R[k]);rects=set()
  for g in G:
   c=sum(1<<g[i]for i in range(32)if a>>i&1);v=sum(1<<g[32+j]for j in range(30)if b>>j&1);rects.add((c,v))
  assert len(rects)==sz
  if k==fid:
   assert t==1 and tuple(base)in rects;sf=val(*base);continue
  m=max(val(c,b)for c,b in rects);caps.append(m);maxsum+=m*t
 assert caps==d['other_caps']and maxsum==d['capacity']and d0-sf==d['demand']and d0-sf>maxsum
 print('VERIFIED all exact orientations over 7 types; demand',d0,'fixed contribution',sf,'residual',d0-sf,'maximal other summed capacities',maxsum,'gap',d0-sf-maxsum,'weighted rows',len(W),flush=True)
if __name__=='__main__':verify(sys.argv[1] if len(sys.argv)>1 else here/'orient_dual_proof.json')
