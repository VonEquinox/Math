"""Independent, direct {-1,0,+1}^t check of each proposed affine-independence witness, no rank solver."""
from mid_radon import *
from itertools import product
from hashlib import sha256
def verifyone(r,side,wit):
 P=[road,vc][side];L=[row(b)for b in r] if not side else r;axes=[i for i in range(len(P))if wit>>i&1];allow={i:sum(1<<k for k,v in enumerate(L)if any(v>>j&1 for j in P[i]))for i in axes};axis={h:i for i in axes for h in P[i]};obs={i:set()for i in axes};rows=[row(b)for b in r]
 for (i,j) in E:
  q=(i,j)[side]
  if q in axis:
   z=sum(1<<l for l,(a,b)in enumerate(zip(rows,r)) if a>>i&1 and b>>j&1);assert z;obs[axis[q]].add(z)
 def U(I):
  v=0
  for i in I:v|=allow[i]
  return v
 def away(I,op):return any(not(h&op)for i in I for h in obs[i])
 n=0
 for signs in product((-1,0,1),repeat=len(axes)):
  if signs[0]==-1:continue # the opposite sign assignment checks the same partition; zero-leading duplicates harmless
  left={i for i,s in zip(axes,signs)if s==1};right={i for i,s in zip(axes,signs)if s==-1}
  if not left or not right:continue
  assert away(left,U(right))or away(right,U(left)),(r,side,axes,left,right);n+=1
 return n
def all(files):
 exe='/tmp/ico_radon';ch=sp.Popen([exe],stdin=sp.PIPE,stdout=sp.PIPE,text=True,bufsize=1)
 for file in files:
  sol=get_components(Path(file),850);z=0;ss=0;hh=sha256()
  for r in sorted(sol):
   ans=rank_r(r,ch);a,b=[n for n,t in ans];assert a+b>9
   for side,(n,wit)in enumerate(ans):assert wit.bit_count()==n;z+=verifyone(r,side,wit)
   ss+=1;hh.update(repr((r,ans)).encode())
  print('independent direct signed-partition checks',Path(file).name,'states',ss,'verified sign cases',z,'hash',hh.hexdigest(),flush=True)
 ch.stdin.close();ch.wait()
if __name__=='__main__':all(sys.argv[1:])
