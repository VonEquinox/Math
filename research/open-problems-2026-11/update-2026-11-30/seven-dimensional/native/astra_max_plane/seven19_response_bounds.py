from pathlib import Path
from seven19_backbone_local import faces
import numpy as np,sys
def make(r):
 r=Path(r);r.mkdir(exist_ok=True,parents=True)
 for L in range(2,8):
  f=faces();qs=[sum((L+1)**j for j in range(7)if a>>j&1)for a in f];s={0}
  for _ in range(L):s={a+b for a in s for b in qs}
  arr=np.zeros((L+1)**7,'u1');arr[list(s)]=1;x=arr.reshape((L+1,)*7)
  for j in range(7):
   u=x.swapaxes(j,0)
   for i in range(L-1,-1,-1):u[i]|=u[i+1]
  arr.tofile(r/f'q{L}');print(L,int(arr.sum()),flush=True)
if __name__=='__main__':make(sys.argv[1])
