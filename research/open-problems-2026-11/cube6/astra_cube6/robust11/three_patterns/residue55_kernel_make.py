"""Find integral transformations by floating LLL proposals, but verify every matrix and the stored starting point natively."""
from pathlib import Path
p=Path(__file__).resolve().parent
exec((p/'residue11_many.py').read_text().split('Z=[];L=')[0])
from itertools import combinations
def mask(T):
 z=sum(1<<i for i in T);return z if z<64 else z^127
E=np.zeros(62,dtype=int)
for e in [(2,3),(0,2,3),(1,2,3),(4,5,6)]:E[V.index(mask(e))]+=1
K=int(__import__('sys').argv[1])if len(__import__('sys').argv)>1 else 55
for k in [K,K+60,K+120]:
 y=k+E;w=np.rint(iv@y[ids]).astype(int);v=w@A[:,:n];assert np.array_equal(M@v,y);mean=deck*(k/360);pos=mean.copy()
 for j in range(len(D)-1,-1,-1):v-=round((qr[j]@(v-mean))/P[j])*D[j]
 assert np.array_equal(M@v,y) and v.sum()==(29*k+11)//12
 path=p/f'five-kernel-{k}.dat'
 with path.open('w')as f:
  print(n,len(D),file=f);print(*v,file=f);print(*map(int,deck),file=f)
  for tr in D:print(*map(int,tr),file=f)
 print('native initial',k,int(v.min()),int(np.maximum(-v,0).sum()),int(np.max(abs(D))),flush=True)
