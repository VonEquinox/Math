from verify_odd_smith import *
from itertools import product
from collections import Counter
from fractions import Fraction as F

def check(q):
 r=q//2;t=r.bit_count()-1;ks=elems(r);K=comb(q,2);M=2**(q-2);delta=3 if r%2 else 2 if r%4==0 else 1;d=K+2-max(0,delta-t);A=matrix(q,q);sfs=local(A,2,7);assert sum(k*n for k,n in sfs.items())==t*(M-1)+d;print('q',q,'index v2',t*(M-1)+d,'direct full geometric 2-Smith',sfs,flush=True)
 if q==6:
  E=list(combinations(range(q),2));es=[[i for i,e in enumerate(E)if j in e]for j in range(q)];edges=[(1<<i)|(1<<j)for i,j in E];vs=[s for s in range(1,1<<(q-1))if s.bit_count()%2==0];good={};H=[[]for _ in range(1<<q)]
  for z in range(1<<K):
   a=0
   for j,v in enumerate(edges):
    if z>>j&1:a^=v
   H[a].append(z)
  hist=Counter();hits=0
  for a in range(4):
   for bt in range(1<<q):
    b=[bt>>i&1 for i in range(q)];B=sum(b)
    if ((r-1)*a+B)%2:continue
    S=[((r-1)*a+B)//2+(r-2)*v for v in b];par=sum((v%2)<<i for i,v in enumerate(S))
    for z in H[par]:
     # Numerator eight: (di+dj+h_bit)/2 = (a+2(bi+bj)+4h)/8.
     y=tuple((a+2*(b[i]+b[j])+4*(z>>k&1))%8 for k,(i,j)in enumerate(E));assert y not in good;good[y]=True;hist[sum(y)%8]+=1
     if hits%101==0:assert all(sum(v for v,e in zip(y,edges)if (e&s).bit_count()==1)%8==0 for s in vs)
     hits+=1
  assert len(good)==2**(K+2)and len(hist)==2**delta and len(set(hist.values()))==1;print('q6 actual distinct even-cut fractional graph designs',len(good),'grade residue distribution',hist)
if __name__=='__main__':
 for q in ([6,8,10,12]if '--q12'in sys.argv else [6,8,10]):check(q)
 print('PASS lattice-index and graphic mass images.')
