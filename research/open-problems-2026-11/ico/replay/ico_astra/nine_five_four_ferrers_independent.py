"""Independent continuous-domain (5,4)-only check, no global 8/9-projective-point extension enumeration required."""
from itertools import combinations,combinations_with_replacement,permutations,product
from pathlib import Path
from collections import Counter
h=Path(__file__).resolve().parent;D=h/'nine_two_rich';T=list(combinations(range(9),3));ix={t:i for i,t in enumerate(T)};S={p:(ix[tuple(sorted(p))],(-1)**sum(p[a]>p[b]for a in range(3)for b in range(a+1,3)))for p in permutations(range(9),3)}
def det(a,b,c):return sum(a[k]*(b[(k+1)%3]*c[(k+2)%3]-b[(k+2)%3]*c[(k+1)%3])for k in range(3))
def group(q):
 L={}
 for z,t in zip(q,T):
  if not z:
   for p in combinations(t,2):L[p]=L.get(p,0)|sum(1<<j for j in t)
 M=sorted(set(L.values()),key=int.bit_count)
 if [a.bit_count()for a in M]!=[4,5]:return None
 return [[j for j in range(9)if (M[0]>>j&1)+2*(M[1]>>j&1)==g]for g in (0,1,2,3)]
def compat(c,a,G):
 # c standard indices: left4, right3, outsider, center.
 for p,q in product(permutations(G[2]),permutations(G[1])):
  V=[*p,*q,*G[0],*G[3]];bs={};ok=True
  for C,tri in zip(c,T):
   J,eps=S[tuple(V[k]for k in tri)];U=a[J]*eps
   if bool(U)!=bool(C):ok=False;break
   if not U:continue
   eq=(sum(1<<i for i in tri)<<1)|int(C!=U)
   while eq>=2:
    k=eq.bit_length()
    if k in bs:eq^=bs[k]
    else:bs[k]=eq;break
   if eq==1:ok=False;break
  if ok:return True
 return False
def go():
 ds={}
 for l in(D/'charts.dat').open():
  v=list(map(int,l.split()));g=group(v[4:])
  if g:ds[v[0]]=(v[4:],g)
 assert len(ds)==19;seen=set();rows=0
 for M in combinations_with_replacement(range(4),4):
  Y=[(9*j*j+15*j,0,1) for j in range(3)];X=[(-(Y[k-1][0]+6)+i if k else 10+i,1,0)for i,k in enumerate(M[::-1])]
  P=X+Y+[(0,-1,-1),(1,0,0)];c=[(v>0)-(v<0)for t in T for v in [det(*(P[k]for k in t))]];match=[i for i,(a,G)in ds.items()if compat(c,a,G)];assert len(match)==1 and group(c);seen.add(match[0]);rows+=1
 assert rows==35 and seen==set(ds)
 print('PASS standalone 5+4 native-intersected two-rich multiplicities: 35 real Ferrers charts exactly the same 19 fully signed chart classes, independently finding each actual permutation and solving a binary reorientation system per rank-three minor.')
if __name__=='__main__':go()
