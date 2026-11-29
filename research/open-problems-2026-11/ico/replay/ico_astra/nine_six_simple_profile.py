from pathlib import Path
from collections import Counter,defaultdict
from itertools import combinations
from fractions import Fraction
O=Path('/tmp/ico9sixpure');h=Path(__file__).resolve().parent
def allrows():
 tr=list(combinations(range(9),3));R={}
 for i,l in enumerate((O/'rankcharts.dat').open()):
  q=list(map(int,l.split()));sf={frozenset(t)for t,v in zip(tr,q[2:])if not v};R[i]=sf
 for l in (O/'reduced.dat').open():
  q=l.split();i,idx,_,z=map(int,q[:4]);w=q[4];geom=R[idx]
  if any(len(a&b)>1 for a,b in combinations(geom,2)):continue
  sl=list(j//2 for j,s in enumerate(w)for _ in range(ord(s)-97));dup=[j for j in range(9)if sl.count(j)==2];sup=[{sl[j]for j in range(11)if m>>j&1}for m in map(int,q[7:])if m.bit_count()<4];n=Counter(frozenset(t)for t in sup);T=tuple(sorted(n.values()));yield i,idx,geom,dup,n,T
if __name__=='__main__':
 C=Counter();z=Counter()
 for i,x,g,d,n,T in allrows():C[T]+=1
 print(C);print('n',sum(C.values()))
