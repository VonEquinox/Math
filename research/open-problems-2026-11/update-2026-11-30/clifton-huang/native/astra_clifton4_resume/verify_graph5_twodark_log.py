from collections import Counter
from functools import reduce
from operator import xor
from pathlib import Path
import sys
D=Counter();alive=Counter();triple=0;blocks=[]
P,Q=15,63
for line in Path(sys.argv[1]).read_text().splitlines():
 a=line.split()
 if a[0]=="BLOCK":
  i,n=map(int,a[1:3]);B=[int(v,16)for v in a[3:]]
  assert i==len(blocks) and len(B)==7
  blocks.append((i,n))
  continue
 assert a[0]=="group"
 p=a.index("/")
 I=tuple(int(x,16)for x in a[2:p]);J=tuple(int(x,16)for x in a[p+1:-6])
 F,G=reduce(xor,I),reduce(xor,J); k=(len(I),len(J),F,G)
 _,charts,surv,_,_,tails=map(int,a[-6:])
 D[k]+=charts
 if max(len(I),len(J))>=3:
  assert not surv
  triple+=charts
 if surv:
  alive[k]+=1
  if len(I)+len(J)==4:
   assert len(I)==len(J)==2 and (F,G)==(P,P) and P in [P&b for b in B]
   assert tails in (64,128,192)
   assert tails==192
assert len(blocks)==15 and sum(v for i,v in blocks)>0
assert triple==32192 and sum(alive[k]for k in alive if k[0]+k[1]==4)==30
assert alive=={(1,1,P,Q):15,(1,2,P,P):77,(1,2,P,Q):89,(2,1,P,Q):35,(2,2,P,P):30}
print(f"{len(blocks)} block types; {triple} triple-group readings excluded; four active implies 2+2, both P, P in one actual block")
print("At four active the unique extra graph direction reads two or all three free good bits.")
