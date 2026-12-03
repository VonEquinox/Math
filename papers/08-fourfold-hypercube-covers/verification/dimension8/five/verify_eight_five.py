"""Exact colored layer duals, four common parity d=2 + one arbitrary d=4."""
from pathlib import Path
from math import comb
D=Path(__file__).parent;P=[list(map(int,x.split()))for x in (D/'n8_five_top4.txt').read_text().splitlines()]
W={4:(81,86,14,5,18,9,6,6,13,16,7,4,11,6),6:(2,1,2,0,0,1,0,0,1,0,1,1,1,0),8:(0,0,0,0,0,0,0,0,0,0,0,0,1,0)}
def C(n,k):return comb(n,k)if 0<=k<=n else 0
for s,w in W.items():
 ub=[max(sum(a*b for a,b in zip(w,p[2:]))for p in P if p[:2]==[s,i])for i in range(3)];req=sum(4*C(s,t)*C(9-s,k-t)*w[(0,0,2,5,9)[k]+t]for k in range(1,5)for t in range(k+1));cap=sum(a*b for a,b in zip((8,4,1),ub));assert cap<req;print('PASS |L|',s,ub,cap,'<',req)
