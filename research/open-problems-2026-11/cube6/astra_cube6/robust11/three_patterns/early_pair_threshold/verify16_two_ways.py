from itertools import combinations,product
from pathlib import Path
from collections import Counter
import json,hashlib
p=Path(__file__).resolve().parent/'free-k16-m39.json';z=json.loads(p.read_text());R=z['planes'];assert len(R)==39 and all(d==1 and len(c)==7 and all(type(x)is int for x in c)and sum(c)==2 for d,c in R)
assert len(set(tuple(c)for d,c in R))==34
def hit(c,s):return sum(c[i]for i in range(6)if s>>i&1)==1
def all0(v):return [sum(hit(c,s)for d,c in v)for s in range(64)]
y=all0(R);assert y==z['hits'] and y[0]==0 and y[3]==4
for i in range(7):
 bits=[j for j in range(7)if j!=i];a={}
 for n in range(7):
  for M in combinations(bits,n):
   s=sum(1<<j for j in M);a[min(s,127^s)]=sum(sum(c[j]*(-1 if j in M else 1)for j in range(7))==0 for d,c in R)
 assert y==[a[s]for s in range(64)]
v=[i for i in range(1,64)if i!=3];assert Counter(y[i]for i in v)=={16:56,18:6} and [i for i in v if y[i]>16]==[25,26,27,37,38,39]
for d,c in R:assert any(y[i]==16 and hit(c,i)for i in v)
bad=next((i,j)for i in range(39)for j in range(39)if any(y[vv]-hit(R[i][1],vv)+hit(R[j][1],vv)<16 for vv in v));i,j=bad;Q=R.copy();Q[i]=R[j];assert min(all0(Q)[s]for s in v)<16
print('PASS 39 real rows; 34 distinct =' ,len(set(tuple(c)for d,c in R)), 'six-axis dot and every seven-label chart. 0:0 q:4 others56x16+6x18. SHA256',hashlib.sha256(p.read_bytes()).hexdigest())
print('PASS deleting any of 39 rows violates a tight required point. Replacing real row',i,'by real row',j,'likewise rejected.')
