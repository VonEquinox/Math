"""Independent full-system high-pivot elimination. No reduced input equations or projection tables consumed.
Also emits one space-selector file for a geometrically separate double-affine-support check."""
from pathlib import Path
from collections import Counter
from itertools import combinations,product
D=Path(__file__).parent
ps=list(combinations(range(8),2));K=13*8+28*8;assert K==328
def bil(l,u,v):
 z=(((l&u&v).bit_count()&1)<<K)
 for m,(a,b) in enumerate(ps):
  if (((u>>a)&(v>>b))^((u>>b)&(v>>a)))&1:
   for o in range(8):
    if l>>o&1:z^=1<<(104+28*o+m)
 return z
def red(B,a):
 for j in sorted(B,reverse=True):
  if a>>j&1:a^=B[j]
 return a
def echelon(data,K):
 B={}
 for z in data:
  w=z
  while w%2**K:
   h=(w%2**K).bit_length()-1
   if h not in B:B[h]=w;break
   w^=B[h]
  else:
   if w:return None
 return B
def rk(row):
 B={}
 for q in row:
  while q and q.bit_length() in B:q^=B[q.bit_length()]
  if q:B[q.bit_length()]=q
 return len(B)
def sub(l):
 A=[]
 for x in range(1,256):
  if not (x&l).bit_count()&1 and rk(A+[x])>len(A):A.append(x)
 return A
f=(D/'eight_two_bad_codes.txt').open();stats=Counter();bf=open(D/'n8_ind_models.txt','w');print(120,file=bf)
for m in range(int(f.readline())):
 q=f.readline();lam=list(map(int,f.readline().split()));H=[list(map(int,f.readline().split()))[1:]for _ in lam]
 actual=[]
 for y in range(1,256):
  w=[((y&l).bit_count()&1)^(i>=11) for i,l in enumerate(lam)]
  assert sum(w)>=4
  if sum(w)==4:actual.append((y,w))
 assert all([y for y,w in actual if w[i]]==H[i]for i in range(13))
 valid=[]
 for d0,d1 in product((0,2),repeat=2):
  rows=[]
  for i,l in enumerate(lam):
   d=([1]*11+[d0,d1])[i]
   for y in H[i]:
    z=(y<<(8*i))|((((d-(l&y).bit_count())//2)&1)<<K)
    for j,(a,b)in enumerate(ps):
     if (y>>a)&(y>>b)&1:
      for o in range(8):
       if l>>o&1:z^=1<<(104+28*o+j)
    rows.append(z)
  B=echelon(rows,K)
  if B is None:continue
  out=[];rr=[]
  for l in lam[-2:]:
   e=sub(l);G=[0]*7
   for i,j in combinations(range(7),2):
    ans=red(B,bil(l,e[i],e[j]));assert ans in(0,1<<K),(m,d0,d1)
    if ans:G[i]|=1<<j;G[j]|=1<<i
   out+=e+G;rr+=[rk(G)]
  if min(rr)>=2:valid.append((d0,d1,rr,out));stats[tuple(sorted(rr))]+=1
 assert len(valid)==1 and valid[0][:2]==(2,2)
 _,_,rr,out=valid[0];print(*lam,file=bf)
 for h in H:print(len(h),*h,file=bf)
 print(*rr,*out,file=bf)
 print(m,rr,flush=True)
assert stats=={(4,4):17,(4,6):30,(6,6):73}
print(stats)
