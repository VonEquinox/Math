"""For four distinct RP1 lines, affine-in-one-parameter circuit vectors attached to physically signed slot classes."""
from collections import Counter
from itertools import combinations
from pathlib import Path
import sys
def features(w,z,C):
 group=[-1]*z;sg=[0]*z
 for j,(p,m)in enumerate(w):group.extend([j]*(p+m));sg.extend([1]*p+[-1]*m)
 assert len(group)==11
 v1=[(1,0),(1,1),(1,2),(0,1)];v2=[(1,0),(1,1),(1,3),(0,1)];ans=[]
 for c in C:
  use=[i for i in range(11)if c>>i&1];m=len(use);h=[0]*22
  for t,i in enumerate(use):
   if m<=2:a,b=1,1
   else:
    j,k=[j for j in use if j!=i];a,b=(abs(v[group[j]][0]*v[group[k]][1]-v[group[j]][1]*v[group[k]][0])for v in (v1,v2))
   assert a>0 and b>0;h[i]=3*a-2*b;h[11+i]=b-a
  assert sum(x*x for x in h)<=4
  for x,v in [(2,v1),(3,v2)]:
   assert all(sum((h[i]+x*h[11+i])*v[group[i]][d]*sg[i]for i in use)==0 for d in (0,1))
  ans.append(tuple(h))
 return ans
def rank(rows,p):
 B={};D=len(rows[0])
 for row in rows:
  a=list(row)
  for i in range(D):
   if not(a[i]%p):continue
   if i not in B:
    m=pow(a[i],-1,p);B[i]=tuple(a[j]*m%p for j in range(D));break
   x=a[i];b=B[i]
   for j in range(i,D):a[j]=(a[j]-x*b[j])%p
 return len(B)
def scan(n):
 R={};cnt=Counter();maxs=Counter()
 for line in Path(f'/tmp/ico_degen{n}.list').read_text().splitlines():
  z,word,N,*old=line.split();z=int(z);N=int(N);w=[tuple(map(int,x.split(',')))for x in word.rstrip(';').split(';')]; 
  if len(w)!=4:continue
  C=sorted(map(int,old),key=lambda c:(c.bit_count(),c)); feat=features(w,z,C);rk=rank(feat,1000000009);cnt[rk]+=1;maxs[rk]=max(maxs[rk],N)
  nm='fourl'+str(z)+'_'+''.join(str(p)+chr(97+m)for p,m in w);R[nm]=(N,rk,feat)
 print(n,'global affine-feature ranks over all 4-line cases',cnt,'max N by rank',maxs,flush=True)
 with open(f'/tmp/ico_fourfeatures{n}.dat','w')as o:
  print(len(R),file=o)
  for nm,(N,rk,feat)in sorted(R.items()):print(nm,N,rk,*[x for y in feat for x in y],file=o)
if __name__=='__main__':scan(int(sys.argv[1]))
