from itertools import combinations
from collections import Counter
from functools import cache
import sys
def bad(R):
 N=len(R);d=[sum((a>>i&1)<<j for j,a in enumerate(R))for i in range(12)];d=[v for v in d if v]
 n=len(d)
 if n>2*N:return False
 m=1<<n;S=[0]*m
 for i in range(1,m):S[i]=S[i&(i-1)]^d[(i&-i).bit_length()-1]
 @cache
 def go(a):
  if not a:return 0
  z=a&-a;v=a;best=-100
  while v:
   if v&z and not S[v]:best=max(best,1+go(a^v))
   v=(v-1)&a
  return best
 return go(m-1)>=n-N
n=g=0
for l in open(sys.argv[1]):
 a=l.split()
 if a[0]=='BLOCK':
  B=tuple(int(x,16)for x in a[3:]);p=a[1];continue
 if a[1]!='2/2' or int(a[-4])==0:continue
 R=tuple(int(x,16)for x in a[2:-6]if x!='/')
 assert len(R)==4;n+=1
 if any(bad(rr)for k in (3,4)for rr in combinations(R,k)):continue
 g+=1
 P,J=15,48
 U,V=R[0]&~P,R[2]&~P
 if U==J: Y=V
 else:
  assert V==J
  Y=U
 assert Y!=J and U.bit_count()==V.bit_count()==2 and ((R[0]^R[2])&P).bit_count()==2
 assert P in B
 if J in B:assert Y in B and (Y&63)==0 and sum(x.bit_count()==1 for x in B)==4
 else:assert any(J&z==J and Y&z==Y and z.bit_count()==3 for z in B) and sum(x.bit_count()==1 for x in B)==5
 print(p,B,tuple(hex(x)for x in R),hex(R[0]^R[1]),hex(R[2]^R[3]))
assert n==30 and g==18
print("TOTAL four-active groups",n,"after actual contractions",g)
