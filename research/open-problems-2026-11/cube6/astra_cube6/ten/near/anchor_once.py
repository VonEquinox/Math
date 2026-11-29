"""One free representative in a selected transitive graph-stabilizer orbit.
This does not require a cover to be invariant."""
import sys
from collections import Counter
f=open(sys.argv[3]);g,h,s,n=map(int,next(f).split());next(f);next(f);O={}
for l in f:
 a=list(map(int,l.split()));orb=tuple(sorted(a[2+s:]));assert len(orb)==a[1]
 for j in orb:O[j]=orb
o=open(sys.argv[2],'w');ss=0
for l in open(sys.argv[1]):
 a=list(map(int,l.split()));g0,idx,k=a[:3];j=3+3*k;r=[]
 for i in range(k):
  t,q,n=a[3+3*i:6+3*i];ids=tuple(a[j:j+n]);j+=n;assert tuple(sorted(ids))==O[ids[0]];r.append((t,q,ids))
 w=max(range(k),key=lambda i:len(r[i][2]));t,q,ids=r.pop(w);rep=min(ids)
 if q>1:r.append((t,q-1,ids))
 r.append((9900,1,(rep,)))
 print(g,idx,len(r),*[x for t,q,z in r for x in(t,q,len(z))],*[u for _,_,v in r for u in v],file=o);ss+=1
print('legitimate free anchors',ss)
