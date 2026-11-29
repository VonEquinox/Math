"""Independent point and plane orbit tables for a fixed prefix of individually marked labels."""
from itertools import combinations
import collections,sys
p,level,target=sys.argv[1],int(sys.argv[2]),sys.argv[3];f=open(p);g,ne,h,N,*order=map(int,next(f).split());d=list(map(int,next(f).split()));fm=sum(1<<j for j in order[:level]);V=[v for v in range(1,128)if v.bit_count()<=3];pts=collections.defaultdict(list)
for i,v in enumerate(V):pts[v.bit_count(),v&fm].append(i)
M=[sum(1<<i for i in r) for r in pts.values()];groups=collections.defaultdict(list)
for l in f:
 i,w,*a,H=map(int,l.split());k=tuple(a[j]for j in order[:level])+tuple(sorted(a[j]for j in order[level:]));groups[k].append((i,w,H))
o=open(target,'w');print(g,h,len(M),len(groups),file=o);print(*(sum(d[i]for i in r)for r in pts.values()),file=o);print(*M,file=o)
for a in groups.values():
 i,w,H=a[0];q=[(H&b).bit_count() for b in M];assert all([w1,*[(z&b).bit_count()for b in M]]==[w,*q] for j,w1,z in a);print(w,len(a),*q,*[i for i,w,H in a],file=o)
