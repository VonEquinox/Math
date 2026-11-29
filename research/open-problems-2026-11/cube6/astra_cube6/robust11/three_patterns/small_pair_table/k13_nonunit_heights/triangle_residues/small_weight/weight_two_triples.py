"""No LP, use actual truth masks. A pair's sum is (xor mask M, double mask I). Two pair sums have componentwise-even total iff their Ms agree. Their average consequently has single mask M|(I^J), double mask I&J."""
from collections import defaultdict
from itertools import combinations,combinations_with_replacement
import sys
def co(n,k):
 if k==1:yield(n,);return
 for j in range(n+1):
  for z in co(n-j,k-1):yield(j,*z)
for n in map(int,sys.argv[1:]):
 N=n+1;U=[];cut={};vdict={}
 for b in co(n-1,N):
  c=[1-z for z in b];X=sum(1<<(s-1)for s in range(1,1<<n)if sum(a for j,a in enumerate(c[:n])if s>>j&1)==1);U.append(X);vdict[X]=c
  if all(x==0 or x==1 for x in c):cut[tuple(i for i,k in enumerate(c)if k)]=X
 P=defaultdict(list)
 for x,y in combinations_with_replacement(U,2):P[x^y].append(x&y)
 P={k:tuple(set(v))for k,v in P.items()};T={(m,i)for m,v in P.items()for i in v};H=set();tests=0
 for m,V in P.items():
  if not m:continue
  for i,j in combinations(V,2):
   tests+=1;z=(m|(i^j),i&j)
   if z not in T:H.add(z)
 F=set()
 for a,b,c,d in combinations(range(N),4):
  for (u,v),(i,j)in [((a,b),(c,d)),((a,c),(b,d)),((a,d),(b,c))]:
   x,y,z,t=[cut[tuple(sorted(s))]for s in ((u,i),(u,j),(v,i),(v,j))];m=x^y;assert m==z^t;I0=x&y;I1=z&t;F.add((m|(I0^I1),I0&I1))
 print('n',n,'unit rows',len(U),'distinct two-sums',len(T),'nontrivial four multisets split',tests,'native integer doubled holes',len(H),'balanced four-cut holes',len(F),'extra',len(H-F),'absent',len(F-H),flush=True)
 if H-F:
  for z in list(H-F)[:3]:print('extra',*[hex(t)for t in z],flush=True)

 stat=defaultdict(int);pick=True
 for s,d in H-F:
  V=[v for v in U if not(v&~(s|d))and v&d==d];ls=[i for i in range((1<<n)-1)if s>>i&1]
  def code(v):return sum(((v>>i)&1)<<(3*l)for l,i in enumerate(ls))
  avail=[code(v)for v in V];x=sum(1<<(3*i)for i in range(len(ls)));tri={sum(q)for q in combinations_with_replacement(avail,3)};yes=any(3*x-u in tri for u in tri);stat[len(V),yes]+=1
  if pick:
   print('sample face',n,'native pure-one count',s.bit_count(),'pure-two',d.bit_count(),'entire eligible truth set',len(V),[vdict[v]for v in V][:14],'triple',yes);pick=False
 print('EXACT triple on all nongraphic doubled holes',dict(stat),flush=True)
