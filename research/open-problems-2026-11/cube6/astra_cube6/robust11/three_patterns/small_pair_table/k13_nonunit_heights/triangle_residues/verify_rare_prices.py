from itertools import product,combinations,permutations
from pathlib import Path
def comp(n,s):
 if n==1:yield (s,);return
 for i in range(s+1):
  for r in comp(n-1,s-i):yield(i,)+r
def plus(u,v):return tuple(a+b for a,b in zip(u,v))
def truth(u,b,e,c):
 D=sum(-a for a in u if a<0);O=sum(a%2 for a in u if a>0)
 return sum(u)==b+2*e and D<=c and D+O<=b+2*c and not(b==0 and c==1 and D==O==0)
for n,cap in [(3,4),(4,3),(5,3),(6,2),(7,2)]:
 nn=range(n);sg={u for u in comp(n,1)};double={tuple(2*a for a in u)for u in sg};arcs={tuple(int(k==i)-int(k==j)for k in nn)for i,j in permutations(nn,2)};zero=(0,)*n;B=[{zero}];E=[{zero}];C=[{zero}]
 for i in range(1,cap+1):
  for L,steps in[(B,sg),(E,double),(C,arcs)]:L.append({plus(u,x)for u in L[-1]for x in steps})
 count=0;yes=0
 for b,e,c in product(range(cap+1),repeat=3):
  S={plus(u,v)for u in B[b]for v in E[e]};U={plus(s,x)for s in S for x in C[c]};vs=set()
  # Every generated coordinate >=-c, every integer vector below -c fails D<=c.
  for a in comp(n,b+2*e+n*c):
   u=tuple(x-c for x in a);count+=1
   if truth(u,b,e,c):vs.add(u)
  assert vs==U,(n,b,e,c,next(iter(U^vs)));yes+=len(U)
 print('PASS all labelled integer marginals with',n,'labels, independent true distinguishable directed slots b,e,c<=',cap,'tested',count,'YES',yes,flush=True)
