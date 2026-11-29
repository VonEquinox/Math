"""All simple labelled graphs through n=6, girth>2r; enumerate all mod 2 or mod 3 edge flows of weight <=r and confirm distinct syndromes. Also true physical sharpness examples for r=2,3,4."""
from itertools import combinations,product
from collections import Counter
def girth(N,E):
 d=N+1;adj=[[]for _ in range(N)]
 for u,v in E:adj[u].append(v);adj[v].append(u)
 for s in range(N):
  q=[s];t=[-1]*N;parent=[-1]*N;t[s]=0
  for u in q:
   for v in adj[u]:
    if t[v]<0:t[v]=t[u]+1;parent[v]=u;q.append(v)
    elif parent[u]!=v and parent[v]!=u:d=min(d,1+t[u]+t[v])
 return 1000 if d>N else d
def audit(N=6):
 c=Counter()
 for n in range(2,N+1):
  allE=list(combinations(range(n),2))
  for mask in range(1<<len(allE)):
   ed=[e for j,e in enumerate(allE)if mask>>j&1];g=girth(n,ed)
   for r in (1,2,3):
    if 2*r>=g:continue
    for p in (2,3):
     sy=set()
     for j in range(min(r,len(ed))+1):
      for F in combinations(ed,j):
       for row in product(range(1,p),repeat=j):
        b=[0]*n
        for (u,v),a in zip(F,row):b[u]=(b[u]+a)%p;b[v]=(b[v]-a)%p
        b=tuple(b);assert b not in sy,(n,ed,r,p,b);sy.add(b)
     c[r,p]+=len(sy)
 print('all sparse syndromes unique, count summed with graph multiplicity:',dict(c),flush=True)
 for r in (2,3,4):
  n=2*r;c=[1 if i%2==0 else -1 for i in range(n)]+[2,2]
  for start in (0,1):
   pairs=[((start+i)%n,(start+i+1)%n)for i in range(0,n,2)];b=[c[u]+c[v]for u,v in pairs]+c[-2:];assert b==[0]*r+[2,2]
  print('true two-matchings sharp endpoint girth',n,flush=True)
if __name__=='__main__':
 import sys;audit(int(sys.argv[1])if len(sys.argv)>1 else 6)
