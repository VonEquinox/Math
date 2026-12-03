"""Tetrahedral seeds and automorphisms for n=7 with exactly two even denominators."""
from itertools import combinations,permutations
from collections import deque, defaultdict
from functools import reduce
from operator import xor
from pathlib import Path
root=Path(__file__).parent; dire=root/'n7_two_bad_inputs';dire.mkdir(exist_ok=True)
def xs(base):
 u=[0]
 for b in base:u +=[x^b for x in u]
 return u
def basis(seq):
 U={0};ix=[]
 for i,x in enumerate(seq):
  if x not in U:ix.append(i);U|={u^x for u in U}
 return ix
def ct(t):return min(tuple(sorted(x^s for x in t)) for s in t)
M=(1<<128)-1; neg=[sum(((j&i).bit_count()%2)<<j for j in range(128))for i in range(128)];tet=defaultdict(list)
for a,b,c in combinations(range(1,128),3):
 l=a^b^c;t=(0,a,b,c)
 if not l or ct(t)!=t:continue
 ds=frozenset(u^v for u,v in combinations(t,2));assert len(ds)==6
 def balanced(m0,m1,m2,m3):
  # even parity minus all four plus or all minus
  return M&~((m0^m1^m2^m3)|(m0&m1&m2&m3)|~(m0|m1|m2|m3))
 v=[neg[x] for x in t];bad=balanced(*v);good=[]
 for i in range(4):w=v.copy();w[i]^=M;good.append(balanced(*w))
 tet[l].append((t,ds,bad,good))
gl=[xs((a,b,c))for a,b,c in permutations(range(1,8),3) if len(set(xs((a,b,c))))==8]
with(root/'seven_two_bad_codes.txt').open()as f:
 num=int(f.readline())
 for m in range(num):
  qk=list(map(int,f.readline().split()));q=qk[:7];lam=list(map(int,f.readline().split()));H=[list(map(int,f.readline().split()))[1:]for _ in lam];HM=[sum(1<<v for v in h) for h in H];lb=set(lam);d={};eligible=set()
  for r,v in enumerate(lam):
   h=HM[r]
   for t,ds,ba,gg in tet[v]:
    if ds&lb:continue
    if not(any(h&~g==0 for g in gg)if r<10 else not(h&~ba)):continue
    d[t]=d.get(t,0)|(1<<r)
    if r<10:eligible.add(t)
  base=basis(lam[:10]);X=xs([lam[i]for i in base]);assert len(X)==128
  gen=[];grp=[[j for j,x in enumerate(z for z,u in enumerate(q,1)for _ in range(u))if x==i+1]for i in range(7)]
  def add(perm):
   Y=xs([lam[perm[i]] for i in base]);P=[0]*128
   for x,y in zip(X,Y):P[x]=y
   assert all(P[lam[i]]==lam[perm[i]] for i in range(10))
   if sorted((P[lam[10]],P[lam[11]]))==sorted(lam[10:]) and P!=list(range(128)) and P not in gen:gen.append(P)
  for I in grp:
   for i,j in zip(I,I[1:]):p=list(range(10));p[i],p[j]=j,i;add(p)
  for P in gl:
   if any(q[P[i]-1]!=q[i-1]for i in range(1,8)):continue
   p=list(range(10))
   for i in range(7):
    for a,b in zip(grp[i],grp[P[i+1]-1]):p[a]=b
   add(p)
  seeds=[];seen=set()
  for t in sorted(eligible):
   if t in seen:continue
   seen.add(t);seeds.append(t);Q=deque([t])
   while Q:
    t=Q.popleft()
    for p in gen:
     u=ct([p[x]for x in t]);assert u in eligible
     if u not in seen:seen.add(u);Q.append(u)
  with(dire/('%02d.txt'%m)).open('w')as out:
   print(*lam,file=out)
   for h in H:print(len(h),*h,file=out)
   print(len(d),file=out)
   for t,mask in d.items():print(*t,mask,file=out)
   print(len(seeds),file=out)
   for t in seeds:print(*t,file=out)
  print(m,len(d),len(eligible),len(seeds),flush=True)
