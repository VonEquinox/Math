"""Build all finite tests for six stress-active vertices when the quotient residual matrix has rank one in outer dimension six. Any single quotient plane contains at most six labels by FIVE_DIMENSIONAL_P. The six failed-row lifts have exact planar zero/pair/positive-triple codes and all used labels satisfy all 30 deformation identities."""
from refined_cnf import here,load,O
from positive_orbits import G
import sys,os
from gale_partial_deformation import info
from left_fiber import ref
from verify_full_vertex_space import val,p
from itertools import permutations,combinations
from collections import Counter
from functools import cache
import json
@cache
def seq(n,m):
 if not m:return [[]]if n==0 else []
 return [[(a,t-a)]+r for t in range(1,n-m+2)for a in range(t+1)for r in seq(n-t,m-1)]
def menus():
 V=set()
 for z in [0,1]:
  for m in range(1,7-z):
   for w in seq(6-z,m):
    L=[None]*z+[(i,s)for i,(a,b)in enumerate(w)for s,h in enumerate((a,b))for k in range(h)];C=[1<<i for i in range(z)]
    for i,j in combinations(range(z,6),2):
     u,s=L[i];v,t=L[j]
     if u==v and s!=t:C.append((1<<i)|(1<<j))
     for k in range(j+1,6):
      h,x=L[k]
      if u<v<h and s==x!=t:C.append((1<<i)|(1<<j)|(1<<k))
    for F in combinations(C,6):V.add(tuple(sorted(F)))
 assert len(V)==579
 G=[{a:sum(1<<g[i]for i in range(6)if a>>i&1)for a in range(64)}for g in permutations(range(6))];M=[]
 while V:
  F=min(V);orb={tuple(sorted(g[a]for a in F))for g in G};M.append(min(orb));V-=orb
 assert len(M)==33;return M
def go():
 S,B,A,K=info();Y=json.loads((here/'full_vertex_cones30_1.json').read_text())['positive'];M=menus();bins=Counter()
 allD=[(s[0],s[1:])for l in (here/'gale_stress6_orbit_list.dat').read_text().splitlines()if(s:=list(map(int,l.split())))];allflag='allsets'in sys.argv
 if allflag:
  todo={sum(1<<i for i in d)for d in combinations(range(30),6)};allD=[]
  while todo:
   a=next(iter(todo));d=tuple(i for i in range(30)if a>>i&1);orb={sum(1<<g[32+i]for i in d)for g in G};assert orb<=todo;todo-=orb
   b=min(orb);D=[i for i in range(30)if b>>i&1];allD.append((len(orb),D))
  allD.sort();assert sum(q for q,d in allD)==593775
 out=open(os.getenv('ICO_SIX_FAILURE_INPUT')or('/tmp/ico_six_failure_all.dat'if allflag else '/tmp/ico_six_failure_plane.dat'),'w');print(len(M),file=out)
 for F in M:print(*F,file=out)
 print(len(allD),file=out)
 for orb,D in allD:
  rank=0 if allflag else len(ref([K[j]for j in D])[0]);bins[rank]+=1;print(orb,rank,*D,file=out)
  print(*(sum(1<<i for i in range(32)if S[i][j]!=O)for j in D),file=out);R=[]
  for mask in range(64):
   T=sum(1<<j for i,j in enumerate(D)if mask>>i&1);r=0
   for a,c in Y:
    if not(T&~c):r|=a
   R.append(r)
  print(*R,file=out)
 print('all 33 isomorphism classes of six labelled target circuits from maximal six on-plane slots; grouped 607 stress-active six-sets by exact stress rank',dict(bins))
if __name__=='__main__':go()
