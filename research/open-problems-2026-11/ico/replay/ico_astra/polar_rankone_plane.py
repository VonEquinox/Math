"""Necessary joint support/private test for all genuine failed polar vertices at once in a 6D outer whose combined residual has intrinsic rank one. All source slots on the common plane are in the full golden Γ_0."""
from itertools import permutations,combinations
from functools import cache
from pathlib import Path
from collections import Counter
from polar_dd_audit import S,dd
from polar_capacity_census import reps
from six_failure_plane import seq
from refined_cnf import O,sub,mul,sign
import sys
def menus(d):
 V=set()
 for z in [0,1]:
  for m in range(1,7-z):
   for w in seq(6-z,m):
    if any(z+a+b>5 for a,b in w):continue # any quotient line plus one off-line slot defines a plane, with at most six slots
    L=[None]*z+[(i,s)for i,(a,b)in enumerate(w)for s,h in enumerate((a,b))for k in range(h)];C=[1<<i for i in range(z)]
    for i,j in combinations(range(z,6),2):
     u,s=L[i];v,t=L[j]
     if u==v and s!=t:C.append(1<<i|1<<j)
     for k in range(j+1,6):
      h,r=L[k]
      if u<v<h and s==r!=t:C.append(1<<i|1<<j|1<<k)
    V.update(tuple(sorted(t))for t in combinations(C,d))
 G=[[sum(1<<p[i]for i in range(6)if a>>i&1)for a in range(64)]for p in permutations(range(6))];M=[]
 while V:
  f=min(V);orb={tuple(sorted(g[a]for a in f))for g in G};M.append(min(orb));V-=orb
 return sorted(M)
def main(k):
 Y,N=dd([],'/tmp/ico_polar_dd');M=menus(k);h=Path(__file__).parent;mr=[sum(1<<i for i in range(30)if S[i][j]!=O)for j in range(32)];print('on-plane slots ≤6; full polar Γ0 rays,faces',N,len(Y),'signed planar circuit-profile isomorphism types',len(M),'actual failed vertices',k,flush=True)
 W=list(reps(k));F=h/f'polar_rankone_{k}.dat';data=[str(k)+' '+str(len(M))]+[' '.join(map(str,c))for c in M];data+=[str(len(W))]
 for D,orb in W:
  data+=[' '.join(map(str,(orb,*D))), ' '.join(str(mr[j])for j in D)]
  R=[]
  for t in range(1<<k):
   g=sum(1<<v for i,v in enumerate(D)if t>>i&1);a=0
   for r,c in Y:
    if not(g&~c):a|=r
   R.append(a)
  data.append(' '.join(map(str,R)))
  for i,j in enumerate(D):
   for g in D[:i]:
    bad=[]
    for x in range(30):
     a=0
     for b in range(30):
      if x!=b and sign(sub(mul(S[x][j],S[b][g]),mul(S[x][g],S[b][j])))>0:a|=1<<b
     bad.append(a)
    data.append(' '.join(map(str,bad)))
 F.write_text('\n'.join(data)+'\n');print('prepared H3 target orbits',len(W),'physical',sum(t for d,t in W),'input',F.name,flush=True)
if __name__=='__main__':main(int(sys.argv[1]))
