"""Orbits of ALL physical three- or four-complete directed triple configurations under genuine native H3 and relabelling the three anonymous source slots. Equal/unequal source quotient scales are determined by the corresponding center being ideal/finite. No symmetry of a lift is requested."""
from eight_triple_context_capacity import *
from itertools import permutations
def go():
 _,_,W,X=run();Q={tuple(sorted(v)):k for k,v in W.items()if len(v)>=3};assert len(Q)==1080
 R=[list(map(int,l.split()[2:]))for l in(h/'eight_physical_mirrors.dat').read_text().splitlines()[1:]];M={tuple(range(30))};pool=list(M)
 while pool:
  u=pool.pop()
  for m in R:
   t=tuple(m[j]for j in u)
   if t not in M:M.add(t);pool.append(t)
 Z=set(Q);rows=[];ee={}
 while Z:
  x=min(Z);orb={tuple(sorted(tuple(p[w[j]]for j in s)for w in x))for p in M for s in permutations(range(3))};assert orb<=Z;Z-=orb;k=Q[x];kind=tuple(sorted(X[a][-1]==O for a in k[:3]));assert all(tuple(sorted(X[a][-1]==O for a in Q[z][:3]))==kind for z in orb)
  rows.append((len(x),len(orb),sum(kind),x))
 print('PASS exact physical native H3 × anonymous-source S3 orbit classification (size,orbitsize,number of equal source pairs):',[(t,q,i)for t,q,i,x in rows],flush=True)
 for t,n,e,x in rows:print(t,n,e,x,flush=True)
if __name__=='__main__':go()
