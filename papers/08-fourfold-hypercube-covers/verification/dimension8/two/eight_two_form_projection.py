"""Compute affine dimensions of possible physical B_l on E_l from all global tight-jet mod4 equations."""
from itertools import combinations
from pathlib import Path
D=Path(__file__).parent;ps=list(combinations(range(8),2));N=226
def red(B,z):
 for t,b in sorted(B.items()):
  if z>>t&1:z^=b
 return z
def app(B,z):
 z=red(B,z)
 if z:
  t=(z&-z).bit_length()-1;B[t]=z
 return z
def basis(P):
 B=[]
 for x in P:
  t=x
  for y in B:t=min(t,t^y)
  if t:B.append(t);B.sort(reverse=True)
 return B
def forms(m,full=False):
 f=(D/f'n8_two_inputs/{m:03}.txt').open();lam=list(map(int,f.readline().split()));H=[f.readline()for _ in lam];B={}
 for _ in range(int(f.readline())):
  z=sum(a<<(64*j)for j,a in enumerate(map(int,f.readline().split())));app(B,z)
 out=[]
 for l in lam:
  E=basis([x for x in range(1,256)if not(l&x).bit_count()%2]);assert len(E)==7
  C={};ev=[]
  for u,v in combinations(E,2):
   q=0
   for j,(a,b)in enumerate(ps):
    if ((u>>a)&(v>>b)^(u>>b)&(v>>a))&1:q^=l<<(8*j)
   q|=((l&u&v).bit_count()%2)<<N
   q=red(B,q);ev.append(q);app(C,q%(1<<N))
  out.append((len(C),l,E,ev)if full else len(C))
 return out,B
if __name__=='__main__':
 for m in range(120):
  v,_=forms(m);print(m,min(v),v[-2:],v)
