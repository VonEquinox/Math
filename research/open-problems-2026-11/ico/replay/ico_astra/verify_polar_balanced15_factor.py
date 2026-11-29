"""Stand-alone exact field product check; does not import the construction, endpoint search, or projected sign calculations."""
from polar_partial_gamma import info
from gale_full_vertex_space import ref
from construct_ico import O,mul,add,sign
from fractions import Fraction as Q
from pathlib import Path
import json,sys
h=Path(__file__).resolve().parent
def sdot(a,b):
 r=O
 for u,v in zip(a,b):
  if u!=O and v!=O:r=add(r,mul(u,v))
 return r
def main():
 S,A,_,I=info();f=list(sorted(h.glob('polar_balanced15_???.json')));assert len(f)==10
 for p in f:
  x=json.loads(p.read_text());T=lambda z:[[tuple(map(Q,k))for k in ll]for ll in z];U=T(x['U']);V=T(x['V']);u=list(zip(*U));v=list(zip(*V));assert len(U)==30 and all(len(l)==15 for l in U)and len(V)==15 and all(len(l)==32 for l in V);assert all(sign(cc)>=0 for b in U+V for cc in b);assert len(ref(U)[0])==5 and len(ref(V)[0])>=4
  n=0
  for i,a in enumerate(U):
   for j,b in enumerate(v):assert sdot(a,b)==S[i][j];n+=1
  assert n==960 and len(A)==24 and all(sdot(a,b)==O for a in A for b in u)
  cf=[sum(1<<j for j,b in enumerate(v)if b[l]!=O)for l in range(15)];degs=sorted(c.bit_count()for c in cf);assert all(sum(t!=O for t in b)==2 for b in v)and len(set(cf))==15
  print('PASS',p.name,'U30x15 V15x32, 960 exact products, 24x15 balance equations, all nonnegative, row-height rank 5, endpoint degrees',degs,flush=True)
 print('PASS all ten explicit balanced rank-five width-fifteen exact golden factorizations.',flush=True)
if __name__=='__main__':main()
