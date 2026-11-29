'''Two true 6D controls with five distinct quotient lines, uniform and with exactly one collinear triple, and all 18 target section vertices.'''
from gale_five6_catalog import circuits,det
from gale_cyclic_control import make
from itertools import combinations
from pathlib import Path
from fractions import Fraction as Q
def main():
 P,C,J=make(0,A=[(i,i*i)for i in range(3)],B=[(i,i*i)for i in range(6)],extra=2);n=len(P);assert n==18
 for typ,dirs in [('u',[(1,0,0),(2,2,1),(-1,-2,-2),(0,1,0),(0,0,1)]),('l',[(1,0,0),(1,1,0),(-1,-2,-1),(0,1,0),(0,0,1)])]:
  G=[0,1,1]+[2]*6+[3,4];B=[dirs[g]for g in G];K=sorted((sum(1<<i for i in c)for c in circuits(B)),key=lambda c:(c.bit_count(),c));assert set(K)==set(C)
  pair=[(i,j)for i,j in combinations(range(11),2)if G[i]==G[j]];rr=[]
  for t in range(32):
   a=[i for i in range(5)if t>>i&1];rr.append(3 if any(det(*(dirs[i]for i in q))for q in combinations(a,3))else min(2,len(a)))
  assert sum(not det(*(dirs[i]for i in c))for c in combinations(range(5),3))==int(typ=='l')
  inp=Path('/tmp/ico_control6d0.dat').read_text().splitlines();h=3+int(inp[2]);inp=inp[:h]+['1',f'five6ctrl_{typ} {len(K)} '+' '.join(map(str,K))+' 0',f'{len(pair)} '+' '.join(str(v)for t in pair for v in t),' '.join(map(str,G+rr))];Path(f'/tmp/ico_five6ctrl_{typ}.dat').write_text('\n'.join(inp)+'\n')
if __name__=='__main__':main()
