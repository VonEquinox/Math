from gale_partial_deformation import *
from positive_orbits import G
from pathlib import Path
from itertools import combinations,product
import sys
def classes(h):
 S,B,A,T=info();K=json.loads((here/'gale_partial_stress_circuits.json').read_text());I={i:next(j for j in range(30)if vs[j]==tuple(neg(x)for x in vs[i]))for i in range(30)}
 E={sum(1<<k for k in (i,I[i]))for i in I};D=[]
 for k,cc in K.items():
  if int(k)>h:continue
  for x in cc:
   for y in product(*[(i,I[i])for i in x]):E.add(sum(1<<i for i in y))
 for j in range(2,h+1):
  cand=set()
  for t in combinations(range(30),j):
   v=sum(1<<i for i in t);cs=[c for c in sub(v)if c in E];c=0
   for a in cs:c|=a
   if c==v:cand.add(v)
  while cand:
   v=min(cand);s=tuple(i for i in range(30)if v>>i&1);o={sum(1<<g[32+i]for i in s)for g in G};assert o<=cand;cand-=o;D.append((s,len(o)))
 return D
def sub(v):
 b=v
 while b:yield b;b=(b-1)&v
if __name__=='__main__':
 x=classes(int(sys.argv[1]));print('candidate minimal noncoloop coordinate sets by size up to',sys.argv[1],Counter(len(s)for s,l in x));print('examples',x[:15])
 open('/tmp/ico_stressclasses'+sys.argv[1]+'.dat','w').writelines(str(l)+' '+' '.join(map(str,s))+'\n'for s,l in x)
