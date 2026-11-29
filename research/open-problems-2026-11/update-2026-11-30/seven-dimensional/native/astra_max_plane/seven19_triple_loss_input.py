from pathlib import Path
from itertools import combinations
from seven19_graph_transfer import forbidden_fold
import sys
def run(kind,base,fs,output):
 from seven19_layers import signatures
 a=(0,2);b=(3,4)if kind=='P'else(2,4);E=[(0,1),(2,3),(4,5),a,b];g=sum(1<<list(combinations(range(8),2)).index(e)for e in E);F=set(forbidden_fold(g))
 for e1,e2 in combinations(E,2):
  F.add(sum(1<<s for s in range(1,128)if all((s>>a^s>>b)&1==0 for a,b in(e1,e2))))
 T=[tuple(map(int,l.split()[:4]))for l in Path(base).read_text().splitlines()];A=signatures();ids=sorted({int(z.split(':')[0])for l in Path(fs).read_text().splitlines()for z in l.split('|')[1].split()});L=[(i,*v)for i in ids for v in A[T[i]]];assert len(L)==1490
 with Path(output).open('w')as f:
  print(len(L),len(F),*a,*b,file=f)
  for q in sorted(F):print(q%(1<<64),q>>64,file=f)
  for v in L:print(*v,file=f)
if __name__=='__main__':run(*sys.argv[1:])
