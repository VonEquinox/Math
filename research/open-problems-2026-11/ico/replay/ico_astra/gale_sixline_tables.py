from pathlib import Path
from itertools import combinations
from gale_five6_catalog import det
from verify_low6_types import circuits
def run():
 L=Path('/tmp/ico_sixclasses.dat').read_text().splitlines();i=0;Z=[]
 while i<len(L):
  q=L[i].split();ic,mg,key,z,ga=map(int,q[:5]);A=list(map(int,q[6:]));D=[tuple(A[j:j+3])for j in range(0,18,3)];B=[q for v in D for q in(v,tuple(-x for x in v))];K=circuits(B);Au=L[i+1:i+1+ga];i+=1+ga
  R=[]
  for w in range(64):
   a=[h for h in range(6)if w>>h&1];R.append(3 if any(det(*(D[x]for x in r))for r in combinations(a,3))else min(2,len(a)))
  for s in Au:
   p=list(map(int,s.split()));assert all(tuple(sorted(p[x]for x in k))in K for k in K)
  Z.append([f'{ic} {len(K)} {ga}',' '.join(str(sum(1<<x for x in k))for k in K),' '.join(map(str,R)),*Au])
 Path('/tmp/ico_sixline_table.dat').write_text(str(len(Z))+'\n'+'\n'.join(s for r in Z for s in r)+'\n')
if __name__=='__main__':run()
