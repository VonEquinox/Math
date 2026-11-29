"""Extend to an eighth real label, with all genuine edge colorings. Complete because some 7-subset realizes at most 5/8 of each full nonnegative 8-set cost."""
from pathlib import Path
from itertools import combinations,product,permutations
import numpy as np,sys
p=Path(__file__).resolve().parent;Q=list(combinations(range(7),3));E=list(combinations(range(7),2));A=np.array([[int(set(e)<=set(q))for e in E]for q in Q],int);extend=np.array(list(product(range(3),repeat=7)),dtype=np.int8);F=np.array([extend[:,i]+extend[:,j]for i,j in E]).T;k=int(sys.argv[1]);U=int(sys.argv[2])if len(sys.argv)>2 else (18 if k==1 else 8);C=[]
def solve(b):
 M=np.column_stack([A,b])%3;h=0;ind=[]
 for j in range(21):
  f=np.flatnonzero(M[h:,j])
  if not len(f):continue
  v=h+int(f[0]);M[[h,v]]=M[[v,h]];M[h]=M[h]*int(M[h,j])%3
  for i in range(35):
   if i!=h:M[i]=(M[i]-M[i,j]*M[h])%3
  ind.append((h,j));h+=1
 assert h==20 and not np.any(M[h:,-1]);x=np.zeros(21,int)
 for i,j in ind:x[j]=M[i,-1]
 assert not np.any((A@x-b)%3);return x
catalog=p/('native1-cap15.log' if k==1 else f'native{k}.log');assert 5*U//8<=(15 if k==1 else 10)
for l in catalog.read_text().splitlines():
 z=l.split()
 if z[0]!='leaf':continue
 m=int(z[1]);w=np.zeros(35,int)
 if m>5*U//8:continue
 for a in z[5:]:
  s,t=map(int,a.split(':'));i,j,c=s//100,s//10%10,s%10;w[Q.index((i,j,c))]=t
 x=solve((w+k)%3);m0=((F+x-k)%3).sum(1)+m
 for j in np.flatnonzero(m0<=U):C.append((int(m0[j]),list(map(int,x)),list(map(int,extend[j])),list(map(int,w)),int(z[3])))
if not C:print('PROVEN full 8-label ternary price exceeds',U);sys.exit()
u=min(x[0]for x in C);print('actual full 8-label sharp cost',u,'among all edge normalizations k=',k,'found',sum(q[0]==u for q in C),'marked-subgraph extensions before full S8. Proof upper',U,'ensures some 7-restriction <=',5*U//8,'and all its parents were included.')
x=next(v for v in C if v[0]==u);normal={e:a for e,a in zip(E,x[1])};normal.update({(i,7):a for i,a in enumerate(x[2])});print('row of upper edge coefficients',normal);w=[(sum(normal[e]for e in combinations(q,2))-k)%3 for q in combinations(range(8),3)];assert sum(w)==u
