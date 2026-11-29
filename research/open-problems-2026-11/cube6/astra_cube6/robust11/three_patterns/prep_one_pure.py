from pathlib import Path
from itertools import combinations
p=Path(__file__).resolve().parent;sr=(p/'pair-mitm-bil.in').read_text().splitlines();n,m,k=map(int,sr[0].split());Y={int(v.split()[0]):tuple(map(int,v.split()[3:]))for v in sr[1:1+n+m]};E=sorted(set(tuple(map(int,l.split()[11:]))for l in(p/'pair-one-orbits.txt').read_text().splitlines()if l.startswith('N')));assert E
def add(u,v):return (u[0]^v[0],sum(((((u[1]>>(4*i))&15)+((v[1]>>(4*i))&15))%5)<<(4*i)for i in range(6)),(u[2]+v[2])%12,u[3]+v[3],u[4]+v[4])
def neg(u):return(u[0],sum((-((u[1]>>(4*i))&15)%5)<<(4*i)for i in range(6)),(-u[2])%12,-u[3],-u[4])
def norm(q):return q^127 if q&64 else q
B=list(range(2,7));allb=124;S=[1<<j for j in B];P=[(1<<i)|(1<<j)for i,j in combinations(B,2)]
G=[S,P,[allb^c for c in P],[allb^c for c in S],[1],[2],[1|v for v in S],[2|v for v in S],[1|v for v in P],[2|v for v in P]];G=[[norm(q)for q in V]for V in G];assert sorted(sum(G,[]))==sorted(Y)
t=(0,0,0,0,0)
for y in Y.values():
 for i in range(11):t=add(t,neg(y))
F=(1,0,-1,0,0,1,1)
for v,z in Y.items():
 if sum(F[i]for i in range(6)if v>>i&1)==1:t=add(t,z)
with(p/'pair-one-pure-mitm.in').open('w')as f:
 print(*t,file=f)
 for g in G:
  print(len(g),file=f)
  for s in g:print(s,*Y[s],file=f)
 print(len(E),file=f)
 for e in E:print(*e,file=f)
