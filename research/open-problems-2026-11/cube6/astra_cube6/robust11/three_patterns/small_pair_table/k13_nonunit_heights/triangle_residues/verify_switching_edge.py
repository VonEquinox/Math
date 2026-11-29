"""Independent raw true-row Fourier and cut graph check; no empirical eigenvalue comparisons."""
from pathlib import Path
from itertools import combinations,combinations_with_replacement
from collections import Counter
p=Path(__file__).resolve().parent;I=tuple(range(7));E=list(combinations(I,2));T=list(combinations(I,3));Q=list(combinations(I,4));fam=[(5,),(4,1),(3,2),(3,1,1),(2,2,1),(2,1,1,1),(1,)*5];ty=lambda r:fam.index(tuple(sorted([1-v for v in r if v!=1],reverse=True)))
for r in {tuple(1-h.count(i)for i in I)for h in combinations_with_replacement(I,5)}:
 t=ty(r);H=[s for s in range(128)if sum(r[i]for i in I if s>>i&1)==1]
 for q in Q:
  z=[r[i]for i in q];F=sum(1-2*((s&sum(1<<i for i in q)).bit_count()%2)for s in H)
  if t==0:w=-4*(-4 not in z)
  elif t==1:w=4*(0 not in z)-8*((0 not in z)and -3 in z)
  elif t==2:w=-2-4*(-2 in z)+4*(-1 in z)+8*((-2 in z)and(-1 in z))
  elif t==4:w=8*(0 not in z)
  else:w=0
  assert (F-w)%16==0
print('PASS 462 native planes times all 35 quartic characters (16170 individual congruences)')
def check(R):
 H=lambda s:sum(sum(r[i]for i in s)==1 for r in R);K=[H((i,))for i in I];assert len(set(K))==1;k=K[0];P={e:H(e)-k for e in E};U={t:H(t)-k for t in T};As=[sum(r[i]==-4 for r in R)for i in I];Ns=[sum(r[i]==-3 for r in R)for i in I];ts=[sum(v for t,v in U.items()if i in t)for i in I];o=Counter(tuple(sorted((r.index(0),r.index(-3))))for r in R if ty(r)==1);c=Counter(tuple(sorted((r.index(-2),r.index(-1))))for r in R if ty(r)==2);tau=(sum(P.values())+sum(U.values())+sum(o.values())+sum(c.values()))%2
 for i,j in E:
  e=i,j;l=P[e]+sum(v for t,v in U.items()if i in t and j in t)+o[e]+c[e];v=tau+ts[i]+ts[j]+As[i]+As[j]+Ns[i]+Ns[j];assert (v-l)%2==0
 return k,tau
for f in sorted(p.glob('plant*.native')):
 R=[list(map(int,s.split()))for s in f.read_text().splitlines()];print('PASS whole independently multiplied true deck',f.name,check(R),flush=True)
R=[list(map(int,s.split()[1:]))for s in(p.parent.parent/'height_spectrum/h5.txt').read_text().splitlines()[1:]];assert check(R)[0]==13
print('PASS 13-hole-5 true optimum as positive control')
