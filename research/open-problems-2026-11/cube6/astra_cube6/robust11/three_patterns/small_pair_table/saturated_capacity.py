from itertools import combinations,permutations
from collections import Counter
from pathlib import Path
from fractions import Fraction
from math import factorial
import sys
p=Path(sys.argv[1])if len(sys.argv)>1 else Path(__file__).resolve().parents[3]/'data/classes.txt'
g=[(0,1),(0,2),(0,3),(1,0),(1,1),(1,2),(2,1)];W=[4,2,2,5,1,3,4];V=[[s for s in range(1,128)if (s&3).bit_count()==a and(s&124).bit_count()==b]for a,b in g];N=[len(v)for v in V];assert sum(a*b for a,b in zip(W,N))==160
S=[];t=Counter()
for l in p.read_text().splitlines():
 d,omit,*c=map(int,l.split())
 for aa in set(combinations(c,2)):
  b=list(c)
  for v in aa:b.remove(v)
  z=aa+tuple(b);edge=d==1 and sorted(z)==[0]*5+[1,1];I=[sum(sum(z[i]for i in range(7)if s>>i&1)==d for s in orbit)for orbit in V];J=sum(a*b for a,b in zip(W,I));assert J<=60+20*edge
  if J==60+20*edge:
   S.append((d,z,edge));t[d,tuple(sorted(z))]+=len(set(permutations(aa)))*len(set(permutations(b)))
print('Saturated cap 160 total, noncut maximum60, each true cut80; source shapes',len(S),'number of normal forms',sum(t.values()),t)
c=Counter()
for d,z,edge in S:
 I=tuple(sum(sum(z[i]for i in range(7)if s>>i&1)==d for s in orbit)for orbit in V)
 c[I]+=1
print('signatures',len(c))
rs={}
def mask(c,d):return sum(1<<s for s in range(1,64)if sum(c[i]for i in range(6)if s>>i&1)==d)
for d,z,edge in S:
 for aa in set(permutations(z[:2])):
  for bb in set(permutations(z[2:])):
   n=mask(aa+bb,d);rs[n]=edge
def rem(x,b):
 while x and x.bit_length()in b:x^=b[x.bit_length()]
 return x
for nocross in [0,1]:
 bs={}
 for m,e in rs.items():
  if nocross and e and(m>>3&1):continue
  v=rem(m,bs)
  if v:bs[v.bit_length()]=v
 tar=(2**64-1)^9
 print('GF2 saturation',nocross,len(bs),'odd k even h completion obstruction iff nonzero',rem(tar,bs)!=0,'even k odd h obstruction',rem(8,bs)!=0)
basis={}
for m in rs:
 v=rem(m,basis)
 if v:basis[v.bit_length()]=v
tar=(2**64-1)^9;r=rem(tar,basis);free=[i for i in range(64)if i+1 not in basis]
dual=[]
for i in free:
 v=1<<i
 for n,b in sorted(basis.items()):
  if (v&b).bit_count()%2:v|=1<<(n-1)
 assert all((v&m).bit_count()%2==0 for m in rs);dual.append(v)
best=min((v for v in dual if(v&tar).bit_count()%2),key=int.bit_count)
for it in range(6):
 for v in dual:
  if (v&tar).bit_count()%2==0 and (best^v).bit_count()<best.bit_count():best^=v
print('explicit binary separating test native masks:',[i for i in range(64)if best>>i&1],'odd inner target',bool((best&tar).bit_count()%2),'includes 0/q',best&9)
