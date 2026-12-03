"""Enumeration of codim-three good binary codes and the two compatible bad functionals."""
import itertools,collections
from functools import reduce
from operator import xor
from pathlib import Path
def allsum(base):
 A=[0]
 for b in base:A +=[x^b for x in A]
 return A
def basis(C):
 B=[]; U={0}
 for x in C:
  if x not in U:B.append(x);U|={v^x for v in U}
 return B
gl=[allsum(J) for J in itertools.permutations(range(1,8),3) if len(set(allsum(J)))==8]
def comps(n,k):
 if k==1:yield(n,);return
 for x in range(n+1):
  for X in comps(n-x,k-1):yield(x,)+X
seen=set();mods=[]; stats=collections.Counter()
for q in comps(11,7):
 if q in seen:continue
 st=[]
 for p in gl:
  v=tuple(q[p[i]-1] for i in range(1,8));seen.add(v)
  if q==v:st.append(p)
 H=[i for i,x in enumerate(q,1) for _ in range(x)]; sb=[i for i,x in enumerate(q,1) if x]
 if len(basis(sb))<3 or any(len(basis(H[:i]+H[i+1:]))<3 for i in range(11)):continue
 cw=[i for i in range(2048) if reduce(xor,(x for j,x in enumerate(H) if i>>j&1),0)==0];base=basis(cw);Y=allsum(base)
 lam=[sum((b>>i&1)<<j for j,b in enumerate(base))for i in range(11)];use=set()
 for a in range(1<<len(sb)):
  k=sum((a>>sb.index(x)&1)<<j for j,x in enumerate(H)); k1=sum(((k&b).bit_count()%2)<<j for j,b in enumerate(base));k2=k1^reduce(xor,lam,0)
  if not(k1 and k2) or k1 in use:continue
  for p in st:
   l=sum((a>>sb.index(p[x])&1)<<j for j,x in enumerate(H));l1=sum(((l&b).bit_count()%2)<<j for j,b in enumerate(base));use.update([l1,l1^reduce(xor,lam,0)])
  z=lam+[k1,k2]; words=[(w|(((v&k1).bit_count()%2^1)<<11)|(((v&k2).bit_count()%2^1)<<12))for v,w in enumerate(Y)]
  assert all(w.bit_count()>=4 for w in words[1:]); tight=[v for v,w in enumerate(words) if w.bit_count()==4];Hs=[[v for v in tight if words[v]>>j&1]for j in range(13)];stats[len(tight)]+=1
  mods.append((q,k1,z,Hs))
assert len(mods)==120
print('models',len(mods),'tight distribution',sorted(stats.items()),flush=True)
with Path(__file__).with_name('eight_two_bad_codes.txt').open('w')as f:
 print(len(mods),file=f)
 for q,k,z,H in mods:
  print(*q,k,file=f);print(*z,file=f)
  for rr in H:print(len(rr),*rr,file=f)
