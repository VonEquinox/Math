"""No exclusions from untried or capped cases. Recompute each shape's actual native layer totals, then apply only independent global budget theorems."""
from pathlib import Path
from collections import Counter
import sys
rows=Path('p17pure-live.in').read_text().splitlines();T=int(rows[0]);V=[s for s in range(1,128)if s.bit_count()<=3];cl=[]
for l in rows[1:T+1]:
 a=list(map(int,l.split()));n,d=a[:2];c=a[2:9];v=a[10];assert n==len(cl)
 S=[s for k,s in enumerate(V)if(v>>k)&1];assert S==[s for s in V if sum(c[k]for k in range(7)if s>>k&1)==d];cl.append(Counter(s.bit_count()for s in S))
counts=list(map(int,[rows[T+1]]));R=rows[T+2:];assert len(R)==counts[0]
closed=set()
for f in sys.argv[1:]:
 for line in Path(f).read_text().splitlines():
  z=line.split()
  if z[-1:]!=['EXHAUSTED']:continue
  closed.add(int(z[0]))
w=[];proof=[];K=Counter()
for i,l in enumerate(R):
 z=list(map(int,l.split()));g,k,m=z[:3];assert m==4;u,v,nt=z[3+m:6+m];rest=z[6+m:];ty=list(zip(rest[::2],rest[1::2]));assert len(ty)==nt
 delta=Counter(x.bit_count()for x in [u,v]);a=[p-s for p,s in zip((34,170,340),(77,231,385))]
 for t,h in ty:
  for j in range(3):a[j]+=h*cl[t][j+1]
 ss,B,C=[b+delta[i+1]for i,b in enumerate(a)];assert min(ss,B,C)>=0
 reason=None
 if delta[3]and B in (0,5):reason='weak-single-triple budget globally impossible'
 if delta[1]==2 and ss:
  if u==v:reason='coincident weak singles force all other singletons exactly 11'
  elif B in(0,1,5,6):reason='distinct weak singles plus positive one, excluded budget'
 if reason:K[g,'structure']+=1;proof.append((i,g,k,u,v,reason));continue
 if i in closed:K[g,'native']+=1;proof.append((i,g,k,u,v,'existing exact integer native closure'));continue
 K[g,'left']+=1;w.append((i,g,k,u,v,l))
print('keys before',len(R),'distinct exact native endpoints represented',len(closed))
for g in range(10):print('graph',g,{j:K[g,j] for j in('structure','native','left')})
out=Path('p17-after-budget.in').open('w');print('\n'.join(rows[:T+1]),file=out);print(len(w),file=out);w.sort(key=lambda r:(K[r[1],'left'],r[1],r[0]));o=Path('p17-after-budget.keys').open('w')
for j,(old,g,k,u,v,l) in enumerate(w):print(l,file=out);print(j,old,g,k,u,v,file=o)
Path('p17-after-budget-closed.tsv').write_text(''.join('\t'.join(map(str,x))+'\n'for x in proof))
