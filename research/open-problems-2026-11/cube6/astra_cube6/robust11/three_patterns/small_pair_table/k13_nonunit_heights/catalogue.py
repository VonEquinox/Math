"""Source honest-real catalogue: at most one nonunit for budget20. Canonicalize each single marked physical plane and singleton excess but not the rest of the cover."""
from pathlib import Path
from itertools import combinations,permutations,combinations_with_replacement as cw
from collections import Counter
import json,sys
p=Path(__file__).resolve().parent;k=13;r=32;R=35;V=[s for s in range(128)if 1<=s.bit_count()<=3];G=tuple(a+b for a in permutations(range(2))for b in permutations(range(2,7)));assert len(G)==240;struct=set()
for l in Path(sys.argv[1]).read_text().splitlines():
 z=list(map(int,l.split()));dd=z[0];c=z[1:7]+[2*dd-sum(z[1:7])];struct.add((dd,tuple(sorted(c))))
assert len(struct)==243
reps=[(0,(),0)];M=0
for dd,c in sorted(struct):
 def h(c,s):return sum(c[j]for j in range(7)if s>>j&1)==dd
 L=60-sum((0,10,2,1)[s.bit_count()]*h(c,s)for s in V)
 if not 0<L<=23:continue
 for aa in sorted(set(combinations(c,2))):
  bb=list(c)
  for b in aa:bb.remove(b)
  u=aa+tuple(bb);assert sorted(u)==sorted(c);reps.append((dd,u,L));M+=len(set(tuple(u[j]for j in g)for g in G))
assert all(x[2]==0 or x[2]>=12 for x in reps)
print('fixed actual nonunit catalogue',len(reps)-1,'orbit representatives and',M,'original hyperplanes',flush=True)
J=[];co=Counter();covered=Counter();prep=p/f'k{k}m{r}';prep.mkdir(exist_ok=True)
for jj,(dn,c,loss) in enumerate(reps):
 m=int(bool(dn));v=[int(m>0 and sum(c[j]for j in range(7)if s>>j&1)==dn)for s in range(128)];origin=tuple(g for g in G if (not m or tuple(c[j]for j in g)==c))
 h0=v[3];gam=sum(v[3|1<<j]-v[1<<j]for j in range(2,7));cz=sum(v[1<<j]for j in range(7));cpp=sum(v[s]for s in V if s.bit_count()==2)
 for h in range(h0,(R-loss)//2+1):
  if h<6 or h>10:continue
  for S in range((R-loss-2*h)//10+1):
   seen=set()
   for ss in cw(range(7),S):
    if ss in seen:continue
    moves=[tuple(sorted(g.index(i)for i in ss))for g in origin];ssg=[g for g,a in zip(origin,moves)if a==ss];seen.update(moves);assert len(set(moves))*len(ssg)==len(origin)
    H=h-h0;fee=3*H+gam+sum(i>=2 for i in ss);L=7*k-2*r+S+2*m-cz;U=12*r-27*k-h-S-12*m+cz+cpp;res=R-loss-2*h-10*S
    if fee<0:continue
    tag=f'{jj}-{h}-'+(''.join(map(str,ss))or'n');cf=prep/f'{tag}.cfg';jobs=[]
    for a in range(min(fee//4,L//4,U//6)+1):
     for b in range(min((fee-4*a)//3,(L-4*a)//3,(U-6*a)//2)+1):
      for c32 in range(min((L-4*a-3*b)//3,(U-6*a-2*b)//7)+1):
       for e in range(min((L-4*a-3*b-3*c32)//2,(U-6*a-2*b-7*c32)//4)+1):
        P=U-6*a-2*b-7*c32-4*e;T=res-2*P;rem=L-4*a-3*b-3*c32-2*e;tot=r-m-a-b-c32-e
        if T<0 or rem>2*tot:continue
        jobs.append([cf.name,a,b,c32,e,P,T,h,len(ssg),[dn,c],loss,ss]);co[m,h]+=1
    covered[m,h]+=1
    if not jobs:continue
    J.extend(jobs);fx=[sum((ss.count(q.bit_length()-1)*(q.bit_count()==1)-v[q])*(1-2*((q&s).bit_count()%2))for q in V)for s in range(128)]
    cf.write_text(' '.join(map(str,[h,m,S,res,L,U,H,fee,len(ssg)]))+'\n'+' '.join(map(str,fx))+'\n'+' '.join(map(str,v))+'\n'+'\n'.join(' '.join(map(str,g))for g in ssg)+'\n')
(prep/'all.json').write_text(json.dumps(J,separators=(',',':')));print('finite all unit + fixed actual nonunit jobs',len(J),'by nonunit,h',dict(sorted(co.items())),flush=True)
