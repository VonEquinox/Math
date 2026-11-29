"""Extract every exactly-eight geometric-zero-triple record from both complete full-nine-source width-eleven atlases. Orbit equivalence preserves both rank of every 11-slot subset and all positive support circuits. H3 acts on targets only. We always distinguish 2+2 same-sign from 2+2 one-mixed positivity."""
from pathlib import Path
from collections import Counter
from itertools import combinations
import sys
h=Path(__file__).resolve().parent;D=h/'nine_eight';D.mkdir(exist_ok=True)
def prepare():
 truth={};T=list(combinations(range(9),3));lens=Counter();ans=Counter();extra=Counter()
 for line in(h/'nine_nondouble/charts.dat').open():
  a=line.split();i=int(a[0]);s=list(map(int,a[4:]));assert len(s)==84;Z={frozenset(t)for t,z in zip(T,s)if not z};F={frozenset.union(*(v for v in Z if u&v and len(u&v)==2 or u==v))for u in Z} if False else None
  if len(Z)==8:
   planes={frozenset(v for v in range(9)if v in set(p)or frozenset((*p,v))in Z)for p in combinations(range(9),2)};p4=sum(len(t)==4 for t in planes);assert max(map(len,planes))<=4 and p4<=2
   assert sum(len(t)==3 for t in planes)==8-4*p4;truth[i]=(8,p4)
  else:truth[i]=(len(Z),-1)
 fl={k:(D/f'type{k}.dat').open('w')for k in range(3)};total=[0]*3;mapf=(D/'origin.dat').open('w')
 for typ,f in [('pure',h/'nine_allpure/byN/all.dat'),('mixed',h/'nine_one_opp/reduced.dat')]:
  ct=0
  for l in f.open():
   s=l.split();i,idx=int(s[0]),int(s[1]);n,sub=int(s[5]),int(s[6]);z,p=truth[idx];ans[typ,z]+=1;ct+=1
   if z!=8:continue
   j=total[p];total[p]+=1;fl[p].write(str(j)+' '+' '.join(s[1:])+'\n');mapf.write(f'{p} {j} {typ} {i} {n} {sub}\n');lens[p,typ]+=1;extra[p,n]+=1
  assert ct==(60253 if typ=='pure'else 24012)
 for f in fl.values():f.close()
 mapf.close();print('PASS complete full nine-axis exact-rank/positive 11-slot source counts by number of collinear triples P/M:',dict(sorted(ans.items())),flush=True);print('EIGHT multiplicity of distinct four-axis carriers, purity',dict(sorted(lens.items())),'N hist',dict(sorted(extra.items())),'total',sum(total),flush=True)
if __name__=='__main__':prepare()
