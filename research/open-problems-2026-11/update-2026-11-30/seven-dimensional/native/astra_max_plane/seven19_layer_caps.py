"""Independently bound each scalar price by sorted prices within the four augmented layers for EVERY source cardinality profile, without Pareto pruning or a nonlinear/LP solver. This deliberately grants all ten double-fold credits to the same extra sheet."""
from pathlib import Path
import sys
def run(geom,price,out):
 lines=Path(geom).read_text().splitlines();n,nf,*r=map(int,lines[0].split());pts=[[(s,i)for s in range(1,128)if min(s.bit_count(),8-s.bit_count())==i]for i in range(1,5)];types=set()
 for l in lines[nf+1:]:
  _,d,*a=map(int,l.split());assert sum(a)==2*d;types.add(tuple(sum(sum(a[j]for j in range(7)if s>>j&1)==d for s,_ in gp)for gp in pts))
 assert n==1490 and len(lines)==nf+1+n
 q=Path(price).read_text().splitlines();assert int(q[0])==len(q)-1;all=[]
 from itertools import accumulate
 for l in q[1:]:
  y=list(map(int,l.split()));assert min(y)>=0 and len(y)==137;pref=[[0]+list(accumulate(sorted((y[s-1]for s,_ in gp),reverse=True)))for gp in pts];all.append(max(sum(z[k]for z,k in zip(pref,ct))for ct in types)+sum(y[127:]))
 Path(out).write_text('\n'.join(map(str,all))+'\n');print('independent native layer-only upper capacities',len(all),'over',len(types),'distinct real layer signatures',flush=True)
if __name__=='__main__':run(*sys.argv[1:])
