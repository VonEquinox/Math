"""Read independent integer all-M price residue, reconstruct five real geometric triggers, check minimality of a potential chosen subcover using only deletion of one double. This check uses no budget-search LP. All selected singleton triggers must exactly pay a deficient fold, and a selected double must touch some final degree 3."""
from pathlib import Path
from itertools import combinations
from collections import Counter
import sys
def check(inp,rows,lower,verbose=True):
 lines=Path(inp).read_text().splitlines();g,L,n,na,*old=map(int,lines[0].split());r=[tuple(map(int,l.split()))for l in lines[2:2+n]];du=[v[2:]for v in r if sum(w>=0 for w in v[2:])==2];E=list(combinations(range(8),2));G=[q for j,q in enumerate(E)if g>>j&1];masks=[sum(1<<j for j,v in enumerate(du)if v[e]>=0)for e in range(5)];q=Counter();lab=Counter();bad=[]
 for row in Path(rows).read_text().splitlines():
  m,l,w=map(int,row.split());d=[(m&t).bit_count()for t in masks];B=m.bit_count()+sum(max(0,3-x)for x in d);assert B==14-l
  essential=all(any(d[i]<=3 for i,h in enumerate(v)if h>=0)for j,v in enumerate(du)if m>>j&1)
  q[B,essential]+=1;lab[B,essential]+=w
  if B>=lower and essential:bad.append((m,B,w))
 if verbose:print('outstanding by (chosen source count—all selected double trigger rows necessary?):',sorted(q.items()),'still possible minimal support at least',lower,bad,flush=True)
 return bad,q,lab
if __name__=='__main__':check(sys.argv[1],sys.argv[2],int(sys.argv[3]))
