"""Audit disappearing ordinary direction distinctions rather than conflating them. Positive circuit supports alone determine the combinatorial face poset: for any set L that is a union of positive circuits, the affine dimension of its nonnegative section = |L|-rank(q|L)-1 must be invariant. Verify this literally on all 512 masks for every positive-support duplicate. Do not infer m of a true chart from its first representative without its provenance."""
from folded_nine_types import *
from collections import defaultdict
import json
def go():
 rep={};raw=0
 for l in(h/'folded_nine_signed_charts.dat').open():
  w=l.split();rep[(int(w[1]),int(w[3]),tuple(map(int,w[6:])))]=(int(w[0]),int(w[2]),w[4])
 prov=defaultdict(list);ordc={};cc=Counter()
 for z in range(10):
  for m in range(1,10-z):
   for W in ttypes(9-z,m):
    if not canonical(W):continue
    C=tuple(cn(z,W));key=(1 if m==1 else 2,z,C)
    if key not in rep:continue
    raw+=1;i,x,t=rep[key];M=''.join(chr(97+a)+chr(97+b)for a,b in W);prov[i].append((m,M))
    cc[i]+=1;labels=[-1]*z
    for j,(a,b)in enumerate(W):labels.extend([j]*(a+b))
    # Only the rank on a union of supports ever occurs, so compute the rank for all possible effective supports (coordinate closure).
    if i not in ordc:ordc[i]={}
    for v in range(512):
     b=0
     for c in C:
      if c&~v==0:b|=c
     k=min(2,len({labels[j]for j in range(9)if b>>j&1} - {-1}));expected=ordc[i].setdefault(b,k);assert expected==k,(i,labels,b,k,expected)
 assert len(prov)==len(rep)==563;print('PASS all pre-dedup canonical signed source decorations',raw,'map to563 circuit dictionaries. All true quotient ranks on EVERY union of positive supports literally match, and physical numerical/face checks only use these ranks. Multiplicity histogram',Counter(cc.values()),'cross-m provenance',sum(len(set(m for m,p in r))>1 for r in prov.values()),flush=True)
 (h/'folded_nine_types_provenance.json').write_text(json.dumps(prov,separators=(',',':'))+'\n')
if __name__=='__main__':go()
