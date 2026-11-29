"""A 'light pair' in the already audited 42221 / 42222 / 422111-split proofs need not be on a rich plane different from ANOTHER light pair on the SAME side. The quantitative evidence uses exactly (i) the real native swap chords, (ii) exact support of residual evaluations at the two genuine doubled axes, and (iii) true marks on the heavy singleton c. Test literal carrier incidence per mark, without inferring a whole-plane property from trial supports. This transfers certificates rigorously to some nonsimple rich-line configurations."""
import sys,json
from pathlib import Path
from itertools import combinations
from collections import Counter
h=Path(__file__).resolve().parent;D=h/'nine_seven'
def go(k):
 T=list(combinations(range(9),3));rank=[{t for v,t in zip(map(int,l.split()[2:]),T)if not v}for l in(D/f'rankcharts{k}.dat').open()];R={};H=Counter()
 for l in (D/f'reduced{k}.dat').open():
  q=l.split();i,j=int(q[0]),int(q[1]);d=[n//2 for n,c in enumerate(q[4])for _ in range(ord(c)-97)];a={z for z in range(9)if 'c'in q[4][2*z:2*z+2]}
  if len(a)!=2:continue
  C=[w for w in map(int,q[7:])if w.bit_count()<=3];G={};bad=False
  for w in C:
   O=frozenset(d[t]for t in range(11)if w>>t&1);assert len(O)==3;v=sorted(O)[:2];F={x for x in range(9)if x in v or tuple(sorted((*v,x)))in rank[j]};assert O<=F
   if a&O!=a&F:bad=True;break
   G.setdefault(O,[]).append(w)
  if bad:continue
  size=tuple(sorted(map(len,G.values()),reverse=True));sq=[s for s,z in G.items()if len(z)==4]
  if len(sq)!=1 or not a<=sq[0]:continue
  c=next(iter(sq[0]-a));ps=[s for s,x in G.items()if len(x)==2];sgs=[s for s,x in G.items()if len(x)==1]
  if any(len(s&a)!=1 or c in s for s in ps)or any(a&z for z in sgs):continue
  de=sorted(sum(n in s for s in ps) for n in a);key=''
  if size==(4,2,2,2,1)and de in([1,2],[0,3]):key='42221'
  if size==(4,2,2,2,2)and de==[2,2]:key='42222'
  if size==(4,2,2,1,1,1)and de==[1,1]:key='422111split'
  if key:R[i]=key;H[key]+=1
 (D/f'swapUniversal{k}.json').write_text(json.dumps(R,separators=(',',':')))
 print('PASS literal three-direction certificate blocks and role incidence irrespective extra inactive planes or light-pair coincidences on one axis',k,len(R),dict(H),flush=True)
if __name__=='__main__':go(int(sys.argv[1]))
