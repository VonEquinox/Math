"""Combinatorial types of 11-slot rank-two positive-circuit hypergraphs in uniform generic case. Relabel and reverse/reorient group checked by complete 22-point cyclic signed word."""
from itertools import combinations,product
from pathlib import Path
from collections import Counter
import json,sys
here=Path(__file__).resolve().parent
def ordertypes(n=11):
 all0=set(''.join(s)for s in product('+-',repeat=n));types={}
 while all0:
  s=min(all0);full=s+''.join('+'if q=='-'else'-'for q in s);circ={w[i:i+n]for o in (full,full[::-1])for w in(o+o,)for i in range(2*n)};all0-=circ;rep=min(circ);K=[p for p in combinations(range(n),3)if rep[p[0]]==rep[p[2]]!=rep[p[1]]];types[rep]=K
 return types
def cli(n):
 out=ordertypes();print('uniform Gale cyclic signed types',len(out),'by #positive triples',Counter(map(len,out.values())),'eligible',sum(len(v)>=n for v in out.values()),flush=True);(here/f'gale_types{n}.json').write_text(json.dumps({a:b for a,b in out.items()if len(b)>=n})+'\n')
if __name__=='__main__':cli(int(sys.argv[1])if len(sys.argv)>1 else 30)
