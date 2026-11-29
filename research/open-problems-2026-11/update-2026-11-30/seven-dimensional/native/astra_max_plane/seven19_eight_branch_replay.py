"""Cold immediate/twofold-price replay. Reconstruct all globally maximal physical selected responders in every pair of folds, independently prove by <=2-denominator grid & verify individual whole-original 7D and actual positive 5D capacities. Uses the established hypothesis that there is no 19-cover with nine cuts, so an eight-cut system may be fully maximalized. Never requests an external solver."""
from pathlib import Path
import json,sys
import seven19_expand_twofold as E
from seven19_grid_twofold_checker import check,chart
from seven19_direct_fold_conflict import reject
from seven19_seed_price_replay import E as edges,CUT
def run(g,src,dst,level=2):
 g=int(g);l=int(level);src=Path(src);dst=Path(dst);dst.mkdir(exist_ok=True,parents=True);case=dst/'canonical-grid';orig=dst/'canonical-arrangements';E.run(g,l,orig);E.chart=chart;E.run(g,l,case)
 data=lambda p:{tuple(map(int,json.loads(f.read_text())['H']))for f in p.glob(f'{g}_*.json')}
 A=data(orig);S=data(case);assert S==A;G=[e for i,e in enumerate(edges)if g>>i&1];D={};c=0;n=0
 for ff in src.glob('*.json'):
  a=json.loads(ff.read_text());assert a['g']==g;H=tuple(map(int,a['H']));assert H not in D;D[H]=(ff,a)
 assert set(D)==S,(len(D),len(S))
 for j,(H,(f,a))in enumerate(sorted(D.items())):
  if 'why'in a:
   v=reject(G,[CUT[e]for e in G]+list(H));assert v and json.dumps(v)==json.dumps(a['why']);n+=1
  else:check(f,dst/'native'/str(j));c+=1
 print('All original source branches settled',g,c,'complete integer 7D+5D prices,',n,'direct genuine local violations, no branch absent.')
if __name__=='__main__':run(*sys.argv[1:])
