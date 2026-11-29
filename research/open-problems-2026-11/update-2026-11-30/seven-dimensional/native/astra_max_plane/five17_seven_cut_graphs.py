"""Classify marked- or unmarked-simple true cut graphs of 5D 17/7 at c=7, using exact fixed-geometry tests. Negative only after replaying all 98 profile trees; genuine yes evaluated on 31 points. Candidate generator allows multiple edges up to2 and no fewer than 6 distinct, by the five-distinct support theorem."""
from five17_graph_support_catalog import P,F,diagonal
from itertools import combinations,permutations
from collections import Counter
from pathlib import Path
import json,subprocess,sys,os
def orbitat(p,s):
 return tuple(sorted(tuple(sorted((p[i],p[j])))for i,j in s))
def canonical(s):return min(orbitat(p,s)for p in permutations(range(6)))
def graphs():
 orbits=[]
 for k in (6,7):
  t={x for x in combinations(F,k)}
  while t:
   e=min(t);orb={orbitat(p,e)for p in permutations(range(6))};t-=orb
   for a in (e if k==6 else [None]):
    q=canonical(e+(a,))if a else e
    if q not in orbits:orbits.append(q)
 return sorted(orbits)
def run(dr,sec):
 dr=Path(dr);dr.mkdir(exist_ok=True,parents=True);graphs_=graphs();print('7cut isotypes',len(graphs_),Counter(len(set(e))for e in graphs_),flush=True);rr=Counter()
 known={}
 for z in (P.parent/'astra_cube6/small/five_7_17').glob('g*.json'):
  A=json.loads(z.read_text());e=tuple(map(tuple,A['cuts']))
  if len(e)==7 and A['solutions']:known[canonical(e)]=str(z)
 for i,e in enumerate(graphs_):
  dp=dr/f'g{i:03d}';dp.mkdir(exist_ok=True)
  if e in known:(dp/'old-positive').write_text(known[e]);rr['yes']+=1;continue
  if diagonal(e):(dp/'diagonal').write_text('x');rr['diagonal']+=1;continue
  s=','.join(''.join(map(str,b))for b in e);subprocess.run([sys.executable,P/'five17_cycle_typed.py','G'+s,dp,str(sec)],stdout=(dp/'log').open('a'));st=Counter(json.load(open(f))['st']for f in dp.glob('case*.json'));tag='yes'if st['yes']else 'open'if st['open']else 'NO';rr[tag]+=1;print(i,s,dict(st),dict(rr),flush=True)
 print('END',dict(rr),flush=True)
if __name__=='__main__':run(sys.argv[1],float(sys.argv[2]))
