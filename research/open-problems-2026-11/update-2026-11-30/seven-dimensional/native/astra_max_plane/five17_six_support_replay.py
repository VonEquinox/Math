"""All realizable six-distinct-edge supports of actual 5D (17,7) optimal covers, even when some cuts repeat. Rebuild labelled geometric inequalities and independently enumerate the layer frequencies. No optimizer in replay. Generation --save <typed output folder> optional."""
from five17_graph_support_catalog import F,recs,diagonal,P
from five17_cycle_support_replay import valid_counts
from five17_cycle_typed import make
from seven19_orbit_proof import test
from itertools import combinations,permutations
from pathlib import Path
from functools import cache
from collections import defaultdict
import json,gzip,sys,numpy as np
EX=(5905,615,921,633,760,1880)
@cache
def allcounts(c):return valid_counts(c)
def norms():
 from five7_cut_frontier import gen
 A,C,H=gen();tt=json.load(gzip.open(P/'certificate_examples'/'five17_sixcut_templates.json.gz','rt'));G=set()
 for _,cc in tt:G.add(sum(1<<i for i,k in enumerate(cc)if k))
 table={sum(1<<j for j in x)for x in combinations(range(15),6)}
 def orbit(g):
  e=[a for i,a in enumerate(F)if g>>i&1];return {sum(1<<F.index(tuple(sorted((p[a],p[b]))))for a,b in e)for p in permutations(range(6))}
 iso=[];hit=[]
 while table:
  g=min(table);o=orbit(g);table-=o;iso.append(g)
  if G&o:hit.append(g)
 assert set(iso)-set(hit)==set(EX),(set(iso)-set(hit))
 return len(iso),len(hit)
def run(src=None):
 n,m=norms();print('all distinct support isotypes',n,'with six-cut native witness',m,flush=True);dest=P/'certificate_examples'/'five17_six_support_prices.json.gz'
 if src:
  src=Path(src);D={}
  for g in EX[:-1]:
   E,R=recs(g);L=[]
   for i,s in enumerate(R):
    if diagonal(E+list(s)):L.append(None);continue
    dr=src/str(g)/f'r{i}';J=json.loads((dr/'geometry.json').read_text());xx=[json.loads((dr/f'case{k:04d}.json').read_text())for k in range(len(J['profiles']))];assert all(x['st']=='NO'for x in xx),(g,i,[(j,x['st'])for j,x in enumerate(xx)if x['st']!='NO']);L.append([x['tree']for x in xx])
   D[str(g)]=L
  with gzip.open(dest,'wt',compresslevel=9)as f:json.dump(D,f,separators=(',',':'))
 D=json.load(gzip.open(dest,'rt'));tot=[0]*4
 for g in EX[:-1]:
  E,R=recs(g);L=D[str(g)];assert len(R)==len(L);sta=[0]*4
  for s,tree in zip(R,L):
   cg=E+list(s);c=len(cg)
   if diagonal(cg):assert tree is None;sta[0]+=1;continue
   assert tree is not None
   J,*_=make(cg);tab=json.loads((P.parent/f'astra_cube6/small/sig5-7-17-{c}.json').read_text())['types'];seen={tuple(sorted((tuple(tab[i]),n)for i,n in p))for e,p in J['profiles']};assert seen==allcounts(c)and len(tree)==len(J['profiles']);sta[1]+=1;sta[2]+=len(tree);sta[3]+=sum(test(J,k,b)for k,b in enumerate(tree))
  tot=[a+b for a,b in zip(tot,sta)];print('support',g,'dimension-obstructed,typed cases,layer-profiles,proof nodes',sta,flush=True)
 print('PASS omitted C6 handled separately, 5 other exclusions',tot,flush=True)
if __name__=='__main__':run(sys.argv[1]if len(sys.argv)>1 else None)
