"""Sharp minimum number of genuinely distinct cut hyperplanes, 5D/17/7. Independent exact cold verifier, positive native witness. No solver used."""
import json,gzip,sys
from itertools import combinations,permutations
from pathlib import Path
from five17_graph_support_catalog import P,F,recs,diagonal
from five17_cycle_support_replay import valid_counts
from five17_cycle_typed import make
from seven19_orbit_proof import test
from functools import cache
allc=cache(valid_counts)
def reps():
 t={sum(1<<j for j in s)for s in combinations(range(15),4)};G=[]
 while t:
  g=min(t);E=[a for j,a in enumerate(F)if g>>j&1];G.append(g);t-={sum(1<<F.index(tuple(sorted((p[i],p[j]))))for i,j in E)for p in permutations(range(6))}
 return G
def run(src=None):
 dt=P/'certificate_examples'/'five17_four_edge_support_prices.json.gz';rr=reps();assert len(rr)==9
 if src:
  src=Path(src);S={}
  for g in rr:
   S[str(g)]=[];E,R=recs(g)
   for j,s in enumerate(R):
    if diagonal(E+list(s)):S[str(g)].append(None);continue
    dr=src/str(g)/f'r{j}';J=json.load(open(dr/'geometry.json'));L=[json.load(open(dr/f'case{k:04d}.json'))for k in range(len(J['profiles']))];assert all(q['st']=='NO'for q in L);S[str(g)].append([q['tree']for q in L])
  with gzip.open(dt,'wt',compresslevel=9)as f:json.dump(S,f,separators=(',',':'))
 S=json.load(gzip.open(dt,'rt'));tot=[0,0,0,0]
 for g in rr:
  E,R=recs(g);assert len(S[str(g)])==len(R)
  for s,t in zip(R,S[str(g)]):
   cg=E+list(s);c=len(cg)
   if diagonal(cg):assert t is None;tot[0]+=1;continue
   J,*_=make(cg);tt=json.load(open(P.parent/f'astra_cube6/small/sig5-7-17-{c}.json'))['types'];assert {tuple(sorted((tuple(tt[i]),j)for i,j in l))for e,l in J['profiles']}==allc(c)and len(t)==len(J['profiles']);tot[1]+=1;tot[2]+=len(t);tot[3]+=sum(test(J,k,b)for k,b in enumerate(t))
 # 0--3 distinct cannot reach c=7, and c=6 already requires all 6 edges distinct.
 f=P/'certificate_examples'/'five_G_01-02-03-04-05-01-02-03-04_native.json';H=json.load(open(f));cut=[tuple(i for i in range(6)if a[i]==d)for d,*a in H if sorted(a)==[0]*4+[d]*2];h=[sum(sum(a[i]for i in range(6)if s>>i&1)==d for d,*a in H)for s in range(1,32)];assert len(H)==17 and len(cut)==9 and len(set(cut))==5 and min(h)==7;print('PASS sharp distinct-cut minimum 5: dim cases,typed cases,profiles,proof nodes',tot,'positive histogram',sorted((v,h.count(v))for v in set(h)),flush=True)
if __name__=='__main__':run(sys.argv[1]if len(sys.argv)>1 else None)
