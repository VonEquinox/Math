"""Ten directions, seven three-flats of degree four at pure doubled axis a; the three off-axis native defects are true; exhaustive native apparent (not necessarily sufficient) mixed-seven/eight heavy motifs after extremal transport. No unknown support treated as forced."""
from original_twodef_width20_locus import *
from original_balanced_low_endpoint import G as GS
from gamma_dd_census import audit,weights,catalog
from fractions import Fraction as Fr
from collections import Counter
from itertools import chain
import sys
def list0():
 gp=[tuple(g[i+32]for i in range(30))for g in GS]; rec={}; stat=Counter()
 for k in ('0_6_9','0_8_20','0_18_21'):
  D=tuple(map(int,k.split('_')));raw=json.loads((h/f'original_small_{k}_basis.json').read_text());I=[j for j,v in raw];u=[[[tuple(map(Q,t))for t in row]for row in v]for j,v in raw]
  for l in(h/f'original_small_{k}.log').read_text().splitlines():
   if not l.startswith('test 20 '):continue
   r=list(map(Q,l.split()[2:10]));b=tuple(zip(r[::2],r[1::2]));E,_=geom(b,I,u)
   for s in (0,1):
    G={}
    for i,z in enumerate(E):G.setdefault(z[s],{})[z[1-s]]=I[i]
    for a,c in combinations(G,2):
     common=G[a].keys()&G[c].keys()
     def add(t):
      j=tuple(sorted(t));assert len(j) in (10,11)and len(set(j))==len(j);d=min(tuple(sorted(g[jj]for jj in j))for g in gp);rec.setdefault(d,set()).add(k);stat[k,len(j)]+=1
     for n in combinations(common,3):
      J=[*D,*(G[a][i]for i in n),*(G[c][i]for i in n)]
      # Four heavy directions yield 8 slots; exactly 7 native short failures needs one more edge incident to either specified common anchor. Allow the fourth opposite endpoint to merge on transport if it was entirely singly served; only its tagged native contact survives. Vertices not carried by the seven-or-eight source circuits must not be marked.
      for x in (a,c):
       for i in G[x].keys()-set(n):add([*J,G[x][i]])
     for n in combinations(common,4):add([*D,*(G[a][i]for i in n),*(G[c][i]for i in n)])
 print('projective seven/degree-four raw marked placements',sorted(stat.items()),'native combined classes',Counter(map(len,rec)),flush=True);return rec
def close(rev):
 R=list0();h0=h/'ten_seven_gamma';ct=Counter();un=[]
 for d in sorted(R,key=lambda d:(len(d),d)):
  k=len(d);n='_'.join(map(str,d));fd=h0/f'gamma{k}_dd_certificates';fd.mkdir(parents=True,exist_ok=True);f=fd/(n+'.json');Y,nr,m=catalog(d,'/tmp/ico_gam_dd_rank'if rev else'/tmp/ico_gam_dd')
  if f.exists():
   v=json.loads(f.read_text());w=[(i,Fr(z))for i,z in v['w']];q=audit(Y,w);assert v['q']==str(q)and v['rays']==nr and v['rects']==len(Y)
  else:
   w=weights(d,Y);q=audit(Y,w);v=dict(w=[(i,str(z))for i,z in w],q=str(q),rays=nr,rects=len(Y));f.write_text(json.dumps(v,separators=(',',':'))+'\n')
  s='strict'if q>11 else'open';ct[k,s]+=1
  if s=='open':un.append(d)
  print('native',d,k,'sources',sorted(R[d]),'exact demand',str(q),'status',s,flush=True)
 print('PASS verified all degree-four seven-triple marked three-defect candidate quotas',ct,'unresolved',un,flush=True)
if __name__=='__main__':close(int(sys.argv[1])if len(sys.argv)>1 else 0)
