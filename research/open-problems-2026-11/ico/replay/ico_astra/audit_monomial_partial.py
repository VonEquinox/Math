"""Starting only from the named physical matrix S and some columns' specified true label sets, derive all private cells forced by zero cross incidences alone, test exact monomial private paths and aggregate lower shares. No Gale circuit rank, balanced-closure, enlarged positive marks, interval floating arithmetic, or inferred external weights are used in this independent verifier."""
from refined_cnf import load,O,mul,sign,sub
from fractions import Fraction as Q
from collections import defaultdict
from itertools import combinations
from pathlib import Path
from functools import lru_cache
import sys,re,json
S=load(False);M,N=len(S),len(S[0]);add=lambda a,b:(a[0]+b[0],a[1]+b[1])
def div(u,v):
 a,b=v;w=a*a+a*b-b*b;return mul(u,(Q(a+b,w),Q(-b,w)))
def test(t):
 Z=[set()for k in range(11)]
 for j,c in t.items():
  for k in range(11):
   if c>>k&1:Z[k].update(i for i in range(M)if S[i][j]==O)
 pri=[[]for k in range(11)]
 for j,c in t.items():
  for i in range(M):
   if S[i][j]==O:continue
   x=[k for k in range(11)if c>>k&1 and i not in Z[k]]
   if not x:return {'kind':'zero'}
   if len(x)==1:pri[x[0]].append((i,j))
 pair=defaultdict(dict);path=defaultdict(dict);cy=False;ker=None
 for k,r in enumerate(pri):
  for i,j in r:pair[i,j][k]=(1,0)
  for (i,j),(a,b)in combinations(r,2):
   if i==a or j==b:continue
   if S[i][b]==O or S[a][j]==O:return {'kind':'zero'}
   q=div(mul(S[i][j],S[a][b]),mul(S[i][b],S[a][j]))
   if sign(sub(q,(1,0)))>0:return {'kind':'pair','k':k}
   for e in ((i,b),(a,j)):
    if sign(sub(q,pair[e].get(k,O)))>0:pair[e][k]=q
  g=defaultdict(dict);d={};par={}
  for i,j in r:g[i][M+j]=S[i][j];g[M+j][i]=S[i][j]
  for v in g:
   if v in d:continue
   q=[v];d[v]=(1,0);hh=[]
   while q:
    x=q.pop();hh.append(x)
    for y,val in g[x].items():
     nv=div(val,d[x])
     if y in d:
      if d[y]!=nv:cy=True
     else:d[y]=nv;par[y]=(x,val);q.append(y)
   for i in hh:
    if i>=M:continue
    for a in hh:
     if a<M:continue
     jj=a-M
     if S[i][jj]==O:return {'kind':'zero'}
     val=div(mul(d[i],d[a]),S[i][jj]);path[i,jj][k]=val
 if cy:return {'kind':'cycle','rows':pri}
 up={}
 for e in set(pair)|set(path):
  ak={k:p for k,p in pair[e].items()}
  for k,v in path[e].items():
   if sign(sub(v,ak.get(k,O)))>0:ak[k]=v
  ps=tuple(map(sum,zip(*pair[e].values())))if pair[e]else O;ts=tuple(map(sum,zip(*ak.values())))if ak else O
  if sign(sub(ts,(1,0)))>0:up[e]=[ak,ps,ts]
 if not up:return {'kind':'none'}
 def tostr(z):return [str(t)for t in z]
 out=[]
 for e,(ak,ps,ts)in sorted(up.items()):
  subunit=all(sign(sub(v,(1,0)))<0 for v in ak.values());out.append({'e':e,'subunit':subunit,'new':sign(sub(ps,(1,0)))<=0,'pair_sum':tostr(ps),'sum':tostr(ts),'label':[[k,tostr(v),k in path[e]and v==path[e][k],k in pair[e]and v==pair[e][k]]for k,v in ak.items()]})
 return {'kind':'capacity','u':out,'pri':pri}
if __name__=='__main__':
 src=list(map(Path,sys.argv[1:]));res=[];stats={}
 for f in src:
  for l in f.read_text().splitlines():
   if not l.startswith('exact private path event'):continue
   w=l.split('assignment',1)[1];P={int(x):int(y)for x,y in re.findall(r'(\d+):(\d+)',w)};z=test(P);stats[z['kind']]=stats.get(z['kind'],0)+1
   if z['kind']!='capacity':continue
   for a in z['u']:
    if a['subunit']and a['new']:
     print('ACTUAL physical labels and zero incidences ONLY -> new strict joint subunit path',P,a,flush=True);res.append({'assignment':P,'cell':a,'private':z['pri']});break
 print('checked',sum(stats.values()),'evidence classes',stats,'actual simple new joint subunit',len(res),flush=True);Path('eight_monomial_simple_witness.json').write_text(json.dumps(res,separators=(',',':'))+'\n')
