"""Standalone replay of an above-11 fractional tier, using independent integer double description (kernel-rank adjacency/reversed input cut order) followed by exact rational weights. A reported failure/weak case is never an exclusion."""
from gamma_dd_census import catalog,audit,here
from fractions import Fraction as F
from pathlib import Path
from collections import Counter
import tempfile,sys,subprocess,json
def run(k,first=0,step=1):
 L=[(int(z[0]),list(map(int,z[2:])))for l in (here/f'gale_stress{k}_orbit_list.dat').read_text().splitlines() if(z:=l.split())];t0=0;raw=0;minimum=F(1<<30);others=[]
 with tempfile.TemporaryDirectory(prefix='ico_dd_rank_')as t:
  exe=Path(t)/'program';subprocess.run(['g++','-std=c++17','-O3',str(here/'gamma_extreme_rank.cpp'),'-o',str(exe)],check=True)
  for i,(orb,D)in enumerate(L):
   if i%step!=first:continue
   key='_'.join(map(str,D));X=json.loads((here/f'gamma{k}_dd_certificates'/(key+'.json')).read_text());Y,N,m=catalog(D,exe);w=[(j,F(z))for j,z in X['w']];q=audit(Y,w);assert q==F(X['q'])and N==X['rays']and len(Y)==X['rects']
   if q<=11:others.append(key)
   else:t0+=1;raw+=orb;minimum=min(minimum,q)
   if (i//step+1)%500==0:print('independent reversed/rank-DD exact replay',i//step+1,flush=True)
 if k==7:
  assert not others
  if step==1:assert t0==3316 and raw==380520 and minimum==F(12224,1091)
 print('PASS full rank-based equality-cut extreme-rays; tier',k,'shard',first,'/',step,'strict certified',t0,'raw',raw,'least exact dual',minimum,'unsettled',len(others),others,flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
