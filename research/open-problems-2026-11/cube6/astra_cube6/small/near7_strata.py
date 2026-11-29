"""Test complete type strata near explicit 18-plane one-short configurations.
Exploratory stratum selection; every stratum that follows is independently
tested against all columns of that type. No global conclusion from these seeds."""
import sys
sys.argv=['filter_sig6.py','7','1']
from filter_sig6 import *
from collections import Counter
orig=json.loads((P/'sig6-7.json').read_text())['options'];pn={}
for f in (P/'pool7-24').glob('g*.json'):pn[int(f.stem[1:])]=json.loads(f.read_text())['remaining']
hard={}
qf=P/'warm7.ids'
if qf.exists():
 for l in qf.open():
  g,n,*zs=map(int,l.split());hard[g]=zs
fs=(P/'near7-strata.in').open('w');sl=(P/'near7-seeds.in').open('w')
out=0
for ln in (P/'near7.log').open():
 if 'planes' not in ln:continue
 r=ln.split();g=int(r[1]);X=list(map(int,r[r.index('planes')+1:]));_,h,_,_,ds=G[g];E=M-h;se=np.bincount(ct[X],minlength=len(T));oo=np.asarray(orig[str(E)],np.int16);cand=hard.get(g,pn.get(g))
 if cand is None:
  for l in (P/'boxes7.ids').open():
   gg,_num,_n,*z=map(int,l.split());
   if gg==g:cand=z;break
 if not cand:continue
 oo0=oo[cand];distance=np.abs(oo0-se).sum(axis=1);take=np.argsort(distance)[:45];good=0
 ids=np.load(P/f'six7-col1/g{g}.npy')
 for j in take:
  o=cand[j];c=oo[o];use,ss=check(ids,ds,c)
  if not use:continue
  nums=[g,o,len(use)];nums2=[]
  for typv,js in zip(use,ss):nums.extend([typv,int(c[typv]),len(js)]);nums2.extend(map(int,js))
  fs.write(' '.join(map(str,nums+nums2))+'\n');sl.write(' '.join(map(str,[g,o,len(X),*X]))+'\n');good+=1;out+=1
 fs.flush();sl.flush();print(g,'closest replacements',int(min(distance)//2),'examined',len(take),'capacity-admissible',good,flush=True)
print('TOTAL',out)
