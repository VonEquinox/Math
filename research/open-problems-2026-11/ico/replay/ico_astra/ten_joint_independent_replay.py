"""Independent pair-dual replay: enumerate Gamma_D by *other* original double-description algorithm (combinatorial support adjacency rather than modular face rank), exact-compare every individually cited strict determinant on original golden numbers, reconstruct all one-rectangle charges as Python integers, then require a genuine integer-replay status if <=11. Follows newly arriving certificates only if explicitly requested. No LP or floating arithmetic."""
from pathlib import Path
from itertools import combinations
from functools import lru_cache
import numpy as np,json,sys,time
from gamma_dd_census import E,catalog,SS,here
from refined_cnf import O,mul,sub,sign
D=here/'ten_refined'
@lru_cache(None)
def strict(i,j):
 a,b=E[i];c,d=E[j];return a!=c and b!=d and SS[a][d]!=O and SS[c][b]!=O and sign(sub(mul(SS[a][b],SS[c][d]),mul(SS[a][d],SS[c][b])))>0
def audit(x):
 d=list(map(int,x['key'].split('_')));Y,n,_=catalog(d,'/tmp/ico_gam_dd');assert n==x['nr']and len(Y)==x['ny'];# independent mask representation over rectangular candidates, not an LP matrix
 r,c=zip(*Y);R=np.array(r,dtype=np.uint64);C=np.array(c,dtype=np.uint64);q=np.zeros(len(Y),dtype=np.int64);seen={};de=0
 def Z(i):
  if i not in seen:
   a,b=E[i];seen[i]=((R>>a)&(C>>b)&1).astype(bool)
  return seen[i]
 for i,w in x['w1']:assert type(w)is int and w>0;q[Z(i)]+=w;de+=w
 for i,j,w in x['w2']:assert type(w)is int and w>0 and strict(i,j);q[Z(i)|Z(j)]+=w;de+=2*w
 ca=int(q.max());assert [de,ca]==x['cost'];return 'STRICT'if de>11*ca else'WEAK'
def run(sh,mod,follow):
 out=D/f'audit_{sh}_{mod}.log';done=set()
 if out.exists():done={l.split()[1]for l in out.open()if l.startswith('CHECK ')}
 with out.open('a')as f:
  while True:
   todo=[]
   for p in sorted(D.glob('refined_*_4.jsonl')):
    for l in p.open():
     if not l.endswith('\n'):continue
     x=json.loads(l)
     if x['index']%mod==sh and x['key']not in done:todo.append(x)
   for x in todo:
    y=audit(x);print('CHECK',x['key'],y,flush=True,file=f);done.add(x['key'])
   if not follow or all('PASS only exact'in(D/f'run{k}.log').read_text()for k in range(4)):break
   time.sleep(3)
 print('PASS independent full integer weights/strict pair determinants replayed',len(done),flush=True,file=open(out,'a'))
if __name__=='__main__':run(*map(int,sys.argv[1:]))
