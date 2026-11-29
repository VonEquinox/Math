"""Constructive search only; no negative search result used as proof. Fixed responders and all proposed extra rows are genuine 127-point real hyperplanes. Sources include two-fold arrangement rows plus all >=30-vertex maximal rows and all unit-weight columns. Original multiplicities are checked whenever a candidate is saved."""
from pathlib import Path
from itertools import permutations
from functools import lru_cache
import sys,subprocess,os,random,json
import numpy as np
from seven19_joint_twofold_original import physical
from seven19_twofold_sources import CUT,cut,E
P=Path(__file__).resolve().parent
@lru_cache(None)
def dense():
 ans={}
 for ln in(P/'seven_augmented_orbits.tsv').read_text().splitlines()[1:]:
  d,*aa=map(int,ln.split());a=aa[:-2];v=[0]
  for x in a[:7]:v +=[u+x for u in v]
  if v.count(d)<30 and not(d==1 and max(a)<=1):continue
  for b in set(permutations(a)):
   v=[0]
   for x in b[:7]:v +=[u+x for u in v]
   h=sum(1<<i for i,w in enumerate(v)if w==d)
   if h not in CUT:ans[h]=(d,b)
 return ans
def recover(h):
 if h in dense():return [dense()[h][0]]+list(dense()[h][1])
 import sympy as sp
 X=sp.Matrix([[s>>i&1 for i in range(7)]for s in range(1,128)if h>>s&1]);pt,par=X.gauss_jordan_solve(sp.ones(X.rows,1))
 for t in range(2,1000):
  z=pt.subs({p:t**(j+1)for j,p in enumerate(par)});d=sp.ilcm(1,*[sp.denom(v)for v in z]);a=[int(v*d)for v in z];a+=[int(2*d-sum(a))];r=sum(1<<s for s in range(1,128)if sum(x for i,x in enumerate(a)if s>>i&1)==d)
  if r==h:return [int(d)]+a
 raise AssertionError
def go(root,k,out,secs,threshold):
 r=Path(root);z=Path(out);z.mkdir(parents=True,exist_ok=True);K=int(k);SEC=float(secs);TH=int(threshold);exe=z/'hunt';subprocess.run(['c++','-O3','-march=native','-std=c++17',P/'seven19_true_primal_seed.cpp','-o',exe],check=True)
 def inp(f,g,base,H,d,L):
  with f.open('w')as u:print(L,len(H),file=u);print(*d[:127],file=u);[print(h%(1<<64),h>>64,file=u)for h in H]
 cases=[]
 if not K:cases=[(int(q.split()[0]),-1,[])for q in(r/'atlas83.tsv').read_text().splitlines()if int(q.split()[1]) in(6,7,8)]
 else:
  for d in sorted(r.glob(f'*-{K}')):
   if not(d/'x.keep').exists():continue
   lines=(d/'input').read_text().splitlines();g=int(d.name.split('-')[0]);n=int(lines[0].split()[2]);rows=[int(v[0])+(int(v[1])<<64)for l in lines[2:2+n]for v in[l.split()]];ids=np.fromfile(d/'x.keep','<i4');ky=np.fromfile(d/'x.key','<i4').reshape(-1,K)
   for i in ids:cases.append((g,int(i),[rows[k]for k in ky[i]]))
 random.Random(7192).shuffle(cases);Dd=dense()
 for g,i,extra in cases:
  f=z/'current';b=z/'best';cc,fb,D,L=physical(g,extra,True);H=sorted(({h for h in Dd if all(h&v for v in fb)}|set(cc)));inp(f,g,extra,H,D,L)
  rs=subprocess.run([exe,f,b,str(SEC),str(g+i+71323)],capture_output=True,text=True,check=True);ls=b.read_text().splitlines();v=int(ls[0]);ans=list(map(int,ls[1].split()));cs=[cut(*e)for j,e in enumerate(E)if g>>j&1];sheets=cs+extra+[H[j]for j in ans];cov=[sum(q>>j&1 for q in sheets)for j in range(1,128)];gap=sum(max(0,7-x)for x in cov);assert gap==v and len(sheets)==19
  print(g,i,len(H),v,flush=True)
  if v<=TH:
   rec=dict(g=g,base=i,sum_deficit=v,hit_histogram={a:cov.count(a)for a in set(cov)},planes=[recover(h) if h not in CUT else [1]+[int(j in next(e for e in E if cut(*e)==h))for j in range(8)]for h in sheets]);(z/f'near-{g}-{i}-{v}.json').write_text(json.dumps(rec))
  if not v:return
if __name__=='__main__':go(*sys.argv[1:])
