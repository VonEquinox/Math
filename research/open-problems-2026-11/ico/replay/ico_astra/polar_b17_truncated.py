"""If the degree-three canonical endpoint m is absent, the only 17-ray height cone keeps all 14 others and has z_i=theta_i*m+b_i along each of 3 physical edges, theta_i>=1, where b_i is retained neighbor. A z_i parallel to m is already excluded by the 15-ray physical certificate. With common apex m every directed 5-bracket of these columns is affine in the 3 independent theta's: mixed terms duplicate m and vanish. Uniformly supporting quadruples are legitimate facets/inequalities without selecting unknown metric values."""
from polar_w16_family import *
from polar_balanced_cut_graph import sub,neg
from collections import Counter
from functools import lru_cache
from pathlib import Path
import json,sys,subprocess,tempfile,gzip
def br_build(want_raw=False):
 i0,J,ij,X,B,F,cX,R=inputd();d=json.loads((h/'polar_cutgraph_3.json').read_text());m=0;J=[j for j,e in enumerate(d['edges'])if m in e];bs=[next(v for v in d['edges'][j]if v!=m)for j in J];assert len(set(bs))==3
 @lru_cache(None)
 def det(R,C):
  if not R:return (1,0)
  i=R[0];t=O
  for j,k in enumerate(C):
   if X[i][k]==O:continue
   v=mul(X[i][k],det(R[1:],C[:j]+C[j+1:]));t=add(t,neg(v)if j%2 else v)
  return t
 def raw(L):
  if len(set(L))<5:return O
  t=det(tuple(sorted(L)),tuple(range(5)));return neg(t)if sum(u>v for i,u in enumerate(L)for v in L[i+1:])%2 else t
 base=[i for i in range(15)if i!=m]+bs;BR={}
 for t in combinations(range(17),5):
  R=[base[v]for v in t];co=[O]*3
  for j,i in enumerate(t):
   if i>=14:co[i-14]=raw(R[:j]+[m]+R[j+1:])
  c0=sumq([raw(R),*co]);BR[t]=[c0,*co] if want_raw else [sign(v)for v in[c0,*co]]
 return X,B,F,bs,BR
def allz():
 X,B,F,bs,BR=br_build();Q=31;E=[]
 for t in range(8):
  ss={}
  for key,cc in BR.items():
   a={cc[0],*[cc[1+i]for i in range(3)if t>>i&1]}-{0};ss[key]=0 if not a else next(iter(a))if len(a)==1 else 2
  rows=set()
  for v in combinations(range(17),4):
   out=[]
   for j in range(17):
    if j in v:y=0
    else:
     w=ss[tuple(sorted(v+(j,)))];y=2 if w==2 else -w if sum(q>j for q in v)%2 else w
    out.append(y)
   sp=set(out)-{0}
   if len(sp)==1 and 2 not in sp:
    mask=sum(1<<j for j,x in enumerate(out)if x);rows.add(mask)
  # Add actual physical s_j beside the 17 height vertices; guaranteed positives in all uniform rows are immutable.
  fi=[x for x in range(1,15)];es=[]
  for v in rows:
   q=v
   for i,nb in enumerate(bs):
    if ((v>>(14+i))&1)or((t>>i)&1 and(v>>fi.index(nb))&1):q|=1<<(17+i)
   es.append(q)
  E.append(sorted(es));print('orthant-stratum active',t,'all exact-affine uniform facets',len(rows),'positive entries incl physical points',sum(x.bit_count()for x in es),'vis support sizes',dict(Counter(17-z.bit_count()for z in rows)),flush=True)
 (h/'polar_b17_truncated_masks.json').write_text(json.dumps({'S':E,'base':bs},separators=(',',':'))+'\n');return E

def cnf0(ms,st):
 # fixed zeros and positives of all these genuine inequalities. Plain rectangle-cover encoding with anchor. No metric guesses.
 n=len(ms);p=[(i,j)for i in range(n)for j in range(20)if ms[i]>>j&1];ed=[[b for b,(u,v)in enumerate(p[:a])if not((ms[u]>>j)&(ms[i]>>v)&1)]for a,(i,j)in enumerate(p)];src=str(len(p))+'\n'+'\n'.join(' '.join(map(str,[i,len(x),*x]))for i,x in enumerate(ed));aa=subprocess.run(['/tmp/ico_gfool2','12','6000000'],input=src,text=True,capture_output=True,check=True).stdout.split();A=[p[int(y)]for y in aa[3:]];assert all(not(ms[i]>>b&ms[a]>>j&1)for(i,j),(a,b)in combinations(A,2));print('target',st,'anchor',len(A),'shape',n,20,flush=True)
 if len(A)>=12:print('PASS ordinary fooling-set lower12 stratum',st,A,flush=True);return 20
 N={};C=[];lab=range(11)
 def v(*t):
  if t not in N:N[t]=len(N)+1
  return N[t]
 for i,R in enumerate(ms):
  for j in range(20):
   if R>>j&1:
    z=[v('z',i,j,l)for l in lab];C.append(z)
    for l,y in enumerate(z):C.extend([[-y,v('x',i,l)],[-y,v('y',j,l)]])
   else:
    for l in lab:C.append([-v('x',i,l),-v('y',j,l)])
 for l,(i,j)in enumerate(A):C.extend([[v('x',i,l)],[v('y',j,l)]])
 with tempfile.TemporaryDirectory(prefix='ico_trunc17')as tx:
  t=Path(tx);f=t/'c';pf=t/'p';f.write_text(f'p cnf {len(N)} {len(C)}\n'+''.join(' '.join(map(str,r))+' 0\n'for r in C));code=subprocess.run([ca,'-q','-t','300',f,pf],capture_output=True).returncode
  if code==20:
   rr=subprocess.run(['/tmp/ico_drattrim',f,pf],capture_output=True,text=True,check=True).stdout;assert 's VERIFIED'in rr;(h/f'polar_b17_truncated_{st}.gz').write_bytes(gzip.compress(pf.read_bytes(),3))
  print('ordinary truncated true extra-facet support trial',st,'status',code,'clauses',len(C),'anchor',A,flush=True);return code
if __name__=='__main__':
 from concurrent.futures import ThreadPoolExecutor
 Z=allz()
 if '--go'in sys.argv:
  with ThreadPoolExecutor(max_workers=3)as pool:V=list(pool.map(lambda t:cnf0(Z[t],t),range(8)))
  print('FINAL uniform facet support by stratum',V,flush=True)
