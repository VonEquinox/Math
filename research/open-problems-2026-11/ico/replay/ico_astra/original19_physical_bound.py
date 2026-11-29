from polar_cutgraph_budget import h,ca,Q
from refined_cnf import encode,O
from math import lcm
from itertools import combinations
from scipy.optimize import linprog
from scipy.sparse import csc_matrix
import numpy as np
import json,subprocess,sys,hashlib,tempfile,gzip
def run():
 x=json.loads((h/'original_four_nineteen_facets.json').read_text());B=[[tuple(map(Q,a))for a in r]for r in x['S']];n,m=len(B),len(B[0]);assert(n,m)==(37,19);P=[(i,j)for i,r in enumerate(B)for j,v in enumerate(r)if v!=O]
 masks=[sum(1<<j for j,a in enumerate(r)if a!=O)for r in B];I=(1<<m)-1;cl={I}
 for r in masks:cl|={s&r for s in cl}
 R=[(sum(1<<i for i,b in enumerate(masks)if not s&~b),s)for s in sorted(cl)if s and s!=I];assert all(c and r for r,c in R)
 T=np.array([[(r>>i&1)&(c>>j&1)for r,c in R]for i,j in P],dtype=np.uint8)
 c=linprog(np.ones(len(R)),A_ub=-csc_matrix(T.astype(float)),b_ub=-np.ones(len(P)),bounds=(0,None),method='highs');assert c.success
 q=[(-Q(float(a))).limit_denominator(1000000)for a in c.ineqlin.marginals];den=lcm(*(v.denominator for v in q));v=[int(a*den)for a in q];usage=max(sum(v[t]for t,(i,j)in enumerate(P)if r>>i&1 and c>>j&1)for r,c in R);lb=Q(sum(v),max(usage,den));print('37x19 source ordinary all rectangle lower',len(P),len(R),lb,flush=True)
 f=(h/'original_four_nineteen_rcb.json');f.write_text(json.dumps(dict(lb=str(lb),E=[[i,j,v[t]]for t,(i,j)in enumerate(P)if v[t]],den=den,usage=usage))+'\n')
 if lb>11:print('PASS canonical nineteen four-outer xc>=12',flush=True);return
 E=[[t for t,(a,b)in enumerate(P[:s])if B[i][b]==O or B[a][j]==O]for s,(i,j)in enumerate(P)];inp=str(len(P))+'\n'+'\n'.join(' '.join(map(str,[s,len(v),*v]))for s,v in enumerate(E));r=subprocess.run(['/tmp/ico_orig_core_fool','12','20000000'],input=inp,text=True,check=True,capture_output=True).stdout.split();F=[P[int(i)]for i in r[3:]];assert all(B[i][b]==O or B[a][j]==O for(i,j),(a,b)in combinations(F,2));print('physical mother fooling',r[:3],F,flush=True)
 if len(F)>=12:print('PASS canonical nineteen four-outer xc>=12 (fooling)',flush=True);return
 with tempfile.TemporaryDirectory(prefix='orig19')as td:
  from pathlib import Path
  t=Path(td);cn=t/'c';pf=t/'p';encode(B,11,cn,F,True,True,False);data=cn.read_bytes();out=subprocess.run([ca,'-q','-t','400',cn,pf],capture_output=True);print('candidate11 ordinary+private',out.returncode,flush=True)
  if out.returncode==20:
   rr=subprocess.run(['/tmp/ico_drattrim',cn,pf],check=True,capture_output=True,text=True).stdout;assert 's VERIFIED'in rr;(h/'original_four_nineteen_11.drat.gz').write_bytes(gzip.compress(pf.read_bytes(),2));(h/'original_four_nineteen_11.json').write_text(json.dumps(dict(anchor=F,sha=hashlib.sha256(data).hexdigest()))+'\n');print('PASS canonical nineteen four-outer xc>=12 (DRAT)',flush=True)
if __name__=='__main__':run()
