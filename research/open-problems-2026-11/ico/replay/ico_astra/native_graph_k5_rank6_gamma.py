"""Eliminate the entire continuous rank-six right-profile branch, if an integer Γ-capacity witness >11 exists in the *fixed 24x30* X (the two hinges themselves lie in the common calibrated space). We do not treat an LP gap or restricted-rank bound as an unrestricted lower bound."""
from pathlib import Path
from fractions import Fraction
from residual_screen import *
from scipy.sparse import coo_matrix
from scipy.optimize import linprog
import numpy as np,json,subprocess,sys
p=Path(__file__).resolve().parent;t=p/'nativeGraph';K=json.load((t/'K5rank6profileSpace.json').open());P=json.load((t/'K5rank4_poly.json').open());src=json.load((t/'forced233699955_1.json').open());M=[[tuple(v)for v in r]for r in src['S']];A=[[tuple(map(Fraction,z))for z in r]for r in K['eq']];H=P['axes'];fixed=K['rows']
if 'cold'in sys.argv:ex='/tmp/ico9sixpure/r4rnkDD';A=A[::-1]
else:ex='/tmp/ico9sixpure/r4dd'
inputdata=f'{len(A)} 30\n'+'\n'.join(' '.join(f'{a} {b}'for a,b in r)for r in A)+'\n';R=subprocess.run([ex],input=inputdata,text=True,capture_output=True,check=True).stdout.split();nc,_,_,*rays=map(int,R);assert nc==len(set(rays));print('rank6 physically possible true right profiles positive cone DD rays',nc,'closure first pass',flush=True)
sups=[sum(1<<j for j,x in enumerate(r)if x!=O)for r in M];inter={(1<<30)-1}
for u in sups:inter|={u&v for v in list(inter)}
RS=set()
for Q in inter:
 g=0
 for r in rays:
  if r&~Q==0:g|=r
 if g:RS.add((sum(1<<i for i,s in enumerate(sups)if g&~s==0),g))
RS=sorted(RS);C=[(i,j)for i in range(24)for j in range(30)if sups[i]>>j&1];E={e:sum(1<<k for k,(a,b)in enumerate(RS)if a>>e[0]&1 and b>>e[1]&1)for e in C};rows=[];mm=[];added=set()
def fresh(g,d,e):
 if(g,d)not in added:rows.append((d,e));mm.append(g);added.add((g,d))
for e,g in E.items():fresh(g,1,e)
for i in fixed:fresh(sum(1<<k for k,(a,b)in enumerate(RS)if a>>i&1),2,(-1,i))
pairs={}
for ind,e in enumerate(C):
 i,j=e
 for f in C[:ind]:
  k,l=f
  if not E[e]&E[f]or sign(sub(mul(M[i][j],M[k][l]),mul(M[i][l],M[k][j])))<=0:continue
  pairs[E[e]|E[f]]=(*e,*f)
for step in range(20):
 A0=[];B=[]
 for j,m in enumerate(mm):
  while m:x=m&-m;m^=x;A0.append(j);B.append(x.bit_length()-1)
 sp=coo_matrix((-np.ones(len(A0)),(A0,B)),shape=(len(rows),len(RS))).tocsr();lp=linprog(np.ones(len(RS)),A_ub=sp,b_ub=-np.array([d for d,_ in rows]),bounds=(0,None),method='highs');assert lp.success;w=list(map(int,np.maximum(0,np.rint(-lp.ineqlin.marginals*1e6))));dem=sum(g*d for g,(d,e)in zip(w,rows));cap=[0]*len(RS)
 for g,m in zip(w,mm):
  if g:
   while m:b=m&-m;m^=b;cap[b.bit_length()-1]+=g
 cap=max(cap);print(step,'actual source rectangles',len(RS),'LP',lp.fun,'integer',dem,cap,'cut count',len(rows),flush=True)
 if dem>11*cap:
  z={'rays':rays,'rect':RS,'w':[[g,d,list(e)]for g,(d,e)in zip(w,rows)if g],'sum':dem,'capacity':cap};(t/'K5rank6RightGammaCertificate.json').write_text(json.dumps(z,separators=(',',':')));print('PASS strict global rank-six-right branch exclusion, independent candidate',flush=True);break
 use=[(1<<j,x)for j,x in enumerate(lp.x)if x>1e-9];viol=sorted((sum(x for t,x in use if t&m),m,e)for m,e in pairs.items()if(m,2)not in added);add=[(m,e)for x,m,e in viol if x<2-1e-7][:60]
 if not add:print('terminal LP no strict branch exclusion',flush=True);break
 for m,e in add:fresh(m,2,e)
