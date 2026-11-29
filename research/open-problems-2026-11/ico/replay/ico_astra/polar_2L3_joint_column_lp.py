"""Universal many-component row/column capacity dual on a true three-pair signed root. Ignore all coupling of column coefficients between different targets, but sum the marked raw cones BEFORE applying the 30 simultaneous physical upper bounds. A genuine possible globally required exterior cell need not be absent from any enclosing rectangle. The LP only discovers nonnegative weights; enforce every exact dominance inequality in Q(phi) by scaling afterwards. No floating success is accepted."""
from polar_2L3_exact_five import *
from polar_r2_3line_common_residual import null
from scipy.optimize import linprog
from itertools import combinations
import numpy as np
from fractions import Fraction as Q
from collections import Counter
from functools import lru_cache
from polar_rankone_five_bands import fl
@lru_cache(None)
def allvectors(D,r):
 js=list(bits(r));keep={k for j in Bc if j not in D for k in Bc[j]};B=ker([[row[i]for i in js]for k,row in enumerate(Bal)if k in keep]);T=list(zip(*B));V=JDD(set(t for t in map(tuple,T)if any(x!=O for x in t)),len(B));w=[]
 for v in V:
  a=[O]*30
  for i,row in zip(js,T):a[i]=qdot(row,v)
  assert all(sign(x)>=0 for x in a);w.append(nr(tuple(a)))
 return tuple(sorted(set(w)))
def go(K,p,mode):
 U=geometry(K,p);pr=[sum(1<<j for k,j in enumerate(K)if t>>k&1)for t in p];allv=set(z for l in(0,1)for z in U[l]);
 for g in groups(mode):
  t=reduce(or_,(pr[l]for l in g),0);D=tuple(j for j in K if not(t>>j&1));
  for l in g:
   r=reduce(or_,map(masks,U[l]),0);V=allvectors(D,r);allv.update(V)
 print('true marked root',K,p,'actual full Γ nonnegative cone rays allowed over all marked groups',len(allv),flush=True);A=sorted(allv);E=[(i,j)for i in range(30)for j in range(32)if S[i][j]!=O and j not in K];ix={e:k for k,e in enumerate(E)};ub=[O]*len(E);W=[]
 for j in range(32):
  if j in K:continue
  js=[i for i in range(30)if S[i][j]!=O];P=[r for r in A if not any(r[k]!=O for k in range(30)if S[k][j]==O)];M=np.array([[fl(r[i])for i in js]for r in P]);b=np.array([fl(S[i][j])for i in js]);
  for l,i in enumerate(js):
   if not P or not any(r[i]!=O for r in P):ub[ix[i,j]]=S[i][j];W.append([i,j,[],['0','0']]);continue
   sol=linprog(b,A_ub=-M,b_ub=-M[:,l],bounds=(0,None),method='highs');assert sol.success
   if sol.fun>=b[l]-1e-7:continue
   w0=[(k,int(round(v*10**7)))for k,v in zip(js,sol.x)if v>1e-11];w=[(k,n)for k,n in w0 if n];rat=[]
   for r in P:
    if r[i]==O:continue
    y=sumq(mul((n,0),r[k])for k,n in w);assert sign(y)>0;rat.append(div(r[i],y))
   a=max(rat,key=keyq);assert all(sign(sub(mul(a,sumq(mul((n,0),r[k])for k,n in w)),r[i]))>=0 for r in P)
   lb=sub(S[i][j],mul(a,sumq(mul((n,0),S[k][j])for k,n in w)));assert sign(lb)>0;ub[ix[i,j]]=lb;W.append([i,j,w,[str(x)for x in a]])
 # Whole physical partial cone Γ_K is allowed for all q outside labels. Test if q+1 compulsory physical cells already force impossible posteriors without choosing any of the marked sheet faces.
 Y=outrect(K);need=[i for i,z in enumerate(ub)if z!=O];cy=[];q=3 if mode=='SSS'else 4
 for k in need:
  i,j=E[k];cy.append(sum(1<<a for a,(r,c)in enumerate(Y)if r>>i&c>>j&1))
 def clique(ls,n):
  if n==1:return ls[:1]or None
  for s,u in enumerate(ls):
   if len(ls)-s<n:return None
   v=clique([a for a in ls[s+1:]if not(cy[a]&cy[u])or comp(a,u)],n-1)
   if v:return [u]+v
  return None
 @lru_cache(None)
 def comp(u,v):
  e,g=need[u],need[v];i,j=E[e];a,b=E[g];return sign(sub(mul((q,0),mul(S[i][b],S[a][j])),mul(ub[e],ub[g])))<0
 o=clique(sorted(range(len(need)),key=lambda k:cy[k].bit_count()),q+1);cst=[]if not o else [list(E[need[l]])for l in o];print('strict compulsory cells without any true twin target branching',len(need),'of',len(E),'global exterior posterior clique',cst,flush=True);return [K,p,[[str(a),str(b)]for a,b in ub],cst,W]
if __name__=='__main__':
 import os;os.environ['ICO_JOINT_DD']='/tmp/ico_joint_20d';mode='SSS';ix=int(sys.argv[1]);K,*_,P=json.loads((h/f'polar_r2_2l3_{mode}_5.json').read_text())[ix];R=[]
 for p,n in P:R.append(go(tuple(K),tuple(p),mode));(h/f'polar_2L3_joint_column_{ix}.json').write_text(json.dumps(R,separators=(',',':'))+'\n')
