"""Five-target critical orbit. Nonnegative affine coordinate on its square subconfiguration has equal weights on the two adjacent marked base points. Exact joint shape bounds via elementary rational-padding dual Farkas tests."""
from polar_rankone_integer import profiles,G,S,dd,h
from polar_value_capacity import pre
from refined_cnf import O,sign
from construct_ico import add,sub,mul,neg
from residual_screen import div
from fractions import Fraction as Q
from functools import cmp_to_key
from scipy.optimize import linprog
import numpy as np,json,sys
from math import sqrt
from itertools import combinations
D=(0,2,4,6,8);base=D[:4];ap=D[-1];phi=(1+sqrt(5))/2;keyq=cmp_to_key(lambda a,b:sign(sub(a,b)));fl=lambda x:float(x[0])+phi*float(x[1])
def sumq(X):
 a=b=0
 for u,v in X:a+=u;b+=v
 return(a,b)
def catalog():
 G0=[g for g in G if {g[j]for j in D}==set(D)];crop=lambda t,g:sum(1<<g[j]for j in D if t>>j&1);P=sorted({min(tuple(sorted(crop(t,g)for t in p))for g in G0)for p in profiles(D)});assert len(P)==35;return P
def bands(prof,M,V):
 # y_{lr} normalizes a marked ray by its common base coefficient (or apex coefficient for an apex-only label). When present the apex value is relaxed to a separately nonnegative combination of the SAME rays.
 F=[];Gfrom=[];sr=[];cset=[]
 for l,t in enumerate(prof):
  J=[j for j in D if t>>j&1];B=[j for j in base if t>>j&1];assert not B or len(B)==2 and len(set(B)&{0,6})==len(set(B)&{2,4})==1
  R=[a for a,x in enumerate(M)if all(all(not(x>>i&1)or S[i][j]!=O for i in range(30))for j in J)];assert R
  for v in R:cset.append((l,v,set(B)if B else {ap},0))
  if B and ap in J:
   for v in R:cset.append((l,v,{ap},1))
 var=len(cset);es=[(i,j)for j in D for i in range(30)if S[i][j]!=O];g=[[V[v][i]if j in J else O for l,v,J,side in cset]for i,j in es];s=[S[i][j]for i,j in es];gf=np.asarray([[fl(x)for x in r]for r in g]);sf=np.asarray(list(map(fl,s)))
 # All candidate duals must certify EVERY column, even if some equality rows are redundant.
 nz=[[(r,g[r][a])for r in range(len(es))if g[r][a]!=O]for a in range(var)];assert all(nz)
 def cert(c):
  z=linprog([fl(x)for x in c],A_eq=gf,b_eq=sf,bounds=(0,None),method='highs');assert z.success,z.message
  H=10**7;y=np.floor(z.eqlin.marginals*H).astype('int64').tolist()
  for it in range(25):
   good=True
   for a,vv in enumerate(nz):
    v=sumq((y[r]*u,y[r]*v)for r,(u,v)in vv if y[r]);x=sign(sub((H*c[a][0],H*c[a][1]),v))
    if x<0:good=False;break
   if good:break
   y=[t-1 for t in y]
  assert good
  a,b=sumq((t*u,t*v)for t,(u,v)in zip(y,s)if t);return(Q(a,H),Q(b,H))
 L=[];U=[];known=[];Gcert=0
 for l in range(len(prof)):
  lo=[];hi=[];force=0
  for i in range(30):
   cc=[V[v][i]if u==l and not z else O for u,v,J,z in cset]
   if any(t!=O for t in cc):
    a=cert(cc);b=neg(cert([neg(x)for x in cc]));a=max(a,O,key=keyq);assert sign(sub(b,a))>=0
   else:a=b=O
   lo.append(a);hi.append(b);Gcert+=int(a!=O)
   if a!=O:force|=1<<i
   elif any(z and u==l and V[v][i]!=O for u,v,J,z in cset):
    cc=[V[v][i]if u==l and z else O for u,v,J,z in cset];a1=cert(cc)
    if sign(a1)>0:force|=1<<i
  L.append(lo);U.append(hi);known.append(force)
 return L,U,known,var,Gcert
def run_case(ix,Y,M,V):
 P=catalog();pr=P[ix];L,U,known,var,Z=bands(pr,M,V);s=len(pr);mext=11-s;lower={}
 for j in set(range(32))-set(D):
  z=sum(1<<i for i in range(30)if S[i][j]==O);caps=[]
  for l in range(s):
   if z&known[l]:caps.append(O);continue
   m=[div(S[i][j],L[l][i])for i in range(30)if L[l][i]!=O];caps.append(min(m,key=keyq)if m else None)
  for i in range(30):
   u=S[i][j];same=sumq(min(u,mul(U[l][i],m),key=keyq)if m is not None else (O if U[l][i]==O else u)for l,m in enumerate(caps));lo=sub(u,same)
   if sign(lo)>0:lower[i,j]=lo
 E=sorted(lower);R=set()
 for r,c in Y:
  a=tuple(k for k,(i,j)in enumerate(E)if r>>i&c>>j&1)
  if a:R.add(a)
 RL=sorted(R);alln=len(E);t=np.array([i for i,j in E]);w=f'/tmp/ico_polar_k5p{ix}.dat';print('profile',ix,'marked/ext',s,mext,'shape vars',var,'positive bounds',Z,'forced exterior cells',alln,'pure',sum(a==S[i][j]for (i,j),a in lower.items()),'rect traces',len(RL),flush=True)
 from scipy.sparse import csc_matrix
 rows=[];cols=[]
 for n,a in enumerate(RL):rows.extend([n]*len(a));cols.extend(a)
 A=csc_matrix((np.ones(len(rows),dtype='float32'),(rows,cols)),shape=(len(RL),len(E)));lp=linprog(-np.ones(alln),A_ub=A,b_ub=np.ones(len(RL)),bounds=(0,None),method='highs');assert lp.success
 wi=np.rint(lp.x*10**7).astype(np.int64).tolist();D0=sum(wi);Mx=max(sum(wi[i]for i in a)for a in RL);print('profile',ix,'fractional lower',D0,Mx,mext,'times max',mext*Mx,'strict?',D0>mext*Mx,flush=True)
 if D0>mext*Mx or D0<=(mext-1)*Mx:return
 bad=[[b for b,(p,q)in enumerate(E[:t])if i!=p and j!=q and sign(sub(mul(lower[i,j],lower[p,q]),mul(S[i][q],S[p][j])))>0]for t,(i,j)in enumerate(E)]
 with open(w,'w')as f:
  print(len(E),len(RL),Mx,file=f)
  for a,b in zip(wi,bad):print(a,len(b),*b,file=f)
  for a in RL:print(len(a),*a,file=f)
 import subprocess
 p=subprocess.run(['/tmp/ico_polar_fixedN',str(mext),'240'],stdin=open(w),check=True,text=True,capture_output=True);print('profile',ix,p.stdout.strip(),flush=True)
if __name__=='__main__':
 _,_,M,V=pre([]);Y,_=dd(D,'/tmp/ico_polar_dd')
 for i in map(int,sys.argv[1:]):run_case(i,Y,M,V)
