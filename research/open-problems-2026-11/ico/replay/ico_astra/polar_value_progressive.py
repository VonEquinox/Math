"""Across independently shape-relaxed columns of a common Γ face, cap the charged SUM at original slack values, not the rectangular binary mark. Y*V nonnegative so original entry capacity applies. Numerical cutting-plane discovery ONLY until dual upper bound and W are certified exactly."""
from polar_dd_audit import I,H,A,B,S,dd,physical,equations
from refined_cnf import O,here
from positive_orbits import G
from itertools import combinations
from fractions import Fraction as Q
from collections import Counter
import numpy as np,json,sys,subprocess
from scipy.optimize import linprog
from math import sqrt
def pre(D):
 K=equations(D,H,A,I);inp=' '.join(map(str,[len(K),*(x for r in K for x in r)]))+'\n';ls=subprocess.run(['/tmp/ico_polar_dd','vectors'],input=inp,text=True,check=True,capture_output=True).stdout.splitlines();N,m,p,*rs=map(int,ls[0].split());L=np.zeros((N,30));vals=[]
 for z,l in enumerate(ls[1:]):
  a=l.split();assert int(a[0])==rs[z];v=[tuple(map(Q,a[1+2*i:3+2*i]))for i in range(30)];vals.append(v)
  for i,(x,y)in enumerate(v):L[z,i]=float(x)+float(y)*(1+sqrt(5))/2
 Y,N1=dd(D,'/tmp/ico_polar_dd');assert N==N1;G0=[g for g in G if {g[j]for j in physical(D)}==set(physical(D))];E={(i,j)for i in range(30)for j in range(32)if S[i][j]!=O};oi={};sizes=[]
 while E:
  i,j=min(E);o={(g[32+i],g[j])for g in G0};assert o<=E;E-=o
  for e in o:oi[e]=len(sizes)
  sizes.append(len(o))
 def gm(a,g,t,n):return sum(1<<g[t+i]for i in range(n)if a>>i&1)
 T=set(Y);types=[];qS=np.asarray([[float(a)+float(b)*(1+sqrt(5))/2 for a,b in u]for u in S])
 while T:
  r,c=min(T);o={(gm(r,g,32,30),gm(c,g,0,32))for g in G0};assert o<=T;T-=o;src=[i for i in range(N)if not(rs[i]&~r)];rows=[i for i in range(30)if r>>i&1];stab=[g for g in G0 if gm(r,g,32,30)==r and gm(c,g,0,32)==c];JS={j for j in range(32)if c>>j&1};rowsd=[]
  while JS:
   j=min(JS);jj={g[j]for g in stab};assert jj<=JS;JS-=jj
   # A_ki = ray_k(i)/S_ij; if factor contributes x, then x_i/S_ij ≤1 in every original cell.
   MM=L[np.ix_(src,rows)]/qS[rows,j][None,:];assert MM.min()>-1.e-10
   oo=np.asarray([oi[(i,j)]for i in rows]);rowsd.append((len(jj),j,src,rows,MM,oo))
  types.append((r,c,rowsd))
 return sizes,types,rs,vals
def solve(D):
 sz,T,rs,V=pre(D);sz=np.asarray(sz);nv=len(sz);cuts=[];keys=set();print('polar Γ face capacities',D,'cell orbit variables',nv,'face orbit constraints',len(T),'LPs for one complete separation',sum(len(u)for r,c,u in T),flush=True)
 best=0
 for it in range(300):
  if not cuts:w=np.ones(nv)
  else:
   a=linprog(-sz,A_ub=np.asarray(cuts),b_ub=np.ones(len(cuts)),bounds=(0,1),method='highs');assert a.success;w=a.x
  nadd=0;worst=0.;allcost=[]
  for r,c,J in T:
   gain=np.zeros(nv);lpv=[]
   for mult,j,src,rows,M,oo in J:
    C=M@w[oo]
    if len(src)==1:
     z=np.array([1/M[0].max()]);lam=None
    else:
     a=linprog(-C,A_ub=M.T,b_ub=np.ones(len(rows)),bounds=(0,None),method='highs');assert a.success;z=a.x;lam=-a.ineqlin.marginals
    p=z@M;assert p.min()>-1.e-6 and p.max()<1.0000001
    np.add.at(gain,oo,mult*p)
   c0=float(w@gain);worst=max(worst,c0);allcost.append(c0)
   if c0>1+1.e-8:
    k=tuple(np.rint(gain*1.e9).astype(np.int64))
    if k not in keys:keys.add(k);cuts.append(gain);nadd+=1
  print('iter',it,'relaxed max estimate',float(sz@w),'feasible numerical after rescale',float(sz@w)/worst,'maxcharge',worst,'new',nadd,flush=True)
  ratio=float(sz@w)/worst
  if ratio>best+.002:
   best=ratio;name='_'.join(map(str,D));(here/f'polar_value_progress_{name}.json').write_text(json.dumps({'drop':D,'weights':w.tolist(),'numerical_total':float(sz@w),'orbit_sizes':sz.tolist(),'face_values':allcost,'iteration':it,'numerical_normalized_value':ratio},separators=(',',':'))+'\n')
  if nadd==0 or (len(D)>0 and float(sz@w)/worst>11.01):
   name='_'.join(map(str,D))if D else 'full';(here/f'polar_value_capacity_{name}.json').write_text(json.dumps({'drop':D,'weights':w.tolist(),'numerical_total':float(sz@w),'orbit_sizes':sz.tolist(),'face_values':allcost},separators=(',',':'))+'\n');break
if __name__=='__main__':solve(list(map(int,sys.argv[1:])))
