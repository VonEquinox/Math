"""Complete native 4+1/3+2 confluent flags in exact integer arithmetic."""
import sympy as s,itertools,sys,time,json
from math import lcm,gcd,comb
from pathlib import Path
from functools import reduce
from collections import defaultdict
from sympy.polys.matrices import DomainMatrix
def weights(w,cap):
 if not w:yield ();return
 for i in range(cap//w[0]+1):
  for a in weights(w[1:],cap-i*w[0]):yield(i,)+a
def build(a,b,D):
 v=s.symbols('c2:6');t=s.symbols('t');F=t**5-3*t**4+sum(a*t**(3-i)for i,a in enumerate(v))
 A=[s.expand(F.diff(t,4-i).subs(t,1)/s.factorial(4-i))for i in range(1,5)]
 B=[F.subs(t,3),F.diff(t).subs(t,3),F.diff(t,2).subs(t,3)/2,F.subs(t,-3)];y=s.symbols('y:4')
 ev=s.solve([j-k for j,k in zip(B,y)],v,dict=True)[0];zero=(0,0,0,0)
 white={v[j]:s.binomial(5,j+2)*(-s.Rational(3,5))**(j+2)for j in range(4)}
 norm=[];cs=[];white_i=[]
 for p in A:
  q=s.expand(p.subs(ev));st=[q.subs(dict.fromkeys(y,0))]+[q.coeff(yy)for yy in y];d=lcm(*(z.q for z in st));z=[int(vv*d)for vv in st];g=reduce(gcd,z);z=[v//g for v in z];cs.append(z);norm.append(s.Rational(d,g));white_i.append(s.factor(p.subs(white)*d/g))
 sh=[t for t in weights([2,3,4,5],D)if sum((j+1)*v for j,v in enumerate(t))>=a]
 rows=list(weights([3,2,1,2],b-1));rid={r:i for i,r in enumerate(rows)};ent={};wt=(3,2,1,2)
 def mult(poly,j):
  res=defaultdict(int);C=cs[j]
  for u,z in poly.items():
   res[u]+=C[0]*z
   for i in range(4):
    if not C[i+1]:continue
    nv=list(u);nv[i]+=1;nv=tuple(nv)
    if nv in rid:res[nv]+=C[i+1]*z
  return {x:v for x,v in res.items()if v}
 col=0
 def dfs(j,fac,va,deg):
  nonlocal col
  if j==4:
   if va>=a:
    for x,vv in fac.items():ent[(rid[x],col)]=vv
    col+=1
   return
  while deg<=D:
   dfs(j+1,fac,va,deg);va+=1+j;deg+=2+j;fac=mult(fac,j)
 dfs(0,{zero:1},0,0);assert col==len(sh)
 M=s.MutableSparseMatrix(len(rows),len(sh),ent);return M,sh,white_i,norm
def run(a,b,D,path=None):
 tm=time.monotonic();M,sh,white,norm=build(a,b,D)
 print('A,B,D integer confluent matrix',a,b,D,M.shape,'nnz',len(M.todok()),flush=True)
 dm=DomainMatrix.from_Matrix(M);K=dm.nullspace().to_Matrix();print('complete exact rational rank',len(sh)-K.rows,'nullity',K.rows,'time',round(time.monotonic()-tm,2),flush=True)
 forms=[]
 for j in range(K.rows):
  st=list(map(int,K.row(j)));g=reduce(gcd,st);st=[v//g for v in st]
  assert M*s.Matrix(st)==s.zeros(M.rows,1)
  W=sum(z*s.prod(e**i for e,i in zip(white,u))for z,u in zip(st,sh));print('white nonzero?',bool(W),'bits',max(abs(v).bit_length()for v in st),flush=True)
  forms.append({'terms':[(u,z)for u,z in zip(sh,st)if z],'white':str(W)})
 if path:Path(path).write_text(json.dumps({'A':a,'B':b,'D':D,'normalization':[str(z)for z in norm],'forms':forms},separators=(',',':'))+'\n')
if __name__=='__main__':run(*[int(v)for v in sys.argv[1:4]],*sys.argv[4:])
