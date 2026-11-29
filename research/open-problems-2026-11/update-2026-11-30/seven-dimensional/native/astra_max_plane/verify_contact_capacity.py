"""Native entire-red Hasse ranks vs. exact contact-partition capacity.
a,b generators y-f(x), H(x)+lambda*y^b with f=prod(x-i)^c_i;
only the finite-red quotient appears in original-coordinate evaluation.
Optionally takes the explicit globally smooth, totally-real two-column
line arrangement instead of the graph. No inverse-series/CB/capacity solver."""
import sys,numpy as np,math
from verify_delayed_staircase import P,poly,hpoly,conv,powpoly,erem
from verify_guardo_first_jumps import rowrank,basis,mult,dtype_poly
from verify_guardo_multipuncture import evalblock
from functools import reduce
def squarefree(z):
 u,v=z.copy(),z[1:]*np.arange(1,len(z))%P
 while len(v):u,v=v,erem(u,v)
 return len(u)==1
def graph(cs,mmax,ks):
 t=len(cs);a=sum(cs);b=a+t-1;H=hpoly(t);f=reduce(conv,[powpoly(poly([-i,1]),c) for i,c in enumerate(cs,1)]);D=mmax*a+a-2-min(ks)
 red0=reduce(conv,[powpoly(poly([-i,1]),c*b-1) for i,c in enumerate(cs,1)])
 for w in range(1,100):
  red=red0.copy();red[0]=(red[0]+w)%P
  if squarefree(red):break
 else:raise ValueError('no good reduction')
 x=dtype_poly([0,1],red);y=dtype_poly(f,red);M={(0,0):dtype_poly([1],red)}
 for h,q in basis(2,D)[1:]:M[h,q]=mult(M[h-1,q],x,red) if h else mult(M[h,q-1],y,red)
 return native(cs,mmax,ks,M,'graph')
def real(cs,mmax,ks):
 import sympy as s
 t=len(cs);a=sum(cs);b=a+t-1;x,y=s.symbols('x y');E=s.prod(y-i for i in range(1,a));H=s.prod(x-i for i in range(1,t+1));o=[j for j,c in enumerate(cs,1) for _ in range(c)];slopes=[4,7,11,16,21,28,36,45,55,66][:a]
 A=s.prod(x-i-l*y for i,l in zip(o,slopes));den=10**32
 F=s.expand(den*y*E+A);hor=[(i+l*j,j) for j in range(1,a) for i,l in zip(o,slopes)]
 assert len(hor)==len(set(hor)) and all(i>t for i,j in hor)
 vertical=[]
 for X in range(1,t+1):
  V=s.Poly(F.subs(x,X),y)
  assert all(V.eval(c-s.Rational(1,4))*V.eval(c+s.Rational(1,4))<0 for c in range(a))
  R=V.exquo(s.Poly(y,y)).set_modulus(P).monic();assert R.gcd(R.diff()).degree()==0 and all(R.eval(j)%P for j in range(a))
  vertical.append(np.array([int(R.nth(k))%P for k in range(a)],dtype=np.int64))
 D=mmax*a+a-2-min(ks);M={}
 for u,v in basis(2,D):
  q=[pow(xx,u,P)*pow(yy,v,P)%P for xx,yy in hor]
  for X,red in enumerate(vertical,1):q+=list(dtype_poly([0]*v+[pow(X,u,P)],red))
  M[u,v]=np.array(q,dtype=np.int32)
 return native(cs,mmax,ks,M,'totally-real')
def native(cs,mmax,ks,M,tag):
 t=len(cs);a=sum(cs);b=a+t-1;z=0;N=a*b-t;assert len(M[0,0])==N
 for m in range(2,mmax+1):
  ders=basis(2,m-1);cols=basis(2,m*a+a-2-min(ks));B=np.zeros((N*len(ders),len(cols)),np.int32)
  for i,(u,v) in enumerate(ders):
   for j,(h,k) in enumerate(cols):
    if h>=u and k>=v:B[i*N:(i+1)*N,j]=math.comb(h,u)*math.comb(k,v)%P*M[h-u,k-v]%P
  for k in ks:
   D=m*a+a-2-k;n=len(basis(2,D));R=B[:,:n];W=np.vstack([R]+[evalblock(2,D,m,(i,0)) for i in range(1,t+1)]);dim=rowrank(W)-rowrank(R)
   rhs=sum(max(0,e-k-sum(max(0,e-c) for c in cs)) for e in range(1,m+1))
   if k>=1: assert dim==rhs,(tag,cs,m,k,dim,rhs)
   elif t>=3 or len(set(cs))>1: assert dim==rhs,(tag,cs,m,k,dim,rhs)
   else: assert rhs<=dim<=rhs+int(m>=2*min(cs)),(tag,cs,m,k,dim,rhs)
   z+=1
   print(tag,'contacts',cs,'a,b,m,k,D,dim,line-only',a,b,m,k,D,dim,rhs,flush=True)
 return z
if __name__=='__main__':
 realflag=len(sys.argv)>1 and sys.argv[1]=='real'
 todo=([( (2,4),5,[1,2]),((3,3),5,[1,2]),((1,5),3,[1])] if realflag else
       [((2,4),5,[1,2]),((3,3),5,[1,2]),((1,5),3,[1]),((2,2,3),4,[1,2]),((2,3,3),4,[1,2])])
 print('PASS',sum((real if realflag else graph)(*args) for args in todo),'complete original red/white comparisons',flush=True)
