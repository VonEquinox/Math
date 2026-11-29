"""Rational, globally smooth, totally real first-unsafe (6,7) example;
verify red roots without assuming real coefficients imply real support.
Native x,y Hasse ranks over good reduction F1009 (not used to infer
the positive characteristic-zero code; that follows from the real local model)."""
import sys, sympy as s, numpy as np, math
delayed=len(sys.argv)>1 and sys.argv[1]=="delayed"
from verify_guardo_first_jumps import P,basis,rowrank,dtype_poly,mult
from verify_guardo_multipuncture import evalblock
x,y,z=s.symbols('x y z')
a,b,t=6,7,2;nh=4 if delayed else 5;E=s.prod(y-c for c in range(1,nh+1));H=(x-1)*(x-2)
K=x+2 if delayed else 1; L0=x+1 if delayed else 1; cols0=(1,2,-1) if delayed else (1,2)
slopes=[(1,4),(1,7),(1,11),(2,16),(2,21),(2,28)]
A=s.prod(x-o-l*y for o,l in slopes);den=10**20
F=s.expand(den*y*K*E+A);G0=s.expand(E*H*L0);Fh=s.Poly(F,x,y).homogenize(z).as_expr()
G=None
for L in [1+x+2*y,2+3*x-5*y,5-x+3*y]:
 v=s.expand(G0+F*L);Gh=s.Poly(v,x,y).homogenize(z).as_expr()
 def smooth(B,Bh):
  C=s.groebner([B,s.diff(B,x),s.diff(B,y)],x,y,modulus=P)
  if list(C.polys)!=[s.Poly(1,x,y,modulus=P)]:return False
  inf=Bh.subs({z:0,y:1});inf=s.Poly(inf,x,modulus=P)
  hdeg=s.Poly(B,x,y).total_degree()
  return inf.gcd(inf.diff()).degree()==0 and (inf.degree()==hdeg or (inf.degree()==hdeg-1))
 assert smooth(F,Fh)
 if smooth(v,Gh):G=v;print('globally nonsingular F and G by unit gradient ideal and squarefree infinity, good prime',P,'L',str(L),flush=True);break
assert G is not None
hor=[(o+l*c,c) for c in range(1,nh+1) for o,l in slopes];assert len(set(hor))==6*nh and all(u not in cols0 for u,c in hor)
print(len(hor),'horizontal rational points, distinct, no vertical grid nodes',flush=True)
vertical=[]
for X in cols0:
 f=s.Poly(F.subs(x,X),y); assert f.degree()==6
 for c in range(nh+1):
  u,v=f.eval(c-s.Rational(1,4)),f.eval(c+s.Rational(1,4))
  assert u*v<0
 rr=(f.exquo(s.Poly(y,y)) if X in (1,2) else f).set_modulus(P).monic();assert rr.gcd(rr.diff()).degree()==0
 assert all(rr.eval(j)%P for j in range(1,nh+1)) and (X not in (1,2) or rr.eval(0)%P)
 vertical.append(np.array([int(rr.nth(k))%P for k in range(rr.degree()+1)],dtype=np.int64))
print(6*len(cols0),'real vertical roots:',nh+1,'certified disjoint opposite-sign intervals per column; if this is 5, degree 6 forces the remaining root real/simple as well; 42 total distinct',flush=True)
for m,first in ([(1,10),(2,16),(3,21)] if delayed else [(1,10),(2,15),(3,20),(4,26),(5,32)]):
 for D in [first-1,first]:
  mons=basis(2,D);ders=basis(2,m-1);ev={}
  for u,v in mons:
   vv=[pow(xx,u,P)*pow(yy,v,P)%P for xx,yy in hor]
   for X,red in zip(cols0,vertical):
    w=dtype_poly([0]*v+[pow(X,u,P)],red);vv+=list(w)
   ev[u,v]=np.array(vv,dtype=np.int32)
  nt=len(ev[0,0]);R=np.zeros((nt*len(ders),len(mons)),np.int32)
  for i,(u,v) in enumerate(ders):
   for j,(h,k) in enumerate(mons):
    if h>=u and k>=v:R[nt*i:nt*(i+1),j]=math.comb(h,u)*math.comb(k,v)%P*ev[h-u,k-v]%P
  W=np.vstack([R]+[evalblock(2,D,m,(xx,0)) for xx in (1,2)])
  dim=rowrank(W)-rowrank(R);assert (dim>0)==(D==first),(m,D,dim)
  print('native Hasse m,D,nonzero dimension',m,D,dim,flush=True)
print('PASS 42 real geometric points; all independent original-coordinate good-reduction rank tests.',flush=True)
