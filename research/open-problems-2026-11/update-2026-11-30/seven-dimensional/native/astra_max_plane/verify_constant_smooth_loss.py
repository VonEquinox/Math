"""Independent original-coordinate Hasse verification of the sharp critical
degree saving (constant multiplier model). No analytic inverses or residues.
C: y=H(x)^q J(x), G: H(x)-lambda*y^b with H=prod (x-i); white sites (i,0).
Residual red points counted over the whole algebraic closure via their
finite etale coordinate algebra F_p[x]/(H^(qb-1)J^b-1/lambda).
The affine lowest curve is irreducible (global smoothing proved separately)."""
import numpy as np, math,sys
from verify_delayed_staircase import P,poly,conv,powpoly,erem,hpoly
from verify_guardo_first_jumps import rowrank,basis,dtype_poly,mult
from verify_guardo_multipuncture import evalblock
def run(a,t,m):
 q,r=divmod(a,t);b=a+t-1;H=hpoly(t);J=powpoly(poly([1,1]),r);A=conv(powpoly(H,q),J)
 for w in range(1,50):
  red=conv(powpoly(H,q*b-1),powpoly(J,b));red[0]=(red[0]-w)%P
  u,v=red.copy(),red[1:]*np.arange(1,len(red))%P
  while len(v):u,v=v,erem(u,v)
  if len(u)==1:break
 else:raise ValueError('all w failed')
 assert len(red)==a*b-t+1 and all(sum(int(c)*pow(i,k,P) for k,c in enumerate(red))%P for i in range(1,t+1))
 K=min(m-1,q-1);dmin=m*a+a-2-K
 ds=tuple(range(max(0,dmin-1),dmin+2)); cols=basis(2,max(ds));ders=basis(2,m-1);N=len(red)-1
 xx=dtype_poly([0,1],red);yy=dtype_poly(A,red);mons={(0,0):dtype_poly([1],red)}
 for i,j in cols[1:]:mons[i,j]=mult(mons[i-1,j],xx,red) if i else mult(mons[i,j-1],yy,red)
 Z=np.zeros((N*len(ders),len(cols)),np.int32)
 for k,(u,v) in enumerate(ders):
  for l,(s,h) in enumerate(cols):
   if s>=u and h>=v:Z[k*N:(k+1)*N,l]=math.comb(s,u)*math.comb(h,v)%P*mons[s-u,h-v]%P
 for D in ds:
  n=len(basis(2,D));B=Z[:,:n];W=np.vstack([B]+[evalblock(2,D,m,(i,0)) for i in range(1,t+1)])
  dim=rowrank(W)-rowrank(B);k=m*a+a-2-D
  if m<=q and k>=0:assert dim== (math.comb(m-k+1,2) if 0<=k<m else 0),(a,t,m,D,dim)
  assert (dim>0)==(D>=dmin),(a,t,m,D,dim,dmin)
  print('a,b,t,q,r,m,D,raw shortened dimension',a,b,t,q,r,m,D,dim,flush=True)
 return len(ds)
if __name__=='__main__':
 todo=[(4,2,1),(4,2,2),(4,2,3),(5,2,2),(5,2,3),(6,2,3),(6,2,4),(7,2,3),(7,2,4),(6,3,3),(7,3,3),(8,2,4)]
 print('PASS',sum(run(*t) for t in todo),'native comparisons',flush=True)
