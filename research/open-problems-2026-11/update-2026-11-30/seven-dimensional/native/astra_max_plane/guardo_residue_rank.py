'''All original coordinates generic PROJECTIVE two-line families (not two fixed pencils). Converts a degree am-1 separator into residue constraints W*b_x^u*b_y^v of homogeneous degree m-1. The implementation computes the inverse equations directly in the bivariate truncated polynomial ring and then uses modular rank.''' 
import numpy as np,sys,random,math,time
from scipy.signal import fftconvolve
from five_centered_low_peak import low_peak_full
from guardo_generic_grid_rank import getlines

def matrices(a,m,p,seed):
 # Fix the two lines through P to be x=0,y=0, and other lines of forms 1+cx+dy. Enforce no three concurrent including at infinity by checking projective integer determinants modulo p.
 rng=random.Random(seed);det=lambda x,y,z:(x[0]*(y[1]*z[2]-y[2]*z[1])+x[1]*(y[2]*z[0]-y[0]*z[2])+x[2]*(y[0]*z[1]-y[1]*z[0]))%p
 lines=[(1,0,0),(0,1,0)]; slopes=[]
 while len(lines)<2*a:
  c,d=rng.randrange(1,p),rng.randrange(1,p); z=(c,d,1)
  if not all(det(x,y,z) for i,x in enumerate(lines) for y in lines[i+1:]):continue
  if any((x[0]*d-x[1]*c)%p==0 for x in lines):continue
  lines.append(z)
 U=lines[2:a+1];V=lines[a+1:];D=m;mask=np.add.outer(np.arange(m),np.arange(m))<m
 one=np.zeros((m,m),dtype=np.int64);one[0,0]=1;s=np.roll(one,1,axis=0);t=np.roll(one,1,axis=1)
 def mul(x,y):return np.rint(fftconvolve(x,y,mode='full')[:m,:m]).astype(np.int64)%p*mask
 def inv(f):
  assert f[0,0]==1;g=one.copy();v=1
  while v<m:g=mul(g,(2*one-mul(g,f))%p);v*=2
  return g
 def value(L,X,Y):
  q=one.copy();qx=0*one;qy=0*one
  for x,y,z in L:
   f=(one+x*X+y*Y)%p;qx=(mul(qx,f)+x*q)%p;qy=(mul(qy,f)+y*q)%p;q=mul(q,f)
  return q,qx,qy
 X,Y=s.copy(),t.copy();step=1
 while step<m:
  u,ux,uy=value(U,X,Y);v,vx,vy=value(V,X,Y);f=(mul(X,u)-s)%p;g=(mul(Y,v)-t)%p
  A=(u+mul(X,ux))%p;B=mul(X,uy);C=mul(Y,vx);E=(v+mul(Y,vy))%p;dv=inv((mul(A,E)-mul(B,C))%p);
  X=(X-mul(dv,(mul(E,f)-mul(B,g))%p))%p;Y=(Y-mul(dv,(mul(A,g)-mul(C,f))%p))%p;step*=2
 u=value(U,X,Y)[0];v=value(V,X,Y)[0];assert np.array_equal(mul(X,u),s) and np.array_equal(mul(Y,v),t)
 powersX=[one];powersY=[one]
 for j in range(a-2):powersX.append(mul(powersX[-1],X));powersY.append(mul(powersY[-1],Y))
 H=m-1; unknown=np.array([(xx,n-xx) for n in range(H) for xx in range(n+1)]).T;i0,j0=unknown; rows=[]
 for ux in range(a-1):
  for uy in range(a-1-ux):
   if ux+uy==0:continue
   v=mul(powersX[ux],powersY[uy]);
   for i in range(ux,H-uy+1):
    ix=i-i0;iy=H-i-j0;ids=(ix>=0)&(iy>=0);row=np.zeros(len(i0),np.uint8);row[ids]=v[ix[ids],iy[ids]];rows.append(row)
 A=np.array(rows);print('a,m,p,seed,rows,cols, U,V:',a,m,p,seed,A.shape,U,V,flush=True);return A
if __name__=='__main__':
 a,m,p,seed=map(int,sys.argv[1:]); start=time.monotonic();A=matrices(a,m,p,seed);ok,v=low_peak_full(A,p);print('RESIDUE full-pivot',ok,v,'time',round(time.monotonic()-start,2),flush=True)
