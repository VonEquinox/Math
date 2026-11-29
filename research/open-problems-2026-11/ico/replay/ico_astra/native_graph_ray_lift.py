"""If the Gamma face containing a physical slack column is simplicial, its coefficients over all primitive balanced nonnegative shape rays are fixed uniquely! In general every left covector that annihilates each column's freedom jointly gives an exact rank lower bound for *every* possible coefficient lift."""
from k6_failure_graph_restriction import *
from refined_cnf import load
from sympy.polys.matrices import DomainMatrix
from sympy import QQ,Matrix
from sympy.polys.domains import QQ
from fractions import Fraction
from math import gcd
import os
def build(m):
 X=[v for i,v in enumerate(A)if not(m>>i&1)];raw=subprocess.run(['/tmp/ico9sixpure/elevenCoords'],text=True,input=' '.join(map(str,[len(X),*(a for v in X for a in v)]))+'\n',capture_output=True,check=True);n,p,c,*v=map(int,raw.stdout.split());rays=[]
 for k in range(n):
  q=v[33*k:33*k+33];mask,*z=q;assert mask==sum(1<<j for j,u in enumerate(z)if u);rays.append(z)
 R=Matrix(rays).T;M=load(False);se=[];P=[];Q=[];N=[];geom=[]
 for j in range(30):
  I=[k for k,z in enumerate(rays)if all(z[i]==0 for i in range(32)if B[j]>>i&1)];F=R[:,I];V=F.nullspace();e=(len(I),len(V));geom.append(e)
  # split exact real Q(phi) column into rational basis coefficients. Matrix may use sqrt5 basis or phi; the input tuples across rows must be actual slack.
  a,b=zip(*(M[i][j]for i in range(32)));aa,tt=F.gauss_jordan_solve(Matrix(a));bb,ss=F.gauss_jordan_solve(Matrix(b));aa=aa.subs(dict.fromkeys(tt,0));bb=bb.subs(dict.fromkeys(ss,0))
  P.append([0]*n);Q.append([0]*n)
  for k,x,y in zip(I,aa,bb):P[-1][k]=x;Q[-1][k]=y
  for t in V:
   w=[0]*n
   for k,x in zip(I,t):w[k]=x
   N.append(w)
  if not V:se.append(j)
 T=Matrix(N).T if N else Matrix.zeros(n,0);F=Matrix.hstack(*T.T.nullspace()).T if T.cols else Matrix.eye(n);U=F*Matrix(P).T;V=F*Matrix(Q).T;pr=1000003;zz=tuple(x for x in range(pr)if False)
 # R original normalized through phi coordinates; check mod two split primes. For rank lower ANY actual quotient common real basis, rational reduction preserves rank lower for a single nondegenerate embedding.
 from sympy import sqrt_mod
 def rankp(x,y):
  # phi^2-phi-1=0 vs raw data check original. 
  from sympy import GF
  return DomainMatrix.from_Matrix(x+y*fc).convert_to(GF(pp)).rank()
 print(m,'rays',n,'rank',R.rank(),'faces (#allowed,#unfixed)',Counter(geom),'fixed coefficient columns',se,'degrees of joint column ambiguity',T.rank(),'common projection rows',F.rows,flush=True)
 return R,P,Q,N,se,geom
if __name__=='__main__':build(int(sys.argv[1]))
