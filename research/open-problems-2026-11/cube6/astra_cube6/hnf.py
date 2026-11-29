from core import *
import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form
import time, json,os
U=sp.Matrix(A.tolist());t=time.monotonic()
# use real (1..6) incidence of nonnegative 0/1 hyperplanes; submatrix (2^6-1)^2 det factors from Boolean inclusion. compute HNF with known determinant multiple.
select=[j for j,b in enumerate(B) if all(c<=1 for c in b[:6])]
d=abs(U[:,select].det(method='domain-ge'));print('first det',d, flush=True)
H=hermite_normal_form(U,D=sp.ZZ(d));print('Hdet',H.det(),'diag',[H[i,i] for i in range(63) if H[i,i]!=1], 'sec',time.monotonic()-t);print('all ok',all(all(c.q==1 for c in H.inv()*sp.Matrix(target(11,p))) for p,c in P))
print('H [last]', [(i,list(H.row(i))) for i in range(63) if H[i,i]!=1])
