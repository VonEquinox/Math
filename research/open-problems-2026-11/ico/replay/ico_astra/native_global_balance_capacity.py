"""A source is fully calibrated iff Au=0, no condition on the lift dimension.
Only valid, actual ray/cell assignments are used. Negative combinatorial
capacities are upper bounds on the number of complete ORIGINAL physical
columns at once, not a bound on the total number of native failure columns
of a factorization of higher residual rank."""
from native_graph_disconnected_k2_types import *
from functools import reduce
from operator import or_
from fractions import Fraction
from itertools import combinations
def ge():
 G,H=getray(0);C0=load(False);good=[i for i,c in enumerate(H)if c.bit_count()>=2];assert len(G)==54 and len(good)==12 and all(H[i].bit_count()==10 for i in good)and all(not H[i]for i in set(range(54))-set(good));H=[H[i]for i in good];G=Matrix([G[i]for i in good]).T;S=[];X=[]
 for j in range(30):
  I=[i for i,c in enumerate(H)if c>>j&1];F=G[:,I];assert len(I)==4 and F.rank()==4;d=[F.gauss_jordan_solve(Matrix([r[j][s]for r in C0]))[0]for s in (0,1)];z=[(Fraction(a),Fraction(b))for a,b in zip(*d)];assert all(sign(q)>0 for q in z);S.append(sum(1<<i for i in I));X.append([(i,a.numerator,a.denominator,b.numerator,b.denominator)for i,(a,b)in zip(I,z)])
 assert all(v.bit_count()==4 for v in S)and len(set(S))==30
 info=[(a,sum(1<<j for j,s in enumerate(S)if a&s==a))for a in range(1,1<<12)];ra=[(a,b)for a,b in info if b.bit_count()>=2];print('verified global calibrated Gamma0',len(good),'every real physical column has exactly four positive coefficients; possible one-true-label supports (>=two genuine native columns) histogram',Counter((a.bit_count(),b.bit_count())for a,b in ra),'total',len(ra),flush=True)
 f=T/'globalBalancedCap.dat';f.write_text(str(len(ra))+'\n'+' '.join(map(str,S))+'\n'+'\n'.join(f'{a} {b}'for a,b in ra)+'\n');return S,X,ra
if __name__=='__main__':ge()
