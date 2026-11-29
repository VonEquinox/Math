import sys,subprocess,numpy as np,warnings,json,struct
from pathlib import Path
from fractions import Fraction as F
from scipy.optimize import linprog
from sparsity_threshold_generate import sig
from sympy import Matrix,Rational
from math import comb
warnings.filterwarnings('ignore');P=Path(__file__).parent
N,r,d=map(int,sys.argv[1:]);m=N//2;raw=subprocess.run(['/tmp/sparshape',str(N),str(r),str(d)],stdout=subprocess.PIPE,check=True).stdout;i=0;B=[];A=[];H=sum(F(1,j)for j in range(1,N))
while i<len(raw):
 l=struct.unpack_from('i',raw,i)[0];i+=4
 q=struct.unpack_from('i'*l,raw,i);i+=4*l;a=np.frombuffer(raw,dtype='float64',count=m,offset=i);i+=8*m;B.append(q);A.append(a)
A=np.array(A).T;z=linprog(np.ones(len(B)),A_ub=-A,b_ub=-np.ones(m),options=dict(threads=1));print('dimension',N-1,'r',r,'partial pool gap',z.fun-float(H),flush=True)
if z.fun-float(H)>=1e-7:
 v=-z.ineqlin.marginals; c=np.rint(v*10**5).astype(int).tolist();(Path('/tmp')/f'sparseTrial_N{N}_s{r}.json').write_text(json.dumps(dict(N=N,smin=r,mode='no',weights=c)))
if z.fun-float(H)<1e-7:
 st=linprog(np.zeros(len(B)),A_eq=A,b_eq=np.ones(m),options=dict(threads=1));I=np.flatnonzero(st.x>1e-8);Bb=[(*B[j],*((1,)*(N-2-sum(B[j]))))for j in I];V=[sig(N,b)for b in Bb];M=Matrix([[Rational(row[i].numerator,row[i].denominator)for row in V]for i in range(m)]);sol,param=M.gauss_jordan_solve(Matrix.ones(m,1));assert not param.rows and all(x>0 for x in sol);D=dict(N=N,smin=r,mode='yes',weights=[(list(x),str(v))for x,v in zip(Bb,sol)]);(P/'certificate_examples'/f'sparseSample_N{N}_s{r}.json').write_text(json.dumps(D,separators=(',',':'))+'\n');print('EXACT positive sample',N,r,len(I))
