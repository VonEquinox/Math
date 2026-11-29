from math import comb
from fractions import Fraction as F
from scipy.optimize import linprog
import numpy as np,sys,random
def C(n,k):return comb(n,k)if 0<=k<=n else 0
for L in range(1,int(sys.argv[1])+1):
 T=[(s,i)for s in range(1,L+1)for i in range(s+1)];data=[];d=[]
 for h in range(1,L+1):data.append([int(s==h)for s,i in T]);d.append(1/h)
 for t in range(L+1):data.append([C(t,i)*C(L-t,s-i)/C(L,s)for s,i in T]);d.append(1+int(t==0)-2/(L+1))
 np.random.seed(4+L);z=linprog(np.random.random(len(T)),A_eq=data,b_eq=d,bounds=(0,None));print(L,'ok'if z.success else 'no',[(s,k,round(v,5))for (s,k),v in zip(T,z.x)if v>1e-8]if z.success and L<=8 else '',flush=True)
