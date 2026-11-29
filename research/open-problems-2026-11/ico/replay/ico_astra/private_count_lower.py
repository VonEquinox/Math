"""Integer certificate: minimum number of genuinely private cells in given orbit for every eleven maximal covers."""
from aggregate_orbits import *
from fractions import Fraction
from math import lcm,gcd
D=np.load(RFILE);c=D['counts'].astype('int64');d=D['sizes'].astype('int64');c=np.unique(c,axis=0);R=11

def single(i):
 # optimize objective C_i = max {sum(d w) + d_i - 11*max_R c_R.w } with w_i=1
 o=np.r_[-d,11];a=np.hstack([c,-np.ones((len(c),1))]);bounds=[(1,1) if j==i else (0,None) for j in range(10)]+[(0,None)];v=linprog(o,A_ub=a,b_ub=np.zeros(len(c)),bounds=bounds,method='highs');assert v.success
 for den in (25,60,250,2500):
  y=[Fraction(float(x)).limit_denominator(den) for x in v.x[:-1]];deno=lcm(*[z.denominator for z in y]);w=np.array([int(t*deno) for t in y],dtype=np.int64);bound=max(c@w);num=d@w+d[i]*w[i]-11*bound;lb=(num+int(w[i])-1)//int(w[i]);
  if lb>=np.ceil(-v.fun+d[i]-1e-7):break
 return list(map(int,w)),int(bound),int(num),int(lb)
if __name__=='__main__':
 X=[]
 for i in range(10):
  w,b,n,lb=single(i);print(i,lb,n,b,w,flush=True);X.append(dict(orbit=i,weights=w,maxload=b,private_weight_lower=n,min_private=lb))
 (here/'private_count_certs.json').write_text(json.dumps(X)+'\n')
