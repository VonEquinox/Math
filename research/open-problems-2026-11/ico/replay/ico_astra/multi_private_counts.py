"""Numerically find, then integer-verify universal lower bounds on numbers of private cells in specified sets."""
from aggregate_orbits import *

def get(c,d,T):
 T=np.array(T,dtype='int64');v=linprog(np.r_[-d*(1+T),11],A_ub=np.hstack([c,-np.ones((len(c),1))]),b_ub=np.zeros(len(c)),bounds=[(0,1) if z else (0,None) for z in T]+[(0,None)],method='highs');assert v.success
 # w restricted to ≤1 on target, so sum_target weighted-private≤total_private.
 best=0;out=[]
 for sc in [*range(1,111),150,500,1000,2500]:
  w=np.rint(v.x[:10]*sc).astype('int64');z=(c@w).max();total=((1+T)*d)@w;num=total-11*z;lb=(num+sc-1)//sc
  if lb>best:out=(int(lb),int(num),int(z),sc,list(map(int,w)));best=lb
  if lb>=np.ceil(-v.fun-1e-7):break
 return out
if __name__=='__main__':
 data=np.load(RFILE);c=np.unique(data['counts'].astype('int64'),axis=0);d=data['sizes'].astype('int64');nums=list(range(10));groups=[('all',nums),('all-triangle',[0,2,3,5,6,8]),('all-pentagon',[1,4,7,9]),('smallest-both',[0,1]),('first-three',[0,1,2]),('slack-below-one',[0,1,2]),('slack-one-or-up',nums[3:]),('slack-gtr-one',nums[5:]),('maximum',[8,9]),('non-min',nums[2:]),('except-triangle-min',nums[1:])];X={}
 for name,T in groups:
  out=get(c,d,[i in T for i in nums]);print(name,T,out,flush=True);X[name]=out
 (here/'aggregate_private_certs.json').write_text(json.dumps(X)+'\n')
