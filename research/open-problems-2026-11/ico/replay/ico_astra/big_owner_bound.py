from aggregate_orbits import *
from fractions import Fraction

def test(c,d,T,h):
 T=np.array(T,dtype='int64');y=d*(1+T);pool=np.unique(c,axis=0);w=np.ones(10)
 for it in range(30):
  res=linprog(-y,A_ub=pool,b_ub=np.ones(len(pool)),bounds=(0,None),method='highs');assert res.success;w=res.x
  if -res.fun<11-1e-7:return (-res.fun,None)
  for scale in [1000000]:
   z=np.rint(w*scale).astype('int64');tmp=np.full(len(c),h,dtype='int64');p=np.zeros_like(c);order=sorted(np.nonzero(T)[0],key=lambda i:-z[i]);
   for i in order:q=np.minimum(tmp,c[:,i]);tmp-=q;p[:,i]=q
   eff=c+p;loads=eff@z;bound=loads.max();total=y@z
   if total>11*bound:
    return (-res.fun,(int(total),int(bound),list(map(int,z))))
   bad=eff[loads>scale+5]
   if not len(bad):return(-res.fun,None)
   pool=np.unique(np.vstack([pool,bad]),axis=0)
 return -res.fun,None
if __name__=='__main__':
 D=np.load(RFILE); c=np.unique(D['counts'].astype('int64'),axis=0);d=D['sizes'].astype('int64');cases=[]
 for inds,around in [(range(10),16),((0,1),7),((0,),3),((0,1,2),8)]:
  T=[i in inds for i in range(10)]
  for h in range(around-1,around+4):
   z,proof=test(c,d,T,h);print('target',list(inds),'max_per_label',h,'upper',z,'proof',proof,flush=True);cases.append([list(inds),h,z,proof]);
   if not proof:break
 (here/'big_owner_candidate_certs.json').write_text(json.dumps(cases)+'\n')
