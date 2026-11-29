from hirows import *
import random,os,sys,time
L=list(np.flatnonzero(np.isin(typeb,[3,5,6])));lo=-F[np.ix_(P4+P2,L)]//8
Q355=lo[:35,:]
pairW=lo[35:]
assert (F[np.ix_(P4+P2,L)]%8==0).all() and (Q355>=0).all()
def solvefixed(k,ids,x,sec=1):
 targetW=W@target(k,P[ids][0]);d=(F[:,x].sum(1)-targetW)[P4+P2];assert not (d%8).any();D=d//8
 if any(D[:35]<0):return 2,None
 ub=np.min(np.floor_divide(D[:35,None],Q355,where=Q355!=0,out=np.full_like(Q355,k)),axis=0);ub[175:]=ub[175:] # noop
 # refine 2-col bounds from numerical pot only; total n suffices if omitted
 active=np.flatnonzero(ub>0);matrix=lo[:,active]
 res=milp(np.zeros(len(active)),bounds=Bounds(np.zeros(len(active)),ub[active]),integrality=np.ones(len(active)), constraints=LinearConstraint(csc_matrix(matrix),D,D),options=dict(time_limit=sec,mip_rel_gap=0))
 if res.x is not None:
  xx=np.zeros(462,int);np.add.at(xx,x,1);xx[np.array(L)[active]]=np.rint(res.x).astype(int);assert (A@xx==target(k,P[ids][0])).all()
  cc={''.join(map(str,b)):int(z) for b,z in zip(B,xx) if z};(path/f'cert-{k}-{ids}-new.json').write_text(json.dumps(cc));return res.status,cc
 return res.status,None
if __name__=='__main__':
 pa=argparse.ArgumentParser();pa.add_argument('--sec',type=float,default=1);pa.add_argument('--max',type=int,default=200);pa.add_argument('--rand',type=int,default=None);pa.add_argument('--offset',type=int,default=0);pa.add_argument('ids',type=int,nargs='+');args=pa.parse_args()
 for id in args.ids:
  z=[tuple(json.loads(s)) for s in open(path/f'hi-31-{id}.jsonl')];ix=list(range(len(z)))
  if args.rand is not None:random.Random(args.rand).shuffle(ix)
  for h in ix[args.offset:args.offset+args.max]:
   t0=time.monotonic();st,cc=solvefixed(31,id,z[h],args.sec);print(id,h,st,round(time.monotonic()-t0,2),flush=True)
   if cc:print('FOUND',id,h,flush=True);sys.exit()
