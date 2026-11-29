from graph_cover import *
def allblocks():
 out=[]
 def go(blocks,i):
  if i==7:
   if 3<=len(blocks)<=6:out.append(tuple(sorted(blocks)))
   return
  for ix in range(len(blocks)):go(blocks[:ix]+[blocks[ix]|(1<<i)]+blocks[ix+1:],i+1)
  go(blocks+[1<<i],i+1)
 go([1],1);return sorted(out)
import itertools
perms=list(itertools.permutations(range(7)));gp=np.array([[sum(1<<g[i] for i in range(7) if t>>i&1) for t in range(128)] for g in perms])
blocks=allblocks()
def mk_orbits(items,lookup,gs):
 unseen=set(range(len(items)));orbs=[]
 while unseen:
  j=min(unseen);o={lookup[tuple(sorted(tr[i] for i in items[j]))] for tr in gs};unseen-=o;orbs.append(sorted(o))
 return orbs
def qp(Q):return sum(1<<j for j,s in enumerate(S) if all(not(s&t) or (s&t)==t for t in Q))
QR=[qp(b) for b in blocks];bf=[{3:6,4:8,5:9,6:10}[len(b)] for b in blocks];rowso=[(s,) for s in S]+blocks;lookup={q:i for i,q in enumerate(rowso)}
def allsum(ind,g,rr=True):
 epl=[e for i,e in enumerate(edges) if g>>i&1];targetSet=set(epl);gs=[m for m in gp if {m[e] for e in epl}==targetSet]
 ro=mk_orbits(rowso,lookup,gs)
 h=11-len(epl);val=[];rhs=[]
 for o in ro:
  z=np.zeros(len(ind),dtype=np.int16);rq=0
  for row in o:
   if row<63:
    z+=A[ind,row];rq+=max(0,4-sum((e&S[row]).bit_count()==1 for e in epl))
   else:
    j=row-63;z+=(masks[ind]&np.uint64(QR[j]))!=0;surv=sum(not any((e&u)==e for u in blocks[j]) for e in epl);rq+=max(0,bf[j]-surv)
  if rq:
    val.append(z);rhs.append(rq)
 return np.array(val,dtype=np.int32).T.copy(),np.array(rhs,int),ro
def filter_strong(ind,g,op):
 mat0,r,ro=allsum(ind,g);h=11-g.bit_count();sel=np.arange(len(ind));Y=[]
 for it in range(op.doses):
  M=mat0[sel];N=len(sel);base=M.min(axis=0);M=M-base;req=r-h*base;act=(req>0)&(M.max(axis=0)>0);M=M[:,act];rx=req[act]
  # reduced LP enforcing preservation of symmetries of the graph; any dual is valid
  ids=np.unique(np.r_[np.argmax(M,axis=0),np.arange(min(N,100)),np.argsort(A[ind[sel]].sum(axis=1))[-min(500,N):]])
  ybest=None
  for nn in range(60):
   if op.math:cb=None
   res=linprog(-rx,A_ub=M[ids],b_ub=np.ones(len(ids)),bounds=(0,1));assert res.x is not None;y=res.x
   va=M@y;new=np.where(va>1.000001)[0]
   if not len(new):ybest=y;break
   ids=np.unique(np.r_[ids,new[np.argsort(-va[new])[:35]],new[np.linspace(0,len(new)-1,min(35,len(new)),dtype=int)]])
   ybest=y
  v=np.rint(ybest*100000).astype(np.int64);score=M@v;C=int(np.max(score));gap=h*C-int(rx@v)
  take=sel[score>=C-gap] if gap>=0 else np.array([],int)
  Y.append((len(sel),C,gap,len(take),list(map(int,v))))
  if len(take)==len(sel):break
  sel=take
  if not len(sel):break
 return ind[sel],Y
if __name__=='__main__':
 pa=argparse.ArgumentParser();pa.add_argument('--ids',type=int,nargs='*',default=range(48));pa.add_argument('--doses',type=int,default=3);pa.add_argument('--math',action='store_true');pa.add_argument('--lim',type=float,default=0.)
 op=pa.parse_args();reps=np.loadtxt(p/'graphreps.txt',dtype=int)
 for id,g,ec,sz in reps:
  if id not in op.ids:continue
  ind=np.load(p/f'graph-{id}.npy');g=int(g)
  if not len(ind):continue
  t=time.monotonic();j,Y=filter_strong(ind,g,op);print(int(id),len(ind),len(j),[(y[2]/y[1] if y[1] else 0) for y in Y],round(time.monotonic()-t,2),flush=True)
  np.save(p/f'center-{id}.npy',j);(p/f'center-{id}.audit').write_text(json.dumps(Y))
  if op.lim and len(j):
   _,r,extra=initial(g);st,cc=sol(int(id),g,j,r,11-ec,extra,op.lim);print('SOL',id,st,bool(cc),flush=True)
