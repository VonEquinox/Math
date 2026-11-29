from native_graph_k5_cal1_signed import *
def solve(E,sec):
 C,U=ZC[E];ix=[fixed[j]for j in range(10)if E>>j&1];A=[[]for _ in range(4)]
 for v in C:A[((v[0]>>ix[0])&1)+2*((v[0]>>ix[1])&1)].append(v)
 J=[j for j,u in enumerate(sec)if u];groups=[A[j]for j in J]+[U];nds=[sec[j]for j in J]+[5];R=sum(groups,[]);CM=bitmem(R);Hown=bitmem(hinge);zz=[];DEM=[];seen=set()
 def mk(ms,d,e):
  if d<=0 or(ms,d)in seen:return
  zz.append(ms);DEM.append((d,e));seen.add((ms,d))
 for i,e in enumerate(C0):mk(CM[i],1-Hown[i].bit_count(),e)
 for i in fixed:mk(sum(1<<k for k,(a,b)in enumerate(R)if a>>i&1),2,(-1,i))
 pr={};
 for e,f in P2:
  d=2-(Hown[e]|Hown[f]).bit_count()
  if d>0:pr[CM[e]|CM[f],d]=(e,f)
 n=len(R);L=len(nds);start=np.cumsum([0]+list(map(len,groups)))
 for step in range(20):
  I=[];J=[];D=[];n0=len(zz)
  for i,ms in enumerate(zz):
   m=ms
   while m:b=m&-m;m^=b;I.append(i);J.append(b.bit_length()-1);D.append(-1.)
  for u,g in enumerate(groups):
   for k in range(start[u],start[u+1]):I.append(n0+u);J.append(k);D.append(1.)
   I.append(n0+u);J.append(n);D.append(-float(nds[u]))
  pp=coo_matrix((D,(I,J)),shape=(n0+L,n+1)).tocsr();sol=linprog(np.r_[np.zeros(n),1.],A_ub=pp,b_ub=-np.array([d for d,e in DEM]+[0]*L),bounds=(0,None),method='highs');
  if not sol.success:
   assert sol.status==2 and 0 in zz;W=np.zeros(n0,dtype=int);W[zz.index(0)]=1
  else:W=np.rint(-sol.ineqlin.marginals[:n0]*10**6).astype(np.int64)
  load=[0]*n;dem=0;witness=[]
  for (d,e),w,ms in zip(DEM,W,zz):
   if w:
    w=int(w);assert w>=0;dem+=w*d;witness.append((w,d,e));m=ms
    while m:b=m&-m;m^=b;load[b.bit_length()-1]+=w
  lim=[max(load[a:b])for a,b in zip(start,start[1:])];bc=sum(a*b for a,b in zip(lim,nds))
  if dem>bc:
   (c/(f'{E}_'+''.join(map(str,sec))+'.bins.json')).write_text(json.dumps({'E':E,'sec':sec,'counts':list(map(len,groups)),'w':witness,'limits':lim,'demand':dem},separators=(',',':')));print('BINS PASS',E,sec,list(map(len,groups)),dem,'>',bc,'cost',step,flush=True);return True
  act=[(1<<j,v)for j,v in enumerate(sol.x[:n])if v>1e-8];cur=[]
  for (ms,d),(e,f)in pr.items():
   if(ms,d)in seen:continue
   v=sum(y for z,y in act if z&ms)
   if v<d-1e-7:cur.append((v/d,ms,d,e,f))
  if not cur:print('BINS OPEN',E,sec,list(map(len,groups)),sol.fun,flush=True);return False
  for _,ms,d,e,f in sorted(cur)[:70]:mk(ms,d,(*C0[e],*C0[f]))
if __name__=='__main__':
 E,sh,mo=map(int,sys.argv[1:]);K0=json.load((c/f'{E}.cone.json').open());ZC={E:([tuple(q)for q in K0['c']],[tuple(q)for q in K0['u']])};J=[v for v in product(range(5),repeat=4)if sum(v)==4 and v[1]+v[3]>=2 and v[2]+v[3]>=2];print('integer calibrated source-bin classes',E,J,flush=True)
 for i,sec in enumerate(J):
  if i%mo==sh:solve(E,sec)
