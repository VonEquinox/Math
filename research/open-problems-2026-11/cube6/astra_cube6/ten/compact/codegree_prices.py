"""Genuinely joint marginal check: a nonlinear price for each pair type tightens the feasible pair codegree.
Cost is A for a triple containing only i, B for only j, and C for both; on fixed labelled degree data
its total is A*t_i+B*t_j+(C-A-B)*t_ij. Residue of t_ij comes from the 35 ternary triangle equations."""
from weighted_marked import *
def solvep(tup,reuse=False):
 A,B,C=tup;H=np.vstack((np.array(P,dtype=np.int64),np.ones((1,35),dtype=np.int64)));L=null(H[:,[i for i,u in enumerate(U)if not u&3]].T,16);d=L.shape[0];assert d==6
 w=np.array([3**k for k in range(d)],dtype=np.int64);gen=w@((L@H)%3);cost=[(0,A,B,C)[u&3]for u in U];code=str(d)+'\n'+'\n'.join(f'{g} {c}'for g,c in zip(gen,cost))
 out=Path('/tmp/euler-paircost'+''.join(map(str,tup))+'.bin')
 if not reuse or not(out.exists() and out.stat().st_size==3**d):subprocess.run([P0/'marked_dist',out],input=code,text=True,capture_output=True,check=True)
 D=np.memmap(out,mode='r',dtype='u1')
 maps=[]
 for i,j in itertools.permutations(range(7),2):
  if A==B and j<i:continue
  order=[i,j]+[k for k in range(7)if k not in(i,j)];im=[U.index(sum(1<<order[k]for k in range(7)if v>>k&1))for v in U]
  M=np.zeros((d,36),dtype=np.int16);M[:,im]=-(L[:,:15]@np.array(P));M[:,35]=L[:,15];maps.append((i,j,M))
 return D,w,maps
def snapshots(c):
 raws=[z[0]for z in struct.iter_unpack('<Q',Path(__import__('os').environ.get('CUBE6_NONEDGE',str(P0.parent/'check-final-full-20261128/rawsmall/nonedge.bin'))).read_bytes())];la=[sum(1<<i for i,v in enumerate(V)if v.bit_count()==k)for k in(1,2,3)];ch={u:sum(1<<i for i,v in enumerate(V)if (u&v).bit_count()%2)for u in off}
 X=[];pairs=[];T=[];gid=[];Bs=[]
 for line in (P0.parent/f'short_sparse/s{c}.in').read_text().splitlines():
  rr=list(map(int,line.split()));q=rr[0];H=[raws[k]for k in rr[3:q+3]];h=25-c-q
  s,b,t=[sum((z&la[k]).bit_count()for z in H)+h*(3,9,12)[k]+c*(2,10,20)[k]-10*la[k].bit_count()for k in range(3)]
  f={u:sum(z.bit_count()-2*(z&ch[u]).bit_count()for z in H)for u in off};dd=degrees(f,(s,b,t),off);R=[(10+f[127^u]-b+s+t-2*sum(dd[k]for k in range(7)if u>>k&1))//4 for u in U];sigs=degs(s,b,t,dd,R);rs=np.array([sum(r for r,u in zip(R,U)if u>>i&1)%3 for i in range(7)],dtype=int)
  pmod=(rs-b)%3
  for tt in sigs:
   pp=pmod;lo=[];hi=[]
   for i,j in itertools.combinations(range(7),2):
    g=int((pp[i]+pp[j]-2*tt[i]-2*tt[j]-sum(r for u,r in zip(U,R)if u>>i&1 and u>>j&1))%3)
    mn=max(0,tt[i]+tt[j]-t);mx=min(tt[i],tt[j]);lo.append(mn+(g-mn)%3);hi.append(mx-(mx-g)%3)
   pairs.append((lo,hi));T.append(tt);gid.append(len(X));Bs.append(t)
  X.append(R+[t%3])
 return np.array(X,dtype=np.int16),np.array(T,dtype=np.int16),np.array(gid),np.array(pairs,dtype=np.int16).transpose(1,0,2),np.array(Bs)
def valid(T,lo,hi):
 good=np.all(lo<=hi,axis=1);ed=list(itertools.combinations(range(7),2))
 for i in range(7):
  k=[q for q,e in enumerate(ed)if i in e];good &= (np.sum(lo[:,k],axis=1)<=2*T[:,i])&(np.sum(hi[:,k],axis=1)>=2*T[:,i])
 return good
if __name__=='__main__':
 allq={c:snapshots(c)for c in(8,9)};xx,tt=plant();ed=list(itertools.combinations(range(7),2));LIM=[(1,1,1),(1,1,3),(1,2,1),(1,2,2),(1,2,4),(1,1,5),(2,2,1),(2,3,1),(1,1,9)]
 for s in [None]+LIM:
  if s is not None:D,w,maps=solvep(s)
  for c,(X,T,ids,(lo,hi),bc)in allq.items():
   if s:
    a,b,d=s;v=d-a-b
    for i,j,M in maps:
     yy=D[((X@M.T)%3)@w][ids].astype(np.int16)-a*T[:,i]-b*T[:,j];e=ed.index(tuple(sorted((i,j))));oldlo=lo[:,e].copy();oldhi=hi[:,e].copy()
     if v>0:m=-((-yy)//v);lo[:,e]=np.maximum(oldlo,m+(oldlo-m)%3)
     elif v<0:m=yy//v;hi[:,e]=np.minimum(oldhi,m-(m-oldhi)%3)
   good=valid(T,lo,hi);print('pair-conditioned',s,'p',c,'roots',len(set(ids[good].tolist())),'degrees',int(good.sum()),flush=True)
