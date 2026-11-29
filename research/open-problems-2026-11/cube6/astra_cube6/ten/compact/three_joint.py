"""Three-mark potentials with signed pair interactions, propagating on the *same* mod-3 co-degree intervals."""
from codegree_prices import *
ED=list(itertools.combinations(range(7),2));CACHE=Path('/tmp')
def rawstart(c):
 X,T,ids,(lo,hi),bc=snapshots(c)
 aa=[(1,1,1),(1,1,3),(1,2,1),(1,2,2),(1,2,4),(1,1,5),(2,2,1),(2,3,1),(1,1,9)]
 for s in aa:
  D,w,maps=solvep(s,True);a,b,v=s[0],s[1],s[2]-s[0]-s[1]
  for i,j,M in maps:
   y=D[((X@M.T)%3)@w][ids].astype(np.int16)-a*T[:,i]-b*T[:,j];e=ED.index(tuple(sorted((i,j))))
   if v>0:m=-((-y)//v);lo[:,e]=np.maximum(lo[:,e],m+(lo[:,e]-m)%3)
   elif v<0:m=y//v;hi[:,e]=np.minimum(hi[:,e],m-(m-hi[:,e])%3)
 g=valid(T,lo,hi)
 for wt in [(1,1),(1,1,1),(2,1),(2,1,1),(2,2,1),(3,2,1),(1,1,1,1)]:
  l,M,w,D=prepare(wt,True)
  for i,mat in enumerate(M):g &= T@l[i]>=D[((X@mat.T)%3)@w][ids]
 return X,T[g],ids[g],lo[g],hi[g]
def closed(T,lo,hi):
 # Each variable stays in its fixed residue; all currently retained true values remain in every interval.
 for i in range(7):
  es=[q for q,e in enumerate(ED)if i in e];low=np.sum(lo[:,es],axis=1);upp=np.sum(hi[:,es],axis=1);val=2*T[:,i]
  for e in es:
   a=val-upp+hi[:,e];b=val-low+lo[:,e]
   l=lo[:,e].copy();h=hi[:,e].copy();lo[:,e]=np.maximum(l,a+(l-a)%3);hi[:,e]=np.minimum(h,b-(b-h)%3)
 return valid(T,lo,hi)
def generator(params):
 fs,bs=params[:3],params[3:];W=np.zeros(8,dtype=np.int16)
 for m in range(8):
  W[m]=sum(a for i,a in enumerate(fs)if m>>i&1)+sum(b for (i,j),b in zip(itertools.combinations(range(3),2),bs)if m>>i&1 and m>>j&1)
 assert min(W[1:])>0
 H=np.vstack((np.array(P,dtype=np.int64),np.ones((1,35),dtype=np.int64)));L=null(H[:,[i for i,u in enumerate(U)if not u&7]].T,16);d=L.shape[0];w=np.array([3**k for k in range(d)],dtype=np.int64);gg=w@((L@H)%3);code=str(d)+'\n'+'\n'.join(f'{g} {W[u&7]}'for g,u in zip(gg,U))
 file=Path('/tmp/euler-interact-'+','.join(map(str,params))+'.bin')
 subprocess.run([P0/'marked_dist',file],input=code,text=True,capture_output=True,check=True);D=np.memmap(file,dtype='u1',mode='r')
 marks=[];seen=set()
 for jj in itertools.permutations(range(7),3):
  f=np.zeros(7,dtype=np.int16);f[list(jj)]=fs;B={ED.index(tuple(sorted((jj[i],jj[j])))):b for (i,j),b in zip(itertools.combinations(range(3),2),bs)if b}
  key=(tuple(map(int,f)),tuple(sorted(B.items())))
  if key in seen:continue
  seen.add(key);order=list(jj)+[k for k in range(7)if k not in jj]
  im=[U.index(sum(1<<order[k]for k in range(7)if u>>k&1))for u in U]
  M=np.zeros((d,36),dtype=np.int16);M[:,im]=-(L[:,:15]@np.array(P));M[:,35]=L[:,15]
  marks.append((f,B,M))
 return marks,w,D
def updates(T,lo,hi,criteria):
 ok=np.ones(len(T),dtype=bool)
 for f,B,price in criteria:
  lhs=T@f;maxv=lhs.copy()
  for e,b in B.items():maxv+=b*(hi[:,e]if b>0 else lo[:,e])
  ok &= maxv>=price
  for e,b in B.items():
   y=price-maxv+b*(hi[:,e]if b>0 else lo[:,e])
   if b>0:a=-((-y)//b);old=lo[:,e];lo[:,e]=np.maximum(old,a+(old-a)%3)
   elif b<0:a=y//b;old=hi[:,e];hi[:,e]=np.minimum(old,a-(a-old)%3)
 return ok & closed(T,lo,hi)
def plant2():
 rng=random.Random(94637);X=[];T=[];co=[]
 for i in range(100):
  tt=[rng.choice(U)for _ in range(rng.randrange(23))];X.append([-tt.count(v)for v in U]+[len(tt)%3]);T.append([sum(bool(v>>k&1)for v in tt)for k in range(7)]);co.append([sum(all(v>>k&1 for k in e)for v in tt)for e in ED])
 return np.array(X,dtype=np.int16),np.array(T,dtype=np.int16),np.array(co,dtype=np.int16)
if __name__=='__main__':
 import argparse
 ap=argparse.ArgumentParser();ap.add_argument('--cache-start',action='store_true');a=ap.parse_args();state={}
 for c in (8,9):
  file=CACHE/f'euler316seed-{c}.npz'
  if a.cache_start and file.exists():dd=np.load(file);state[c]=[dd[k] for k in ('X','T','ids','lo','hi')]
  else:
   X,T,ids,lo,hi=rawstart(c);state[c]=[X,T,ids,lo,hi];np.savez(file,X=X,T=T,ids=ids,lo=lo,hi=hi)
 x0,t0,c0=plant2()
 wts=[(2,2,2,-1,-1,-1),(1,1,1,1,1,1),(1,1,1,-1,-1,1),(2,2,2,-2,-1,0),(2,2,2,-3,0,1),(1,1,1,-1,1,1),(2,2,1,-3,0,1),(3,2,1,-3,-1,1),(2,2,2,-3,1,1),(1,1,1,3,0,0)]
 for cfg in wts:
  mark,w,D=generator(cfg)
  for f,B,M in mark:
   p=D[((x0@M.T)%3)@w];ach=t0@f
   for e,b in B.items():ach+=b*c0[:,e]
   assert np.all(ach>=p)
  for c,(X,T,idx,lo,hi)in state.items():
   crit=[(f,B,D[((X@M.T)%3)@w][idx].astype(np.int16))for f,B,M in mark]
   g=updates(T,lo,hi,crit);state[c]=[X,T[g],idx[g],lo[g],hi[g]]
   print('cost',cfg,'p',c,'roots',len(np.unique(idx[g])),'degree count',int(g.sum()),flush=True)
 print('PASS planted nonlinear marked-three incidence costs on 100 explicit triple multisets for each placement.')
