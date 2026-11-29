from joint_marked import *
import joint_marked
import os
def prepare(weight,reuse=False):
 j=len(weight);H=np.vstack((np.array(P,dtype=np.int64),np.ones((1,35),dtype=np.int64)));J=(1<<j)-1
 L=null(H[:,[i for i,u in enumerate(U)if not u&J]].T,16);d=L.shape[0];H0=(L@H)%3;ww=np.array([3**k for k in range(d)],dtype=np.int64);gg=ww@H0
 costs=[sum(k for i,k in enumerate(weight)if u>>i&1)for u in U]
 code=str(d)+'\n'+'\n'.join(f'{k} {c}'for k,c in zip(gg,costs));file=Path('/tmp/euler-weighted15-'+''.join(map(str,weight))+'.bin')
 if not reuse or not(file.exists() and file.stat().st_size==3**d):
  out=subprocess.run([P0/'marked_dist',file],input=code,text=True,capture_output=True,check=True);print('w',weight,out.stdout.strip(),flush=True)
 dist=np.memmap(file,dtype='u1',mode='r');seen=set();MM=[];prices=[]
 for jj in itertools.permutations(range(7),j):
  weights=np.zeros(7,dtype=int);weights[list(jj)]=weight;key=tuple(map(int,weights))
  if key in seen:continue
  seen.add(key);order=list(jj)+[k for k in range(7)if k not in jj]
  im=[U.index(sum(1<<order[i]for i in range(7)if u>>i&1))for u in U]
  M=np.zeros((d,36),dtype=np.int64);M[:,im]=-(L[:,:15]@np.array(P));M[:,35]=L[:,15];MM.append(M);prices.append(weights)
 return np.array(prices),np.array(MM),ww,dist
def plant():
 rng=random.Random(87131);q=[]
 for i in range(100):
  ts=[rng.choice(U)for v in range(rng.randrange(19))];t=len(ts);coeff=[-ts.count(u)for u in U];q.append((coeff+[t%3],[sum(bool(u>>j&1)for u in ts)for j in range(7)]))
 return np.array([x for x,y in q]),np.array([y for x,y in q])
def data(c):
 raws=[z[0]for z in struct.iter_unpack('<Q',Path(__import__('os').environ.get('CUBE6_NONEDGE',str(P0.parent/'check-final-full-20261128/rawsmall/nonedge.bin'))).read_bytes())]
 layer=[sum(1<<i for i,v in enumerate(V)if v.bit_count()==k)for k in(1,2,3)];chr={u:sum(1<<i for i,v in enumerate(V)if (u&v).bit_count()%2)for u in off}
 X=[];ds=[];group=[]
 for ll in (P0.parent/f'short_sparse/s{c}.in').read_text().splitlines():
  rr=list(map(int,ll.split()));q,tot=rr[:2];H=[raws[k]for k in rr[3:q+3]];h=25-c-q
  s,b,t=[sum((z&layer[k]).bit_count()for z in H)+h*(3,9,12)[k]+c*(2,10,20)[k]-10*layer[k].bit_count()for k in range(3)]
  f={u:sum(z.bit_count()-2*(z&chr[u]).bit_count()for z in H)for u in off};d=degrees(f,(s,b,t),off);R=[(10+f[127^u]-b+s+t-2*sum(d[k]for k in range(7)if u>>k&1))//4 for u in U];sig=degs(s,b,t,d,R)
  for g in sig:
   group.append(len(X));ds.append(g)
  X.append(R+[t%3])
 return np.array(X,dtype=np.int16),np.array(ds,dtype=np.int16),np.array(group),np.ones(len(ds),dtype=bool)
if __name__=='__main__':
 xp,dp=plant();orig={c:data(c)for c in (8,9)}
 WLIST=[(1,1),(1,1,1),(2,1),(2,1,1),(2,2,1),(3,2,1),(1,1,1,1)]
 for weights in WLIST:
  l,M,w,dist=prepare(weights)
  for c,(xx,dd,ids,good)in orig.items():
   # Batch each marking. Exact int16 matrix products have absolute value <= 2*35*max|R| (<32767 for these data).
   assert max(abs(int(xx.min())),abs(int(xx.max())))*73<32767
   for i,mat in enumerate(M):
    assert np.all(dist[((xp@mat.T)%3)@w]<=dp@l[i])
    price=dist[((xx@mat.astype(np.int16).T)%3)@w]
    good &= dd@l[i]>=price[ids]
   remain=len(set(ids[good].tolist()));print('w',weights,'p',c,'surviving original high roots',remain,'of',len(xx),'degrees',int(good.sum()),'of',len(good),flush=True)
 print('PASS each oriented marking checked against 100 genuinely planted nonnegative triple multisets.')
