"""Jointly require all 56 labelled projected syndrome prices for one and the same integer degree vector, incl. its forced residue mod 3."""
from marked_price import *
import marked_price
def degs(s,b,t,dd,R):
 r=[(sum(r for u,r in zip(U,R)if u>>i&1)-b)%3 for i in range(7)]
 out=[]
 for ss in itertools.combinations_with_replacement(range(7),s):
  so=[ss.count(i)for i in range(7)]
  pools=[]
  for i in range(7):
   lo=max(0,so[i]-dd[i]);hi=min(b,t+so[i]-dd[i]);pools.append(range(lo+(r[i]-lo)%3,hi+1,3))
  if any(not x for x in pools):continue
  # Native p_i >=0 and t_i within C, repeated edges/triples legitimate.
  for p in itertools.product(*pools):
   if sum(p)==2*b:out.append(tuple(p[i]+dd[i]-so[i]for i in range(7)))
 return list(set(out))
def take(c,lines,ready):
 X=[];data=[]
 for line in lines:
  rr=list(map(int,line.split()));q,tot=rr[:2];H=[raw[k]for k in rr[3:q+3]];h=25-c-q
  s,b,t=[sum((z&layer[k]).bit_count()for z in H)+h*(3,9,12)[k]+c*(2,10,20)[k]-10*layer[k].bit_count()for k in range(3)]
  f={u:sum(z.bit_count()-2*(z&chr[u]).bit_count()for z in H)for u in off};d=degrees(f,(s,b,t),off)
  R=[(10+f[127^u]-b+s+t-2*sum(d[k]for k in range(7)if u>>k&1))//4 for u in U]
  X.append(R+[t%3]);data.append(degs(s,b,t,d,R))
 X=np.array(X,dtype=np.int64);l=[];prices=[]
 for sz,(labels,M,w,dist) in ready.items():
  for k,j in enumerate(labels):
   l.append([int(x in j)for x in range(7)]);prices.append(dist[((X@M[k].T)%3)@w])
 price=np.array(prices,dtype=int).T;L=np.array(l,dtype=int).T
 cnt=sum(map(len,data));passes=0;num=0;survive=[]
 for k,dd in enumerate(data):
  if not dd:continue
  t=np.array(dd,dtype=int);good=np.all((t@L)>=price[k],axis=1);n=int(good.sum());passes+=int(n>0);num+=n
  if n:survive.append(k)
 print('joint marks cuts',c,'original',len(data),'exact marginal signatures',cnt,'remaining',passes,'remaining degrees',num,'excluded high roots',len(data)-passes,flush=True)
 return survive
if __name__=='__main__':
 raw=[z[0]for z in struct.iter_unpack('<Q',Path(__import__('os').environ.get('CUBE6_NONEDGE',str(P0.parent/'check-final-full-20261128/rawsmall/nonedge.bin'))).read_bytes())]
 layer=[sum(1<<i for i,v in enumerate(V)if v.bit_count()==k)for k in(1,2,3)];chr={u:sum(1<<i for i,v in enumerate(V)if (u&v).bit_count()%2)for u in off}
 d={j:prep(j)for j in (2,3)}
 for c in(8,9):
  take(c,(P0.parent/f'short_sparse/s{c}.in').open(),d)
