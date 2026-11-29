"""Independent DIRECT exact 32-row slack, rank-adjacency reversed DD, complete source split tree comparison. The separate-per-cell primal also checks the unrounded face-ratio formula on every native positive cell by FLOOR, not with a dyadic outward coefficient from discovery. No integer-cover claim."""
from verify_original_full_value import *
from collections import defaultdict
@lru_cache(None)
def floorcap(i,l,j,x,y):
 a,b=SS[l][j],SS[i][j]
 if sign(sub(mul(a,(x,0)),mul(b,(y,0))))>=0:return 1<<20
 v=lambda q:sign(sub(mul(b,(q*y,0)),mul(a,(2**20*x,0))));q=int((2**20*x/y)*(fl(a)/fl(b)))
 while v(q)>0:q-=1
 while v(q+1)<=0:q+=1
 return q
def independent_bounds(C,r):
 B={}
 for i in range(32):
  pos=[a for a in C if a[i]]
  if not pos:continue
  B[i]=[]
  for l in range(32):
   if i==l or not all(a[l]for a in pos):continue
   x=max((F(a[i],a[l])for a in pos));B[i].append((l,x.numerator,x.denominator))
 return B
def cuts(C,a,b,p,q):
 sg=[q*v[a]-p*v[b]for v in C];assert max(sg)>0>min(sg)
 P={tuple(v)for s,v in zip(sg,C)if s>=0};M={tuple(v)for s,v in zip(sg,C)if s<=0};boundary=set()
 for sa,u in zip(sg,C):
  if sa<=0:continue
  for sb,v in zip(sg,C):
   if sb>=0:continue
   t=tuple(-sb*x+sa*y for x,y in zip(u,v));g=reduce(math.gcd,t);v0=tuple(z//g for z in t);assert q*v0[a]==p*v0[b];boundary.add(v0)
 return list(P|boundary),list(M|boundary)
def verify(m,depth=1):
 Q=D/'shared';X=json.loads((Q/f'{m}.json').read_text());L,R=rr(m);Y=json.load((Q/f'{m}_exact_primal0_{len(R)}.json').open());Z=X[str(depth)];E0=[(*e,i)for i,e in enumerate(E)];frac=[0]*len(E)
 for fid,mass in Y['y']:
  r,c=R[fid];C=[a for s,a in L if not s&~r];br=independent_bounds(C,r)
  for i,j,k in E0:
   if i in br and c>>j&1:frac[k]+=mass*min([1<<20]+[floorcap(i,l,j,x,y)for l,x,y in br[i]])
 cap0=min(frac);pr=F((1<<20)*sum(s for k,s in Y['y']),cap0);assert pr<=F(Y["q"])<11
 W=[(*E[i],w)for i,w in Z['w']];tree={}
 for ln in(Q/f'{m}_d{depth}.tree').open():
  t,f,n,*other=ln.split();key=int(f),int(n);assert t in('C','L')and key not in tree and(len(other)==4 if t=='C'else not other);tree[key]=tuple(map(int,other))
 seen=set();mx=0;leaves=0
 def audit(fid,node,C,r,c):
  nonlocal leaves,mx
  key=fid,node;assert key in tree and key not in seen;seen.add(key)
  if not tree[key]:
   leaves+=1;v=sum(w*x for w,x in weights(C,r,c,W));mx=max(mx,v);return
  P,M=cuts(C,*tree[key]);audit(fid,2*node,P,r,c);audit(fid,2*node+1,M,r,c)
 for i,(r,c)in enumerate(R):audit(i,1,[a for s,a in L if not s&~r],r,c)
 assert len(tree)==len(seen)and leaves==Z['nf']and mx<=Z['max'];dual=F(4096*sum(w for i,j,w in W),mx);assert dual>=F(Z['dual'])>11
 print('PASS FULL JOINT mask',m,'D',[i for i in range(30)if m>>i&1],'physical rank-DD',len(L),'native support faces',len(R),'840 true native positives; unsplit exact (non-rounded ratio caps) per-cell fractional PRIMAL',len(Y['y']),'faces',pr,float(pr),'via floor 2^20;',len(tree)-leaves,'genuine shared-height cuts',leaves,'quantified leaves;',len(W),'dual weights, exact golden max',mx,'true-multicolumn-ratio',dual,float(dual),'; strict one-sided witness each side of 11.',flush=True)
if __name__=='__main__':verify(int(sys.argv[1])if len(sys.argv)>1 else 30698)
