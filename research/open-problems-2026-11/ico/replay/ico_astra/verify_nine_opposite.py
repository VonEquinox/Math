"""Root the two real native diagonal endpoints first. Independent off-axis scanning uses alternate split prime 241 plus exact wedge-over-Q(phi), including proportional/ideal poles; recompute oriented transfer weights in native Cartesian coordinates. No forced value at either virtual corner."""
from nine_five_opposite_corners import *
from gale_full_vertex_space import ker
from time import monotonic
NP=241;rt=next(u for u in range(NP)if (u*u-u-1)%NP==0)
pts=[tuple(tuple(map(F,z))for z in x)+(U,)for x in json.loads((h.parent/'ico_mining/ico_exact.json').read_text())['vertices']]
@lru_cache(None)
def native(P):
 i,j=P[0];k,l=P[1];w=ker([list(r)for r in zip(pts[i],pts[j],pts[k],pts[l])]);assert len(w)==1
 w=[div(v,w[0][0])for v in w[0]];assert [sign(v)for v in w]==[1,-1,-1,1]
 v,q=neg(w[1]),neg(w[2]);d=tuple(sub(r[i],mul(v,r[j]))for r in SS);assert all(a==sub(mul(q,r[k]),mul(w[3],r[l]))for a,r in zip(d,SS))
 return tuple(sub(a,mul(v,b))for a,b in zip(pts[i],pts[j])),d,tuple(min((r[i],mul(q,r[k])),key=keyq)for r in SS)
def md1(v):
 d=lcm(*(F(x).denominator for z in v for x in z));t=[(int(a*d)+rt*int(b*d))%NP for a,b in v];assert any(t);return t
def wedge(a,b):return tuple(sub(mul(a[i],b[j]),mul(a[j],b[i]))for i,j in combinations(range(4),2))
def alt(a,b):return sumq0((mul(a[i],b[5-i])if i in (0,2,3,5)else neg(mul(a[i],b[5-i])))for i in range(6))
def verify():
 S=d4();GG=[tuple(g[32+i]for i in range(30))for g in G];D0={tuple(sorted(g[i]for i in d)):(d,tuple(g.index(i)for i in range(30)))for d,n,r in S for g in GG};MP=[list(map(int,l.split()))for l in(h/'original16_native_maps.dat').read_text().splitlines()[1:]];PS={}
 for i,mp in enumerate(MP):
  m=[(j,k)for j,k in enumerate(mp)if k>=0]
  for P in combinations(m,2):
   ds=tuple(sorted(t for p in P for t in p))
   if ds in D0:assert P not in PS;PS[P]=(ds,i)
 PS=list((p,d,i)for p,(d,i)in PS.items());N0=[native(p)[0]for p,d,i in PS];MM=np.asarray([md1(v)for v in N0],dtype=np.int64);mdpoints=[np.asarray(md1(p),dtype=np.int64)for p in pts]
 @lru_cache(None)
 def tab(d):return tables(d,True)
 @lru_cache(None)
 def phase(d,p,x,y):
  r,g=D0[d];T,flip,_=tab(r);near=[x,*[i for i,j in p]];far=[y,*[j for i,j in p]];v=T(zero(list(map(g.__getitem__,near))))&T(zero(list(map(g.__getitem__,far))))
  for e in p:v&=flip(T(zero(list(map(g.__getitem__,e)))))
  return v
 @lru_cache(None)
 def gs(d):return [g for g in GG if tuple(sorted(g[i]for i in d))==D0[d][0]]
 @lru_cache(None)
 def ww(i,j):return wedge(N0[i],N0[j])
 tours=set(permutations(range(30),2));roots=[]
 while tours:
  e=next(iter(tours));orb={tuple(g[i]for i in e)for g in GG};assert orb<=tours;tours-=orb;roots.append(min(orb))
 Z=set();ct=Counter();print('independent true diagonal-root orbit count, native oriented two-chord assignments, alternate split prime',len(roots),len(PS),NP,rt,flush=True)
 for x,y in roots:
  good=[i for i,(p,d,m)in enumerate(PS)if x not in d and y not in d];M=MM[good];T=np.zeros((4,4),dtype=np.int64);X=mdpoints[x];Y=mdpoints[y]
  for i,j,k,l in permutations(range(4)):
   v=(i,j,k,l);sg=1-2*(sum(a>b for t,a in enumerate(v)for b in v[t+1:])%2);T[i,j]+=sg*X[k]*Y[l]
  ok=np.argwhere((M@T@M.T)%NP==0);wx=wedge(pts[x],pts[y])
  for ii,jj in ok:
   i,j=good[ii],good[jj];pa,da,ia=PS[i];pb,db,ib=PS[j]
   if not set(da).isdisjoint(db):continue
   if not phase(db,pa,x,y)or not phase(da,pb,x,y):continue
   wt=ww(i,j)
   if any(z!=O for z in wt):
    if alt(wt,wx)!=O:ct['alternate prime spurious']+=1;continue
   else:
    if MP[ia][x]!=y and MP[ia][y]!=x:continue
   ct['true both-phase & incidence']+=1
   def nm(g):
    a=sorted((g[s],g[t])for s,t in pa);b=sorted((g[s],g[t])for s,t in pb);u=sorted((t,s)for s,t in a);v=sorted((t,s)for s,t in b)
    return min((g[x],g[y],*(j for e in a for j in e),*(j for e in b for j in e)),(g[y],g[x],*(j for e in u for j in e),*(j for e in v for j in e)))
   Z.add(min(nm(g)for g in gs(db)))
  print('independent physical diagonal',x,y,'native four-set incidence and both real contact cones',ct,'classes',len(Z),flush=True)
 ff=json.loads((h/'nine_five_opposite_two_pencil_boxes.json').read_text());F0={tuple(map(int,k.split()))for k in ff};assert Z<=F0;print('PASS opposite native target enumeration exact feasible incidence/phase is covered by archived one-box obstructions',len(Z),len(F0),len(F0-Z),flush=True);ct=Counter()
 for z in F0:
  x,y=z[:2];pa=tuple(zip(z[2:6:2],z[3:6:2]));pb=tuple(zip(z[6::2],z[7::2]));v=ff[' '.join(map(str,z))];assert v[0]=='one-axis'and v[2]=='contradiction';p,other=(pa,pb)if v[1]==0 else(pb,pa);D=tuple(sorted(j for e in other for j in e));_,d,u=native(p);upper=tuple(min((a,O if r[x]==O else a,dd if r[y]==O else a),key=keyq)for a,dd,r in zip(u,d,SS));b=upper+tuple(neg(a)if sign(a)>0 else O for a in d);C,L,_=prepare(D);assert check(C,b,[(i,F(w))for i,w in v[3]])<0;ct[v[1]]+=1
 print('PASS independently recomputed exact real 2,589 Farkas certificates, source-A or B first certificate:',ct,flush=True)
if __name__=='__main__':verify()
