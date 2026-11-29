"""Asymmetric exact-weight cuts for two singleton endpoint omissions on facet shore. Build complete permitted catalogue in each endpoint class."""
from even_refined_weights import *
from even_common_exception import perm_axes
import scipy.sparse as spa
sm=[sum(1<<j for j,x in enumerate(r)if x!=O)for r in S];allc=(1<<30)-1
def exact_family(except_axes,side=0):
 key=tuple(sorted(except_axes));sh = [sum(1<<i for i,r in enumerate(S)if r[j]!=O)for j in range(30)] if side else sm;P=[p for i,p in enumerate([road,vc][side])if i not in key];rows=[v for p in P for v in p];pool={(1<<(32 if side else 30))-1}
 # pick a signed row from every required pair, and optionally both. The resulting C rectangles are already closed by row intersections.
 for i,k in P:pool={b&sh[z]for b in pool for z in (i,k)}|{b&sh[i]&sh[k]for b in pool}
 pool.discard(0);out=[]
 for b in pool:
  a=sum(1<<i for i in rows if sh[i]&b==b);assert all(a>>i&1 or a>>k&1 for i,k in P);out.append((b,a)if side else(a,b))
 return out
def go(side=0):
 P=[road,vc][side];per=perm_axes(P,side);pool=set(combinations(range(len(P)),2));opts=[]
 while pool:
  a,b=min(pool);pool-={tuple(sorted((p[a],p[b])))for p in per};opts.append((a,b))
 idx={e:x for x,e in enumerate(E)};V=np.array(E,dtype=np.int64);spec=[[(0,2)],[(1,6)],[(0,4),(1,6)],[(0,4),(24,12)],[(0,1),(24,2)],[(0,3),(8,10)],[(0,4),(25,6)],[(1,4),(27,6)]]
 rules=sorted({tuple(sorted((idx[g[i],g[32+j]]for i,j in pt)))for pt in spec for g in G});targets=np.array([len(x)for x in rules],dtype=int);A=np.asarray([p[0]for p in rules]);B=np.asarray([p[-1]for p in rules]);full0=exact_family([],side);assert len(full0)==[4356,7714][side]
 saved=[]
 for i,j in opts:
  rr=full0+exact_family([i],side)+exact_family([j],side)+exact_family([i,j],side);# stabilizer orbit collapse on individual inequalities and full eligible rectangles
  stab=[];groups=[]
  for g in G:
   aa=set(P[i]);bb=set(P[j]);uu={g[32*side+x]for x in aa};vv={g[32*side+x]for x in bb};
   if (uu==aa and vv==bb)or(uu==bb and vv==aa):stab.append(g)
  gr=[];unseen=set(rules)
  while unseen:
   t=min(unseen);o={tuple(sorted(idx[g[E[e][0]],g[32+E[e][1]]]for e in t))for g in stab};unseen-=o;gr.append(o)
  ixr={t:q for q,o in enumerate(gr)for t in o};grp=np.array([ixr[t]for t in rules],dtype=int);d=np.bincount(grp,weights=targets).astype(int)
  handles=[]
  for a,b in rr:
   h=((a>>V[:,0])&(b>>V[:,1])&1).astype(bool);hit=h[A]|h[B];handles.append(np.bincount(grp,weights=hit,minlength=len(gr)).astype('uint8'))
  C=np.unique(np.array(handles,dtype='uint8'),axis=0);res=linprog(-d,A_ub=C,b_ub=np.ones(len(C)),bounds=(0,None),method='highs');assert res.success;print('fixed singleton pair',i,j,'catalogue',len(rr),'profiles',len(C),'constraint-orbits',len(gr),'LP lower',-res.fun,flush=True)
  if -res.fun<=11.000001:continue
  w=res.x
  for scale in (20,100,1000,10000,1000000):
   y=np.floor(w*scale+.5).astype(int);nz=np.flatnonzero(y)
   if not len(nz):continue
   mx=int((C[:,nz]@y[nz]).max());dem=int(d@y)
   if dem>11*mx:break
  assert dem>11*mx;ts=[([E[a]for a in min(gr[z])],int(y[z]))for z in nz]
  saved.append(dict(facet_axes=[i,j],demand=dem,maxload=mx,catalogue=len(rr),terms=ts));(here/f'two_exception_duals{side}.json').write_text(json.dumps(saved)+'\n');print('checked integer demand/max',dem,mx,'nonzeros',len(nz),flush=True)
if __name__=='__main__':go(int(sys.argv[1]))
