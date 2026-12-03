"""Enumerate five-dimensional maximal trace multisets with 10 planes, by their
simple graph of 16-point cuts. Numerical LP only proposes nonnegative integer
weights; pruning uses integer inequalities. Enumeration is labelled within
fixed cut-graph representatives (repetition of non-cut planes allowed)."""
import itertools as it,numpy as np,time,os,json,sys,math
from scipy.optimize import linprog
root_out=os.environ.get('CLIFTON_OUTPUT','astra_clifton4'); os.makedirs(root_out,exist_ok=True)
R=list(map(int,open(os.environ.get('CLIFTON5_CATALOG','/tmp/ch4_real5t.txt'))))
assert len(R)==len(set(R))==2629
V=range(1,32); T=np.array(sorted(h for h in R if h.bit_count()<16),dtype=np.int64)
A=np.array([[(int(h)>>(v-1))&1 for v in V]for h in T],dtype=np.int64)
edges=list(it.combinations(range(6),2))
cuts={e:sum((1<<(v-1)) for v in V if ((v>>e[0])^(v>>e[1]))&1) for e in edges}
class Graph:
 def __init__(self,es):self.es=tuple(es)
 def edges(self):return self.es
 def number_of_edges(self):return len(self.es)
perms=list(it.permutations(range(6)))
def mkgraphs():
 trans=[[1<<edges.index(tuple(sorted((p[i],p[j])))) for (i,j) in edges]for p in perms]
 tri=[sum(1<<edges.index(e) for e in it.combinations(t,2)) for t in it.combinations(range(6),3)];seen=set();out=[]
 for bits in range(1,1<<15):
  if bits in seen or bits.bit_count()>10 or any(bits&t==t for t in tri):continue
  ids=[j for j in range(15) if bits>>j&1];out.append(Graph(edges[j] for j in ids))
  seen.update(sum(t[j]for j in ids) for t in trans)
 return sorted(out,key=lambda g:(g.number_of_edges(),g.edges()))
graphs=mkgraphs()
def enumerate_g(g):
 global nodes
 rootd=4-np.array([sum((cuts[tuple(sorted(e))]>>(v-1))&1 for e in g.edges()) for v in V]);b=10-len(g.edges());S=[];nodes=0
 def dfs(idx,d,b,cand):
  global nodes;nodes+=1
  if d.max()==0:
   if b:raise ValueError('violated f(5,4)=10')
   S.append(tuple(sorted(cand)));return
  if b<d.max() or not len(idx):return
  for it in range(7):
   B=A[idx]
   if (B.max(0)<(d>0)).any():return
   vv=np.where(d>0)[0];D=d[vv];M=B[:,vv]
   ys=[np.ones(len(vv),dtype=np.int64)];kill=False
   for y in ys:
    w=M@y;ma=int(max(w));obj=int(D@y)
    if obj>b*ma:return
    keep=w>=obj-(b-1)*ma
    if not keep.all():idx=idx[keep];kill=True;break
   if kill:continue
   if b<=1:
    if b==1:
     S.extend(tuple(sorted(cand+[int(T[j])])) for j in idx[(M.min(1)>0)])
    return
   # in sparse nodes exact search is cheaper than asking for a trial weight
   if len(idx)<=40:break
   re=linprog(-D,A_ub=M,b_ub=np.ones(len(M)),bounds=(0,None),method='highs')
   if not re.success:raise ValueError(re)
   y=np.maximum(0,np.rint(re.x*100000)).astype(np.int64)
   assert y.min()>=0 and y.max()<=10**7  # exact nonnegative integer weights, with ample int64 margin
   w=M@y;ma=int(max(w));obj=int(D@y)
   if obj>b*ma:return
   keep=w>=obj-(b-1)*ma
   if keep.all():break
   idx=idx[keep]
  if not len(idx):return
  B=A[idx];vv=np.where(d>0)[0];cnt=B[:,vv].sum(0)
  if not min(cnt):return
  v=vv[np.argmin(cnt/d[vv])];ix=idx[B[:,v]!=0]; ix=sorted(ix,key=lambda j:(-int(A[j]@d),j))
  ban=set()
  for j in ix:
   sub=idx if not ban else np.array([z for z in idx if z not in ban],dtype=np.int64)
   dfs(sub,np.maximum(d-A[j],0),b-1,cand+[int(T[j])]);ban.add(j)
 dfs(np.arange(len(T)),np.maximum(rootd,0),b,[])
 return S,nodes
if __name__=='__main__':
 lo=int(sys.argv[1])if len(sys.argv)>1 else 0;hi=int(sys.argv[2])if len(sys.argv)>2 else len(graphs)
 print('graph cases',len(graphs),'run',lo,hi,flush=True)
 for k,g in enumerate(graphs):
  if not(lo<=k<hi):continue
  st=time.time();S,nn=enumerate_g(g);D={'graph_edges':[list(z)for z in g.edges()],'solutions':S,'nodes':nn};p=f'{root_out}/enum5g{k:02}.json'
  with open(p,'w') as f:json.dump(D,f,separators=(',',':'))
  print(k,'edges',g.number_of_edges(),'solutions',len(S),'nodes',nn,'sec',round(time.time()-st,2),flush=True)
