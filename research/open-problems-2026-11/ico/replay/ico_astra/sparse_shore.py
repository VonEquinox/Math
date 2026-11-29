"""Sparse-on-one-shore support relaxation justified by conic Caratheodory at vertices. Only the other shore is maximized."""
from near_symmetric_support import *
from itertools import combinations
from reflection_search import G
def build(side,cap,out,ref='sparse',w=11,Cone=True):
 n,m=32,30;L=range(w);nv=(n+m)*w;F=[]
 def new():
  nonlocal nv;nv+=1;return nv
 def add(*v):F.append(tuple(v))
 def a(i,l):return 1+i*w+l
 def b(j,l):return 1+(n+j)*w+l
 z=[]
 for i,j in E:
  zz=[new()for l in L];z.append(zz);add(*zz)
  for l,v in enumerate(zz):add(-v,a(i,l));add(-v,b(j,l))
 for i,j in D:
  for l in L:add(-a(i,l),-b(j,l))
 for l in L:
  if side==1:
   for i in range(n):add(a(i,l),*(b(j,l)for h,j in D if h==i))
  else:
   for j in range(m):add(b(j,l),*(a(i,l)for i,k in D if k==j))
 # cap on each SIGNED sparse row/column; do not maximalize the sparse shore. 
 # If extra surviving cell can be added without increasing cardinality (total<cap) one may optionally do it, not needed.
 for i in range(n if side==0 else m):
  v=[(a if side==0 else b)(i,l)for l in L]
  for xs in combinations(v,cap+1):add(*[-x for x in xs])
 # Verified fooling anchor and universal unused-label sorting. These are label-permutations, not geometry assumptions.
 an=anchors(list(range(len(E))),w)
 for l,x in enumerate(an):add(z[x][l])
 for l in range(len(an),w-1):
  prev=()
  for i in range(n):
   A,B=a(i,l),a(i,l+1);add(*prev,-A,B)
   if i<n-1:k=new();add(*prev,-A,-B,k);add(*prev,A,B,k);prev=(-k,)
 ix={e:i for i,e in enumerate(E)}
 if ref=='full':pairs=strict
 elif ref=='ordinary':pairs=[]
 else:
  ps=[((0,1),(24,2)),((0,4),(1,6)),((0,4),(24,12)),((0,3),(8,10)),((0,4),(25,6)),((1,4),(27,6))];pairs=sorted({tuple(sorted((ix[h[i],h[32+j]],ix[h[a0],h[32+b0]])))for(i,j),(a0,b0)in ps for h in G})
 if ref=='full':
  # two private cells sharing a label impossible for each strict determinant; only mark 'is sole owner' if actual signs both active for chosen label and no other.
  t=[[new()for l in L]for _ in E]
  for e,(i,j)in enumerate(E):
   # z can be made exactly expansions; if seeking witnesses one can always set them true at all selected label hits.
   for l in L:
    add(-a(i,l),-b(j,l),z[e][l]);add(t[e][l],-z[e][l],*(z[e][k]for k in L if k!=l))
  for x,y in pairs:
   for l in L:add(-t[x][l],-t[y][l])
 else:
  for x,y in pairs:
   for l in L:add(*(v for k in L if k!=l for v in (z[x][k],z[y][k])))
 with open(out,'wb')as f:f.write(f'p cnf {nv} {len(F)}\n'.encode());f.writelines((' '.join(map(str,u))+' 0\n').encode()for u in F)
 print('side cap width',side,cap,w,'strictpairs',len(pairs),'vars clauses',nv,len(F),'anchor',[E[i]for i in an],flush=True)
if __name__=='__main__':build(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3],sys.argv[4]if len(sys.argv)>4 else'sparse')
