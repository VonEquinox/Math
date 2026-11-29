"""Independent replay of local wall equalities (12) quoted for H3 in Remark 8.6, with no icosidodecahedron geometry as input."""
from refined_cnf import O,sub,mul,here
from construct_ico import add,U,neg
from left_fiber import ref
from fractions import Fraction as Fr
from collections import Counter
import json
def cox():
 A=(((2,0),(0,-1),O),((0,-1),(2,0),(-1,0)),(O,(-1,0),(2,0)));I=tuple(tuple(U if i==j else O for j in range(3))for i in range(3))
 def lin(B,x):return tuple(add(add(mul(B[0][i],x[0]),mul(B[1][i],x[1])),mul(B[2][i],x[2]))for i in range(3))
 def right(B,k):
  im=lin(B,[A[q][k]for q in range(3)]);v=tuple(sub(h,t)for h,t in zip(B[k],im));return tuple(v if i==k else w for i,w in enumerate(B))
 G={I};st=[I]
 while st:
  w=st.pop()
  for k in range(3):
   y=right(w,k)
   if y not in G:G.add(y);st.append(y)
 assert len(G)==120;rays=sorted({v for w in G for v in w});D={v:i for i,v in enumerate(rays)};print('direct fundamental-weight coordinate H3 group/ray orbit sizes',len(G),[len({w[i]for w in G})for i in range(3)],'total rays',len(rays),flush=True)
 blocks=[set()for _ in range(3)]
 for w in G:
  for i in range(3):
   v=[O]*len(rays);q=right(w,i)[i];v[D[w[i]]]=U;v[D[q]]=add(v[D[q]],U)
   for j in range(3):
    if j!=i:v[D[w[j]]]=add(v[D[w[j]]],A[j][i])
   blocks[i].add(tuple(v))
 M=list(blocks[0]|blocks[2]);p,R=ref(M);free=[i for i in range(len(rays))if i not in p];print('distinct wall rows by reflection, rank(active i=1,3), nullity, mod translations:',list(map(len,blocks)),len(p),len(free),len(free)-3,flush=True)
 assert len(p)==55 and len(rays)==62 and len(free)==7
 # Independent finite-prime lower bound (minor result); nullspace vectors are solved/replayed exactly in Q(phi).
 basis=[]
 for k in free:
  x=[O]*len(rays);x[k]=U
  for i,j in enumerate(p):x[j]=neg(R[i][k])
  for v in M:
   y=O
   for a,b in zip(x,v):y=add(y,mul(a,b))
   assert y==O
  basis.append(x)
 def enc(v):return [[str(a),str(b)]for a,b in v]
 (here/'minkowski_wall_kernel.json').write_text(json.dumps({'ray_coords':[enc(r)for r in rays],'basis':[enc(u)for u in basis],'free_indices':free})+'\n')
 for mod in [1009,1019]:
  phi=next(i for i in range(mod)if (i*i-i-1)%mod==0);mm=[[((int(a)%mod)+(int(b)%mod)*phi)%mod for a,b in w]for w in M];rr=0
  for j in range(62):
   piv=next((i for i in range(rr,len(mm))if mm[i][j]),None)
   if piv is None:continue
   mm[rr],mm[piv]=mm[piv],mm[rr];inv=pow(mm[rr][j],-1,mod);mm[rr]=[d*inv%mod for d in mm[rr]]
   for t in range(rr+1,len(mm)):
    h=mm[t][j]
    if h:mm[t]=[(a-h*b)%mod for a,b in zip(mm[t],mm[rr])]
   rr+=1
  assert rr==55;print('independent finite field lower-rank witness',mod,'phi',phi,'rank',rr,flush=True)
if __name__=='__main__':cox()
