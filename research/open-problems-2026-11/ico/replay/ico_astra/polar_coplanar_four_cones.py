"""Only remaining four-failure H3 orbit in a 6D polar intrinsic-rank-one candidate. For a tree marking the line-coordinate argument gives all five heights jointly; for 3-support circuits the common simplex section has dimension 2 and projects affinely isomorphically onto the square, so the four barycentric coordinates satisfy the physical parallelogram relation. Nonnegative marked coefficients split as nonnegative flows across its two diagonals; independent Γ0 shapes per edge relax true proportionality. For K2,2 line the signed edge relation leaves all four edge scales equal, yielding the same adjacent-pair description."""
from polar_rankone_four_line_cones import *
from itertools import product
D=(0,2,4,6)
def sqshape(pr,U,M):
 s=len(pr);pos=(0,6);minus=(2,4);es=[];hrows=[[] for _ in pr];Ueq=[];ineq=[];orig=[[(S[i][j])for j in D]for i in range(30)]
 assert all(add(b[0],b[3])==add(b[1],b[2])for b in orig)
 for l,t in enumerate(pr):
  js=[j for j in D if t>>j&1];zmask=sum(1<<i for i in range(30)if any(S[i][j]==O for j in js));good=[q for q,m in zip(U,M)if not(m&zmask)];pp=ref(list(zip(*good)))[0]if good else [];B=[good[i]for i in pp]
  edges=[(i,j)for i in pos for j in minus if i in js and j in js];assert edges
  if not B:return None
  for e in edges:es.append((l,e,B))
 sizes=[len(B)for l,e,B in es];n=1+sum(sizes);v=lambda: [O]*n;tv=v();tv[-1]=one;raw=[ [v()for i in range(30)] for l in pr];E={(i,j):v()for i in range(30)for j in D};k=0
 for l,e,B in es:
  for i in range(30):
   r=v()
   for b,q in enumerate(B):
    r[k+b]=q[i];raw[l][i][k+b]=q[i]
    for j in e:E[i,j][k+b]=q[i]
   if any(a!=O for a in r):ineq.append(r)
  k+=len(B)
 for (i,j),r in E.items():r[-1]=neg(S[i][j]);Ueq.append(r)
 K=ker(Ueq);dol=lambda r:tuple(sumq(mul(x,y)for x,y in zip(r,k)if x!=O and y!=O)for k in K);H={l:[dol(r)for r in g]for l,g in enumerate(raw)};Z=[dol(tv)];I={r for r in map(dol,ineq+[tv])if any(x!=O for x in r)};return K,H,Z,I,[]
def main():
 import polar_rankone_four_line_cones as core
 _,_,m,U=pre([]);p=ref(list(zip(*U)))[0];B=[U[i]for i in p];P=prlist(D);out=[]
 for i,pr in enumerate(P):
  if len(pr)>5:continue
  js=[sum(t>>j&1 for t in pr)for j in D];use_tree=len(pr)==5 and max(js)<=2
  if use_tree:shape1=shape
  else:
   x=sqshape(pr,U,m);shape1=lambda D_,pr_,B_:x
  ds=shape1(D,pr,B);print('START coplanar profile',i,'s',len(pr),'tree',use_tree,'joint dimension/inequalities',None if ds is None else(len(ds[0]),len(ds[3])),flush=True)
  if ds is None:r={'p':i,'possible':False,'rays':0,'dim':0}
  else:
   core.shape=shape1;r=core.calc(D,i,pr,B);assert r is not None
  r['s']=len(pr);r['tree']=use_tree;out.append(r);print('END coplanar profile',i,'s',len(pr),'rays',r.get('rays'),'possible',r['possible'],'tuples',len(r.get('face_tuples',[])),flush=True)
  Path('polar_four_tree_0_2_4_6.json').write_text(json.dumps({'D':D,'profiles':out},separators=(',',':'))+'\n')
 print('FINAL coplanar profiles',len(out),'s-four',sum(r['s']==4 for r in out),'s-five',sum(r['s']==5 for r in out),flush=True)
if __name__=='__main__':main()
