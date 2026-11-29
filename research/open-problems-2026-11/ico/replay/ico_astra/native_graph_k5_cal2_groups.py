"""Width-seven right shore, tight 2D defect quotient. Each actually disturbed fixed facet has a unique bad direction and every true supplier in its kernel is fully calibrated on ALL same-direction facets. Test each such target group in isolation. A strict refined-capacity dual is an exact stronger lower bound, independent of membership of all other groups."""
from native_graph_k5_cal1_quota import *
from scipy.sparse import coo_matrix
from fractions import Fraction as F
out=t/'cal2';out.mkdir(exist_ok=True)
def solve(G):
 fx=[fixed[j]for j in range(10)if G>>j&1];E=1023^G;nr=raycone(E);R=rectangles(nr,sum(1<<i for i in fx));KK=[(i,j)for i,j in C0 if i in fx];cm={k:v for k,v in zip(KK,[sum(1<<j for j,(a,b)in enumerate(R)if a>>i&b>>v&1)for i,v in KK])};D={};M0={};
 for k,v in cm.items():D[v,1]=k
 for i in fx:D[sum(1<<j for j,(a,b)in enumerate(R)if a>>i&1),2]=(-1,i)
 for x,y in P2:
  a=C0[x];b=C0[y]
  if a in cm and b in cm:M0[cm[a]|cm[b],2]=(*a,*b)
 for k in range(20):
  I=[];J=[]
  for i,(v,d) in enumerate(D):
   while v:b=v&-v;v^=b;I.append(i);J.append(b.bit_length()-1)
  mat=coo_matrix((-np.ones(len(I)),(I,J)),shape=(len(D),len(R))).tocsr();a=linprog(np.ones(len(R)),A_ub=mat,b_ub=-np.array([d for v,d in D]),bounds=(0,None),method='highs');assert a.success;wt=np.rint(-a.ineqlin.marginals*10**6).astype(np.int64);loads=[0]*len(R);DM=0;w=[]
  for ((v,d),e),y in zip(D.items(),wt):
   if y:
    y=int(y);DM+=d*y;w.append((y,d,e))
    while v:b=v&-v;v^=b;loads[b.bit_length()-1]+=y
  c0=max(loads);lower=(DM+c0-1)//c0;assert c0>0
  active=[(1<<j,y)for j,y in enumerate(a.x)if y>1e-8];bad=[]
  for (v,d),e in M0.items():
   if(v,d)in D:continue
   sc=sum(y for q,y in active if v&q)
   if sc<d-1e-7:bad.append((sc,v,d,e))
  if not bad or lower>=len(fx):
   output={'G':G,'rays':nr,'rect':R,'w':w,'demand':DM,'cap':c0,'lb':lower};(out/f'grp{G}.json').write_text(json.dumps(output,separators=(',',':')));print('GROUP',G,len(fx),'rays',len(nr),'rects',len(R),'weighted LB',lower,DM,c0,'float',a.fun,flush=True);return
  for sc,v,d,e in sorted(bad)[:50]:D[v,d]=e
if __name__=='__main__':
 sh,mo=map(int,sys.argv[1:]);FX=[v for v in sorted(orbits)if 7<=v.bit_count()<=9];
 for j,G in enumerate(sorted(FX,key=lambda g:(-g.bit_count(),g))):
  if j%mo==sh:solve(G)
