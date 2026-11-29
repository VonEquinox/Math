"""Direct global maximal-rectangle recomputation and exact weight checks for every <=2-common-exceptions axis constellation, independent of singleton-family generator."""
from even_rank_one import *
from near_symmetric_support import E
import subprocess as sp
def test(side):
 D=json.loads((here/f'two_exception_duals{side}.json').read_text());P=[road,vc][side];Q=[(i,j)for i,j in E];Qidx={p:i for i,p in enumerate(Q)};S=load(False)
 if side: S=[list(t)for t in zip(*S)]
 sm=[sum(1<<j for j,v in enumerate(r)if v!=O)for r in S];pool={(1<<len(S[0]))-1}
 for m in sm:pool|={v&m for v in pool}
 allmask=np.array(sorted(v for v in pool if v!=0 and v!=(1<<len(S[0]))-1),dtype=np.int64);rs=np.zeros(len(allmask),dtype=np.int64)
 for i,m in enumerate(sm):rs|=np.where((allmask&m)==allmask,1<<i,0)
 keep=rs!=0;rs=rs[keep];cs=allmask[keep];assert len(rs)==1509714
 gone=np.zeros(len(rs),dtype=np.int64)
 for ax,(i,j)in enumerate(P):gone|=np.where((rs&(1<<i|1<<j))==0,1<<ax,0)
 explored=set()
 for case in D:
  i,j=case['facet_axes'];M=(1<<i)|(1<<j);G0=[g for g in G if {frozenset(g[side*32+x]for x in P[t])for t in(i,j)}=={frozenset(P[i]),frozenset(P[j])}];sup=[frozenset((frozenset(g[32*side+x]for x in P[i]),frozenset(g[32*side+x]for x in P[j])))for g in G];assert not explored.intersection(sup);explored.update(sup)
  ok=(gone&(~M))==0;R=(cs if side else rs)[ok];C=(rs if side else cs)[ok];loads=np.zeros(len(R),dtype=np.int64);dem=0
  for ps,w in case['terms']:
   if len(ps)==2:
    (i0,j0),(a,b)=ps;A=load(False);assert sign(sub(mul(A[i0][j0],A[a][b]),mul(A[i0][b],A[a][j0])))>0
   orb={tuple(sorted((g[i],g[32+j])for i,j in ps))for g in G0};dem+=len(orb)*len(ps)*w
   for pairs in orb:
    hit=np.zeros(len(R),dtype=bool)
    for a,b in pairs:hit|=((R>>a)&(C>>b)&1).astype(bool)
    loads+=w*hit
  assert dem==case['demand']and loads.max()==case['maxload']and dem>11*loads.max();print('VERIFIED side and pair',side,case['facet_axes'],'global admissible rectangles',len(R),'demand/max',dem,loads.max(),flush=True)
 from math import comb
 assert len(explored)==comb(len(P),2);print('all',len(explored),'possible pairs exhausted: at least 3 distinct axis omissions per width-11 cover on this shore',flush=True)
if __name__=='__main__':test(int(sys.argv[1]))
