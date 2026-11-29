'''Independent exact check from directly constructed common row intersections, with all 2^k free choices for the marked pairs, no candidate input profiles.'''
from even_rank_one import *
from near_symmetric_support import E
from itertools import combinations
def verify(s,k):
 M=load(False);H=[road,vc][s];G2=G;Q=list(zip(*M))if s else M;rm=[sum(1<<j for j,v in enumerate(w)if v!=O)for w in Q];maxc=(1<<len(Q[0]))-1;names={v:i for i,p in enumerate(H)for v in p};found=set();res=json.loads((here/f'kex_{s}_{k}.json').read_text());data=[]
 for g in G2:data.append((g,tuple(names[g[32*s+x]]for x,j in H)))
 for spec in res:
  m=spec['axesmask'];ax=tuple(i for i in range(len(H))if m>>i&1);orb={tuple(sorted(p[i]for i in ax))for g,p in data};sg=[g for g,p in data if tuple(sorted(p[i]for i in ax))==ax];assert not found&orb;found|=orb
  cc={maxc}
  for q,(i,j)in enumerate(H):
   d={b&rm[t]for b in cc for t in(i,j)}|{b&rm[i]&rm[j]for b in cc}
   if q not in ax:cc=d
   else:cc|=d
  cc.discard(0);cc.discard(maxc);b=np.array(sorted(cc),dtype=np.int64);a=np.zeros(len(b),dtype=np.int64)
  for i,r in enumerate(rm):a|=np.where((b&r)==b,1<<i,0)
  ok=a!=0;a,b=a[ok],b[ok];assert len(a)==spec['maxcount'];r,c=(b,a)if s else(a,b);z=np.zeros(len(a),dtype=np.int64);d=0;rc={}
  def hit(i,j):
   if(i,j)not in rc:rc[i,j]=((r>>i)&(c>>j)&1).astype(bool)
   return rc[i,j]
  for v,w in spec['terms']:
   if len(v)==2:
    (i,j),(x,y)=v;assert sign(sub(mul(M[i][j],M[x][y]),mul(M[i][y],M[x][j])))>0
   os={tuple(sorted((g[i],g[32+j])for i,j in v))for g in sg};d+=w*len(v)*len(os)
   for t in os:z+=w*(hit(*t[0])if len(t)==1 else(hit(*t[0])|hit(*t[1])))
  assert d==spec['demand']and int(max(z))==spec['maxload']and d>11*max(z)
 print('independent exact replay',s,k,'#case orbits',len(res),'actual marked subsets certified',len(found),'of',len(list(combinations(range(len(H)),k))),flush=True)
if __name__=='__main__':verify(int(sys.argv[1]),int(sys.argv[2]))
