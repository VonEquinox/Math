"""For the remaining three-heavy case, intersect all FIVE true projected native-contact cones in the small four-defect residual space (dimension one/two). Only actually marked native data is used. The entire positive residual angle including rays and open sectors is tested, not sample floating LPs."""
from gamma_fast_verify import A,B,here as h
from native_four_defect_orbits import get
from original_balanced_low_endpoint import G as GS
from functools import lru_cache,cmp_to_key
from itertools import combinations
from math import gcd
from collections import Counter
import subprocess,sys,json
def nn(x):
 a=gcd(*x);return tuple(i//a for i in x)
def s(x,y):return tuple(i+j for i,j in zip(x,y))
def neg(x):return tuple(-i for i in x)
def det(a,b):return a[0]*b[1]-a[1]*b[0]
def cone_test(Rs,v):
 for x in Rs:
  if det(x,v)==0 and x[0]*v[0]+x[1]*v[1]>0:return True
 for x,y in combinations(Rs,2):
  d=det(x,y)
  if d and det(x,v)*d>=0 and det(v,y)*d>=0:return True
 return False
def tables(D,rev=False):
 rows=[r for j,r in enumerate(A)if j not in D];exe='/tmp/ico_gdd_coords';G=list(map(int,subprocess.run([exe],input=' '.join(map(str,[len(rows),*(v for r in rows[::(-1 if rev else 1)]for v in r)])),check=True,text=True,capture_output=True).stdout.split()));n=G[0];assert len(G)==3+33*n
 rr=[]
 for i in range(n):
  m,*v=G[3+33*i:3+33*(i+1)];w=tuple(sum(a*b for a,b in zip(A[j],v))for j in D)
  if any(w):rr.append((m,nn(w)))
 R={w for m,w in rr};p=0;q=None
 for t in range(1,4):
  if any(x[p]*y[t]!=y[p]*x[t]for x,y in combinations(R,2)):q=t;break
 if q is None:
  x=next(iter(R));assert all(x)and all(any(w[0]*x[j]==x[0]*w[j] for j in [j])for w in R for j in range(4));ww=[x,neg(x)]
  @lru_cache(None)
  def face(mm):return sum(1<<i for i,v in enumerate(ww)if any(not(m&mm)and w[0]*v[0]>0 for m,w in rr))
 else:
  def proj(x):return(x[p],x[q])
  u,v=next((x,y)for x,y in combinations(R,2)if det(proj(x),proj(y)));Z=R|{neg(x)for x in R}
  for j in range(4):
   t=nn(tuple(v[j]*xi-u[j]*yi for xi,yi in zip(u,v)));Z|={t,neg(t)}
  def half(w):return w[1]>0 or w[1]==0 and w[0]>0
  def cmp(u,v):
   x,y=proj(u),proj(v)
   if half(x)!=half(y):return -1 if half(x)else 1
   d=det(x,y);return -1 if d>0 else 1 if d<0 else 0
  L=sorted(Z,key=cmp_to_key(cmp));assert all(det(proj(v),proj(L[(i+1)%len(L)]))>0 for i,v in enumerate(L));ww=[x for x in L+[nn(s(v,L[(i+1)%len(L)]))for i,v in enumerate(L)]if all(x)]
  @lru_cache(None)
  def face(mm):
   g={proj(w)for m,w in rr if not(m&mm)}
   return sum(1<<i for i,v in enumerate(ww)if cone_test(g,proj(v)))
 Dct={v:i for i,v in enumerate(ww)};opp=[Dct[neg(v)]for v in ww]
 @lru_cache(None)
 def flip(m):return sum(1<<v for j,v in enumerate(opp)if(m>>j)&1)
 return face,flip,len(ww)
def go(rev=False):
 GP=[tuple(g[i+32]for i in range(30))for g in GS]; allD=get();maps=[list(map(int,l.split()))for l in(h/'original16_native_maps.dat').read_text().splitlines()[1:]];motifs=set()
 for x in maps:
  P=[(j,k)for j,k in enumerate(x)if k>=0]
  for t in combinations(P,3):motifs.add(tuple(sorted(t)))
 assert all(tuple(sorted((y,x)for x,y in p))in motifs for p in motifs);motifs=sorted(p for p in motifs if p<=tuple(sorted((y,x)for x,y in p)));T=[]
 for pp in motifs:
  ns,fs=zip(*pp);ms=sum(1<<j for j in(*ns,*fs));T.append((pp,ms,B[ns[0]]|B[ns[1]]|B[ns[2]],B[fs[0]]|B[fs[1]]|B[fs[2]],tuple(B[j]|B[k]for j,k in pp)))
 R={};B0=set();st=Counter()
 for D,n,g0 in allD:
  F,flip,q=tables(D,rev);dm=sum(1<<j for j in D);stat=Counter()
  for P,ms,a,b,ps in T:
   if dm&ms:continue
   stat['total']+=1;f=F(a)&F(b)
   if not f:continue
   stat['both heavy']+=1
   for p in ps:
    f&=flip(F(p))
    if not f:break
   if not f:continue
   stat['all five']+=1;v=tuple(sorted([*D,*(j for p in P for j in p)]));c=min(tuple(sorted(g[j]for j in v))for g in GP);R.setdefault(c,[]).append((D,P,bin(f).count('1')))
  print('four-deformation support',D,'full H3',n,'res dim',g0,'oriented open chambers + rays',q,'actual feasible native contact cones across all geometric K23 placements',stat,flush=True);st.update(stat)
 print('PASS continuous residual cone concurrence five true signed sources across',len(motifs),'literal K23 motifs and all19 true four-defect H3 classes;',st,'surviving native10 orbits',len(R),flush=True);f=h/('ten_seven_degree3_real_face_reverse.json'if rev else'ten_seven_degree3_real_face.json');f.write_text(json.dumps({' '.join(map(str,k)):v for k,v in sorted(R.items())},separators=(',',':'))+'\n')
if __name__=='__main__':go('reverse'in sys.argv)
