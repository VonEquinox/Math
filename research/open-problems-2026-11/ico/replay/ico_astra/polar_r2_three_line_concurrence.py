"""Independent bare-geometry proof in the six-failure K2,3 configuration. The difference of the two contracted nonnegative virtual square-side columns is the same nonzero projective vector on all three disjoint chords; each chord represents it by two coefficients of opposite signs (otherwise not a difference with positive scales). Handle points at infinity via homogeneous coordinates directly. Only then impose true local balanced ray supports and private determinants, using the actual numerical polar columns, not previous five-slot mark menus."""
from polar_r2_three_line_cores import *
from polar_grid_data import F,fs
from polar_rankone_four_line import div,one
from polar_ranktwo_fourline_outside import rr
from fractions import Fraction
from itertools import combinations

def mod(x,p=11):
 a,b=x;a=Fraction(a);b=Fraction(b);return (a.numerator*pow(a.denominator,-1,p)+4*b.numerator*pow(b.denominator,-1,p))%p
def mker_rank(M):
 A=[list(x)for x in M];p=11;i=0
 for c in range(4):
  z=next((v for v in range(i,len(A))if A[v][c]),None)
  if z is None:continue
  A[i],A[z]=A[z],A[i];v=pow(A[i][c],-1,p);A[i]=[j*v%p for j in A[i]]
  for e in range(i+1,len(A)):
   t=A[e][c];A[e]=[(a-t*b)%p for a,b in zip(A[e],A[i])]
  i+=1
 return i
def go():
 _,A,inc,I=info();K=sorted(I);V={j:(one,)+tuple(div(z,F[fs[j]][1])for z in F[fs[j]][0])for j in K};lines=list(combinations(K,2));L=[ker([V[i],V[j]])for i,j in lines];M=[[[mod(x)for x in u]for u in t]for t in L];R=rr(());Gm={i:((1<<30)-1)^inc[i]for i in K}
 @lru_cache(None)
 def gamma(mask):
  return_mask=0
  for r in R:
   if not(r&~mask):return_mask|=r
  return return_mask
 Sg=Counter();surv=[]
 for a,b,c in combinations(range(len(lines)),3):
  ps=[lines[i]for i in (a,b,c)]
  if len(set(sum((list(e)for e in ps),[])))<6:continue
  Sg['physical_unoriented']+=1
  if mker_rank(M[a]+M[b]+M[c])==4:Sg['skew_mod']+=1;continue
  t=ker(L[a]+L[b]+L[c]);assert len(t)<=1
  if not t:Sg['skew_real_after_mod']+=1;continue
  H=t[0];ori=[]
  for i,j in ps:
   P=[list(s)+[v]for s,v in zip(zip(V[i],V[j]),H)];pp,R0=ref(P);assert pp==[0,1];x,y=R0[0][-1],R0[1][-1]
   if sign(x)*sign(y)!=-1:break
   ori.append((i,j)if sign(x)>0 else(j,i))
  if len(ori)<3:Sg['concurrent_wrong_side']+=1;continue
  Sg['out_at_infinity'if H[0]==O else'out_finite']+=1
  P=tuple(u for u,v in ori);Q=tuple(v for u,v in ori);mp=gamma(Gm[P[0]]&Gm[P[1]]&Gm[P[2]]);mq=gamma(Gm[Q[0]]&Gm[Q[1]]&Gm[Q[2]]);rv=tuple(gamma(Gm[u]&Gm[v])for u,v in ori)
  if not mp or not mq or not all(rv):Sg['empty_five_face']+=1;continue
  if any(Gm[i]&~(mp|v)or Gm[j]&~(mq|v)for(i,j),v in zip(ori,rv)):Sg['missing_forced_physical']+=1;continue
  maps=[[(P[i],Gm[P[i]]&~rv[i])for i in range(3)],[(Q[i],Gm[Q[i]]&~rv[i])for i in range(3)]]+[[(i,Gm[i]&~mp),(j,Gm[j]&~mq)]for i,j in ori]
  def conf(q):
   for (j,R),(y,W)in combinations(q,2):
    for i in bits(R):
     for z in bits(W):
      if sign(sub(mul(S[i][j],S[z][y]),mul(S[i][y],S[z][j])))>0:return True
   return False
  if any(conf(x)for x in maps):Sg['strict_private']+=1;continue
  surv.append((P,Q))
 assert Sg['physical_unoriented']==13860 and not surv;print('PASS all triples of six disjoint genuine physical pentavalent chord endpoints:',dict(Sg),'no possible positive exterior finite OR infinite concurrency with the five true marked height families.',flush=True)
if __name__=='__main__':go()
