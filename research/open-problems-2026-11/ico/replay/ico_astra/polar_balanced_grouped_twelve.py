"""Positive control and possible inverse-section embeddings: pair the six zone generators of the rhombic triacontahedron in each of the 15 ways, obtaining explicit balanced rank-(6,...) width-twelve factors. Test every external triple fiber-line pencil of the corresponding true 5D outer."""
from polar_rankone_five_bands import *
from positive_orbits import vs
from gale_full_vertex_space import ker,ref
from itertools import combinations,product
from collections import Counter
def nor(a):
 k=next(y for y in a if y!=O);return tuple(div(v,k)for v in a)
def match(t):
 if not t:yield [];return
 a,*r=t
 for b in r:
  for g in match([j for j in r if j!=b]):yield [(a,b)]+g
def main():
 _,_,ms,V=pre([]);ids=[0,1,2,3,7,8,16,19,30,50,53,60];opp={i:vs.index(tuple(neg(a)for a in v))for i,v in enumerate(vs)};cp=[(i,k)for i,k in opp.items()if i<k];even=lambda a:[add(a[i],a[j])for i,j in cp];A={}
 for v in ids:A.setdefault(nor(even(V[v])),[]).append(v)
 assert len(A)==6 and all(len(a)==2 for a in A.values());A=list(A.values());E=[even(V[f[0]])for f in A];hh=even([r[0]for r in S]);p,r=ref([list(w)+[b]for w,b in zip(zip(*E),hh)]);assert p==list(range(6));coeff=[v[-1]for v in r[:6]];assert all(sign(v)>0 for v in coeff);U={}
 for aa,d in zip(A,coeff):
  a,b=aa;ev=even(V[a]);iv=next(i for i,z in enumerate(ev)if z!=O);dd=mul(d,div(ev[iv],even(V[b])[iv]));U[a]=[mul(d,x)for x in V[a]];U[b]=[mul(dd,x)for x in V[b]];assert even(U[a])==even(U[b])
 labels=[]
 for j in range(32):
  one=[]
  for a,b in A:
   v=[t for t in (a,b)if all(U[t][i]==O or S[i][j]!=O for i in range(30))];assert len(v)==1;one+=v
  assert all(sumq(U[t][i]for t in one)==S[i][j]for i in range(30));labels.append(set(one))
 assert len(ref(list(U.values()))[0])==9;stats=Counter()
 for mt in match(list(range(6))):
  outer=[];factors=[]
  for a,b in mt:
   for p,q in product(A[a],A[b]):
    outer.append([add(v,w)for v,w in zip(U[p],U[q])]);factors.append({p,q})
  assert all(all(sumq(outer[k][i]for k,fs in enumerate(factors)if fs<=sel)==S[i][j]for i in range(30))for j,sel in enumerate(labels));iv=ref(outer)[0];assert len(iv)==6;pt=[tuple(v[i]for i in iv)for v in outer];allv=range(12);assert all(len(ref([pt[i]for i in t])[0])==3 for t in combinations(allv,3));centers={}
  for t in combinations(allv,4):
   # Over the true field line-line intersection iff exact one-dimensional kernel; no parallel pairs are missed.
   K=ker(list(zip(*[pt[i]for i in t])))
   if not K:continue
   assert len(K)==1 and all(v!=O for v in K[0]);ww=dict(zip(t,K[0]))
   for j in t[1:]:
    a,b=t[0],j;c,d=sorted(set(t)-{a,b})
    if sign(mul(ww[a],ww[b]))>=0 or sign(mul(ww[c],ww[d]))>=0:continue
    y=nor([add(mul(ww[a],u),mul(ww[b],v))for u,v in zip(pt[a],pt[b])]);z=centers.setdefault(y,set());z.add((a,b));z.add((c,d))
  pencils=Counter();sixes=set()
  for y,es in centers.items():
   for a,b,c in combinations(sorted(es),3):
    t=tuple(sorted(set(a+b+c)))
    if len(t)==6:pencils[len(es)]+=1;sixes.add(t)
  stats[(sum(pencils.values()),len(sixes))]+=1;print('generator pairing',mt,'rank6 all 32 original columns exact; external 3-fiber pencils',dict(pencils),'distinct six-sets',len(sixes),flush=True)
 print('PASS all 15 pairings give exact balanced width12 5D outers; complete actual exterior 3-fiber checks by configuration',dict(stats),flush=True)
if __name__=='__main__':main()
