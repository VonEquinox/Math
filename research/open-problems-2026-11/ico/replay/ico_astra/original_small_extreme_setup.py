"""Exact universal extremal-slope reduction: from a balanced-height model over a real nonzero defect slope beta select its nonsingleton signed contact faces F_l. The intersection of sign_l * q(F_l) is a nonzero pointed polyhedral cone and contains beta, so has an extreme ray with nonzero defect of the same sign. Transport each selected height into its own closed contact face at that new ray, and retain the singleton physical targets. Width cannot go up. Therefore one need only test triples of boundary hyperplanes of these *actual projected face cones*, not real coefficient guesses."""
from original_small_defect_mod import *
from itertools import combinations
from fractions import Fraction as Fr
from polar_threelevel_pencils import sign
def norm(a):
 return tuple(div(v,next(x for x in a if x!=O))for v in a)
def ints(a):
 den=lcm(*(x.denominator for z in a for x in z));v=tuple(int(x*den)for z in a for x in z);g=gcd(*v);return tuple(x//g for x in v)
def setup():
 data,proj,alg=algebra();D,I,R,T,C=data;A0=[[(Fr(x),Fr(0))for x in row]for row in A];H0=list(zip(*ker(A0)));Hd=list(zip(*ker([r for j,r in enumerate(A0)if j not in D])));cols=ref(SS)[0];P=[[row[j]for j in cols]for row in SS];ix=ref([list(p)+list(z)+list(x)for p,z,x in zip(P,H0,Hd)])[0];X=[[u[i]for i in ix]for p,z,x in zip(P,H0,Hd)for u in[list(p)+list(z)+list(x)]];W=[r[4:]for r in X];ALL=set();hist=Counter();facets={}
 for raw,mask,pos,neg0,rays in T:
  V0=[proj[m]for m,v,s in rays];piv=ref(V0)[0];d=len(piv);assert d>=1
  # All projected rays nonzero (no nonzero physical ray vanishes on two different target vertices).
  assert all(any(u!=O for u in v)for v in V0)
  vv=[tuple(v[i]for i in piv)for v in V0];face=set()
  for u in ker(V0):face.add(norm(u))
  ct=0
  if d==1:
   assert len({(v[0]>O)for v in vv})>=1 # exact sign checked separately below, lexicographic pair order is not used for cone membership
   assert len(set(sign(v[0])for v in vv))==1
   y=[O]*4;y[piv[0]]=(Fr(1),Fr(0));face.add(norm(y));ct=1
  else:
   dic=set()
   for cb in combinations(vv,d-1):
    F=ker(cb)
    if len(F)!=1:continue
    r=F[0];s={sign(sumq(mul(x,y)for x,y in zip(v,r)))for v in vv}
    if 1 in s and -1 in s:continue
    assert s!={0};dic.add(norm(r))
   ct=len(dic);assert ct>=d
   for v in dic:
    r=[O]*4
    for i,x in zip(piv,v):r[i]=x
    face.add(norm(r))
  ALL.update(face);hist[d,ct]+=1;facets[mask]=face
 print('all sign-spanning projected true cones',len(T),'dimensions/facets',dict(hist),'distinct exact supporting/span hyperplanes',len(ALL),flush=True)
 L=[str(len(ALL))];L.extend(' '.join(map(str,ints(v)))for v in sorted(ALL));L.append(str(len(I)));D0=[];G=[]
 for j in I:
  J=[i for i,r in enumerate(SS)if r[j]==O];B=[]
  for v in range(4):
   p,f=ref([P[i]+[W[i][v]]for i in J]);assert len(p)==3 and 4 not in p;z=[O]*4
   for k,q in enumerate(p):z[q]=f[k][-1]
   g=[sub(x[v],sumq(mul(y,t)for y,t in zip(z,p0)))for x,p0 in zip(W,P)];assert all(g[i]==O for i in J);B.append(g)
  r={}
  for i in range(32):
   if SS[i][j]==O:continue
   x=tuple(div(t[i],SS[i][j])for t in B);r[x]=r.get(x,0)|(1<<i)
  den=lcm(*(q.denominator for v in r for z in v for q in z));L.append(f'{sum(1<<i for i in J)} {len(r)}')
  for v,m in r.items():L.append(' '.join(map(str,[m,*[int(q*den)for z in v for q in z]])))
  D0.append([j,[[[str(a),str(b)]for a,b in t]for t in B]])
 (h/('original_small_'+os.environ['ICO_NATIVE_DEFECT']+'_planes.dat')).write_text('\n'.join(L)+'\n');(h/('original_small_'+os.environ['ICO_NATIVE_DEFECT']+'_basis.json')).write_text(json.dumps(D0,separators=(',',':'))+'\n')
if __name__=='__main__':
 from polar_threelevel_pencils import sign
 setup()
