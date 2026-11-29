"""Exact fractional orbit witness for an explicit family of additive saturation/mass relaxations. Not a nonnegative factorization or original-rank upper bound."""
from actual_saturation import *
from left_fiber import ref
from construct_ico import U,add
from itertools import product
from fractions import Fraction
from functools import cmp_to_key
from bisect import bisect_right
import scipy.linalg as la

def addn(seq):
 x=O
 for v in seq:x=add(x,v)
 return x

def describe(meta):
 R=np.load(RFILE)['reps'];
 if isinstance(meta,list):return meta
 for a,b,w in R:
  a,b=int(a),int(b);xs=[i for i in range(32)if a>>i&1];ys=[j for j in range(30)if b>>j&1];t=len(ys)+1+len(xs)+1+1
  if meta>=t:meta-=t;continue
  if meta<=len(ys):return [a,b,0,(ys+[-1])[meta]]
  meta-=len(ys)+1
  if meta<=len(xs):return [a,b,1,(xs+[-1])[meta]]
  return [a,b,0,-2]
 raise RuntimeError('bad meta')

def features(meta,eps=Fraction(1,10**7)):
 V=sorted({v for f,v,z in orbs},key=fl);rates=sorted({div(a,b)for a,b in product(V,repeat=2)},key=cmp_to_key(lambda a,b:sign(sub(a,b))));scale=sorted({div(q,(k,0))for q in rates for k in range(1,5)}|{O},key=cmp_to_key(lambda a,b:sign(sub(a,b))));S=load(False);S=[[div(x,F[f][1])for x in row]for row,f in zip(S,fs)];osm={p:i for i,(_,_,e)in enumerate(orbs) for p in e};a,b,s,p,*keys=meta;xs=[i for i in range(32)if a>>i&1];ys=[j for j in range(30)if b>>j&1];assert all(S[i][j]!=O for i in xs for j in ys);A,B=(xs,ys) if s==0 else(ys,xs);target=lambda t,j:S[t][j] if not s else S[j][t];which=lambda t,j:osm[t,j]if not s else osm[j,t];
 xx={i:(target(i,p) if p>=0 else U)for i in A};yy={}
 for it,j in enumerate(B):
  vv=[div(target(i,j),xx[i])for i in A];mn=min(vv,key=cmp_to_key(lambda a,b:sign(sub(a,b))));
  if keys:key=keys[it];v=scale[key] if key else(eps,0)
  elif p==-2:v=(eps,0)
  else:v=mn
  assert sign(v)>0 and sign(sub(mn,v))>=0;yy[j]=v
 prof=[[O for j in range(10)]for i in range(6)]
 for i,j in product(A,B):
  o=which(i,j);f=div(mul(xx[i],yy[j]),target(i,j));assert sign(f)>0 and sign(sub(U,f))>=0;prof[0][o]=add(prof[0][o],U)
  for k in range(1,5):
   if sign(sub(mul((k,0),f),U))>=0:prof[k][o]=add(prof[k][o],U)
  prof[5][o]=add(prof[5][o],f)
 for k in range(1,5):
  for o in range(10):prof[k][o]=add(prof[k][o],prof[k-1][o]);
 return sum(prof,[])

def generate():
 src=json.loads((here/'threshold_primal_candidates.json').read_text());meta=[describe(x[0])for x in src];d=[len(z)for f,v,z in orbs];rhs=sum([[k*z for z in d]for k in range(1,6)],[])+d;fe=[features(z)for z in meta];M=np.array([[float(fl(y))for y in row]for row in fe]).T;t=np.asarray(rhs);l=len(fe);ans=linprog(np.ones(l),A_eq=M[50:],b_eq=t[50:],A_ub=-M[:50],b_ub=-t[:50],bounds=(0,None),method='highs');print('with finite small masses',ans.success,ans.message,ans.fun,flush=True)
 assert ans.success;J=[i for i,x in enumerate(ans.x)if x>1e-8];tight=[q for q in list(range(50,60))+list(range(50)) if abs((M@ans.x)[q]-t[q])<1e-7];M0=M[np.ix_(tight,J)];_,R,piv=la.qr(M0.T,mode='economic',pivoting=True);K=[tight[i]for i in piv[:len(J)]];mat=[[fe[j][i] for j in J]+[(rhs[i],0)]for i in K];pd,red=ref(mat);assert pd==list(range(len(J)));ll=[q[-1] for q in red];assert all(sign(v)>=0 for v in ll);summ=addn(ll);print('rationalized',len(J),'atoms mass',float(fl(summ)),'<11',sign(sub((11,0),summ))>0,flush=True);assert sign(sub((11,0),summ))>0
 for i in range(60):
  v=addn(mul(a,fe[j][i])for a,j in zip(ll,J));cmp=sign(sub(v,(rhs[i],0)))
  assert cmp==0 if i>=50 else cmp>=0,(i,v,rhs[i]);
 strf=lambda a:[str(v) for v in a];out={'scope':'invariant additive normalized-mass plus d=1..5 per-cell occupancy/reciprocal-threshold scores; fractional, not NMF','atoms':[dict(descriptor=meta[j],mass=strf(a))for a,j in zip(ll,J)],'total':strf(summ),'eps':'1/10000000'};(here/'threshold_barrier_certificate.json').write_text(json.dumps(out)+'\n');return out

def verify():
 x=json.loads((here/'threshold_barrier_certificate.json').read_text());d=[len(z)for f,v,z in orbs];rhs=sum([[k*z for z in d]for k in range(1,6)],[])+d;ll=[tuple(Fraction(t)for t in a['mass'])for a in x['atoms']];ff=[features(a['descriptor'],eps=Fraction(x['eps']))for a in x['atoms']];assert all(sign(a)>0 for a in ll) and sign(sub((11,0),addn(ll)))>0
 for u,D in enumerate(rhs):
  val=addn(mul(a,b[u]) for a,b in zip(ll,ff));cmp=sign(sub(val,(D,0)));assert cmp==0 if u>=50 else cmp>=0
 print('VERIFIED: exact rank-one actual atoms, 10 orbit mass equalities, 50 simultaneous threshold quotas; total fractional mass',fl(addn(ll)),'strictly less than 11.',flush=True)
if __name__=='__main__':
 from itertools import product
 if '--verify-only'not in sys.argv:generate()
 verify()
