"""Small-dimensional maximal-real-support analogue of capacity_frontier.py.
Discovery via LP is optional; the default is a fresh exact finite verification
of Cramer classification plus all primal-dual endpoint witnesses."""
from fractions import Fraction as F
from pathlib import Path
from itertools import combinations
from math import comb
import json,sys,tempfile,subprocess,os
root=Path(__file__).parent;fresh=('--discover' not in sys.argv)
def catalog(n,exe):
 q=subprocess.run([exe,str(n)],text=True,capture_output=True,check=True);T={};N=n+1;d=N//2
 sz=tuple(comb(N,j)//(2 if N==2*j else 1) for j in range(1,d+1));wa=tuple(F(1,j*comb(n,j)) for j in range(1,d+1));V=[m for m in range(1,1<<N) if 2*m.bit_count()<N or (2*m.bit_count()==N and not m>>(N-1))]
 for l in q.stdout.splitlines():
  den,*a,old=map(int,l.split());a.append(2*den-sum(a));lv=[m.bit_count() for m in V if sum(c for i,c in enumerate(a) if m>>i&1)==den];sig=tuple(lv.count(j) for j in range(1,d+1));wt=sum(x*y for x,y in zip(wa,sig));assert wt<=1;T[sig]=int(wt<1)
 mmax=1/sum((F(1,j) for j in range(1,n+1)),F());return T,sz,mmax
def score(p,r,sz):return p[-1]-r*sum(x*y for x,y in zip(p,sz))
def okprice(p,T,sz):return all(x>=0 for x in p[:-1]) and all(sum(x*y for x,y in zip(p,t))+c<=p[-1] for t,c in T.items())
def discover(T,sz,upper):
 from scipy.optimize import linprog
 d=len(sz);A=[(*t,-1) for t in T];B=[-c for c in T.values()]
 def sl(r):
  z=linprog([-float(r)*m for m in sz]+[1],A_ub=A,b_ub=B,bounds=[(0,None)]*d+[(None,None)],method='highs')
  p=tuple(F(float(x)).limit_denominator(10**6) for x in z.x);assert okprice(p,T,sz);pr={t:F(-float(v)).limit_denominator(10**6) for t,v in zip(T,z.ineqlin.marginals) if v<-1.e-9};return p,pr
 U={sl(upper*i/100)[0] for i in range(101)}
 def cuts():
  w=lambda p:sum(x*y for x,y in zip(p,sz))
  return sorted({F(0),upper}|{(a[-1]-b[-1])/(w(a)-w(b)) for a,b in combinations(U,2) if w(a)!=w(b) and 0<(a[-1]-b[-1])/(w(a)-w(b))<upper})
 for _ in range(6):
  v=cuts();add={sl((a+b)/2)[0] for a,b in zip(v,v[1:])}
  if add<=U:break
  U|=add
 Z=[];v=cuts()
 for a,b in zip(v,v[1:]):
  p=min(U,key=lambda p:score(p,(a+b)/2,sz))
  if Z and Z[-1][2]==p:Z[-1]=(Z[-1][0],b,p)
  else:Z.append((a,b,p))
 proof={'pieces':[[str(a),str(b),*[str(x) for x in p]] for a,b,p in Z],'endpoints':[]}
 for r in sorted({x for a,b,p in Z for x in (a,b)}):
  _,pr=sl(r);proof['endpoints'].append([str(r),[[*t,str(x)] for t,x in pr.items()]])
 return proof
def verify(T,sz,up,q):
 Z=[(F(a),F(b),tuple(map(F,p))) for a,b,*p in q['pieces']];Y={F(r):{tuple(t):F(x) for *t,x in v} for r,v in q['endpoints']}
 assert Z[0][0]==0 and Z[-1][1]==up
 for j,(a,b,p) in enumerate(Z):
  assert a<b and (not j or a==Z[j-1][1]) and okprice(p,T,sz)
  for r in (a,b):
   v=Y[r];assert all(t in T and x>=0 for t,x in v.items()) and sum(v.values())==1
   assert all(sum(t[i]*x for t,x in v.items())>=s*r for i,s in enumerate(sz))
   assert sum(T[t]*x for t,x in v.items())==score(p,r,sz)
  print(f'{a}..{b}: {p[-1]} - {sum(m*y for m,y in zip(sz,p))} τ; prices {p[:-1]}')
if __name__=='__main__':
 with tempfile.TemporaryDirectory(prefix='cube-n-frontier-') as w:
  exe=Path(w)/'e';subprocess.run([os.getenv('CXX','c++'),'-O3','-std=c++17',root/'enumerate_maximal.cpp','-o',exe],check=True)
  saved=json.loads((root/'frontiers12345.json').read_text()) if fresh else {}
  for n in range(1,6):
   T,sz,upper=catalog(n,exe);print('dimension',n,'signatures',len(T))
   if not fresh:saved[str(n)]=discover(T,sz,upper)
   verify(T,sz,upper,saved[str(n)])
  if not fresh:(root/'frontiers12345.json').write_text(json.dumps(saved,indent=2))
  print('PASS dimensions 1,2,3,4,5; integer enumeration + exact rational endpoint certificates')
