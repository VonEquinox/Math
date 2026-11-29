"""Exact metric five-height box for the same-signed physical 2-by-3 chord motif. HS integer local-balance matrix, golden right sides. SciPy only proposes nonnegative rational Farkas witnesses; all annihilation and signs are audited exactly, and unknowns are retained."""
from gamma_fast_verify import A,B,SS,here as h
from original_balanced_low_endpoint import G
from left_fiber import ref
from polar_threelevel_pencils import div,mul,sub,add,neg,sign,O,keyq
from fractions import Fraction as F
from itertools import combinations
from math import gcd,lcm
from collections import Counter
from functools import lru_cache
from sympy import Matrix
from scipy.optimize import linprog
import numpy as np,json,sys
U=F(1),F(0);phi=(1+5**.5)/2
def fl(x):return float(x[0])+phi*float(x[1])
def scale(x,z):return(x[0]*z,x[1]*z)
def allmo():
 T={};maps=[list(map(int,l.split()))for l in(h/'original16_native_maps.dat').read_text().splitlines()[1:]]
 pts=[tuple(tuple(map(F,z))for z in p)+(U,)for p in json.loads((h.parent/'ico_mining/ico_exact.json').read_text())['vertices']]
 for x in maps:
  P=[(j,k)for j,k in enumerate(x)if k>=0]
  if len(P)<3:continue
  (j,k),(s,t)=P[:2];X=[(b,c,neg(d),a)for a,b,c,d in zip(pts[j],pts[k],pts[s],pts[t])];iv,RR=ref(X);assert iv==[0,1,2];mu,lam,nu=[rr[3]for rr in RR[:3]];assert all(sign(z)>0 for z in(mu,lam,nu));delta=[sub(rr[j],mul(mu,rr[k]))for rr in SS];lo=tuple(z if sign(z)>0 else O for z in delta);Z={}
  for j,k in P:
   i=next(i for i,rr in enumerate(SS)if rr[k]==O and rr[j]!=O);ii=next(i for i,rr in enumerate(SS)if rr[j]==O and rr[k]!=O);a=div(delta[i],SS[i][j]);b=div(neg(delta[ii]),SS[ii][k]);assert sign(a)>0 and sign(b)>0;up=tuple(mul(rr[j],a)for rr in SS);assert all(sub(hi,mul(rr[k],b))==d for hi,rr,d in zip(up,SS,delta));Z[j,k]=up
  for w in combinations(P,3):
   if w>tuple(sorted((k,j)for j,k in w)):continue
   # Store exactly without float ranking.
   up=tuple(min(z,key=keyq)for z in zip(*(Z[v]for v in w)));assert w not in T;T[w]=tuple(up)+tuple(map(neg,lo))
 assert len(T)==5270;return T
@lru_cache(None)
def prepare(D):
 K=Matrix([r for j,r in enumerate(A)if j not in D]).nullspace();N=[]
 for r in K:
  den=lcm(*(F(p).denominator for p in r));N.append([int(p*den)for p in r])
 N=[list(t)for t in zip(*N)];C=N+[[-j for j in q]for q in N];L=[[sum(x*y for x,y in zip(A[d],q))for q in zip(*N)]for d in D];return C,L,np.array(C,float)
def strict(w,b):return sign(sumq0(scale(b[i],k)for i,k in w))<0
def sumq0(z):
 a,b=0,0
 for x,y in z:a+=x;b+=y
 return a,b
def check(C,b,w,goal=None):
 if goal is None:goal=[0]*len(C[0])
 v=[sum(k*C[i][j]for i,k in w)for j in range(len(goal))];assert v==goal and all(k>=0 for i,k in w);return sign(sumq0(scale(b[i],k)for i,k in w))
def ww(z):
 return [(i,F(float(-x)).limit_denominator(10**6))for i,x in enumerate(z.ineqlin.marginals)if x< -1.e-10]
def propose(C,L,x,b):
 n=len(C[0]);B=np.array([fl(q)for q in b]);z=linprog([0]*n+[1],A_ub=np.column_stack((x,[-1]*len(B))),b_ub=B,bounds=[(None,None)]*n+[(0,None)],method='highs')
 if z.success and z.fun>1.e-8:
  w=ww(z)
  if check(C,b,w)<0:return ('contradiction',w)
 for t,g in enumerate(L):
  sols=[]
  for s in(1,-1):
   goal=[s*j for j in g];z=linprog([-i for i in goal],A_ub=x,b_ub=B,bounds=(None,None),method='highs')
   if not z.success or z.fun<-1.e-7:break
   w=ww(z)
   if check(C,b,w,goal)>0:break
   sols.append(w)
  if len(sols)==2:return('zero',t,*sols)
 return('open',)
def canonical(P,gs):
 def norm(w):return min(tuple(sorted(w)),tuple(sorted((j,i)for i,j in w)))
 return min(norm(tuple((g[i],g[j])for i,j in P))for g in gs)
def go(all0=False,replay=False):
 T=allmo();R=json.loads((h/'ten_seven_degree3_real_face.json').read_text());I=json.loads((h/'ten_seven_degree3_gamma_inventory.json').read_text());f=h/('ten_seven_box_all.json'if all0 else'ten_seven_box_open.json');old=json.loads(f.read_text())if replay else{};GP=[tuple(g[i+32]for i in range(30))for g in G];d0={}
 for k,rec in R.items():
  if not all0 and I[k][1]not in ('weak','missing'):continue
  for D,P,w in rec:
   D=tuple(D);P=tuple(map(tuple,P));gs=[g for g in GP if {g[j]for j in D}==set(D)];v=canonical(P,gs);d0.setdefault((D,v),set()).add(k)
 print('actual Galilean five-height physical source configurations, up to exact target H3',len(d0),'requested all native ten sets?',all0,flush=True);Z={};cts=Counter();open0=set()
 for it,((D,P),ks) in enumerate(sorted(d0.items())):
  b=T[P];C,L,x=prepare(D);kt=' '.join(map(str,[*D,*(j for a in P for j in a)]))
  if replay:
   gr=old[kt];k=gr[0]
   def read(w):return [(i,F(q))for i,q in w]
   if k=='contradiction':assert check(C,b,read(gr[1]))<0
   if k=='zero':
    _,t,w1,w2=gr;assert check(C,b,read(w1),L[t])<=0 and check(C,b,read(w2),[-i for i in L[t]])<=0
  else:
   g=propose(C,L,x,b);k=g[0];gr=[g[0],*(([g[1]]if k=='zero'else[])),*([[(i,str(q))for i,q in t]for t in(g[1:]if k=='contradiction'else g[2:]if k=='zero'else())])];Z[kt]=gr
  if k=='open':open0.update(ks)
  cts[k]+=1
  if it%300==0:print('real five-height boxes',it,cts,'native10 open so far',len(open0),flush=True)
 if not replay:
  f.write_text(json.dumps(Z,separators=(',',':'))+'\n');(h/('ten_seven_box_all_survivors.json'if all0 else'ten_seven_box_open_survivors.json')).write_text(json.dumps(sorted(open0))+'\n')
 print('PASS exact golden bounds on nonnegative joint three private-pair transfers at 5 actual source vertices;',len(d0),'joint contact patterns',cts,'native10 sets still possible',len(open0),'with Γ inventory',Counter(I[k][1]for k in open0),flush=True)
if __name__=='__main__':go('--all'in sys.argv,'--replay'in sys.argv)
