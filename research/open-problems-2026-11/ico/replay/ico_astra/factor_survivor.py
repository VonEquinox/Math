from check_fixed_cover import *
from axial_deleted import S0
import sympy as sy
from scipy.optimize import least_squares
import numpy as np

def vars_eq(S,rr):
 P={(i,j):[k for k,(a,b) in enumerate(rr) if a>>i&1 and b>>j&1] for i in range(len(S))for j in range(len(S[0]))};n=len(S);m=len(S[0]);ph=(1+sy.sqrt(5))/2;ky=lambda v:sy.expand(v[0]+v[1]*ph);aa=[];bb=[];syms=[];state=[]
 for k,(a,b) in enumerate(rr):
  pk=[e for e,u in P.items() if u==[k]];adj=defaultdict(list)
  for i,j in pk:adj[i].append((n+j,S[i][j]));adj[n+j].append((i,S[i][j]))
  tab={};ng=0
  for u in sorted(adj):
   if u in tab:continue
   g=sy.Integer(1) if not ng else sy.Symbol(f'g{k}_{ng}',positive=True);ng+=1
   if g!=1:syms.append(g)
   tab[u]=(U,g);stk=[u]
   while stk:
    z=stk.pop();f,w=tab[z]
    for v,c in adj[z]:
     t=(div(c,f),1/w)
     if v in tab:assert tab[v]==t
     else:tab[v]=t;stk.append(v)
  x=[];y=[];extra=[]
  for side,ar,N,M,off in [('R',x,n,a,0),('C',y,m,b,n)]:
   for i in range(N):
    if not(M>>i&1):ar.append(sy.Integer(0));continue
    if i+off in tab:f,g=tab[i+off];ar.append(ky(f)*g);continue
    v=sy.Symbol(f'{side}{k}_{i}',nonnegative=True);syms.append(v);extra.append(v);ar.append(v)
  state.append((ng,extra));aa.append(x);bb.append(y)
 E=[];ij=[]
 for i in range(n):
  for j in range(m):
   eq=sy.expand(sum(x[i]*y[j] for x,y in zip(aa,bb))-ky(S[i][j]));
   if eq!=0:E.append(eq);ij.append((i,j))
 return E,ij,syms,aa,bb,state

def run():
 S=S0();rr=json.loads((here/'axial_ratio_survivor.json').read_text());E,ij,Y,a,b,st=vars_eq(S,rr);print('private gauges/optional',st,'variables',Y,'numEq',len(E),flush=True)
 for t in sorted(set((len(eq.free_symbols),str(eq),p) for eq,p in zip(E,ij)))[:17]:print(t,flush=True)
 f=sy.lambdify(Y,E,'numpy');jac=sy.lambdify(Y,sy.Matrix(E).jacobian(Y),'numpy');v=least_squares(lambda z:np.asarray(f(*z),dtype=float),np.ones(len(Y)),jac=lambda z:np.asarray(jac(*z),dtype=float),bounds=(1e-10,np.inf),max_nfev=200,xtol=1e-13,ftol=1e-13,gtol=1e-13);print('numeric residual',max(abs(v.fun)),v.x,flush=True)
 if max(abs(v.fun))<1e-7:
  ph=(1+sy.sqrt(5))/2;sol={y:sy.nsimplify(z,[sy.sqrt(5)],tolerance=1e-8,full=False) for y,z in zip(Y,v.x)};print('rationalize',sol,flush=True)
  assert all(sy.simplify(eq.subs(sol))==0 for eq in E);assert all(sy.simplify(x.subs(sol)).is_nonnegative for c in a+b for x in c);print('EXACT FACTOR VERIFIED',flush=True)
  def field(x):
   x=sy.expand(sy.radsimp(x.subs(sol)));v=2*x.coeff(sy.sqrt(5));u=sy.simplify(x-v*ph); assert u.is_Rational and v.is_Rational;return [str(u),str(v)]
  F=[([field(v) for v in x],[field(v) for v in y]) for x,y in zip(a,b)];(here/'axial_exact_factors9.json').write_text(json.dumps(F)+'\n')
if __name__=='__main__':run()
