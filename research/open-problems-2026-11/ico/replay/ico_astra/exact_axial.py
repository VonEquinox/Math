from factor_survivor import *
from itertools import product
from fractions import Fraction

def solve():
 S=S0();rr=json.loads((here/'axial_ratio_survivor.json').read_text());E,ij,Y,a,b,st=vars_eq(S,rr);G={v:sy.Integer(1) for v in Y if str(v).startswith('g')};rest=[v for v in Y if v not in G];eqs=[eq.subs(G) for eq in E];ss=sy.linsolve(eqs,rest);v=next(iter(ss));free=sorted(set().union(*(e.free_symbols for e in v)),key=str);print('gauge=1 affine exact free',free,flush=True);print('family',v,flush=True);ph=(1+sy.sqrt(5))/2
 for x in product((1,2,0,ph,3),repeat=len(free)):
  t=dict(zip(free,x));z=[sy.simplify(w.subs(t)) for w in v];
  if any(w.is_nonnegative is not True for w in z):continue
  sol={**G,**dict(zip(rest,z))};
  if not all(sy.simplify(eq.subs(sol))==0 for eq in E):continue
  def field(y):
   y=sy.expand(sy.radsimp(y.subs(sol)));v=2*y.coeff(sy.sqrt(5));u=sy.simplify(y-v*ph);assert u.is_Rational and v.is_Rational;return [str(u),str(v)]
  factor=[([field(v) for v in x],[field(v) for v in y]) for x,y in zip(a,b)];(here/'axial_exact_factors9.json').write_text(json.dumps(factor)+'\n');print('chosen',t,'canonical fields',flush=True);return
 raise RuntimeError('no nonnegative specialization')
def verify():
 F=json.loads((here/'axial_exact_factors9.json').read_text());S=S0();fld=lambda v:tuple(Fraction(t) for t in v);pp=[([fld(z) for z in a],[fld(z) for z in b]) for a,b in F];assert len(pp)==9 and all(sign(z)>=0 for a,b in pp for z in a+b)
 for i in range(20):
  for j in range(16):
   q=O
   for a,b in pp:q=add(q,mul(a[i],b[j]))
   assert q==S[i][j]
 print('VERIFIED EXACT: all 320 original entries in Q(sqrt5), 9 rank-one nonnegative components. Combined with certified lower =9.',flush=True)
if __name__=='__main__':
 if '--verify-only' not in sys.argv:solve()
 verify()
