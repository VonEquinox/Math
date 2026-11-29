"""Matrix-free origin-price column generation around a known six-cut core. At most 96 true maximizing directions are saved per iteration; any negative result must pass the independent all-labelled replay. Empty fractional relaxation is not called a counterexample."""
import numpy as np,json,sys,subprocess
from pathlib import Path
from scipy.optimize import linprog
from seven19_full_axis_micro import high
from seven19_seed_price_replay import oracle,E,CUT
P=Path(__file__).resolve().parent
def go(src,root,out,steps=250):
 z=Path(src);t=json.loads((z/'spec.json').read_text());g=t['G'];k=t['K'];j=t['i'];obs=t['ob'];D=np.array(t['D']);L=t['L'];ln=(Path(root)/'input').read_text().splitlines();H=[int(q[0])+(int(q[1])<<64)for h in t['core']for q in[ln[2+h].split()]];gs=[v for i,v in enumerate(E)if g>>i&1];F=oracle([CUT[e]for e in gs]+H,gs);O=[sum(1<<p for p in b)for b in obs];idx=np.array([next(i for i,o in enumerate(O)if o>>s&1)for s in range(1,128)]);hx=high(24)-set(CUT.values());Y={tuple((v&o).bit_count()for o in O)for v in hx if all(v&f for f in F)};K=len(D);print('initial native profiles',len(Y),'stabilizer-point-orbits',K,flush=True)
 exe=z.parent/'pricing-oracle'; 
 if not exe.exists():subprocess.run(['c++','-std=c++17','-O2','-march=native',P/'seven19_seed_pricing_oracle.cpp','-o',exe],check=True)
 X=np.array(sorted(Y),'i4');X=X[np.argsort(-X.sum(axis=1))];active=X[:1000];logical=set();state=z/'pricing-active'
 if state.exists():logical|={tuple(map(int,l.split())) for l in state.read_text().splitlines()}
 for it in range(int(steps)):
  Z=np.array(list(logical),'i4');inp=active if not len(Z) else np.vstack([active,Z]);r=linprog(np.r_[-D,L],np.c_[inp,-np.ones(len(inp))],np.zeros(len(inp)),A_eq=[np.r_[np.ones(K),0]],b_eq=[1],bounds=(0,None),method='highs');assert r.success
  if r.fun>=-1e-9:print('OPEN exact-price necessary linear envelope fractionally feasible',r.fun,flush=True);return
  y=np.maximum(0,np.rint(r.x[:K]*1000000)).astype('i4');yy=y[idx];goal=int(D@y);vs=X@y;mx=int(max(vs))
  if L*mx>=goal:
   for u in np.flatnonzero(vs>=goal/L)[np.argsort(-vs[np.flatnonzero(vs>=goal/L)])[:80]]:logical.add(tuple(map(int,X[u])))
   continue
  (z/'yp').write_text(' '.join(map(str,[L,goal,96,*yy]))+'\n');subprocess.run([exe,z/'in',z/'yp',z/'ym'],check=True)
  viol=[tuple(map(int,l.split()))for l in(z/'ym').read_text().splitlines()];print(it,'restricted gap',round(-r.fun,7),'actual tail',len(viol),flush=True)
  if not viol:
   Path(out).write_text(json.dumps(dict(g=g,K=k,i=j,H=list(map(str,H)),y=yy.tolist()),separators=(',',':')));print('global certified after second replay');return
  base=len(logical)
  for value,a,b in viol:
   v=a+(b<<64);logical.add(tuple((v&o).bit_count()for o in O))
  assert len(logical)>base;(z/'pricing-active').write_text(''.join(' '.join(map(str,l))+'\n' for l in sorted(logical)))
 print('budget reached',flush=True)
if __name__=='__main__':go(*sys.argv[1:])
