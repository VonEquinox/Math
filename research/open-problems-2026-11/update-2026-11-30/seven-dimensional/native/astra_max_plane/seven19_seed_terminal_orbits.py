"""For two star cores in the seven-fold problem and arbitrary other single cores. Generate all physical 7D maximal real residue columns and wedges, compute invariant orbit counts, then find exact integer linear prices. Floating math is never trusted for an exclusion. Run with rootD K index destination."""
from pathlib import Path
import numpy as np,sys,subprocess,os,json
from itertools import permutations
from seven19_twofold_sources import E,cut
from seven19_joint_twofold_original import physical
from seven19_layers import signatures
from scipy.optimize import linprog
from scipy.spatial import cKDTree
P=Path(__file__).resolve().parent
def go(d,k,i,z):
 d=Path(d);z=Path(z);z.mkdir(exist_ok=True,parents=True);k=int(k);i=int(i);g=int((d/'graph').read_text());ln=(d/'input').read_text().splitlines();n=int(ln[0].split()[2]);H=[int(x[0])+(int(x[1])<<64)for l in ln[2:2+n]for x in [l.split()]];keys=np.fromfile(d/'x.key','<i4').reshape(-1,k);S=[H[j]for j in keys[i]];G={e for j,e in enumerate(E)if g>>j&1};B=[cut(*e)for e in G]+S
 # Only monotone exclusions matter since no credit for positive first- or two-fold response is being used here.
 _,F,_,L=physical(g,S,export=True);defi=[max(0,7-sum(h>>s&1 for h in B))for s in range(1,128)];ref=set(S);A=[];V=[]
 for p in permutations(range(8)):
  if {tuple(sorted((p[x],p[y])))for x,y in G}!=G:continue
  m=[0]
  for j in range(7):m+= [t|1<<p[j]for t in m]
  m=[min(x,255^x)for x in m]
  if {sum(1<<m[s]for s in range(1,128)if h>>s&1)for h in S}!=ref:continue
  A.append(p);V.append(m)
 grp=sorted({tuple(sorted({m[s]for m in V}))for s in range(1,128)});idx={s:j for j,b in enumerate(grp)for s in b};D=np.array([sum(defi[s-1]for s in b)for b in grp]);T=sorted({t for rr in signatures().values()for t in rr});p=z/'in'
 with p.open('w')as f:
  print(len(D),len(A),len(F),len(T),file=f);print(*[idx[j]for j in range(1,128)],file=f)
  for a in A:print(*a,file=f)
  for h in sorted(F):print(h%2**64,h>>64,file=f)
  for t in T:print(*t,file=f)
 (z/'spec.json').write_text(json.dumps(dict(G=g,K=k,i=i,D=D.tolist(),L=L,core=keys[i].tolist(),ob=grp)))
 exe=z.parent/'seed-price-tool'; 
 if not exe.is_file():subprocess.run(['c++','-std=c++17','-O2','-march=native',P/'seven19_seed_terminal_profiles.cpp','-o',exe],check=True)
 subprocess.run([exe,p,z/'raw'],check=True);Y=np.fromfile(z/'raw','u1').reshape(-1,len(D));order=np.argsort(-Y.sum(axis=1).astype('i4'));Y=Y[order];start=Y[:min(len(Y),2500)].astype('f8');c=np.r_[-D,L]
 for step in range(300):
  t=linprog(c,np.c_[start,-np.ones(len(start))],np.zeros(len(start)),A_eq=np.array([np.r_[np.ones(len(D)),0.]]),b_eq=[1.],bounds=(0,None),method='highs')
  assert t.success
  y=np.maximum(0,np.rint(t.x[:-1]*2000000)).astype('i4');v=Y@y;M=int(max(v));gap=int(D@y)-L*M
  if gap>0:print('original exact price',len(Y),D.tolist(),M,gap,flush=True);(z/'int.json').write_text(json.dumps(dict(D=D.tolist(),y=y.tolist(),M=M,gap=gap)));return
  if t.fun>=-1e-8:print('OPEN fractional scaled deficiency',t.fun,flush=True);return
  z0=np.argsort(-v)[:120];start=np.vstack([start,Y[z0]])
 print('BUDGET',flush=True)
if __name__=='__main__':go(*sys.argv[1:])
