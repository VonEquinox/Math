"""Check independently every distinct strict native six-set template and pure support certificate. Import no LP/SciPy catalogue. Recompute ray supports by reversed equalities, rank adjacency; enumerate eligible maximal rectangles by growing coordinate-zero families. Different integer numerator via common denominator, native ratios bounded on ALL rectangles. Append successes only; certify each true six-set by containment and target symmetry, or separate singleton-stress rule. A partial ledger is not a proof of the entire layer."""
from pathlib import Path
from collections import Counter
from itertools import combinations
from math import lcm
from fractions import Fraction as F
import os,json,sys,subprocess,time
h=Path(__file__).resolve().parent;O=h/'pent10_fivefour';M=O/'mass';Y=O/'six_replay';Y.mkdir(exist_ok=True)
raw=json.loads((h.parent/'ico_mining/ico_exact.json').read_text());fs=raw['facets'];F0=set(fs[0]);E=[(i,j)for i,r in enumerate(raw['S'])for j,v in enumerate(r)if v!=[0,0]];assert len(E)==840;A=[[((1 if len(f)==3 else -1)if j in f else 0) for f in fs]for j in range(30)];B=[sum(1<<i for i,v in enumerate(r)if v)for r in A]
def faces(d):
 H=[r for j,r in enumerate(A)if j not in F0|set(d)];s=' '.join(map(str,[len(H),*(u for r in H for u in r)]))+'\n';v=subprocess.run(['/tmp/ico_gam_dd_rank'],input=s,text=True,check=True,capture_output=True);nr,peak,st,*rays=map(int,v.stdout.split());assert len(set(rays))==nr and 1 in rays;rays=[r for r in rays if r!=1];assert all(r>0 and not r&1 for r in rays)
 # The zero-intersections can be generated in one ascending-column pass, not stack DFS. State is set of accepted rays.
 mask=(1<<len(rays))-1;eligible=[sum(1<<k for k,r in enumerate(rays)if not(r&b))for b in B];D={mask}
 for e in eligible:D|={s&e for s in D}
 FR=set()
 for s in D-{0}:
  r=0;t=s
  while t:v=t&-t;t-=v;r|=rays[v.bit_length()-1]
  c=sum(1<<i for i,b in enumerate(B)if not(b&r));
  if c:FR.add((r,c))
 return FR,len(rays)
def valid(d,w,nrr,nf):
 # sparse row-wise representation, positive supported cells only
 Z={};total=0
 for i,j,v in w:
  assert v>0 and i!=0 and (i,j)in E;Z.setdefault(i,[]).append((j,v));total+=v
 R,n=faces(d);assert len(R)==nf and n==nrr
 mx=max(sum(v for i,a in Z.items()if r&(1<<i) for j,v in a if c&(1<<j))for r,c in R);return total,mx
def run(k,n):
 L=[tuple(map(int,l.split()))for l in(M/'n6.dat').open()];log=Y/f'verified{k}.log';done={v.split()[1]for v in log.open()if v.startswith('VERIFIED ')}if log.exists()else set();num=0;by={}
 lines=[l for f in M.glob('result_n6_*of*.log')for l in f.read_text().splitlines()if l.startswith('COVER ')];off=[]
 with(M/'templates.dat').open('rb')as f:
  ct=int(f.readline())
  while True:
   i=f.tell()
   if not f.readline():break
   off.append(i)
 assert len(off)==ct
 with log.open('a')as fout,(M/'templates.dat').open('rb')as fp:
  for folder in ('gamma_pentsup','gamma_cover','gamma_pentline','gamma_protected6','gamma_game'):
   for p in sorted((O/folder).glob('*.json')):
    key=folder+'/'+p.stem;sh=sum(map(ord,key))%n
    if key in done or sh!=k:continue
    try:a=json.loads(p.read_text())
    except json.JSONDecodeError:continue
    q=F(a['q'])
    if q<=10:continue
    d=tuple(map(int,p.stem.split('_')));w=[(*E[i],F(v))for i,v in a['weights']];den=lcm(*(v.denominator for i,j,v in w));total,mx=valid(d,[(i,j,int(v*den))for i,j,v in w],a['rays'],a['rects']);assert F(total,mx)>=q>10
    print('VERIFIED',key,total,mx,flush=True,file=fout);num+=1
  for l in lines:
   _,a,b,total,mx,nf,rc=l.split();i=int(a);key='template/'+a
   if i%n!=k or key in done:continue
   fp.seek(off[int(b)]);c,*row=map(int,fp.readline().split());w=list(zip(row[::3],row[1::3],row[2::3]));assert c==len(w);tot,v=valid(L[i],w,int(nf),int(rc));assert tot==int(total) and v==int(mx) and tot>10*v;print('VERIFIED',key,tot,v,flush=True,file=fout);num+=1
 print('PASS independent fixed input native six quota batch',k,n,'new receipts',num,flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
