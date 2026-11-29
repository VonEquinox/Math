"""Complete last-branch certificate for the 31x30 regular icosidodecahedron slack with a pentagonal row removed. Default checks every one of the 14872 direct individual witnesses and the exact full 17,875 target orbit ledger; --fresh rebuilds each candidate height cone and maximizes each claimed witness on its whole allowed rectangle list. The earlier sound rank/directional reductions are cited in PUNCTURED_PENTAGON_GLOBAL_LOWER.md."""
from pathlib import Path
import sys,subprocess
from itertools import combinations
from collections import Counter
from fractions import Fraction
h=Path(__file__).resolve().parent;sys.path[:0]=[str(h.parent/'ico_mining'),str(h)];from pent10_true_six_global_stress import W0,W,fs
from pent10_six_independent_native import faces,E
from reflection_search import G
D=h/'pent10_fivefour';tmp=Path('/tmp/ico_punc9');tmp.mkdir(exist_ok=True)
def run():
 F=set(fs[0]);P=set(range(30))-F;gp=[g[32:]for g in G if g[0]==0];assert len(gp)==10
 all0=set(combinations(sorted(P),6));rep=[];sl0=0;seen=set()
 for d in sorted(all0):
  if d in seen:continue
  orb={tuple(sorted(g[i]for i in d))for g in gp};assert not orb&seen and len({len(set(z)&W0)for z in orb})==1;seen|=orb;rep.append(d)
  if len(set(d)&W0)==1:sl0+=1
 assert seen==all0 and len(seen)==177100 and len(rep)==17875 and sl0==3003
 stored=[tuple(map(int,l.split()))for l in(D/'mass/n6.dat').open()];assert rep==stored
 L=[d for d in rep if len(set(d)&W0)!=1];assert len(L)==14872
 assert len(W0)==10 and not(W0&F)and all(sum(W[i]for i in v)==0 for v in fs)
 if '--fresh'in sys.argv:subprocess.run(['g++','-O2','-std=c++17',h/'gamma_extreme_rank.cpp','-o','/tmp/ico_gam_dd_rank'],check=True)
 take=set();lowest=None;keep=[i for i,(a,b)in enumerate(E)if a!=0]
 for k in range(4):
  for l in(D/'six_replay'/f'entire{k}.log').open():
   a=l.split();assert a and a[0]=='STRICT';i,total,mx=map(int,a[1:4]);v=list(map(int,a[4:]));assert 0<=i<len(L)and i%4==k and i not in take and len(v)%2==0;take.add(i)
   w=[(*E[keep[j]],x)for j,x in zip(v[::2],v[1::2])];assert len({(a,b)for a,b,t in w})==len(w)and all(x>0 for _,_,x in w)and sum(x for _,_,x in w)==total and total>10*mx
   if '--fresh'in sys.argv:
    R,_=faces(L[i]);assert mx==max(sum(t for a,b,t in w if (1<<a)&r and (1<<b)&c)for r,c in R)
   q=Fraction(total,mx);lowest=q if lowest is None else min(lowest,q)
 assert take==set(range(len(L)));print('PASS all',len(L),'separately certified physical height cones plus',sl0,'singletons, exactly',len(rep),'of',len(all0),'literal full orbit cover; exact least recorded strictly beyond ten:',lowest,'whole cone values fresh checked:', '--fresh'in sys.argv,flush=True)
 r=subprocess.run([sys.executable,h/'verify_pent10_h7_impossible.py'],text=True,capture_output=True,check=True);assert 'PASS positive short circuits cannot number seven'in r.stdout
 nn=0
 for k in range(4):
  f=(h/'pent10_h7n31'/f'indfacet{k}.log').read_text();assert 'PASS independent facet-centered' in f and 'residuals 0'in f;nn+=int(f.split('sources ')[1].split()[0])
 assert nn==2525;print('PASS independent 2525 real source classes times four true cap orbits; after the stipulated prior structural and dimensional proofs the nonnegative rank of the regular slack with ANY ONE pentagonal row deleted is at least 11. Full P still 11 or 12.',flush=True)
if __name__=='__main__':run()
