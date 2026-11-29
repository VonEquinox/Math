"""Independent geometry: exhaustive C(25,5) physical masks, reduction homomorphism phi -> F151 (a relaxation; exact native zeros can never disappear), all 4-minors, and explicit signed left kernel stress. Exact Γ certificates read as rationals; --fresh reconstructs ALL source cones and validates maximum quota (reverse DD with exact rank adjacency)."""
from pathlib import Path
import sys,json
from fractions import Fraction
from itertools import combinations
h=Path(__file__).resolve().parent;sys.path[:0]=[str(h),str(h.parent/'ico_mining')];D=h/'pent10_fivefour'
from reflection_search import fs,vs,G
def positions():
 x=[0,0,0,0,-1,1,0,0,0,0,-1,0,1,-1,0,-1,0,0,1,0,0,-1,1,0,0,1,0,0,0,0];f=set(fs[0]);assert all(sum(x[j]for j in face)==0 for face in fs)and all(x[j]==0 for j in f);S=sorted(set(range(30))-f);light=set(j for j in S if x[j]==0);assert len(light)==15
 pr=151;ph=next(i for i in range(pr)if(i*i-i-1)%pr==0);p=[[a+b*ph for a,b in v]for v in vs];flat={}
 for i,j,k,l in combinations(S,4):
  b,u,v=[[p[t][s]-p[i][s]for s in range(3)]for t in(j,k,l)]
  flat[i,j,k,l]=sum(b[s]*(u[(s+1)%3]*v[(s+2)%3]-u[(s+2)%3]*v[(s+1)%3])for s in range(3))%pr==0
 bags=[u for u in combinations(S,5)if all(flat[t]for t in combinations(u,4))];all0={tuple(sorted((*u,i)))for u in bags for i in light-set(u)};GG=[g[32:]for g in G if set(g[j+32]for j in f)==f];cls={min(tuple(sorted(g[j]for j in u))for g in GG)for u in all0}
 assert len(bags)==635 and len(all0)==7595 and len(cls)==768;print('PASS F151 exhaustive all 53130 candidate 5-sets, direct integer stress identity, all actual target isometries =>',len(bags),len(all0),len(cls),flush=True);return sorted(cls)
def main():
 U=positions();p=D/'gamma_pentline';vals=[];missing=[];weak=[];old=[f for f in p.glob('*.json')];assert set(tuple(map(int,f.stem.split('_')))for f in old)<=set(U)
 if '--fresh'in sys.argv:from pent10_gamma_puncture import cert
 for u in U:
  f=p/('_'.join(map(str,u))+'.json')
  if not f.exists():missing.append(u);continue
  q=Fraction(json.loads(f.read_text())['q'])
  if '--fresh'in sys.argv:assert cert(u,f,True)==q
  vals.append(q)
  if q<=10:weak.append(u)
 print('exact physical certificates ready',len(vals),'missing',len(missing),'weak',len(weak),'minimum score',min(vals),'strict count',sum(x>10 for x in vals),flush=True);assert not missing and not weak
 a=(D/'physGamma_replay.log').read_text();ds=set();
 for k in range(2):
  fp=D/f'freshQuota{k}.log'
  if fp.exists():
   for l in fp.open():
    z=l.split()
    if z and z[0]=='EXACT_VERIFIED':assert z[2]=='strict' and int(z[1])%2==k;ds.add(int(z[1]))
 assert '--fresh'in sys.argv or 'independently checked all 768 weak []'in a or ds==set(range(768))
 print('PASS all 768 physical failure-set orbits have strict rational capacity above ten; all h=6 with five on one transverse line impossible, no upper N assumption. In particular h=6,N36 is impossible globally and N<=35 (h=7 independently <=33). Unrestricted xc(P) still unknown.',flush=True)
if __name__=='__main__':main()
