import sys
"""Exact flat/regular envelopes, 29 seven-good multisets, and all 20 integer separators."""
from pathlib import Path
from math import comb
import json,itertools
D=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent;orig={};big={};regs={0:[],1:[]}
for f,v in [('n9_contraction_profiles.txt',orig),('n9_rank67_big_profiles.txt',big)]:
 for l in (D/f).read_text().splitlines():
  g,t,*h=map(int,l.split());v.setdefault((g,t),[]).append(h)
for z in range(1,256):
 t=z.bit_count()+(z.bit_count()%2);h=[[0]*4 for _ in range(2)]
 for y in range(1,256):
  if (y&3).bit_count()==1:h[(y&z).bit_count()%2][min(y.bit_count(),9-y.bit_count())-1]+=1
 for g in (0,1):orig[g,t].append(h[g])
for l in (D/'n9_regular_profiles.txt').read_text().splitlines():
 if l.startswith('pareto '):g,s,*h=map(int,l.split()[1:]);regs[g].append(h)
def C(n,k):return comb(n,k)if 0<=k<=n else 0
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def frag(g,W,grid,local):
 us=[]
 for s in (4,6,8,10):
  aa={int(j):v for j,v in local[str(s)].items()};score=0
  for j,v in aa.items():
   assert min(v)>=0;tp=s-2*(j==2);vals=[dot(h,v)for h in big.get((g,tp),[])];order=sorted(range(4),key=lambda z:-v[z])
   for h in orig[g,tp]:
    n=16;u=0
    for i in order:c=min(n,h[i]);u+=c*v[i];n-=c
    vals.append(u)
   score+=2*C(s,j)*C(10-s,2-j)*max(vals)
  for k in range(1,10):
   for t in range(k+1):
    ct=C(s,t)*C(10-s,k-t)
    if not ct or t%2!=g:continue
    cv=0
    for j,v in aa.items():
     a=C(t,j)*C(k-t,2-j);b=C(s-t,j)*C(10-s-k+t,2-j)
     if a:cv+=a*v[min(k-1,10-k)-1]
     if b:cv+=b*v[min(k,9-k)-1]
    score+=ct*max(0,grid*W[min(k,10-k)-1]-cv)
  us.append(score)
 return max(us)
base=json.loads((D/'n9_rank67_fragile_fixed_certificate_7.json').read_text());W=base['W'];grid=base['grid'];U=[]
for g in(0,1):
 a={str(s):base['local'][f'{g} {s}']for s in(4,6,8,10)};U.append(frag(g,W,grid,a));
assert U==[7587150,10173632];M=[max(dot(W,h)for h in regs[g])for g in(0,1)];assert M==[39990,67089] and all(2*grid*m>u for m,u in zip(M,U))
reserve=7*sum(M)-base['demand']//(2*grid);assert reserve==14313
lines=(D/'n9_b7_high_summary.txt').read_text().splitlines();good=[list(map(int,x.split()))for x in lines[lines.index(next(l for l in lines if l.startswith('good ')))+1:]];assert len(good)==13
for score,d,*zs in good:
 a=zs[:10];h=zs[10:];hh=[0]*5
 for word in range(1,512):
  if sum(a[j] for j in range(9)if word>>j&1)==d:hh[min(word.bit_count(),10-word.bit_count())-1]+=1
 assert hh==h and dot(h,W)==score and d==1
universe={x for x in itertools.combinations_with_replacement(range(13),7)if sum(M[1]-good[j][0]for j in x)<=reserve};assert len(universe)==29
excluded=set();bad0max=max(dot(W,h)for h in regs[0]if h[0]);assert bad0max==39198
for j in json.loads((D/'n9_b7_patterns20.json').read_text()):
 a=j['W'];grid=j['grid'];m=tuple(j['mk']);assert m in universe and m not in excluded;excluded.add(m);u=max(frag(0,a,grid,j['local']),2*grid*max(dot(a,h)for h in regs[0]));tar=[2*(4*z-sum(good[i][-5+k]for i in m))for k,z in enumerate([10,45,120,210,126])];d=grid*dot(tar,a);assert u==j['U'] and d==j['demand']and 7*u<d
left=universe-excluded;assert len(left)==9 and min(m.count(0)for m in left)==5
print('ABS rank6/7 + full pair splits; W',W,'fragile upper (scale200)',U,'regular',M,'slack',reserve,'good 13 shapes, 20/29 integer bounds; 9 patterns; >=5 maximal seed, PASS')
jseen=set();
for jj in json.loads((D/'n9_b7_split_witnesses.json').read_text()):
 m=tuple(jj['mk']);k=jj['j'];assert m in left and (m,k)not in jseen and 0<=k<=7;jseen.add((m,k));a=jj['W'];grid=jj['grid'];uf=frag(0,a,grid,jj['local']);ur=2*grid*max(dot(a,h)for h in regs[0]);tar=[2*(4*z-sum(good[i][-5+x]for i in m))for x,z in enumerate([10,45,120,210,126])];d=grid*dot(tar,a);assert (uf,ur,d)==(jj['uf'],jj['ur'],jj['demand'])and k*uf+(7-k)*ur<d
branch={(m,k)for m in left for k in range(8)}-jseen
assert len(branch)==16 and len({m for m,k in branch})==4 and all(m.count(0)>=6 and k<=5 for m,k in branch)
print('separate integer fragile row count, 56 more multipliers; four multisets, >=6 maximum odd seed, >=2 regular bad; PASS')
