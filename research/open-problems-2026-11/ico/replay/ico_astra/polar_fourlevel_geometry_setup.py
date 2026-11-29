"""Fix the affine coefficient gauge 0<x<y<1 with ordered blocks 0,x,y,1. Enumerate all surjections from six labeled zone directions to four distinct levels up to negative scalar reversal and native H3, but not arbitrary symmetry of any lift. Output every native slack-ratio line after uniform positive denominator clearing separately at each physical target."""
from polar_threelevel_pencils import *
from math import lcm
from itertools import product
def run():
 A,U,L=data();P=axes(A,U);blocks={tuple(sum(1<<i for i,v in enumerate(s)if v==j)for j in range(4))for s in product(range(4),repeat=6)if len(set(s))==4};assert len(blocks)==1560;R=[]
 while blocks:
  b=min(blocks);o={t for p in P for z in [tuple(gmask(j,p)for j in b)]for t in (z,z[::-1])};assert o<=blocks;blocks-=o;R.append((b,len(o)))
 K=[sum(1<<i for i in range(30)if S[i][j]==O)for j in range(32)];H=Path(__file__).resolve().parent;rs=[]
 for j,e in enumerate(L):rs.append([tuple(div(U[v][i],S[i][j])for v in e)if S[i][j]!=O else None for i in range(30)])
 print('all physical ordered partitions',sum(o for b,o in R),'projective/native-orbits',len(R),R,flush=True)
 for n,(b,o)in enumerate(R):
  lines=[];mx=0;W=set()
  for j,rows in enumerate(rs):
   vs={}
   for i,row in enumerate(rows):
    if row is None:continue
    v=tuple(sumq(x for m,x in enumerate(row)if w>>m&1) for w in (b[3],b[1],b[2]));vs[v]=vs.get(v,0)|(1<<i)
   den=lcm(*(x.denominator for v in vs for a in v for x in a));lines.append([len(vs),K[j]]);D=[]
   for v,m in vs.items():
    arr=tuple(int(x*den)for a in v for x in a);mx=max(mx,*map(abs,arr));lines.append([m,*arr]);D.append(v)
   for a,c in combinations(D,2):W.add(nrm([sub(x,y)for x,y in zip(a,c)]))
  (H/f'polar_fourlevel_data_{n}.dat').write_text(' '.join(map(str,[n,o,*b]))+'\n'+''.join(' '.join(map(str,r))+'\n'for r in lines));print('rep',n,b,'all difference forms',len(W),'largest cleared integer',mx,flush=True)
if __name__=='__main__':run()
