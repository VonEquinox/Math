"""Second angular count by literal planar sign determinants and disjoint signed multiplicity necklaces. Source vector order is not assumed generic; zero, parallel and equal/opposite rays and all metric magnitudes are covered."""
from pathlib import Path
import itertools,collections,json,sys
t=Path(__file__).resolve().parent/'nativeGraph';D={}
for l in(t/'K5rank4ang.dat').open():
 a=l.split();i,d,m,z=map(int,a[:4]);mu=tuple(ord(q)-97 for q in a[4]);assert len(mu)==2*m;f=tuple(sorted(map(int,a[6:])));assert len(f)==int(a[5]);D[(z,mu)]=f,i
seen=set();counts=[0,0];tot=0
for z in range(9):
 nn=9-z
 for m in range(2,nn+1):
  for cuts in itertools.combinations(range(1,nn),m-1):
   fun=[b-a for a,b in zip((0,*cuts),(*cuts,nn))]
   for aa in itertools.product(*[range(t0+1)for t0 in fun]):
    bb=[h-k for h,k in zip(fun,aa)];word=tuple(aa)+tuple(bb);rr=[]
    for w in (word,word[::-1]):
     for j in range(2*m):
      w=w[1:]+w[:1];ww=tuple(x for i in range(m)for x in(w[i],w[i+m]));rr.append(ww)
    can=min(rr);key=(z,can)
    if key in seen:continue
    seen.add(key);tot+=1;q=[(0,0)]*z
    for k in range(m):
     for b,sg in enumerate((1,-1)):q.extend([(sg,k*sg)]*can[2*k+b])
    det=lambda a,b:a[0]*b[1]-a[1]*b[0];C=[1<<i for i,u in enumerate(q)if u==(0,0)]
    for i,j in itertools.combinations(range(z,9),2):
     if det(q[i],q[j])==0 and q[i][0]*q[j][0]<0:C.append((1<<i)|(1<<j))
    for i,j,k in itertools.combinations(range(z,9),3):
     w=(det(q[i],q[j]),det(q[j],q[k]),det(q[k],q[i]))
     if min(w)>0 or max(w)<0:C.append((1<<i)|(1<<j)|(1<<k))
    S=set(k for c in C for k in range(9)if c>>k&1)
    if len(C)<20 or len(S)<9:assert key not in D;continue
    assert key in D;f,id=D[key];assert f==tuple(sorted(C));c0=sum(c.bit_count()<3 for c in C)
    if c0>=3:
     counts[0]+=1
     if len(C)>=22:counts[1]+=1
assert len(D)==575 and counts==[60,5];print('PASS independently generated all signed planar multiorders including degenerate and zero slots, determinant rules match every saved circuit mask:',len(D),'charts compel possible 20+ actual targets; with >=3 short circuits only',counts,'for primal/polar vertex targets.',flush=True)
for side,nn in enumerate((20,22)):
 needed={i for f,i in D.values()if len(f)>=nn and sum(c.bit_count()<3 for c in f)>=3};a={int(v[0]):int(v[1])for f in t.glob(f'K5rank4FiveLow_{side}_*.dat')for l in f.open()if(v:=l.split())};b={int(v[0]):int(v[1])for l in(t/f'K5rank4ActualCold{side}.dat').open()if(v:=l.split())};assert needed==set(b)and all(a[i]==b[i]==0 for i in needed);print('PASS actual marked charts closed by two separate source-face searches',side,len(needed),flush=True)
