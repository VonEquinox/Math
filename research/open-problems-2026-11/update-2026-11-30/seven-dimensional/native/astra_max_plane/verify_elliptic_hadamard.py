"""Independent integer-only 4-variable reciprocal orbit and multiplicity verifier (Python stdlib)."""
from itertools import product
from functools import lru_cache
from math import comb,gcd
import sys
vertices=[(1,*u) for u in product((-1,1),repeat=3)]
tet=[[v for v in vertices if sum(e<0 for e in v)%2==k] for k in range(2)]
H=[(1,1,1,1),(1,-1,1,-1),(1,1,-1,-1),(1,-1,-1,1)]
@lru_cache(None)
def kraw(a,b):
 p=[0]*(a+b+1)
 for i in range(a+1):
  for j in range(b+1):
   p[i+j]+=comb(a,i)*comb(b,j)*(-1)**(b-j)
 return [(i,c) for i,c in enumerate(p) if c]
def butterfly(f,i,j):
 g={}
 for ex,c in f.items():
  n=ex[i]+ex[j]; z=list(ex)
  for k,kc in kraw(ex[i],ex[j]):
   z[i]=k;z[j]=n-k;a=tuple(z);g[a]=g.get(a,0)+c*kc
 return {a:c for a,c in g.items() if c}
def had(f):
 for i,j in [(0,1),(2,3),(0,2),(1,3)]:f=butterfly(f,i,j)
 return f
def signperm(f,rows):
 g={}
 for a,c in f.items():
  b=[0]*4
  for k,(j,s) in enumerate(rows):b[j]=a[k];c*=s**(a[k]&1)
  g[tuple(b)]=c
 return g
def chart(f,block,trans=False):
 rows=[]
 for i in range(4):
  row=tuple(v[i] for v in block)
  i0,ss=next((j,sg) for j,h in enumerate(H) for sg in (1,-1) if row==tuple(sg*x for x in h));rows.append((i0,ss))
 if not trans:return had(signperm(f,rows))
 inv=[None]*4
 for i,(j,ss) in enumerate(rows):inv[j]=(i,ss)
 return signperm(had(f),inv)
def prim(f):
 g=0
 for c in f.values():g=gcd(g,c)
 return {a:c//g for a,c in f.items()}
def reciprocal(f,block):
 p=chart(f,block);hi=[max(a[i] for a in p) for i in range(4)]
 inv={tuple(hi[i]-a[i] for i in range(4)):c for a,c in p.items()}
 return prim(chart(inv,block,True))
def verify(tmax,idx):
 v=vertices[idx];k=int(v in tet[1]); f={tuple(int(i==j) for i in range(4)):x for j,x in enumerate(v)}
 for t in range(1,tmax+1):
  d=t*(t+1)//2
  assert all(sum(a)==d for a in f)
  m={v1:d-max(a[i] for a in p) for blk in tet for p in [chart(f,blk)] for i,v1 in enumerate(blk)}
  assert all(m[b]==(((t+1)//2)**2-(b==v) if b in tet[k] else t//2*(t//2+1)) for b in vertices)
  assert 4*d-sum(m.values())==1
  print('marker',v,'t',t,'d',d,'terms',len(f),'max coefficient bits',max(abs(c).bit_length() for c in f.values()),'m',[m[b] for b in vertices],flush=True)
  if t<tmax:f=reciprocal(f,tet[k^(t%2)])
if __name__=='__main__':verify(int(sys.argv[1]) if len(sys.argv)>1 else 7,int(sys.argv[2]) if len(sys.argv)>2 else 7)
