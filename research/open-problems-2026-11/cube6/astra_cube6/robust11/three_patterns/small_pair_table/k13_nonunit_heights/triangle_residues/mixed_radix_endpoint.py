from pathlib import Path
p=Path(__file__).resolve().parent
exec((p/'endpoint_modular_rounding.py').read_text().split('rng=np.random.default_rng(771342)')[0])
# In each coprime phase, first pay a small actual row multiplicity, then only allow multiples of its precise order in that modulus; this preserves earlier components exactly.
from itertools import permutations
schemes=list(permutations([(5,5),(3,3),(4,2)]));prem={}
for sch in schemes:
 b0=C.copy();scale=np.ones(len(rows),dtype='int64');banks=[]
 for q,r in sch:
  last=np.gcd.reduce(abs(b0),axis=0);madd=q//np.gcd(last,q);banks.append((q,r,b0,scale,madd));b0=(b0*madd)//q;scale=scale*madd
 prem[sch]=banks
 assert np.all(scale==ordj)
class Order:
 def __init__(self,w,rng):self.w=w;self.rng=rng
 def permutation(self,n):
  if n!=len(self.w):return self.rng.permutation(n)
  return np.argsort(self.w*self.rng.lognormal(0,1.2,n))
def solve(m,idx,rng):
 n=np.zeros(len(rows),dtype='int64');v=m*u;B=prem[schemes[idx]];h=int(rng.integers(0,3))
 for q,r,M,s,md in B:
  if h:heur=np.sum(np.maximum(0,C)/u[:,None],axis=0)if h==1 else np.max(np.maximum(0,C)/u[:,None],axis=0);w=(.15+heur)*s+0.01
  else:w=np.ones(len(s))
  p=Order(w,rng);zz=np.zeros(len(rows),dtype='int64')if not np.any(v%q)else lin(M,v,q,r,p)
  if zz is None:return
  zz%=md;n+=s*zz;v=v-M@zz;assert not np.any(v%q);v//=q
 assert not np.any((m*u-C@n)%60) and np.all(m*u-C@n==60*v)
 return n,v
rng=np.random.default_rng(17495);best={};fscale={}
for f in p.glob('h5-endpoint-scale*-modular.json'):
 import re
 d=int(re.search(r'scale(\d+)-',f.name)[1]);idx=d%120 or 120;best[idx]=min(d,best.get(idx,99999))
for ii in range(int(sys.argv[1])if len(sys.argv)>1 else 20000):
 d=(ii%59+1)*2 if ii<118 else int(rng.choice([2,4,6,8,10,12,14,16,18,20,22,24,28,30,32,36,40,42,48,50,52,56,60,64,68,70,72,80,84,90,96,100,108,110,112,114,116,118])); idx=(ii%6)if ii<118 else (int(rng.choice([0,0,0,1,1,2,3,4,5])));n,v=solve(d//2,idx,rng);steps=max(0,max((-v+u-1)//u));dd=int(d+120*steps)
 if dd<best.get(d,10**5):
  best[d]=dd;certify(dd,v+steps*u,n);print('PASS exact 128 original points, signed-to-actual integer true scale',dd,'residue',d,'rare row count',sum(n),'order',schemes[idx],flush=True)
