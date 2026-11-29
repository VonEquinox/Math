"""Sharp lower actual-cut frontier for EVERY feasible 4D resource pair (k,m). No optimizer calls. Verifies each primitive integer equation on every original point, both harmonic congruence defects, and the finite interval induction parameters."""
from four_truecuts import *
from four_modular_capacity import audit as scalar_audit
from itertools import product
import json
Q=P/'certificate_examples/four_complete_cut_frontier.json'
beta=(0,5,4,3,2,3)
def c0(k,m):return max(0,(15*k+beta[k%6]-6*m)//2)
def lo(k):return (25*k+11)//12
def hi(k):return (15*k+beta[k%6])//6
def pred(k,m):return c0(k,m)+(2 if k%12==10 and m==lo(k)else 1 if k%12==11 and m==lo(k)else 0)
def make(folder):
 src=Path(folder);bases={};used=set()
 for k in range(2,14):
  for m in range(lo(k),hi(k)+1+int((15*k+beta[k%6])%6!=0)):
   d=json.loads((src/f'k{k}-m{m}-c{pred(k,m)}.json').read_text());L=[(int(s),int(n))for s,n in d.items()];bases[f'{k},{m}']=L;used|={h for h,n in L if n}
 # Independent parseable native equation for every column mask, small integer normals searched in increasing coefficient height.
 allX=np.array([[(s>>i)&1 for i in range(4)]for s in pts]);eq={}
 for w in range(1,8):
  E=np.array(list(product(range(-w,w+1),repeat=4)),dtype='int32');dd=allX@E.T
  for b in range(1,w+1):
   masks=(np.array([1<<s for s in pts])@(dd==b)).tolist()
   for n,h in enumerate(masks):
    if h in used and h not in eq:eq[h]=[b,*map(int,E[n])]
  if used==set(eq):break
 assert used==set(eq);Q.write_text(json.dumps({'note':'sheet count, actual-cut joint optimum; vertex s is binary x in 1..15; each basis value is [native-mask,multiplicity]','equations':eq,'bases':bases},separators=(',',':'))+'\n')
def verify():
 J=json.loads(Q.read_text());eq={}
 for s,v in J['equations'].items():
  h=int(s);b,*a=v;assert b!=0 and h==sum(1<<x for x in pts if sum(a[i]for i in range(4)if x>>i&1)==b)and h in D;eq[h]=v
 wi={s:3 if min(s.bit_count(),5-s.bit_count())==1 else 1 for s in pts};cc={h:sum(v for s,v in wi.items()if h>>s&1) for h in D};unit={h for h,x in cc.items()if x==12};assert max(cc.values())==12 and max(x for x in cc.values()if x!=12)<=9
 def mask(v):return sum(1<<s for s in pts if sum(v[i]for i in range(4)if s>>i&1)==1)
 from itertools import permutations
 cu={mask(v)for v in permutations((1,1,0,0,0))};AA={mask(v)for v in permutations((-1,0,1,1,1))};SS={mask(v)for v in permutations((-2,1,1,1,1))};assert len(cu)==10 and len(AA)==20 and len(SS)==5 and cu|AA|SS==unit
 B={}
 for z,S in J['bases'].items():
  k,m=map(int,z.split(','));cov=np.zeros(15,dtype=int);n=c=0
  for h,v in S:
   assert v>0 and h in eq and h in D;n+=v;c+=v*(h in cut);cov+=v*np.array([h>>s&1 for s in pts])
  assert n==m and min(cov)>=k and c==pred(k,m),(k,m,n,c,dict(Counter(cov)));B[k,m]=c
 for k in range(2,14):
  assert all((k,m)in B for m in range(lo(k),hi(k)+1))
  assert B[k,hi(k)+int((15*k+beta[k%6])%6!=0)]==0
 assert all(B[12,m]==90-3*m for m in range(25,31))
 print('PASS all 4D two-parameter seeds:',len(B),'native k,m pairs;',len(eq),'primitive integer equations; both boundary penalties',B[10,21]-c0(10,21),B[11,23]-c0(11,23),flush=True)
if __name__=='__main__':
 if len(sys.argv)>1:make(sys.argv[1])
 scalar_audit();verify()
