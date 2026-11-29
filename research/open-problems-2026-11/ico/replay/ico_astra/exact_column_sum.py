"""No-LP cold audit for fractional full-column factors whose sum is EXACTLY the physical golden slack (no entrywise over-cover). On construction mode, extract rational-in-φ basic adjustments for a numerically proposed feasible solution. Positive margins and all physical equations are always verified exactly."""
from verify_original_joint_separation import *
from collections import defaultdict
from sympy import Matrix
import gzip
def coords(x):return F(int(x.p),int(x.q))if hasattr(x,'p')else F(x)
def make(m,mode):
 L,R=rr(m);D0=D/'shared';X=json.load((D0/f'{m}_eqcols{mode}.json').open());F0=sorted({p[0]for v in X.values()for p in v});ret=[]
 for j in range(30):
  data=X[str(j)];data.sort(key=lambda z:-z[2]);v={k:[]for f,k,x in data}
  for k in v:v[k]=L[k][1]
  K=list(v);mat=Matrix([v[k]for k in K]).T;ix=mat.rref()[1];Ks=[K[t]for t in ix];sel={k:next(i for i,(f,s,x)in enumerate(data)if s==k)for k in Ks};basis=Matrix([v[k]for k in Ks]).T;ri=list(basis.T.rref()[1]);inv=basis[ri,:].inv();anchors={u for u in sel.values()};V={(f,k):(F(round(w*10**10),10**10),F(0))for i,(f,k,w)in enumerate(data)if i not in anchors};assert all(t[0]>=0 for t in V.values())
  # Attempt to force every possible face row/column positive via uniform positive coefficients for all of its rays, followed by an exact basis correction that preserves S.
  old=V.copy()
  for t in [1,0]:
   V=old.copy();eps=F(1,10**12)if t else F(0);extra=set()
   if t:
    for f in F0:
     r,c=R[f]
     if c>>j&1:
      for k,(s,a)in enumerate(L):
       if not s&~r:
        u=V.get((f,k),(F(0),F(0)));V[f,k]=(u[0]+eps,u[1]);extra.add((f,k))
   res=[tuple(map(F,SS[i][j]))for i in range(32)]
   for (f,k),(a,b)in V.items():
    if a or b:
     for i,xi in enumerate(L[k][1]):
      if xi:res[i]=(res[i][0]-xi*a,res[i][1]-xi*b)
   c0=inv*Matrix([[res[i][0],res[i][1]]for i in ri]);bad=False
   for h,k in enumerate(Ks):
    f=data[sel[k]][0];a,b=map(coords,c0[h,:]);old0=V.get((f,k),(F(0),F(0)));V[f,k]=old0[0]+a,old0[1]+b
    if sign(V[f,k])<0:bad=True
    for i,xi in enumerate(L[k][1]):
     if xi:res[i]=(res[i][0]-xi*a,res[i][1]-xi*b)
   if not bad and all(not(a or b)for a,b in res):break
  else:raise AssertionError(('no exact',j))
  dat=[(f,k,a.numerator,a.denominator,b.numerator,b.denominator)for(f,k),(a,b)in V.items()if a or b];ret.append(dat)
 dest=D0/f'{m}_exactSum{mode}.json.gz'
 with gzip.open(dest,'wt',compresslevel=6)as f:json.dump(ret,f,separators=(',',':'))
 print('exported exact sum candidates need cold audit',m,mode,len(F0),sum(map(len,ret)),flush=True)
def audit(m,mode):
 L,R=rr(m);V=json.load(gzip.open(D/'shared'/f'{m}_exactSum{mode}.json.gz','rt'));assert len(V)==30;mx=defaultdict(int);cnt=0;full=0;present=set();SCALE=10**8
 for j,W in enumerate(V):
  chk=[[F(0),F(0)]for _ in range(32)];fs={};seen=set()
  for f,k,p,q,s,t in W:
   assert (f,k)not in seen and q>0 and t>0;seen.add((f,k));present.add(f);a=F(p,q),F(s,t);assert sign(a)>0;r,c=R[f];rs,coord=L[k];assert not rs&~r and c>>j&1
   if f not in fs:fs[f]=[[F(0),F(0)]for _ in range(32)]
   for i,xi in enumerate(coord):
    if xi:
     for d in range(2):fs[f][i][d]+=a[d]*xi;chk[i][d]+=a[d]*xi
  assert all(tuple(v)==SS[i][j]for i,v in enumerate(chk))
  for f,z in fs.items():
   r,c=R[f];full+=all(sign(v)>0 for i,v in enumerate(z)if r>>i&1);cnt+=1
   for i,v in enumerate(z):
    if not(v[0]or v[1]):continue
    s=SS[i][j];q=math.ceil(fl(v)/fl(s)*SCALE);ev=lambda a:sign(sub(mul(s,(a,0)),mul(v,(SCALE,0))))
    while ev(q)<0:q+=1
    while ev(q-1)>=0:q-=1
    mx[f]=max(mx[f],q)
 Y=F(sum(mx.values()),SCALE);possible=sum(R[f][1].bit_count()for f in present);assert Y<11;print('PASS exact Γ_COLUMN-SUM width fractional mass',Y,float(Y),'on',len(present),'faces, NO over-coverage throughout all 960 original entries; true full-support on face-columns',full,'/',cnt,'/',possible,'genuine column vectors,',sum(map(len,V)),'positive golden ray coefficients; every normalized column ≤ y_face S; strictly below 11.',flush=True)
if __name__=='__main__':
 m,mode=map(int,sys.argv[1:3]);make(m,mode)if '--make'in sys.argv else audit(m,mode)
