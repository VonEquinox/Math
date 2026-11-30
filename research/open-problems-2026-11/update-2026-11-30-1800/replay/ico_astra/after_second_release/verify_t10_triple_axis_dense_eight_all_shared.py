"""Mixed common triple, two generic dense kernels + actual singleton/path.
Seven output forms are assumed all shared; W20/22 exact signed metric lines,
W26 support-only (safe as its actual slopes could move)."""
from replay_common import *
import json
p=(R/'t10_concurrent_large_m3_saturations.py').read_text()
exec(p[:p.index('p=(R/')])
p=(R/'t10_four_singleton_w20_saturated.py').read_text()
g={**globals()};exec(p[p.index('P=set()'):p.index('def canon')],g)
known=g['sets']
AT={str(beta):(w,U,E,Z) for w,beta,U,E,Z in models((20,22))}
def hcan(F,h):
 C,B=profiles(F)
 return all((x&h).bit_count()!=1 for x in C) and all((x&h).bit_count()==1 for x in B)
@lru_cache(None)
def small(F4,F5):
 F=F4|F5
 o=[]
 U=tuple(i for i in range(30)if not F>>i&1)
 for p in U:
    h=K[p]
    if not hcan(F4,h)or not hcan(F5,h):continue
    for q,r in combinations((i for i in U if i!=p),2):
        if K[q]^K[r]!=h:continue
        v=0
        for j in (*bits(F),p,q,r):v|=K[j]
        if v==63:o.append((p,q,r))
 return tuple(o)
def square(f,E,b):
 for q in combinations(bits(f),4):
  Y=Counter(v for j in q for v in bits(E[j]))
  if b in Y and len(Y)==4 and all(a==2 for a in Y.values()):
   F=f^mask(q)
   if not F or E[next(bits(F))]>>b&1:return True
 return False
def run(w,E,J,F0,b,pairs,metric):
 ct[w,'labelled paired forms']+=1
 for c in range(3):
  p=mask(pairs[c]);q=mask(pairs[(c+1)%3]);r=mask(pairs[(c+2)%3])
  b0=1<<b
  a=p|q|b0;m=p|r|b0
  u=mask(j for j in F0 if E[j]&a==E[j])
  v=mask(j for j in F0 if E[j]&m==E[j])
  if (u|v).bit_count()<8:continue
  ct[w,'structural compatible eight']+=1
  for S0 in combinations(bits(u|v),8):
   F=mask(S0)
   A0=u&F;B0=v&F
   if min(A0.bit_count(),B0.bit_count())<3:continue
   for k in (3,4,5):
    for A in combinations(bits(A0),k):
     x=mask(A);y=F^x
     if y&~B0:continue
     if x not in known or y not in known:continue
     if k==5 and not square(x,E,b):continue
     if k==3 and not square(y,E,b):continue
     ss=small(x,y)
     if ss:
        ct[w,'coflow-legal source families']+=1
        arr.append((w,metric,b,J,F,x,y,list(ss)))
ct=Counter();arr=[]
for w,beta,J,F0,b,p,q,r,z in json.loads((R/'t10_generic_two_dense_triple_axis_mixed_ge8_survivors.json').read_text()):
    assert z=='exact'
    _,U,E,Z=AT[beta]
    run(w,[mask(e)for e in E],J,F0,b,(p,q,r),beta)
print('real W20/W22 metric-ge8 gains',dict(ct),'records',len(arr),flush=True)
n0=len(arr)
for E0,J,F0 in json.loads((R/'t10_triple_axis_dense_w26_eight_survivors.json').read_text()):
    E=[mask(e)for e in E0]
    for b in J:
      T=set(J)-{b}
      for cp in combinations(sorted(T),2):
       Q=sorted(T-set(cp))
       for p in combinations(Q,2):
        q=tuple(x for x in Q if x not in p)
        if p>q:continue
        run(26,E,J,F0,b,(cp,p,q),E0)
print('actual all-shared W26 conservative records',len(arr)-n0,'total',len(arr),dict(ct),flush=True)
(R/'t10_triple_axis_dense_eight_all_shared_survivors.json').write_text(json.dumps(arr,separators=(',',':'))+'\n')
