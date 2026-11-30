"""Exact saturation cut for m=1 and 8 short shapes including b, retained
as its own reusable stage before larger-support candidate enumeration."""
from pathlib import Path
R=Path(__file__).resolve().parent
g0=(R/'t10_concurrent_large_m2_saturation.py').read_text()
# Import exact W20/W22 shape graphs, the previous cap census, and real helpers.
exec(g0[:g0.index('@lru_cache(None)\ndef configurations')])
exec(g0[g0.index('@lru_cache(None)\ndef sim'):g0.index('X=json.loads')])
def hcan(F,h):
 C,B=profiles(F)
 return all((x&h).bit_count()!=1 for x in C) and all((x&h).bit_count()==1 for x in B)
@lru_cache(None)
def seedRole(w,t,sh):
 info=I[w]
 cases=set();ct=0
 J,E,U=info
 def union(f):
  u=0
  for j in bits(f):u|=E[j]
  return u
 def square(f,b):
  for q in combinations(bits(f),4):
   D=Counter(x for j in q for x in bits(E[j]))
   if len(D)!=4 or set(D.values())!={2}or b not in D:continue
   g=f^mask(q)
   if not g or E[next(bits(g))]>>b&1:return True
  return False
 def test(f,b,s):
  return (union(f)&~(1<<b)).bit_count()<=s and (f.bit_count()<=s or (s>=3 and square(f,b)))
 for x,F in J:
  for b in U:
   if not x>>b&1:continue
   for p in bits(F):
    C=1<<p;h=K[p]
    if not test(C,b,sh[2]):continue
    U0=F^C
    for S in combinations(bits(U0),t):
     Q=mask(S)
     if t==1:
      if K[S[0]]!=h:continue
     elif K[S[0]]^K[S[1]]!=h:continue
     if not test(Q,b,sh[3]):continue
     m0=U0^Q
     for sa in range(3,min(5,sh[0]+1)+1):
      sb=10-t-sa
      if sb<3 or sb>min(5,sh[1]+1):continue
      for q in combinations(bits(m0),sa):
       A0=mask(q);B0=m0^A0
       if not hcan(A0,h)or not hcan(B0,h):continue
       if A0 not in known or B0 not in known or not test(A0,b,sh[0])or not test(B0,b,sh[1]):continue
       ct+=1
       rr=[union(j)for j in (A0,B0,C,Q)]
       req=tuple(sorted(sum(1<<i for i,r in enumerate(rr)if r>>j&1)for j in bits(x&~(1<<b))))
       sizes=(sa,sb,1,t)
       must=0
       for i,s in enumerate(sh):
        c=s-1
        if sizes[i]>(c if c<=2 else c+1):must|=1<<i
       assert len(req)==7 and all(req)
       cases.add((req,must))
 print('actual saturated layouts W,t,sh',w,t,sh,'physical',ct,'unique roles',len(cases),flush=True)
 return sorted(cases)
D=Counter();keep=[]
for t,n,a,cc,h,sh,W in json.loads((R/'t10_generic_two_dense_one_intersection_stage0.json').read_text()):
 budget=sum(bool(j)for j in h)+1
 if budget==8:
  B0=tuple(sorted(u for u in h if u))
  use=[w for w in W if any(sim(B0,p,m)for p,m in seedRole(w,t,tuple(sh)))]
  if not use:D[t,n,'closed8']+=1;continue
  W=use
 D[t,n,'left']+=1;keep.append((t,n,a,cc,h,sh,W))
print('finished widths with saturated-8 cut',dict(sorted(D.items())),'remaining',len(keep),flush=True)
(R/'t10_generic_two_dense_one_intersection_stage1.json').write_text(json.dumps(keep,separators=(',',':'))+'\n')
