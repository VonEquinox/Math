"""Eight-shape saturation with all compatible local forms used; exact physical
W20/W22 orbits, true common K6 circulation, and simultaneous incidence roles."""
from pathlib import Path
import json
q=Path(__file__).resolve().parent/'t10_concurrent_large_m3_saturations.py'
s=q.read_text()
exec(s[:s.index('X=json.loads')])
# E, Z algebraic source graph orbits use true row labels. Stabilizer restricts b.
I={}
for W in (20,22):
 D={tuple(sorted(g['vertex'](e,z))):(e,z)for e,z,p in ALL if p[0][-1]==W}
 while D:
  name=min(D);e,z=D[name];Vt=g['vertex'](e,z)
  R0={g['eqv'](Vt,i,j)for i,j in g['GA']};assert R0<=set(D)
  for a in R0:del D[a]
  ss=[k for k,(x,y)in enumerate(Vt)if x.bit_count()>=2]
  stab=[(i,j)for i,j in g['GA']if g['eqv'](Vt,i,j)==name]
  who={u:k for k,u in enumerate(Vt)}
  root=set(ss);reps=[]
  while root:
   b=min(root);reps.append(b)
   vv={who[(g['im'](Vt[b][0],i),g['im'](Vt[b][1],j))]for i,j in stab};assert vv<=root
   root-=vv
  F=[];em=tuple(mask(a)for a in e)
  for j in combinations(ss,8):
   x=mask(j);f=mask(i for i,k in enumerate(em)if k&x==k)
   if f.bit_count()>=11:
    assert f.bit_count()==11
    F.append((x,f))
  assert F
  I[W]=(F,em,reps)
print('actual width saturation inventories by W',{w:(len(F),len(b))for w,(F,E,b)in I.items()},flush=True)
@lru_cache(None)
def configurations(w,sh):
 J,E,U=I[w]
 totals=Counter();out=set()
 def union(f):
  t=0
  for a in bits(f):t|=E[a]
  return t
 def circ(f,b):
  for q in combinations(bits(f),4):
   H=Counter(v for j in q for v in bits(E[j]))
   if b in H and len(H)==4 and set(H.values())=={2}:
    r=f^mask(q)
    if not r or E[next(bits(r))]>>b&1:return True
  return False
 def cap(f,b,i):
  n=sh[i]
  return (union(f)&~(1<<b)).bit_count()<=n and (f.bit_count()<=n or (n>=3 and circ(f,b)))
 for u,f in J:
  for b in U:
   if not u>>b&1:continue
   for sk in range(1,min(2,sh[3])+1):
    for q in combinations(bits(f),sk):
     sm=mask(q)
     if not cap(sm,b,3):continue
     e=f^sm
     for tk in range(3,min(5,sh[2]+1)+1):
      if e.bit_count()-tk<6:continue
      for q in combinations(bits(e),tk):
       t=mask(q)
       if t not in known or profiles(t)[1] or not cap(t,b,2):continue
       r=e^t
       for ak in range(3,min(5,sh[0]+1)+1):
        bk=r.bit_count()-ak
        if not 3<=bk<=min(5,sh[1]+1):continue
        for q in combinations(bits(r),ak):
         a=mask(q);bb=r^a
         totals['tested strong physical partitions']+=1
         if a not in known or bb not in known or not cap(a,b,0)or not cap(bb,b,1):continue
         if not coflow(a,bb,sm):continue
         nn=0
         for i in bits(f):nn|=K[i]
         if nn!=63:continue
         M=[]
         for vert in bits(u&~(1<<b)):
          m=0
          for i,z in enumerate((a,bb,t,sm)):
           if union(z)>>vert&1:m|=1<<i
          M.append(m)
         # Group of c0 shapes may be forced to use them all: shrinking by one
         # leaves below actual number for c0<=3 or when saturated by c0+1.
         must=0
         for i,z in enumerate((a,bb,t,sm)):
          q=sh[i]-1
          if z.bit_count()>(q if q<3 else q+1):must|=1<<i
         assert len(M)==7 and all(M)
         out.add((tuple(sorted(M)),must))
 print('coflow-saturated actual shape roles',w,sh,len(out),dict(totals),flush=True)
 return tuple(sorted(out))
@lru_cache(None)
def sim(E,F,must):
 def rec(t,a):
  if not a:return not t
  b=a[0];seen=set()
  for i,c in enumerate(t):
   if c in seen:continue
   seen.add(c)
   if (b&c)==b and ((c&must)&b)==(c&must) and rec(t[:i]+t[i+1:],a[1:]):return True
  return False
 return rec(E,tuple(sorted(F,key=lambda x:-x.bit_count())))
X=json.loads((R/'t10_concurrent_large_m2_canonical.json').read_text())
D=Counter();store0=[]
for n,a,c,H0,sh in X:
 m=sum(bool(z)for z in H0)+1
 if m<=7:
  assert all(max(cap[w,m])<11 for w in I if n+1>=w)
  D[n,'≤7 shape cap']+=1;continue
 if m==8:
  z=tuple(sorted(t for t in H0 if t));assert len(z)==7
  if not any(sim(z,p,r)for w in I if n+1>=w for p,r in configurations(w,tuple(sh))):
   D[n,'8 shape saturation']+=1;continue
 D[n,'left']+=1;store0.append((n,a,c,H0,sh))
print('M2 exact cuts',dict(sorted(D.items())),'left',len(store0),flush=True)
(R/'t10_concurrent_large_m2_after_saturations.json').write_text(json.dumps(store0,separators=(',',':'))+'\n')
