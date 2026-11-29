from native_graph_k5_closed_pencil_fold import *
RX=[]
for (rp,cp),(c,d)in S.items():
 # rp/cp are fold representatives, reconstruct full involution from the true difference row heights
 g0=next((g for (r,g)in G if all((r[i] if sign(c[i])<0 else i)==v for i,v in enumerate(rp))and all((g[j]if sign(d[j])>0 else j)==v for j,v in enumerate(cp))),None)
 if g0 not in RX:RX.append(g0)
H={tuple(range(N))};q=list(H)
while q:
 u=q.pop()
 for v in RX:
  w=tuple(u[v[j]]for j in range(N))
  if w not in H:H.add(w);q.append(w)
orb=[];seen=set()
for j in range(N):
 if j not in seen:
  z=sorted({g[j]for g in H});seen.update(z);orb.append(z)
print('reflection subgroup number',len(H),'orbits physical index',[[J[E[j]]for j in s]for s in orb],flush=True)
# Probe ordered mirror unfolding (three source reflections) from one representative per orbit; one-sided application to each whole partial convex hull required, so each move adds at most two inequalities.
ref=[];j0=0
for gp in RX:
 dd=next(d for(rp,cp),(c,d)in S.items()if all((gp[j]if sign(d[j])>0 else j)==v for j,v in enumerate(cp)));ref.append((gp,[sign(x)for x in dd]))
from itertools import product
for s in product(*orb):
 for steps in product(range(len(ref)),repeat=3):
  o=set(s)
  for r in steps:
   perm,d=ref[r]
   if len({d[j]for j in o}-{0})>1:break
   o|={perm[j]for j in o}
  else:
   if len(o)==N:print('YES shared three-mirror halfspace construction source sizes',len(s),s,steps,o,flush=True);raise SystemExit
print('NO full target reached in three one-sided mirror reflections from exactly one representative per reflection orbit',len(orb),'initial representatives (not a proof against unstructured sources).',flush=True)
