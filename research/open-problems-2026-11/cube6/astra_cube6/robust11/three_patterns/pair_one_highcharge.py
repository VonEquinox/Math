"""For hole multiplicity one, eliminate every sole hitting sheet except a cross-edge (second cost -27) or unit 2111 (second cost 3), if exact lattice audit succeeds."""
import pair_double_lattice as L
from collections import Counter,defaultdict
from itertools import permutations,combinations_with_replacement
import numpy as np
w=L.w;p=L.p;x=L.x;V=L.V;unilateral=[i for i,z in enumerate(L.loss)if z[0]>0 and z[1]==0];assert len(unilateral)==50
repre={};cnt=Counter()
for d,c in L.ss:
 if 60-L.u@(x@c[:6]==d)>23:continue
 for z in set(permutations(c)):
  a=(x@z[:6]==d).astype(int);l,m=60-L.u@a,60-L.v@a
  if not a[3]:continue
  cnt[l,m]+=1;key=(d,tuple(sorted(z[:2])),tuple(sorted(z[2:])));repre[key]=(int(l),int(m),a[V])
print('actual h=1 through columns in original budget by losses',dict(cnt));stats=Counter()
for k,(l,m,a)in sorted(repre.items()):
 if m>25:continue
 if m<23:
  assert l==0 and m in(-27,3);continue
 assert m==23
 for special in [None]+unilateral:
  ll=0 if special is None else L.loss[special][0]
  if l+ll>23:continue
  y=np.full(62,11)-a-(0 if special is None else L.D[:,special]);a0,b0=23-l-ll,25-m;assert b0<=2
  stats['systems']+=1
  for n in range(b0+1):
   for vs in combinations_with_replacement(range(62),n):
    if sum(w(V[i])for i in vs)!=a0 or sum(w(V[i]^3)for i in vs)!=b0:continue
    z=y.copy()
    for i in vs:z[i]+=1
    stats['charged']+=1;stats['survive']+=L.sig(z)
print('single through high-cost marked cases',stats,'remaining (l,m) under h(q)=1 if zero survivors: (0,-27) or (0,3).')
