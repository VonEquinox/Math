"""Check explicit proper local geometric obstructions among rows ALREADY fixed. This is not a dual and not an assertion-based omission. Local counts: 6D needs 18, 5D needs 17, 4D needs at least 15."""
from itertools import combinations
from seven19_seed_price_replay import E,CUT,cube
def reject(gs,B):
 for e in gs:
  d=cube^CUT[e];re=[i for i in range(8)if i!=e[1]];cuts={CUT[z]&d:z for z in combinations(re,2)};r=[h&d for h in B]
  if r.count(0)>1:return ['one-fold excess loss',e,r.count(0)]
  for h,edge in cuts.items():
   if r.count(h)>1:return ['one-fold repeated true cut',e,edge,r.count(h)]
  ed={cuts[q]for q in r if q in cuts}
  for tri in combinations(re,3):
   if all(t in ed for t in combinations(tri,2)):return ['one-fold genuine triangle',e,tri]
  for f in sorted(ed):
   df=d&(cube^CUT[f]);rr=[u for u in re if u!=f[1]];vals=[h&df for h in B];cs=[df&CUT[z]for z in combinations(rr,2)]
   if vals.count(0)>2:return ['two-fold excess loss',e,f,vals.count(0)]
   for z in cs:
    if vals.count(z)>2:return ['two-fold triple true cut',e,f,str(z),vals.count(z)]
 return None
