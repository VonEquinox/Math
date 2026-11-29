"""Orbit-first exact cyclic kernel check on native rhombic rows; true failure is every coordinate nonzero, not merely a nontrivial kernel."""
from native_three_defect_orbits import Krows,group,Counter,Matrix,combinations
def get():
 K=Krows();G=group();U=set(combinations(range(30),4));O=[];res=Counter()
 while U:
  d=min(U);orb={tuple(sorted(g[j]for j in d))for g in G};assert orb<=U;U-=orb
  X=Matrix([K[j]for j in d]);ks=X.T.nullspace();t=len(ks)
  genuine=all(any(v[j]!=0 for v in ks)for j in range(4));res[t,genuine]+=len(orb)
  if genuine:O.append((d,len(orb),t))
 print('all 27,405 native four-row subsets, nullity and genuinely all four possible',sorted(res.items()),flush=True);print('source orbit sizes by extra dimension',[(t,sum(v for d,v,r in O if r==t),sum(1 for d,v,r in O if r==t))for t in (1,2)],flush=True);print('native four-defect literal geometric orbit representatives',O,flush=True);return O
if __name__=='__main__':get()
