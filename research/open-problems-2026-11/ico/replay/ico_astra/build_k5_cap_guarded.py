"""Entire 12-dimensional cap cube is reduced only by verified actual target/shape automorphisms. Within a fixed true zero pattern a new nine-label ordering is freely allowed. Every anchor is rechecked against that exact pattern; never combine a new and a prior incompatible label order. Residual full numerical feasibility is not inferred just from SAT."""
from pathlib import Path
p=Path(__file__).resolve().parent;s=(p/'native_graph_k5_two_halfmid.py').read_text()
s=s.replace('for k,(i,j)in enumerate(A):add(at[i][k]);add(bt[j][k])','pass # state-local independent anchors below')
s=s.replace('for k in range(len(A),K-1):','for k in range(K,K-1):')
needle="strong=conditional=0"
e="""# At least eight residual labels occur on the verified true 10x30 mandatory anchor core, from its exact width-7 DRAT and width-8 construction.
 core=[i for i in range(ns)if i not in vary];assert len(core)==10
 for a,b in combinations(H,2):add(*(at[i][k]for i in core for k in(a,b)))
 # Independently justified physical target K5 reorientation + case-local nine-label relabeling.
 dd=json.load((D/'K5capOrbits.json').open());row=dd['rows'];assert set(row)==vary;cl={};FP={}
 for ff in sorted(D.glob('K5branches[0-9].json')):FP.update({int(a):v for a,v in json.load(ff.open()).items()})
 for raw,orbit in dd['orbits']:
  if raw not in FP:raise RuntimeError('incomplete anchor table')
  sig=[(raw>>j)&1 for j in range(12)];active={(i,j)for i in range(ns)for j in range(nc)if V[i][sig[row.index(i)] if i in vary else 0][j]!=O};anc=FP[raw];assert all((i,j)in active for i,j in anc)and all((i,b)not in active or(a,j)not in active for(i,j),(a,b)in combinations(anc,2))
  if len(anc)>K:continue
  qcase=vn('case',raw);cl[raw]=qcase
  for j,i in enumerate(row):add(-qcase,(1 if sig[j]else -1)*cap[i])
  for k,(i,j)in enumerate(anc):add(-qcase,at[i][k]);add(-qcase,bt[j][k])
  for k in range(len(anc),K-1):
   pr=None
   for i in range(ns):
    a,b=at[i][k:k+2];pre=[] if pr is None else[-pr];add(-qcase,*pre,-a,b);pr=vn('caselex',raw,i,k);add(-qcase,*pre,-a,-b,pr);add(-qcase,*pre,a,b,pr)
 add(*cl.values())
 (D/'K5capGuards.json').write_text(json.dumps({'case':cl,'flag':cap,'row':row},separators=(',',':')))
 strong=conditional=0"""
s=s.replace(needle,e).replace("D/'K5twoShoreHM.json'","D/'K5twoShoreGuards.json'");(p/'native_graph_k5_two_guarded.py').write_text(s)
