"""Adds true half-ownership variables to the two-exclusive-label nine-term residual. A fixed positive cell with at most two covering enlarged rectangles has at least one actual half-owner. If both are half-owners, the cross ratio cannot be <1/4; for a private and a half-owner it cannot be <1/2. Parameter intervals/cap faces are certified by independent bilinear endpoint interpolation. No equality/positive contribution inferred from an optional rectangle."""
from pathlib import Path
p=Path(__file__).resolve().parent
s=(p/'native_graph_k5_two_exclusive.py').read_text()
s=s.replace("strong=conditional=0","""heavy={q:[vn('half',*q,k)for k in H]for q in P}
 for q in P:
  hs=heavy[q];vs=z[q]
  for k in H:add(-hs[k],vs[k]);add(-priv[q][k],hs[k])
  if q not in hard:continue
  # If no half-owner was selected, every subset of two possible owners must leave at least one other covering rectangle, hence there are >=3 supporters.
  for i,j in combinations(H,2):add(*hs,*(vs[k]for k in H if k!=i and k!=j))
 strong=conditional=0""")
start=s.index('  det=[[');end=s.index(" print('PASS exact",start)
u=s[start:end];u=u.replace('det=[[sign(sub(mul(V[i][s][j],V[a][q][b]),mul(V[i][s][b],V[a][q][j])))','det=[[sign(sub(mul(V[i][s][j],V[a][q][b]),mul((den,0),mul(V[i][s][b],V[a][q][j]))))').replace('pr=priv[i,j];qr=priv[a,b]',"pair=[(priv[i,j],priv[a,b])]if den==1 else([(priv[i,j],heavy[a,b]),(heavy[i,j],priv[a,b])]if den==2 else[(heavy[i,j],heavy[a,b])])").replace('for k in H:add(-pr[k],-qr[k])','for pr,qr in pair:\n    for k in H:add(-pr[k],-qr[k])').replace('for k in H:add(*c,-pr[k],-qr[k])','for pr,qr in pair:\n     for k in H:add(*c,-pr[k],-qr[k])')
s=s[:start]+'  for den in (1,2,4):\n'+'\n'.join(' '+a for a in u.rstrip().split('\n'))+'\n'+s[end:];s=s.replace("D/'K5twoShore.json'","D/'K5twoShoreH.json'");(p/'native_graph_k5_two_exclusive_half.py').write_text(s)
