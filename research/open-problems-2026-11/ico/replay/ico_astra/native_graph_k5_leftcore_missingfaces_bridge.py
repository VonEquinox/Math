"""Insert the ninth true nonzero-height source (untouched on the ten chosen native E marks) into an eight-slot 4x4 core. Its four added crosses must supply the *actual* extra P0 target on each of the four previously unreachable Q facets. Decomposing the actual target-column coefficients into opposite-height pairs forces the new label to be positive at all four physical columns and zero on the four corresponding fixed rows simultaneously. This fixes precisely the isolated-contact case, not discarding it."""
from native_graph_k5_leftcore_rgs_orbits import *
from itertools import permutations
from native_graph_k5_calibration_families import fixed
z=t/'cal2';D=json.load((z/'leftAllSlotModels.json').open());P=json.load((z/'leftCoreProof.json').open());other={f:j for j,f in P['otherTrue']};m0=D[0][2][:16];oldm={6,7,8,9};out=[];dig=[]
for idx in(2,5):
 n,m,g,lim=D[idx];assert (n,m)==(4,5);emp=next(j for j in range(m)if all(g[i*m+j]<0 for i in range(n)));q=[[g[i*m+j]for j in range(m)if j!=emp]for i in range(n)];maps=[]
 for i,h in enumerate(GP):
  A=[[h[m0[j*4+k]]for k in range(4)]for j in range(4)];
  for Y in(A,list(zip(*A))):
   for u in permutations(range(4)):
    Y0=[Y[j]for j in u]
    for v in permutations(range(4)):
     if all(q[j][k]==Y0[j][v[k]]for j in range(4)for k in range(4)):maps.append(i)
 assert maps;h=maps[0];M={gperm[h][2][j]for j in oldm};aa=set();tar=[];qf=[];kk=n+emp
 for j in sorted(M):
  f=fixed[j];v=other[j];tar.append(v);qf.append(f);assert S[f][v]==O
 X=[r.copy()for r in lim];a,b,ax,bx=X[kk];a&=~sum(1<<f for f in qf);bx|=sum(1<<v for v in tar)
 for v in tar:a&=sum(1<<i for i in range(24)if S[i][v]!=O)
 for f in range(24):
  if ax>>f&1:b&=SS[f]
 contradiction=bool(ax&~a or bx&~b or not(a&sum(1<<j for j in fixed)));X[kk]=[a,b,ax,bx];dig.append({'source':idx,'map':h,'missing':sorted(M),'label':kk,'native_cols':tar,'fixedrow_ids':qf,'upper':X[kk],'contradiction':contradiction});print('actual isolated source',idx,'four mandatory native extra columns',tar,'projected possible rows',[j for j in fixed if a>>j&1],'conflict',contradiction,flush=True)
 if not contradiction:out.append((n,m,g,X))
(z/'leftEmptyBridge.json').write_text(json.dumps(out,separators=(',',':')));(z/'leftEmptyBridgeDerivation.json').write_text(json.dumps(dig,separators=(',',':')))
