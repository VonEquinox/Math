from native_graph_k5_cal1_quota import *
from fractions import Fraction as F
q=json.load((t/'cal2/leftCoreProof.json').open());Q=[sum(1<<j for j,z in enumerate(r)if any(F(a)for a in z))for r in q['vertices']];matches={int(v):int(k)for k,v in q['match'].items()};withfile=t/'cal2/leftMarkCell.dat'
with withfile.open('w')as f:
 print(*H,*fixed,file=f);print(*SS,file=f);print(*Q,file=f);print(*(matches.get(i,-1)for i in range(12)),file=f);print(*q['missing'],file=f);print(len(P2),file=f)
 for i,j in P2:a,b=C0[i];c,d=C0[j];print(30*a+b,30*c+d,file=f)
