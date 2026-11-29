"""Read the recorded full cover, none of the stored numeric claims, and recompute a 4-private-cell strict coupling from scratch."""
from refined_cnf import load
from residual_screen import O,sign,mul,sub,add,div
from pathlib import Path
import json
R=json.loads(Path(__file__).with_name('full_freestanding_joint_core.json').read_text())['rectangles']
S=load(False);n,m=len(S),len(S[0]);assert len(R)==11
def owner(i,j):return [k for k,(a,b) in enumerate(R) if a>>i&1 and b>>j&1]
assert all(bool(owner(i,j))==(x!=O)for i,r in enumerate(S)for j,x in enumerate(r))
i,j=9,4
total=O
for k,a,c in [(0,23,13),(5,0,21)]:
 assert owner(i,c)==[k] and owner(a,j)==[k]
 cross=S[a][c];assert sign(cross)>0
 delta=div(mul(S[i][c],S[a][j]),cross)
 assert sign(delta)>0 and sign(sub(S[i][j],delta))>0
 print('label',k,'private',((i,c),S[i][c]),((a,j),S[a][j]),'upper bound on cross',cross,'lower bound on target',delta)
 total=add(total,delta)
assert total==(8,4)and S[i][j]==(4,4)and sub(total,S[i][j])==(4,0)
print('VERIFIED: resultant two linear inequalities in the two target summands, total',total,'> capacity',S[i][j],'excess 4')
