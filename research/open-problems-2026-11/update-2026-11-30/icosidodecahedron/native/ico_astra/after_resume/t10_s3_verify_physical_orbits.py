from real_rays import H
from native_global_balance_joint_exact import Gp
import json
K=json.loads((H/'ten_nine/k6Native.json').read_text())['edge']
M=[sum(1<<j for j,e in enumerate(K)if i in e)for i in range(6)]
assert len(Gp)==120 and len({tuple(p)for p,_ in Gp})==120
for p,_ in Gp:
 W=[sum(1<<p[j]for j in range(30)if m>>j&1)for m in M]
 assert set(W)==set(M)
print('PASS all 120 literal H3 column permutations preserve the six K6 stars and hence scalar pure circulation support')
