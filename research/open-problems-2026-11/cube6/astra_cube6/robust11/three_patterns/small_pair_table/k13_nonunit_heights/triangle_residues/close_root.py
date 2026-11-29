import root_lanes as r
from pathlib import Path
import json,concurrent.futures,os
# Revisit genuinely still missing single colour roots of one candidate family using a different solver, not the parent bulk queue.
P=r.p/f'root-lanes-{r.prefix}.jsonl';X=r.all_targets()
for t in r.secs:
 known=r.known();A=[j for j in X if j[:2]not in known and j[2]==0];print('revisit unlifted missing',len(A),flush=True)
 def run(j):return r.check(j,t,r.mode)
 with concurrent.futures.ThreadPoolExecutor(max_workers=r.threads)as pool:
  for v in pool.map(run,A):
   if v is None:continue
   with P.open('a')as f:f.write(json.dumps(v,separators=(',',':'))+'\n')
   if v['verdict']=='YES':raise SystemExit
