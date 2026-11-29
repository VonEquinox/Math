"""Only exact integer capacity inequalities retire/remove. LP heuristic supplies y>=0; all cuts and aggregate quotas are re-evaluated with integers."""
from pathlib import Path
import json,sys,numpy as np,os
from scipy.optimize import linprog
p=Path(sys.argv[1]);M=np.fromfile(p/'noncut.u64',np.uint64);G=json.loads((p/'graphs.json').read_text());log=[]
def sep(B,d):
 picks=set(np.linspace(0,len(B)-1,min(48,len(B))).astype(int));n=B.shape[1];f=d.astype(float)
 for it in range(150):
  I=sorted(picks);sol=linprog(-f,A_ub=B[I],b_ub=np.ones(len(I)),bounds=[(0,1)]*n,method='highs');assert sol.success; y=sol.x;v=B@y;t=np.flatnonzero(v>1+1e-7)
  if not len(t):break
  q=t[np.argsort(v[t])[-min(len(t),32):]];picks.update(q.tolist())
 return np.maximum(np.rint(y*1000000),0).astype(np.int64)
for g in sorted(G,key=lambda t:t[-1]):
 if g[-2]!='retain':continue
 id=g[0];a=json.loads((p/f'{id}.json').read_text());r=a['r'];d=np.array(a['needs'],np.int64);I=np.flatnonzero(d);J=np.fromfile(p/f'{id}.i32',np.int32);counts=[len(J)]
 for it in range(8):
  B=((M[J,None]>>I.astype(np.uint64)[None,:])&1).astype(float);y=sep(B,d[I]);pr=(B@y.astype(float)).astype(np.int64);maxi=int(pr.max());rhs=int(d[I]@y);lo=rhs-(r-1)*maxi;assert np.max(np.abs(y))*64*14<2**50 and np.all(y>=0)
  if rhs>r*maxi:J=J[:0]
  else:J=J[pr>=lo]
  counts.append(len(J))
  if not len(J)or len(J)==len(B):break
 (p/f'{id}.lp.i32').write_bytes(J.tobytes());log.append([id,r,counts]);print('graph',id,'noncuts',r,'domain',counts,flush=True)
(p/'lp.json').write_text(json.dumps(log));print('complete 62 graph relaxations:',sum(v[-1][-1]==0 for v in log),'actual NO roots; remainder',sum(bool(v[-1][-1])for v in log),flush=True)
