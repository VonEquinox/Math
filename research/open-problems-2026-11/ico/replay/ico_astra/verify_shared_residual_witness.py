"""Minimal genuinely joint (not individually infeasible) example. Recompute both height cones with direct exact coordinate rays from the independent rank-based DD routine. Output two opposite singular residual rays."""
from verify_nine_split3 import h,Odir,prep,rays,bit,masks,A,B
import json
def go():
 z=json.loads((Odir/'square22same_joint_only_example.json').read_text());d=bit(z['canonical_three']);R=rays(d);ans=[]
 for v in z['rays']:
  ix=v['lifted_marks'];uu=0
  for j in ix:uu|=B[j]
  p={r for m,r in R if not(m&uu)and any(r)};assert sorted(p)==list(map(tuple,v['all_projected_extreme_rays']));ans.append(sorted(p));print(ix,sorted(p),flush=True)
 assert len(ans)==2 and len(ans[0])==len(ans[1])==1 and all(x==-y and x for x,y in zip(ans[0][0],ans[1][0]))
 print('PASS individually nonzero exact extreme shape residuals but opposite rays; no positive common gauge. Actual original physical labels',z['row'],'canonical residual ordered rows',masks(d),flush=True)
if __name__=='__main__':
 if not (h.__class__('/tmp/ico_punc9/gauger')).exists():prep()
 go()
